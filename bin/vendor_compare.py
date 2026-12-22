#!/usr/bin/env python3
"""
Compare a vendor pipeline's count matrix with one of the pipeline's STARsolo runs for the
same sample (standard library only).

Inputs:
  --pipeline    which vendor pipeline wrote --vendor (lib/VendorPipelines.groovy's keys):
                  cellranger    filtered_feature_bc_matrix/: barcodes '<barcode>-1', genes by
                                gene_id; features other than 'Gene Expression' are left out
                  dropseqtools  DigitalExpression's matrix: genes x cells, tab-separated, header
                                'GENE' + barcodes, genes by the names bin/dropseq_tools_gtf.py
                                gives them (plain or .gz); a repaired barcode ends in 'N'
                  splitpipe     DGE_filtered/: count_matrix.mtx (cells x genes), all_genes.csv
                                (gene_id) and cell_metadata.csv, whose cells are named by their
                                wells (bc1_well/bc2_well/bc3_well, bc1_wind/bc2_wind/bc3_wind)
                  rhapsody      <run>_RSEC_MolsPerCell_MEX.zip: cells named by their Cell_Index,
                                genes by name
  --vendor      the vendor matrix (a file, a directory or the zip above)
  --starsolo    the STARsolo matrix of the cells the pipeline called: a directory with
                barcodes.tsv, features.tsv and one .mtx (plain or .gz; matrix.mtx preferred)
  --whitelist   the sample's whitelist, one file per barcode segment in segment order (plain
                lists, or tables whose field of only A/C/G/T is the barcode): it translates
                split-pipe's wells and BD Rhapsody's Cell_Index into barcodes
  --wells       split-pipe's well CSV (bci,sequence,uid,well,stype): a round-1 well becomes its
                oligo-dT ('T') barcode, as PARSEBIO_COLLAPSE_BC1 writes it for the mappers

Cells are named as STARsolo names them, then lined up with bin/barcode_match.py: exactly, by
Drop-seq tools' repaired '...N' barcodes (bin/n_prefix.py), or with the '_' between barcode
segments disregarded. A split cell barcode is its segments joined with '_' (CB_UMI_Complex):

  splitpipe   <bc1 of the round-1 well>_<bc2 of wind 2>_<bc3 of wind 3>
  rhapsody    Cell_Index - 1 = ((i1 * n2) + i2) * n3 + i3, with n2, n3 the lengths of the
              second and third whitelist (96 for the original beads, 384 for the enhanced
              ones): <CLS1 i1>_<CLS2 i2>_<CLS3 i3>

When under half of the smaller of the two cell sets is lined up, the JSON says why that
probably is (barcode_match.diagnose) and a warning is printed: a wrong translation shows up
there. The smaller set, as a pipeline that calls far more cells than the other (a knee on few
reads) is a difference in cell calling, not in barcodes.

Outputs (prefix --prefix, default '<run_id>_<pipeline>'):
  <prefix>_vs_starsolo.json  cells called by both / by one only; per-cell UMI correlation
      (Pearson on log10 UMIs, Spearman) over the cells of both, and the median vendor /
      STARsolo UMI ratio; per-gene correlation of the summed counts over those cells (Pearson
      on log10(1 + UMIs), Spearman) of the genes found in either, and the genes found by each
      and by both.
  <prefix>_vs_starsolo.tsv   one row per cell: the vendor's name for it, its barcode in each
      matrix, both UMI totals, and who called it.

The pipelines count different things: the pipeline's matrix (GeneFull_Ex50pAS) holds exonic and
intronic reads with multi-mappers distributed, Drop-seq tools only uniquely mapped reads within
exons or UTRs, and so on. The correlations, not the ratio, say whether they agree.
"""

import argparse
import csv
import gzip
import json
import math
import os
import re
import sys
import zipfile
from typing import Dict, List, Optional, Sequence, Set, Tuple

from barcode_match import diagnose, match, normalise
from dropseq_tools_gtf import gene_names

PIPELINE_NAMES = {
    "cellranger": "Cell Ranger",
    "dropseqtools": "Drop-seq tools",
    "splitpipe": "split-pipe",
    "rhapsody": "BD Rhapsody",
}

# Below this share of the smaller cell set lined up, the match is diagnosed
POOR_MATCH = 0.5

_DNA = re.compile(r"^[ACGTN]+$")


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------

def open_text(path: str):
    """Text handle on ``path``, through gzip when it is gzipped (by content, not name)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt", newline="") if magic == b"\x1f\x8b" else open(path, newline="")


def find_file(directory: str, names: Sequence[str]) -> Optional[str]:
    for name in names:
        for candidate in (name, name + ".gz"):
            path = os.path.join(directory, candidate)
            if os.path.exists(path):
                return path
    return None


def find_dir_with(root: str, name: str) -> Optional[str]:
    """The first directory at or under ``root`` that holds ``name`` (plain or .gz)."""
    for directory, _dirs, files in sorted(os.walk(root)):
        if name in files or name + ".gz" in files:
            return directory
    return None


def read_lines(path: str) -> List[str]:
    with open_text(path) as fh:
        return [line.rstrip("\r\n") for line in fh if line.strip()]


def read_whitelist(path: str) -> List[str]:
    """
    A whitelist's barcodes in file order: a plain list, or a table whose field of only A/C/G/T
    is the barcode (a header without one is skipped).
    """
    barcodes = []
    for line in read_lines(path):
        fields = [f.strip().strip('"') for f in re.split(r"[,\t ]+", line)]
        dna = [f for f in fields if f and _DNA.match(f.upper())]
        if dna:
            barcodes.append(dna[0].upper())
    return barcodes


def read_wells(path: str) -> Dict[str, str]:
    """split-pipe's well CSV (bci,sequence,uid,well,stype): each well's oligo-dT barcode."""
    with open_text(path) as fh:
        rows = list(csv.DictReader(fh))
    t_of: Dict[str, str] = {}
    for row in rows:
        if (row.get("stype") or "").strip().upper() == "T" and row.get("well") and row.get("sequence"):
            t_of.setdefault(row["well"].strip(), row["sequence"].strip().upper())
    if not t_of:
        raise SystemExit(f"ERROR: {path} holds no oligo-dT ('T') barcode per well (columns well, sequence, stype)")
    return t_of


# ---------------------------------------------------------------------------
# Matrices
# ---------------------------------------------------------------------------

def mtx_header(path: str) -> Tuple[int, int, int]:
    with open_text(path) as fh:
        for line in fh:
            if not line.startswith("%"):
                rows, cols, entries = (int(x) for x in line.split()[:3])
                return rows, cols, entries
    raise SystemExit(f"ERROR: {path} has no MatrixMarket size line")


def cells_by_rows(path: str, n_features: int, n_cells: int, default: bool) -> bool:
    """Whether ``path`` holds cells in its rows, from its size; ``default`` when it can't tell."""
    rows, cols, _ = mtx_header(path)
    if (rows, cols) == (n_features, n_cells) and (rows, cols) != (n_cells, n_features):
        return False
    if (rows, cols) == (n_cells, n_features) and (rows, cols) != (n_features, n_cells):
        return True
    if (rows, cols) in ((n_features, n_cells), (n_cells, n_features)):
        return default
    raise SystemExit(f"ERROR: {path} is {rows} x {cols}, but there are {n_features} features and {n_cells} cells")


def mtx_totals(path: str, n_features: int, n_cells: int, rows_are_cells: bool,
               feature_ok: Optional[List[bool]], keep: Set[int]) -> Tuple[List[float], List[float]]:
    """
    UMIs per cell (of the features kept) and UMIs per feature summed over the cells in ``keep``.
    """
    kept = [False] * n_cells
    for c in keep:
        kept[c] = True
    cell_totals = [0.0] * n_cells
    gene_totals = [0.0] * n_features
    with open_text(path) as fh:
        header_seen = False
        for line in fh:
            if line.startswith("%"):
                continue
            if not header_seen:
                header_seen = True     # rows cols entries
                continue
            fields = line.split()
            if len(fields) < 3:
                continue
            a, b, x = int(fields[0]) - 1, int(fields[1]) - 1, float(fields[2])
            c, g = (a, b) if rows_are_cells else (b, a)
            if feature_ok is not None and not feature_ok[g]:
                continue
            cell_totals[c] += x
            if kept[c]:
                gene_totals[g] += x
    return cell_totals, gene_totals


class Matrix:
    """
    A count matrix as the comparison reads it: its cells (the matrix's own names, and the
    barcode STARsolo would give each), its genes under one key, and two passes over the counts.
    """
    gene_key = "gene_id"      # gene_id, gene_name (the feature's name), dropseq_name

    def __init__(self):
        self.cells: List[str] = []         # the matrix's own names
        self.barcodes: List[str] = []      # as STARsolo spells them
        self.genes: List[str] = []         # under gene_key
        self.notes: List[str] = []

    def totals(self, keep: Set[int]) -> Tuple[List[float], Dict[str, float]]:
        """UMIs per cell, and UMIs per gene summed over the cells (indices) in ``keep``."""
        raise NotImplementedError


class MexMatrix(Matrix):
    """A 10x-style directory: barcodes.tsv, features.tsv (or genes.tsv), a .mtx (genes x cells)."""

    def __init__(self, directory: str, gene_key: str = "gene_id", expression_only: bool = False):
        super().__init__()
        self.gene_key = gene_key
        barcodes_path = find_file(directory, ["barcodes.tsv"])
        features_path = find_file(directory, ["features.tsv", "genes.tsv"])
        matrix_path = find_file(directory, ["matrix.mtx"])
        if matrix_path is None and os.path.isdir(directory):
            mtx = sorted(f for f in os.listdir(directory) if f.endswith(".mtx") or f.endswith(".mtx.gz"))
            matrix_path = os.path.join(directory, mtx[0]) if mtx else None
        if not (barcodes_path and features_path and matrix_path):
            raise SystemExit(f"ERROR: {directory} needs barcodes.tsv, features.tsv and a .mtx")
        self.matrix_path = matrix_path

        self.cells = [line.split("\t")[0].strip() for line in read_lines(barcodes_path)]
        self.barcodes = list(self.cells)
        self.gene_ids: List[str] = []
        self.gene_names: Dict[str, Optional[str]] = {}
        self.feature_ok: Optional[List[bool]] = [] if expression_only else None
        for line in read_lines(features_path):
            fields = line.split("\t")
            if not fields[0]:
                continue
            gene_id = fields[0]
            self.gene_ids.append(gene_id)
            name = fields[1] if len(fields) > 1 and fields[1] and fields[1] != gene_id else None
            self.gene_names.setdefault(gene_id, name)
            if self.feature_ok is not None:
                self.feature_ok.append(len(fields) < 3 or fields[2] == "Gene Expression")
        self.genes = self.keyed(self.gene_key)
        self.rows_are_cells = cells_by_rows(matrix_path, len(self.gene_ids), len(self.cells), default=False)

    def keyed(self, key: str) -> List[str]:
        """Each feature under ``key``: its gene_id, its name (or ID), or Drop-seq tools' name."""
        if key == "gene_id":
            return list(self.gene_ids)
        if key == "dropseq_name":
            names = gene_names(self.gene_names.items())
            return [names.get(g, g) for g in self.gene_ids]
        return [self.gene_names.get(g) or g for g in self.gene_ids]

    def totals(self, keep: Set[int]) -> Tuple[List[float], Dict[str, float]]:
        cell_totals, feature_totals = mtx_totals(self.matrix_path, len(self.gene_ids), len(self.cells),
                                                 self.rows_are_cells, self.feature_ok, keep)
        gene_totals: Dict[str, float] = {}
        for gene, total, ok in zip(self.genes, feature_totals, self.feature_ok or [True] * len(self.genes)):
            if ok:
                gene_totals[gene] = gene_totals.get(gene, 0.0) + total
        return cell_totals, gene_totals


class DropseqToolsMatrix(Matrix):
    """DigitalExpression's dense matrix: genes x cells."""
    gene_key = "dropseq_name"

    def __init__(self, path: str):
        super().__init__()
        self.path = path
        with open_text(path) as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
        self.cells = [b.strip('"') for b in header[1:]]
        self.barcodes = list(self.cells)
        self.notes.append("Drop-seq tools counts uniquely mapped reads within exons and UTRs by default.")

    def totals(self, keep: Set[int]) -> Tuple[List[float], Dict[str, float]]:
        kept = [i in keep for i in range(len(self.cells))]
        cell_totals = [0.0] * len(self.cells)
        gene_totals: Dict[str, float] = {}
        with open_text(self.path) as fh:
            fh.readline()
            for line in fh:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 2:
                    continue
                gene = fields[0].strip('"')
                total = 0.0
                for i, value in enumerate(fields[1:]):
                    if value != "0":
                        x = float(value)
                        cell_totals[i] += x
                        if kept[i]:
                            total += x
                gene_totals[gene] = gene_totals.get(gene, 0.0) + total
        return cell_totals, gene_totals


class CellRangerMatrix(MexMatrix):
    """filtered_feature_bc_matrix/: '-1' left off the barcodes, only Gene Expression features."""

    def __init__(self, directory: str):
        super().__init__(directory, gene_key="gene_id", expression_only=True)
        self.barcodes = [normalise(b) for b in self.cells]


class SplitpipeMatrix(Matrix):
    """DGE_filtered/: count_matrix.mtx (cells x genes), all_genes.csv, cell_metadata.csv."""
    gene_key = "gene_id"

    def __init__(self, directory: str, whitelist: List[List[str]], wells: Optional[Dict[str, str]],
                 bc1_collapsed: bool):
        super().__init__()
        matrix_path = find_file(directory, ["count_matrix.mtx"])
        genes_path = find_file(directory, ["all_genes.csv"])
        cells_path = find_file(directory, ["cell_metadata.csv"])
        if not (matrix_path and genes_path and cells_path):
            raise SystemExit(f"ERROR: {directory} needs count_matrix.mtx, all_genes.csv and cell_metadata.csv")
        self.matrix_path = matrix_path
        with open_text(genes_path) as fh:
            self.genes = [row["gene_id"] for row in csv.DictReader(fh)]
        with open_text(cells_path) as fh:
            rows = list(csv.DictReader(fh))
        if not rows or "bc_wells" not in rows[0]:
            raise SystemExit(f"ERROR: {cells_path} has no 'bc_wells' column")
        self.cells = [row["bc_wells"] for row in rows]
        self.barcodes = [self.barcode(row, whitelist, wells) for row in rows]
        self.rows_are_cells = cells_by_rows(matrix_path, len(self.genes), len(self.cells), default=True)
        if wells is None:
            self.notes.append("No well CSV ('bc_whitelist_parse_splitwells'): round-1 barcodes were taken "
                              "from the first whitelist by bc1_wind.")
        if not bc1_collapsed:
            self.notes.append("'parse_collapse_bc1' is off, so STARsolo splits each cell over its oligo-dT "
                              "and random-hexamer barcodes: only the oligo-dT part is lined up with split-pipe's cell.")

    @staticmethod
    def barcode(row: Dict[str, str], whitelist: List[List[str]], wells: Optional[Dict[str, str]]) -> str:
        """The cell's barcode as STARsolo writes it, or its split-pipe name when it can't be built."""
        segments = []
        for k in (1, 2, 3):
            seq = None
            if k == 1 and wells is not None:
                seq = wells.get((row.get("bc1_well") or "").strip())
            if seq is None:
                wind = (row.get(f"bc{k}_wind") or "").strip()
                if wind.isdigit() and len(whitelist) >= k and 0 < int(wind) <= len(whitelist[k - 1]):
                    seq = whitelist[k - 1][int(wind) - 1]
            if seq is None:
                return row["bc_wells"]
            segments.append(seq)
        return "_".join(segments)

    def totals(self, keep: Set[int]) -> Tuple[List[float], Dict[str, float]]:
        cell_totals, feature_totals = mtx_totals(self.matrix_path, len(self.genes), len(self.cells),
                                                 self.rows_are_cells, None, keep)
        gene_totals: Dict[str, float] = {}
        for gene, total in zip(self.genes, feature_totals):
            gene_totals[gene] = gene_totals.get(gene, 0.0) + total
        return cell_totals, gene_totals


class RhapsodyMatrix(MexMatrix):
    """<run>_RSEC_MolsPerCell_MEX.zip: cells by Cell_Index, genes by name."""

    def __init__(self, path: str, whitelist: List[List[str]], workdir: str = "rhapsody_mex"):
        if zipfile.is_zipfile(path):
            with zipfile.ZipFile(path) as zf:
                zf.extractall(workdir)
            root = workdir
        else:
            root = path
        directory = find_dir_with(root, "barcodes.tsv")
        if directory is None:
            raise SystemExit(f"ERROR: {path} holds no barcodes.tsv")
        super().__init__(directory, gene_key="gene_name", expression_only=True)
        if len(whitelist) != 3:
            raise SystemExit(f"ERROR: BD Rhapsody's Cell_Index needs the three cell label whitelists, got {len(whitelist)}")
        self.barcodes = [self.barcode(c, whitelist) for c in self.cells]
        self.notes.append("BD Rhapsody's RSEC-corrected molecules; its cells are named by Cell_Index, "
                          "translated with the sample's cell label whitelists.")

    @staticmethod
    def barcode(cell: str, whitelist: List[List[str]]) -> str:
        """Cell_Index -> CLS1_CLS2_CLS3, or the index as it is when it is out of range."""
        if not cell.isdigit():
            return cell
        n1, n2, n3 = (len(wl) for wl in whitelist)
        q = int(cell) - 1
        i3, q = q % n3, q // n3
        i2, i1 = q % n2, q // n2
        if q < 0 or i1 >= n1:
            return cell
        return f"{whitelist[0][i1]}_{whitelist[1][i2]}_{whitelist[2][i3]}"


def read_vendor(pipeline: str, path: str, whitelist: List[List[str]], wells: Optional[Dict[str, str]],
                bc1_collapsed: bool) -> Matrix:
    if pipeline == "cellranger":
        return CellRangerMatrix(path)
    if pipeline == "dropseqtools":
        return DropseqToolsMatrix(path)
    if pipeline == "splitpipe":
        return SplitpipeMatrix(path, whitelist, wells, bc1_collapsed)
    if pipeline == "rhapsody":
        return RhapsodyMatrix(path, whitelist)
    raise SystemExit(f"ERROR: unknown --pipeline '{pipeline}' (one of {', '.join(PIPELINE_NAMES)})")


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def pearson(xs: Sequence[float], ys: Sequence[float]) -> Optional[float]:
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    sy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return round(sxy / (sx * sy), 4) if sx > 0 and sy > 0 else None


def ranks(values: Sequence[float]) -> List[float]:
    """Ranks, ties given their average rank."""
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            result[order[k]] = (i + j) / 2.0
        i = j + 1
    return result


def spearman(xs: Sequence[float], ys: Sequence[float]) -> Optional[float]:
    return pearson(ranks(xs), ranks(ys)) if len(xs) >= 3 else None


def median(values: Sequence[float]) -> Optional[float]:
    if not values:
        return None
    s = sorted(values)
    mid = len(s) // 2
    return s[mid] if len(s) % 2 else (s[mid - 1] + s[mid]) / 2.0


# ---------------------------------------------------------------------------
# Comparison
# ---------------------------------------------------------------------------

def compare(vendor: Matrix, starsolo_dir: str, pipeline: str, sample: str, run_id: str
            ) -> Tuple[dict, List[List[object]]]:
    starsolo = MexMatrix(starsolo_dir, gene_key=vendor.gene_key)
    v_cells, _ = vendor.totals(keep=set())
    s_cells, _ = starsolo.totals(keep=set())

    # Cells: the vendor's barcodes (as STARsolo spells them) on STARsolo's; one STARsolo cell
    # pairs with one vendor cell at most
    m = match(vendor.barcodes, starsolo.barcodes)
    s_index = {b: i for i, b in enumerate(starsolo.barcodes)}
    pairs: Dict[int, int] = {}
    used: Set[int] = set()
    for i, b in enumerate(vendor.barcodes):
        s = m.to_axis.get(b)
        j = s_index.get(s) if s is not None else None
        if j is not None and j not in used:
            pairs[i] = j
            used.add(j)
    inexact = sum(1 for i, j in pairs.items() if vendor.barcodes[i] != starsolo.barcodes[j])

    rows: List[List[object]] = []
    shared_v, shared_s = [], []
    for i, name in enumerate(vendor.cells):
        j = pairs.get(i)
        if j is None:
            rows.append([name, vendor.barcodes[i], "", v_cells[i], "", "vendor"])
            continue
        rows.append([name, vendor.barcodes[i], starsolo.barcodes[j], v_cells[i], s_cells[j], "both"])
        if v_cells[i] > 0 and s_cells[j] > 0:
            shared_v.append(v_cells[i])
            shared_s.append(s_cells[j])
    for j, b in enumerate(starsolo.barcodes):
        if j not in used:
            rows.append(["", "", b, "", s_cells[j], "starsolo"])

    # Genes: summed over the cells both called, under the vendor's gene key; genes found in
    # neither are left out
    _, v_genes = vendor.totals(keep=set(pairs))
    _, s_genes = starsolo.totals(keep=used)
    names = sorted(n for n in set(v_genes) | set(s_genes) if v_genes.get(n, 0.0) > 0 or s_genes.get(n, 0.0) > 0)
    g_v = [v_genes.get(n, 0.0) for n in names]
    g_s = [s_genes.get(n, 0.0) for n in names]

    smaller = min(len(vendor.cells), len(starsolo.cells))
    fraction = len(pairs) / smaller if smaller else 0.0
    barcode_match = {
        "matched_on": m.matched_on,
        "fraction_vendor_cells_found": round(len(pairs) / len(vendor.cells), 4) if vendor.cells else 0.0,
        "fraction_smaller_set_found": round(fraction, 4),
    }
    if smaller and fraction < POOR_MATCH:
        barcode_match["diagnosis"] = diagnose(vendor.barcodes, starsolo.barcodes)

    ratios = [a / b for a, b in zip(shared_v, shared_s)]
    result = {
        "sample_id": sample,
        "starsolo_run": run_id,
        "pipeline": pipeline,
        "pipeline_name": PIPELINE_NAMES.get(pipeline, pipeline),
        "cells": {
            "vendor": len(vendor.cells),
            "starsolo": len(starsolo.cells),
            "both": len(pairs),
            "both_not_exact": inexact,
            "vendor_only": len(vendor.cells) - len(pairs),
            "starsolo_only": len(starsolo.cells) - len(used),
        },
        "barcode_match": barcode_match,
        "umis_per_cell": {
            "cells_compared": len(shared_v),
            "pearson_log10": pearson([math.log10(x) for x in shared_v], [math.log10(x) for x in shared_s]),
            "spearman": spearman(shared_v, shared_s),
            "median_ratio_vendor_to_starsolo": round(median(ratios), 4) if ratios else None,
            "median_vendor": median(shared_v),
            "median_starsolo": median(shared_s),
        },
        "umis_per_gene": {
            "gene_key": vendor.gene_key,
            "cells_summed": len(pairs),
            "genes_vendor": sum(1 for x in g_v if x > 0),
            "genes_starsolo": sum(1 for x in g_s if x > 0),
            "genes_in_both": sum(1 for a, b in zip(g_v, g_s) if a > 0 and b > 0),
            "pearson_log10p1": pearson([math.log10(1 + x) for x in g_v], [math.log10(1 + x) for x in g_s]),
            "spearman": spearman(g_v, g_s),
        },
        "notes": vendor.notes + [
            "Genes are summed over the cells both called, and only those found in either are compared. "
            "The pipelines count reads differently: compare the correlations rather than the UMI ratio."
        ],
    }
    return result, rows


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pipeline", required=True, choices=sorted(PIPELINE_NAMES))
    parser.add_argument("--vendor", required=True, help="The vendor pipeline's count matrix.")
    parser.add_argument("--starsolo", required=True, help="STARsolo matrix directory of the called cells.")
    parser.add_argument("--whitelist", nargs="*", default=[], help="The sample's whitelist, one file per segment in order.")
    parser.add_argument("--wells", default=None, help="split-pipe's well CSV (bci,sequence,uid,well,stype).")
    parser.add_argument("--bc1_not_collapsed", action="store_true",
                        help="split-pipe: STARsolo kept the random-hexamer round-1 barcodes ('parse_collapse_bc1' off).")
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--run_id", default=None, help="The STARsolo run (default: --sample_id).")
    parser.add_argument("--prefix", default=None, help="Output prefix (default: <run_id>_<pipeline>).")
    args = parser.parse_args(argv)

    run_id = args.run_id or args.sample_id
    prefix = args.prefix or f"{run_id}_{args.pipeline}"
    whitelist = [read_whitelist(p) for p in args.whitelist]
    wells = read_wells(args.wells) if args.wells else None
    vendor = read_vendor(args.pipeline, args.vendor, whitelist, wells, not args.bc1_not_collapsed)
    result, rows = compare(vendor, args.starsolo, args.pipeline, args.sample_id, run_id)

    with open(f"{prefix}_vs_starsolo.json", "w") as f:
        json.dump(result, f, indent=1)
    with open(f"{prefix}_vs_starsolo.tsv", "w") as f:
        f.write("cell_vendor\tbarcode_vendor\tbarcode_starsolo\tumis_vendor\tumis_starsolo\tcalled_by\n")
        for row in rows:
            f.write("\t".join("" if v == "" else (f"{v:g}" if isinstance(v, float) else str(v)) for v in row) + "\n")

    c, u, bm = result["cells"], result["umis_per_cell"], result["barcode_match"]
    name = result["pipeline_name"]
    print(f"{run_id}: {c['both']} cells called by {name} and STARsolo ({c['both_not_exact']} not by an exact "
          f"barcode), {c['vendor_only']} by {name} only, {c['starsolo_only']} by STARsolo only; "
          f"per-cell UMI Pearson (log10) {u['pearson_log10']}")
    if "diagnosis" in bm:
        print(f"WARNING\tonly {c['both']} of the {min(c['vendor'], c['starsolo'])} cells of the smaller cell call "
              f"({name} {c['vendor']}, STARsolo {c['starsolo']}) were lined up by barcode: {bm['diagnosis']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
