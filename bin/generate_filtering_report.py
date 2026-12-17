#!/usr/bin/env python3
"""
Build ``filtering_report.html``: the interactive metacell filtering report.

Fills the template ``filtering_report.html`` with one JSON payload, assembled from

    *_mc_summary.json          run_metacells.py, one per sample
    *_mt_rrna_metrics.txt      CALC_READ_METRICS (BAM), STARsolo samples only
    *_antisense_metrics.txt    CALC_READ_METRICS (STARsolo CellReads.stats), STARsolo samples only
    CellReads.stats            STARsolo's per-barcode read counts, given as id=path pairs, for
                               the reads and sequencing saturation of every cell, and the
                               UMIs of every raw barcode (cells.raw_umi_hist, the background
                               of the report's "UMIs per cell")
    *_barcode_reads.tsv.gz     CALC_READ_METRICS' mapped, mtDNA and rRNA reads per barcode,
                               given as id=path pairs, for each cell's mtDNA and rRNA share of
                               its reads: the QC dashboard's per-cell numbers. rRNA regions
                               (ref_gtf_addfeature, ref_fasta_addfeature) are counted from
                               reads only, never as genes, so without these files a cell's
                               rRNA share is unknown

Both files cover every raw barcode, not only the called cells. A sample annotated with
a published cell list has the listed cells the pipeline did not call in its summary
(cells.published_missed); each is looked up in the same files as the sample's cells, so
the report can show them beside the cells it called (cells.published_missed: UMIs,
genes, reads, saturation, mapped/mtDNA/rRNA reads, and n_not_seen, those with no read).

the samplesheet's expected cells per sample (``--expected_cells``), shown beside the
called cells, and the default thresholds the report's sliders start at. The page does the
filtering itself and exports the selection ``apply_metacell_filter.py`` applies, so
nothing here decides what is kept.

``--attempted`` names every METACELL2 input. One without a summary had its task fail
(the pipeline ignores that failure so the run goes on) and is listed with status
'failed', so the report says which sample is missing and why instead of leaving it out.

A pooled 'filtering_report' group appears as one sample. Its summary lists its members,
whose own read metrics and CellReads.stats are read for it: each cell's reads come from
its member's file (the cell is named '<sample>:<barcode>'), and the read metrics are the
members' values averaged over their cells, with each member's kept alongside.

The gene axis is the bulk of the payload, and samples counted against the same
annotation share it: every distinct gene axis becomes one "universe" (ids, names,
mito/rRNA flags, domains as indices into one run-wide dictionary), and each sample
carries only its own per-gene numbers aligned to it. Genes with no UMI in any sample
of a universe are left out of it; ``apply_metacell_filter.py`` excludes those by
rule rather than by list.

The header carries the BCA logo (``--logo``, assets/bca_logo.svg in the pipeline) in
the style of dashboard_report.html.

Standard library only, like generate_dashboard.py, so it runs without a container.
Every embedded block is escaped against ``</script>``, and the template is filled
in a single pass, so neither a gene name nor a domain can break out of its block or
be mistaken for a placeholder.
"""

import argparse
import base64
import csv
import datetime
import gzip
import json
import logging
import math
import os
import re
import sys

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)]
)
logger = logging.getLogger("FilteringReport")

SUMMARY_SCHEMA = "bca_metacell_summary"
PLACEHOLDER_RE = re.compile(r"__([A-Z_]+)_PLACEHOLDER__")

# The suffixes apply_suffix in mapping_workflow.nf gives an analytical run's id
MAPPER_SUFFIXES = ("_geneext_subsampled_starsolo", "_geneext_alevinfry", "_geneext_starsolo",
                   "_subsampled_starsolo", "_starsolo", "_alevinfry")

# Rows of *_mt_rrna_metrics.txt the report shows: the called-cell value first, the
# whole-BAM value when no barcode list reached CALC_READ_METRICS. Both are percentages of
# mapped reads (primary alignment), so mtDNA and rRNA share one denominator. Rows of
# earlier pipeline versions are not read: their mtDNA value counted alignment
# records and their rRNA value had uniquely mapped reads as the denominator.
FC_KEYS = {
    "mt_reads_pct": (
        "Percentage of mtDNA reads (of mapped reads, primary alignment, called cells)",
        "Percentage of mtDNA reads (of mapped reads, primary alignment)",
    ),
    "rrna_reads_pct": (
        "Percentage of rRNA reads (of mapped reads, primary alignment, called cells)",
        "Percentage of rRNA reads (of mapped reads, primary alignment)",
    ),
}
# Antisense comes from STARsolo's CellReads.stats, summed over the called cells or, without
# a barcode list, over every barcode: the whole library rather than the BAM
ANTISENSE_KEYS = (
    "Percentage of antisense reads (of reads assigned to genes, called cells)",
    "Percentage of antisense reads (of reads assigned to genes)",
)

# Columns of CellReads.stats, as secondderiv_filter_matrices.py reads them: the reads counted
# into the matrix (unique-gene reads, in preference order) and their deduplicated UMIs
CELLREADS_READ_COLUMNS = ("countedU", "featureU")
CELLREADS_UMI_COLUMN = "nUMIunique"
# ... and the genes those UMIs fall on, read where the file has it (the listed cells the
# pipeline did not call have no matrix row to count genes from)
CELLREADS_GENES_COLUMN = "nGenesUnique"
# The share of a sample's cells that must be found in a CellReads.stats before its reads
# are used; below it the barcodes are not the same cells (another mapper's barcode form)
CELLREADS_MIN_MATCH = 0.9
# Columns of CALC_READ_METRICS' <id>_barcode_reads.tsv.gz, in the order they are read
BARCODE_READS_COLUMNS = ("MappedReads", "MTReads", "rRNAReads")


# --------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------

def parse_metrics(path):
    """A read metrics file (``key,value`` CSV rows) as a dict.

    Read as CSV: metric names carry commas ("of mapped reads, primary alignment")
    and are quoted. Files of earlier versions, unquoted, read the same way.
    """
    data = {}
    if not path or not os.path.exists(path):
        return data
    with open(path, newline="") as fh:
        for rec in csv.reader(fh):
            if len(rec) >= 2:
                data[rec[0].strip()] = ",".join(rec[1:]).strip()
    return data


def to_pct(value):
    """The scripts write fractions (0.0123); the report shows percentages."""
    try:
        return round(100.0 * float(value), 3)
    except (TypeError, ValueError):
        return None


def base_id(sample_id):
    for suffix in MAPPER_SUFFIXES:
        if sample_id.endswith(suffix):
            return sample_id[: -len(suffix)]
    return sample_id


def index_by_suffix(paths, suffix):
    """``{analytical_id: path}`` for files named ``<id><suffix>``, matched exactly."""
    out = {}
    for p in paths or []:
        name = os.path.basename(p)
        if name.endswith(suffix):
            out[name[: -len(suffix)]] = p
    return out


def pick_scoped(metrics, cells_key, bam_key, library_scope="whole BAM"):
    """``(percentage, scope)``: the called-cell value when there is one, else the
    library-level value (labelled *library_scope*), else ``(None, None)``."""
    for key, scope in ((cells_key, "called cells"), (bam_key, library_scope)):
        value = to_pct(metrics.get(key))
        if value is not None:
            return value, scope
    return None, None


def starsolo_candidates(sample_id):
    """
    The runs whose STARsolo outputs can stand in for this sample's: the sample itself,
    then the STARsolo run of the same sample. A GeneExt run takes the STARsolo run
    mapped against the same extended annotation first.
    """
    candidates = [sample_id]
    b = base_id(sample_id)
    if sample_id.endswith("_geneext_alevinfry"):
        candidates += [b + "_geneext_starsolo", b + "_geneext_subsampled_starsolo"]
    candidates += [b + "_starsolo", b + "_subsampled_starsolo"]
    return candidates


def featurecounts_for(sample_id, mt_files, antisense_files):
    """
    The sample's read metrics, or those of the STARsolo run of the same sample
    (they are read from STARsolo's BAM and CellReads.stats), labelled so.
    """
    for cid in starsolo_candidates(sample_id):
        if cid in mt_files or cid in antisense_files:
            mt = parse_metrics(mt_files.get(cid))
            anti = parse_metrics(antisense_files.get(cid))
            out = {
                "source_id": cid,
                "from_other_mapper": cid != sample_id,
            }
            out["antisense_pct"], out["antisense_scope"] = pick_scoped(anti, *ANTISENSE_KEYS, "whole library")
            for key, (cells_key, bam_key) in FC_KEYS.items():
                out[key], out[key.replace("_pct", "_scope")] = pick_scoped(mt, cells_key, bam_key)
            return out
    return None


def parse_pairs(pairs, option):
    """``{sample_id: value}`` from ``id=value`` pairs."""
    out = {}
    for pair in pairs or []:
        sample_id, sep, value = pair.rpartition("=")
        if not sep:
            raise ValueError(f"{option} takes id=value pairs, got {pair!r}")
        out[sample_id] = value
    return out


def parse_expected_cells(pairs):
    """``{sample_id: expected_cells}`` from ``id=n`` pairs: the samplesheet's numbers,
    for the samples that give one."""
    return {k: int(v) for k, v in parse_pairs(pairs, "--expected_cells").items()}


def parse_cellreads(path):
    """
    ``{barcode: (reads, umis, genes)}`` from a STARsolo CellReads.stats: the reads counted
    into the matrix, their unique UMIs and the genes these fall on (None without the
    column). Empty when the file lacks the reads or UMI columns.
    """
    out = {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None) or []
        reads_col = next((header.index(c) for c in CELLREADS_READ_COLUMNS if c in header), None)
        if reads_col is None or CELLREADS_UMI_COLUMN not in header:
            logger.warning(f"{path} has none of {CELLREADS_READ_COLUMNS} or no {CELLREADS_UMI_COLUMN}; "
                           "no per-cell reads from it")
            return out
        umi_col = header.index(CELLREADS_UMI_COLUMN)
        genes_col = header.index(CELLREADS_GENES_COLUMN) if CELLREADS_GENES_COLUMN in header else None
        for rec in reader:
            try:
                genes = float(rec[genes_col]) if genes_col is not None else None
                out[rec[0]] = (float(rec[reads_col]), float(rec[umi_col]), genes)
            except (IndexError, ValueError):
                continue
    return out


def cell_reads_for(sample_id, barcodes, cellreads_files, cache):
    """
    ``(reads, saturation, source_id)`` per cell from the sample's CellReads.stats, or that
    of the STARsolo run of the same sample. A file is used only when it holds at least
    CELLREADS_MIN_MATCH of the sample's cells, as another mapper names barcodes its own way.
    Saturation is 1 - unique UMIs / counted reads; None where a cell has no counted read.
    *cache* keeps each parsed file for the other samples that borrow it.
    """
    for cid in starsolo_candidates(sample_id):
        if cid not in cellreads_files:
            continue
        if cid not in cache:
            cache[cid] = parse_cellreads(cellreads_files[cid])
        stats = cache[cid]
        found = [stats.get(b) for b in barcodes]
        n_found = sum(1 for f in found if f is not None)
        if not barcodes or n_found < CELLREADS_MIN_MATCH * len(barcodes):
            logger.info(f"{sample_id}: {cid}'s CellReads.stats holds {n_found} of {len(barcodes)} cells; not used")
            continue
        reads = [int(f[0]) if f else None for f in found]
        saturation = [round(1.0 - f[1] / f[0], 4) if f and f[0] > 0 else None for f in found]
        return reads, saturation, cid
    return None, None, None


def parse_barcode_reads(path):
    """
    ``{barcode: (mapped, mt, rrna)}`` from CALC_READ_METRICS' ``<id>_barcode_reads.tsv.gz``:
    reads with a CB tag at their primary alignment, and how many of them lie on the
    mitochondrial contigs and in rRNA regions. Empty when the file lacks the columns.
    """
    out = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None) or []
        cols = [c for c in BARCODE_READS_COLUMNS if c in header]
        if len(cols) < len(BARCODE_READS_COLUMNS):
            logger.warning(f"{path} lacks one of {BARCODE_READS_COLUMNS}; no per-cell mtDNA or rRNA reads from it")
            return out
        idx = [header.index(c) for c in BARCODE_READS_COLUMNS]
        for rec in reader:
            try:
                out[rec[0]] = tuple(int(rec[i]) for i in idx)
            except (IndexError, ValueError):
                continue
    return out


def cell_mt_rrna_for(sample_id, barcodes, barcode_reads_files, cache):
    """
    ``(mapped, mt, rrna, source_id)`` per cell from the sample's barcode reads, or those of
    the STARsolo run of the same sample, matched the way cell_reads_for matches
    CellReads.stats. All None when no file matches.
    """
    for cid in starsolo_candidates(sample_id):
        if cid not in barcode_reads_files:
            continue
        if cid not in cache:
            cache[cid] = parse_barcode_reads(barcode_reads_files[cid])
        table = cache[cid]
        found = [table.get(b) for b in barcodes]
        n_found = sum(1 for f in found if f is not None)
        if not barcodes or n_found < CELLREADS_MIN_MATCH * len(barcodes):
            logger.info(f"{sample_id}: {cid}'s barcode reads hold {n_found} of {len(barcodes)} cells; not used")
            continue
        cols = [[f[k] if f else None for f in found] for k in range(3)]
        return cols[0], cols[1], cols[2], cid
    return None, None, None, None


def group_cell_mt_rrna(members, barcodes, cell_member, barcode_reads_files, cache):
    """
    ``(mapped, mt, rrna, source)`` per cell of a pooled group, each cell looked up in its own
    member's barcode reads under its original barcode; as group_cell_reads.
    """
    n = len(barcodes)
    out = [[None] * n for _ in range(3)]
    sources = []
    for k, m in enumerate(members):
        idx = [i for i in range(n) if cell_member[i] == k]
        own = [barcodes[i].rpartition(":")[2] for i in idx]
        *cols, src = cell_mt_rrna_for(m["id"], own, barcode_reads_files, cache)
        if cols[0] is None:
            continue
        sources.append(src)
        for c in range(3):
            for i, v in zip(idx, cols[c]):
                out[c][i] = v
    if not sources:
        return None, None, None, None
    return out[0], out[1], out[2], ", ".join(sources)


def group_featurecounts(members, mt_files, antisense_files):
    """
    A pooled group's read metrics: each member's own (see featurecounts_for), and their
    mean weighted by the member's cells for every percentage some member has. None when
    no member has any.
    """
    per_member = []
    for m in members:
        fc = featurecounts_for(m["id"], mt_files, antisense_files)
        if fc is not None:
            per_member.append((m, fc))
    if not per_member:
        return None

    keys = ["antisense_pct"] + list(FC_KEYS)
    out = {
        "source_id": f"pooled from {len(per_member)} of {len(members)} samples",
        "from_other_mapper": any(fc["from_other_mapper"] for _m, fc in per_member),
        "members": [dict(fc, sample=m["sample"]) for m, fc in per_member],
    }
    for key in keys:
        scope_key = key.replace("_pct", "_scope")
        values = [(fc[key], max(1, m.get("n_cells") or 0)) for m, fc in per_member if fc.get(key) is not None]
        if values:
            total = sum(w for _v, w in values)
            out[key] = round(sum(v * w for v, w in values) / total, 3)
            scopes = {fc.get(scope_key) for _m, fc in per_member if fc.get(key) is not None}
            out[scope_key] = scopes.pop() if len(scopes) == 1 else "mixed"
        else:
            out[key], out[scope_key] = None, None
    return out


def group_cell_reads(members, barcodes, cell_member, cellreads_files, cache):
    """
    ``(reads, saturation, source)`` per cell of a pooled group, each cell looked up in its
    own member's CellReads.stats under its original barcode. A member whose file is
    missing or does not match leaves its cells None; all None gives ``(None, None, None)``.
    """
    n = len(barcodes)
    reads, saturation = [None] * n, [None] * n
    sources = []
    for k, m in enumerate(members):
        idx = [i for i in range(n) if cell_member[i] == k]
        own = [barcodes[i].rpartition(":")[2] for i in idx]
        r, s, src = cell_reads_for(m["id"], own, cellreads_files, cache)
        if r is None:
            continue
        sources.append(src)
        for i, rv, sv in zip(idx, r, s):
            reads[i], saturation[i] = rv, sv
    if not sources:
        return None, None, None
    return reads, saturation, ", ".join(sources)


def load_summaries(paths):
    summaries = []
    for p in paths or []:
        with open(p) as fh:
            s = json.load(fh)
        if s.get("schema") != SUMMARY_SCHEMA:
            logger.warning(f"Skipping {p}: not a metacell summary")
            continue
        summaries.append(s)
    summaries.sort(key=lambda s: s["sample"]["id"])
    return summaries


FAILED_REASON = "Metacell2 did not finish (see the METACELL2 warning in the run log)"


def parse_attempted(pairs):
    """``{sample_id: (mapping_method, [member ids])}`` from ``id=mapping_method:m1,m2`` pairs,
    one per METACELL2 input; a plain sample has no members."""
    out = {}
    for sample_id, value in parse_pairs(pairs, "--attempted").items():
        method, _sep, members = value.partition(":")
        out[sample_id] = (method, [m for m in members.split(",") if m])
    return out


def add_failed(summaries, attempted):
    """
    ``summaries`` plus a 'failed' entry for every METACELL2 input without a summary. A
    failed METACELL2 task is ignored so the run goes on, and leaves no summary behind:
    without this the sample would be missing from the report, or the report empty.
    """
    have = {s["sample"]["id"] for s in summaries}
    failed = []
    for sample_id, (method, members) in sorted(attempted.items()):
        if sample_id in have:
            continue
        logger.warning(f"No summary for {sample_id} ({method}): its METACELL2 task failed; listed as failed")
        sample = {"id": sample_id, "mapping_method": method, "status": "failed",
                  "reason": FAILED_REASON, "n_cells": None, "params": {}}
        if members:
            sample["members"] = [{"sample": m, "id": m, "n_cells": None} for m in members]
        failed.append({"schema": SUMMARY_SCHEMA, "sample": sample, "metacells": [],
                       "cells": None, "genes": None, "expression": None})
    return sorted(summaries + failed, key=lambda s: s["sample"]["id"])


# --------------------------------------------------------------------------
# Payload
# --------------------------------------------------------------------------

def columnar(records, keys):
    return {k: [r.get(k) for r in records] for k in keys}


METACELL_KEYS = ["id", "pseudo", "n_cells", "umis", "median_umis", "mito_pct", "median_cell_mito_pct",
                 "rrna_pct", "n_doublets", "doublet_pct", "alpha_hat_mean", "x", "y", "markers", "max_lfc", "n_genes_lfc1",
                 "member_counts"]
CELL_KEYS = ["barcodes", "group", "umis", "n_genes", "mito_umis", "rrna_umis", "doublet", "alpha",
             "doublet_callers", "scrublet_score", "scdblfinder_score", "member",
             "published", "published_annotations", "x", "y"]

# The raw barcodes' UMIs (every barcode of CellReads.stats, empty droplets too) as a histogram
# of log10 UMIs, for the report's "UMIs per cell" background: fine bins, re-binned there
RAW_HIST_STEP = 0.02
RAW_HIST_MAX_LOG10 = 7.0
# CellReads.stats' first row sums the reads of every barcode not in the passlist
CELLREADS_NOT_PASSLIST = "CBnotInPasslist"


def build_universes(summaries):
    """
    One universe per distinct gene axis, each sample pointing at its own.

    Returns ``(universes, domains, per_sample)`` where ``per_sample[i]`` is
    ``(universe_index, kept_positions)`` for summaries[i], or None for a skipped one.
    """
    by_axis = {}
    groups = []
    for i, s in enumerate(summaries):
        genes = s.get("genes")
        if not genes:
            continue
        key = tuple(genes["ids"])
        if key not in by_axis:
            by_axis[key] = len(groups)
            groups.append([])
        groups[by_axis[key]].append(i)

    domain_index = {}
    domains = []
    universes = []
    per_sample = [None] * len(summaries)

    for members in groups:
        first = summaries[members[0]]["genes"]
        n = len(first["ids"])
        expressed = [False] * n
        for i in members:
            for j, v in enumerate(summaries[i]["genes"]["total_umi"]):
                if v:
                    expressed[j] = True
        keep = [j for j in range(n) if expressed[j]]

        pfam = []
        for j in keep:
            idx = []
            for d in first["pfam"][j]:
                if d not in domain_index:
                    domain_index[d] = len(domains)
                    domains.append(d)
                idx.append(domain_index[d])
            pfam.append(idx)

        universes.append({
            "ids": [first["ids"][j] for j in keep],
            "names": [first["names"][j] for j in keep],
            "mito": [first["mito"][j] for j in keep],
            "rrna": [first["rrna"][j] for j in keep],
            "pfam": pfam,
            "n_unexpressed": n - len(keep),
        })
        for i in members:
            per_sample[i] = (len(universes) - 1, keep)

    return universes, domains, per_sample


def raw_umi_histogram(stats_list, source):
    """
    The UMIs of every barcode in one or more parsed CellReads.stats (parse_cellreads) as
    ``{lo, step, counts, n_barcodes, source}``: counts per log10-UMI bin of RAW_HIST_STEP
    from 0 (1 UMI); barcodes with no UMI and the not-in-passlist row are left out. None
    without a barcode with UMIs.
    """
    n_bins = int(round(RAW_HIST_MAX_LOG10 / RAW_HIST_STEP))
    counts = [0] * n_bins
    n = 0
    for stats in stats_list:
        for barcode, (_reads, umis, _genes) in stats.items():
            if barcode == CELLREADS_NOT_PASSLIST or not umis or umis < 1:
                continue
            k = min(n_bins - 1, int(math.log10(umis) / RAW_HIST_STEP))
            counts[k] += 1
            n += 1
    if not n:
        return None
    while counts and counts[-1] == 0:
        counts.pop()
    return {"lo": 0.0, "step": RAW_HIST_STEP, "counts": counts, "n_barcodes": n, "source": source}


def cells_block(s, cellreads_files, cache, barcode_reads_files=None, br_cache=None, stripped_cache=None):
    """
    The summary's per-cell arrays, with the reads and saturation of each cell from
    CellReads.stats, and its mapped, mtDNA and rRNA reads from the barcode reads, where a
    matching file was given; None for a summary without them (written before per-cell
    arrays, or a skipped sample).
    """
    barcode_reads_files = barcode_reads_files or {}
    br_cache = {} if br_cache is None else br_cache
    cells = s.get("cells")
    if not cells:
        return None
    out = {k: cells.get(k) for k in CELL_KEYS}
    members = s["sample"].get("members")
    if members and cells.get("member") is not None:
        out["reads"], out["saturation"], out["reads_source"] = group_cell_reads(
            members, cells["barcodes"], cells["member"], cellreads_files, cache)
        out["mapped_reads"], out["mt_reads"], out["rrna_reads"], out["mt_rrna_source"] = group_cell_mt_rrna(
            members, cells["barcodes"], cells["member"], barcode_reads_files, br_cache)
    else:
        out["reads"], out["saturation"], out["reads_source"] = cell_reads_for(
            s["sample"]["id"], cells["barcodes"], cellreads_files, cache)
        out["mapped_reads"], out["mt_reads"], out["rrna_reads"], out["mt_rrna_source"] = cell_mt_rrna_for(
            s["sample"]["id"], cells["barcodes"], barcode_reads_files, br_cache)
    # The raw barcodes of the same CellReads.stats the cells' reads came from (a pooled
    # group's: each member's, summed)
    sources = out["reads_source"].split(", ") if out["reads_source"] else []
    out["raw_umi_hist"] = raw_umi_histogram([cache[c] for c in sources if c in cache],
                                            out["reads_source"]) if sources else None
    out["published_missed"] = missed_cells_block(s, cells, cellreads_files, cache, barcode_reads_files,
                                                 br_cache, {} if stripped_cache is None else stripped_cache)
    return out


def _lookup(table, barcode, stripped_of):
    """``table[barcode]``, else the one entry that is the same once '_' is removed (STARsolo
    joins split-pool barcode segments with '_', alevin-fry and some lists do not)."""
    hit = table.get(barcode)
    if hit is not None:
        return hit
    stripped = stripped_of()
    key = stripped.get(barcode.replace("_", ""))
    return table.get(key) if key is not None else None


def _stripped_index(table):
    """``{barcode without '_': barcode}`` of a parsed file; None for two that collide."""
    out = {}
    for b in table:
        key = b.replace("_", "")
        out[key] = None if key in out else b
    return out


def missed_cells_block(s, cells, cellreads_files, cache, barcode_reads_files, br_cache, stripped_cache):
    """
    The listed cells the pipeline did not call (the summary's cells.published_missed),
    each looked up in the raw barcodes of the files its sample's cells were read from:
    UMIs, genes, counted reads and saturation from CellReads.stats, and mapped, mtDNA and
    rRNA reads from the barcode reads. ``n_not_seen`` counts those not in CellReads.stats
    at all (no read with the barcode); a metric is None where no file of the sample matched
    its cells. None for a summary without the block. Shown by the report only: they are
    not cells of the object, so no filter or export counts them.
    """
    missed = (s.get("cells") or {}).get("published_missed")
    if not missed:
        info = s["sample"].get("published_list") or {}
        if (info.get("n_listed") or 0) > (info.get("n_in_object") or 0):
            logger.warning(
                f"{s['sample']['id']}: {info['n_listed'] - info['n_in_object']} listed cells were not called, but its "
                "summary does not name them (made before they were recorded), so the report cannot show them. "
                "Run bin/annotate_published_results.py on the results; a -resume run reuses the old objects, as "
                "Nextflow does not track changes to bin/ scripts.")
        return None
    barcodes = list(missed.get("barcodes") or [])
    member = missed.get("member")
    n = len(barcodes)
    out = {
        "barcodes": barcodes, "member": member, "annotations": missed.get("annotations") or {},
        "umis": [None] * n, "n_genes": [None] * n, "reads": [None] * n, "saturation": [None] * n,
        "mapped_reads": [None] * n, "mt_reads": [None] * n, "rrna_reads": [None] * n,
        "n_not_seen": None, "source": None,
    }
    if not n:
        return out

    # The parts to look up, each with the sample whose files its cells were read from
    members = s["sample"].get("members")
    if members and member is not None and cells.get("member") is not None:
        parts = []
        for k, m in enumerate(members):
            idx = [i for i in range(n) if member[i] == k]
            if not idx:
                continue
            called = [b.rpartition(":")[2] for b, cm in zip(cells["barcodes"], cells["member"]) if cm == k]
            parts.append((m["id"], idx, [barcodes[i].rpartition(":")[2] for i in idx], called))
    else:
        parts = [(s["sample"]["id"], list(range(n)), barcodes, cells["barcodes"])]

    def stripped(kind, cid, table):
        def get():
            if (kind, cid) not in stripped_cache:
                stripped_cache[(kind, cid)] = _stripped_index(table)
            return stripped_cache[(kind, cid)]
        return get

    sources, not_seen, looked = [], 0, False
    for sample_id, idx, own, called in parts:
        _r, _s, cid = cell_reads_for(sample_id, called, cellreads_files, cache)
        if cid is not None:
            looked = True
            sources.append(cid)
            table = cache[cid]
            get = stripped("cellreads", cid, table)
            for i, b in zip(idx, own):
                f = _lookup(table, b, get)
                if f is None:
                    not_seen += 1
                    continue
                reads, umis, genes = f
                out["umis"][i] = int(umis)
                out["n_genes"][i] = int(genes) if genes is not None else None
                out["reads"][i] = int(reads)
                out["saturation"][i] = round(1.0 - umis / reads, 4) if reads > 0 else None
        *_cols, bid = cell_mt_rrna_for(sample_id, called, barcode_reads_files, br_cache)
        if bid is not None:
            table = br_cache[bid]
            get = stripped("barcode_reads", bid, table)
            for i, b in zip(idx, own):
                f = _lookup(table, b, get)
                if f is not None:
                    out["mapped_reads"][i], out["mt_reads"][i], out["rrna_reads"][i] = f
    for key in ("n_genes", "mapped_reads"):
        if all(v is None for v in out[key]):
            out[key] = None
    if out["mapped_reads"] is None:
        out["mt_reads"] = out["rrna_reads"] = None
    if looked:
        out["n_not_seen"] = not_seen
        out["source"] = ", ".join(sources)
        logger.info(f"{s['sample']['id']}: {n} listed cells not called, {n - not_seen} of them among the raw "
                    f"barcodes of {out['source']}")
    else:
        for key in ("umis", "reads", "saturation"):
            out[key] = None
        logger.info(f"{s['sample']['id']}: {n} listed cells not called; no CellReads.stats to look them up in")
    return out


def expression_block(expression, keep):
    """The summary's metacell profiles, their gene positions moved onto the universe's."""
    if not expression:
        return None
    position = {j: k for k, j in enumerate(keep)}
    rows = [(position[j], peak, q) for j, peak, q in zip(expression["genes"], expression["max"], expression["q"])
            if j in position]
    return {"mc": expression["mc"], "genes": [r[0] for r in rows],
            "max": [r[1] for r in rows], "q": [r[2] for r in rows]}


ANNOTATION_STAT_KEYS = ["annotation", "annotation_format", "annotation_rows", "annotation_rows_resolved",
                        "unresolved_examples", "gtf_id_examples", "n_genes_with_domains", "n_domains"]
# What the gene table looked for, so the report can say why no gene is mitochondrial or rRNA
REFERENCE_STAT_KEYS = ["mt_contig", "rrna_pattern", "n_mito", "n_rrna", "gtf_contigs", "n_gtf_contigs"]


def load_annotation_stats(path):
    """
    How pfam_annotation matched the GTF, from build_gene_table.py's stats; None when no
    stats are given or no annotation was. The report uses it to tell a missing
    annotation apart from one whose ids matched no gene.
    """
    stats = read_gene_table_stats(path)
    if not stats or not stats.get("annotation"):
        return None
    stats["annotation"] = os.path.basename(stats["annotation"])
    return {k: stats.get(k) for k in ANNOTATION_STAT_KEYS}


def read_gene_table_stats(path):
    if not path:
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_reference_stats(path):
    """
    The mitochondrial contigs and rRNA biotype the gene table looked for, with the GTF's
    contigs; None without stats. The report names them when no gene matched.
    """
    stats = read_gene_table_stats(path)
    if not stats:
        return None
    return {k: stats.get(k) for k in REFERENCE_STAT_KEYS}


def build_payload(summaries, mt_files, antisense_files, defaults, run_info, expected_cells=None,
                  cellreads_files=None, annotation=None, barcode_reads_files=None, reference=None):
    universes, domains, per_sample = build_universes(summaries)
    expected_cells = expected_cells or {}
    cellreads_files = cellreads_files or {}
    cellreads_cache = {}
    barcode_reads_cache = {}
    stripped_cache = {}

    samples = []
    for s, placement in zip(summaries, per_sample):
        sample = dict(s["sample"])
        sample["expected_cells"] = expected_cells.get(sample["id"])
        sample["featurecounts"] = (
            group_featurecounts(sample["members"], mt_files, antisense_files) if sample.get("members")
            else featurecounts_for(sample["id"], mt_files, antisense_files)
        )
        sample["metacells"] = columnar(s.get("metacells") or [], METACELL_KEYS)
        sample["cells"] = cells_block(s, cellreads_files, cellreads_cache,
                                      barcode_reads_files, barcode_reads_cache, stripped_cache)

        if placement is not None:
            u, keep = placement
            g = s["genes"]
            sample["universe"] = u
            sample["genes"] = {
                "total_umi": [g["total_umi"][j] for j in keep],
                "n_cells": [g["n_cells"][j] for j in keep],
                "ambient_hat": [g["ambient_hat"][j] for j in keep] if g.get("ambient_hat") else None,
                "tau": [g["tau"][j] for j in keep] if g.get("tau") else None,
            }
            sample["expression"] = expression_block(s.get("expression"), keep)
        else:
            sample["universe"] = None
            sample["genes"] = None
            sample["expression"] = None
        samples.append(sample)

    return {
        "run": run_info,
        "defaults": defaults,
        "domains": domains,
        "annotation": annotation,
        "reference": reference,
        "universes": universes,
        "samples": samples,
    }


# --------------------------------------------------------------------------
# Rendering
# --------------------------------------------------------------------------

def safe_json(obj):
    """JSON that cannot close the <script> block it is embedded in."""
    return (json.dumps(obj, separators=(",", ":"), allow_nan=False)
            .replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
            .replace("\u2028", "\\u2028").replace("\u2029", "\\u2029"))


def logo_tag(path):
    """
    The BCA logo for the header, inlined so the report stays one portable file. It is
    the same image dashboard_report.html embeds, kept once in assets/bca_logo.svg.
    """
    if not path:
        return ""
    with open(path, "rb") as fh:
        data = base64.b64encode(fh.read()).decode("ascii")
    return f'<img src="data:image/svg+xml;base64,{data}" class="logo" alt="Biodiversity Cell Atlas logo">'


def render(template, blocks):
    """
    Fill every ``__NAME_PLACEHOLDER__`` in one pass, so text substituted in is never
    scanned for placeholders again. An unknown placeholder is an error, and so is a
    value with no placeholder: a template without them is a report already filled in,
    which would otherwise be passed on unchanged with another run's data.
    """
    found = set(PLACEHOLDER_RE.findall(template))
    missing = found - set(blocks)
    if missing:
        raise KeyError(f"The template has placeholders with no value: {sorted(missing)}")
    unused = set(blocks) - found
    if unused:
        raise ValueError(
            f"The template has no placeholder for {sorted(unused)}: it is a filled report, not the "
            "template. Restore bin/filtering_report.html (git checkout -- bin/filtering_report.html).")
    return PLACEHOLDER_RE.sub(lambda m: blocks[m.group(1)], template)


def main():
    parser = argparse.ArgumentParser(description="Build the interactive metacell filtering report.")
    parser.add_argument("--template", required=True, help="filtering_report.html template")
    parser.add_argument("--summaries", nargs="*", default=[], help="*_mc_summary.json files")
    parser.add_argument("--mt_rrna_metrics", nargs="*", default=[], help="*_mt_rrna_metrics.txt files")
    parser.add_argument("--antisense_metrics", nargs="*", default=[], help="*_antisense_metrics.txt files")
    parser.add_argument("--expected_cells", nargs="*", default=[],
                        help="The samplesheet's expected cells as id=n pairs, for the samples that give one")
    parser.add_argument("--cellreads_stats", nargs="*", default=[],
                        help="STARsolo CellReads.stats files as id=path pairs, for per-cell reads and saturation")
    parser.add_argument("--barcode_reads", nargs="*", default=[],
                        help="CALC_READ_METRICS' <id>_barcode_reads.tsv.gz files as id=path pairs, for each "
                             "cell's mtDNA and rRNA reads")
    parser.add_argument("--attempted", nargs="*", default=[],
                        help="Every METACELL2 input as id=mapping_method:member1,member2 (members for a "
                             "pooled group only); one without a summary is listed as failed")
    parser.add_argument("--gene_table_stats", default=None,
                        help="build_gene_table.py's gene_table_stats.json: how pfam_annotation matched the GTF")
    parser.add_argument("--max_mito_pct", type=float, default=None, help="Initial mito %% threshold")
    parser.add_argument("--max_doublet_pct", type=float, default=None, help="Initial doublet %% threshold")
    parser.add_argument("--max_alpha_hat", type=float, default=None, help="Initial ambient-fraction threshold")
    parser.add_argument("--min_gene_umis", type=float, default=None, help="Initial min total UMIs per gene")
    parser.add_argument("--pfam_presets", default="",
                        help="Domain regular expressions offered as presets, ';'-separated")
    parser.add_argument("--version", default="", help="Pipeline version")
    parser.add_argument("--logo", default=None,
                        help="Header logo (SVG), e.g. assets/bca_logo.svg; without it the header is text only")
    parser.add_argument("--output", default="filtering_report.html")
    args = parser.parse_args()

    summaries = add_failed(load_summaries(args.summaries), parse_attempted(args.attempted))
    if not summaries:
        logger.warning("No metacell summaries given; the report will say so")

    defaults = {
        "max_mito_pct": args.max_mito_pct,
        "max_doublet_pct": args.max_doublet_pct,
        "max_alpha_hat": args.max_alpha_hat,
        "min_gene_umis": args.min_gene_umis,
        "pfam_presets": [p for p in (s.strip() for s in args.pfam_presets.split(";")) if p],
    }
    run_info = {
        "pipeline_version": args.version,
        "generated": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    }

    payload = build_payload(
        summaries,
        index_by_suffix(args.mt_rrna_metrics, "_mt_rrna_metrics.txt"),
        index_by_suffix(args.antisense_metrics, "_antisense_metrics.txt"),
        defaults, run_info,
        parse_expected_cells(args.expected_cells),
        parse_pairs(args.cellreads_stats, "--cellreads_stats"),
        load_annotation_stats(args.gene_table_stats),
        parse_pairs(args.barcode_reads, "--barcode_reads"),
        load_reference_stats(args.gene_table_stats),
    )

    with open(args.template, encoding="utf-8") as fh:
        template = fh.read()
    data = safe_json(payload)
    html = render(template, {"REPORT_DATA": data, "LOGO": logo_tag(args.logo)})

    # A staged template is a symlink into the pipeline's bin/; writing the report
    # through it would replace the template for every later run
    if os.path.exists(args.output) and os.path.samefile(args.output, args.template):
        raise ValueError(f"--output {args.output} is the template itself; write the report elsewhere")
    with open(args.output, "w", encoding="utf-8") as fh:
        fh.write(html)

    n_ok = sum(1 for s in payload["samples"] if s.get("status") == "ok")
    n_failed = sum(1 for s in payload["samples"] if s.get("status") == "failed")
    n_cells = sum(1 for s in payload["samples"] if s.get("cells"))
    n_reads = sum(1 for s in payload["samples"] if s.get("cells") and s["cells"]["reads"])
    n_mt_rrna = sum(1 for s in payload["samples"] if s.get("cells") and s["cells"].get("mt_reads"))
    logger.info(
        f"Wrote {args.output}: {len(payload['samples'])} samples ({n_ok} with metacells, {n_failed} failed, {n_cells} with "
        f"per-cell data, {n_reads} with per-cell reads, {n_mt_rrna} with per-cell mtDNA/rRNA reads), {len(payload['universes'])} gene universe(s), "
        f"{len(payload['domains'])} domains; {len(data) / 1e6:.1f} MB of data"
    )


if __name__ == "__main__":
    main()
