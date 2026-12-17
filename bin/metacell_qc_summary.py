#!/usr/bin/env python3
"""
The per-metacell and per-gene numbers the metacell filtering report filters on,
computed from a cells h5ad whose ``obs['metacell']`` assigns every cell to a group.

Shared by ``run_metacells.py``, which calls it right after grouping so the h5ad is
never staged twice, and by ``apply_metacell_filter.py``, which has to recompute the
fingerprint the report's selection was made against. It also runs on its own, on any
cells h5ad that already carries an assignment, which is what the tests do.

Every number is computed on the full count matrix of the called cells, before the
exclusions Metacell2 applies to choose its grouping genes: a mitochondrial fraction
computed after the mitochondrial genes were excluded would read 0 everywhere.

Groups:

    <name>          a metacell, named as Metacell2 names it (e.g. "M12.34")
    __outliers__    cells Metacell2 grouped with no metacell (metacell -1)
    __excluded__    cells Metacell2 never grouped (too few UMIs, see exclude_cells)

The two pseudo-groups are reported like metacells, so the report can show what is in
them and the user can choose to keep them.

The summary JSON is the report's only input per sample:

    sample        id, mapping method, status, doublet mode and consensus method,
                  fingerprint, counts
    metacells     one record per group (see summarize_groups)
    cells         per-cell arrays in obs order (see summarize_cells), so the report can
                  filter single cells and re-sum each metacell over the cells it keeps
    genes         per-gene arrays aligned to one another (see summarize_genes)
    expression    the metacell profiles of the genes the report can show across
                  metacells (see expression_profiles)

A 'filtering_report' group (merge_group_h5ad.py) is summarised like a sample. Its cells
carry their member in ``obs['sample']``, which adds ``sample.members`` (each member's
samplesheet name, analytical id and cells), ``cells.member`` (each cell's index into
those) and, per metacell, ``member_counts`` (its cells per member). A plain sample has
none of the three.

A sample annotated with a published cell list also carries ``cells.published_missed``:
the listed cells the pipeline did not call (see published_missed), which the report
looks up among the raw barcodes. They are not cells of the object, so nothing else in
the summary, the fingerprint included, depends on them.
"""

import argparse
import hashlib
import json
import logging
import math
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

logger = logging.getLogger("MetacellQC")

PSEUDO_OUTLIERS = "__outliers__"
PSEUDO_EXCLUDED = "__excluded__"
PSEUDO_GROUPS = (PSEUDO_OUTLIERS, PSEUDO_EXCLUDED)

METACELL_COL = "metacell"
DOUBLET_COL = "doublet_status"
ALPHA_COL = "alpha_hat"
# Each doublet tool's own call and score (doublet_calls.annotate_callers), and its bit
# in a cell's doublet_callers
CALLER_BITS = {"scrublet": 1, "scdblfinder": 2}
DOUBLET_METHOD_UNS = "doublet_method"
AMBIENT_VAR_COL = "ambient_hat"
# The member sample of each cell of a pooled filtering_report group, and the group's
# members as merge_group_h5ad.py recorded them
MEMBER_COL = "sample"
# A publication's list of the sample's cells (published_barcodes.annotate): whether each
# cell is in it, and the list's own annotations, obs['published_<column>']
PUBLISHED_COL = "in_published_list"
PUBLISHED_PREFIX = "published_"
# How the list matched, in uns (a pooled group: one per member, 'published_barcodes:<sample>'),
# with the listed cells the object lacks under its 'not_in_object' (published_barcodes.annotate)
PUBLISHED_UNS = "published_barcodes"
PUBLISHED_NOT_IN_OBJECT = "not_in_object"
# The colour of a category only the missed cells have, where the list's palette has none
PUBLISHED_EXTRA_COLOUR = "#9a9a9a"
MEMBERS_UNS = "group_members"

SUMMARY_SCHEMA = "bca_metacell_summary"
SUMMARY_VERSION = 1

N_MARKERS = 5
MARKER_MIN_UMIS = 5
MARKER_EPS = 1e-5
# A gene counts as enriched in a metacell above this log2 fold change over the median metacell
FC_LOG2_CUTOFF = 1.0

# Besides every marker, the most expressed genes and the genes that vary most across metacells
# get a metacell profile in the summary, so the report can correlate them. A variable gene needs
# on average this many UMIs per metacell: below it a profile is mostly counting noise, and its
# correlations shrink towards 0 whatever the biology.
N_PROFILED_GENES = 500
N_VARIABLE_GENES = 1000
VARIABLE_MIN_UMIS_PER_METACELL = 1.0

# Each cell's place on Metacell2's UMAP (project_cells), kept with the cells
CELL_UMAP_OBSM = "X_mc_umap"
PROJECT_N_GENES = 1000      # the genes that vary most across the metacells
PROJECT_N_NEAR = 30         # a grouped cell is compared with its metacell's nearest metacells
PROJECT_TOP_K = 5           # and placed by the most similar of them
PROJECT_OWN_WEIGHT = 0.5    # the pull of the cell's own metacell


# --------------------------------------------------------------------------
# Genes
# --------------------------------------------------------------------------

def load_gene_table(path):
    """``build_gene_table.py``'s output, with flags as booleans and domains as lists."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "annot_name" not in table.columns:  # tables built before annotation names were carried
        table["annot_name"] = ""
    table["is_mito"] = table["is_mito"].astype(int).astype(bool)
    table["is_rrna"] = table["is_rrna"].astype(int).astype(bool)
    table["pfam"] = table["pfam"].map(lambda s: [d for d in s.split(",") if d])
    return table


def _unique_index(keys):
    """key -> row for the keys that occur exactly once; an ambiguous key matches nothing."""
    counts = pd.Series(keys).value_counts()
    unique = set(counts.index[counts == 1])
    return {k: i for i, k in enumerate(keys) if k in unique and k != ""}


def match_genes(var_names, table):
    """
    The gene-table row each feature corresponds to (-1 when none), and how it matched.

    Tried in order, so a feature takes the most specific match available:

        gene_id     STARsolo's features.tsv column 0
        gene_name   a feature axis of names
        cut_id      the part of a GTF gene_id before its first '-', which is what
                    salmon_create_splici_ref.R reduces alevin-fry's gene ids to
    """
    by_id = {gid: i for i, gid in enumerate(table["gene_id"])}
    by_name = _unique_index(list(table["gene_name"]))
    by_cut = _unique_index([gid.split("-", 1)[0] for gid in table["gene_id"]])

    rows = np.full(len(var_names), -1, dtype=np.int64)
    how = {"gene_id": 0, "gene_name": 0, "cut_id": 0, "unmatched": 0}

    for j, name in enumerate(map(str, var_names)):
        for kind, index in (("gene_id", by_id), ("gene_name", by_name), ("cut_id", by_cut)):
            if name in index:
                rows[j] = index[name]
                how[kind] += 1
                break
        else:
            how["unmatched"] += 1

    return rows, how


def gene_info(var_names, table):
    """
    Per-feature annotation aligned to ``var_names``, plus the match statistics.

    Features with no gene-table row -- GeneExt's new genes, or a feature axis from a
    different annotation -- are kept, unflagged and without domains.
    """
    rows, how = match_genes(var_names, table)
    matched = rows >= 0
    take = np.where(matched, rows, 0)

    info = pd.DataFrame(index=pd.Index(list(map(str, var_names))))
    info["gene_name"] = np.where(matched, table["gene_name"].to_numpy()[take], "")
    info["annot_name"] = np.where(matched, table["annot_name"].to_numpy()[take], "")
    info["is_mito"] = np.where(matched, table["is_mito"].to_numpy()[take], False).astype(bool)
    info["is_rrna"] = np.where(matched, table["is_rrna"].to_numpy()[take], False).astype(bool)
    pfam = table["pfam"].to_numpy()
    info["pfam"] = [pfam[r] if r >= 0 else [] for r in rows]

    n = len(var_names)
    how["match_rate"] = (n - how["unmatched"]) / n if n else 0.0
    return info, how


def display_names(info):
    """
    The name the report shows per feature: the functional annotation's where it gives
    one (non-model GTFs often name genes only 'LOC...'), else the GTF's, else ''.
    """
    gtf = info["gene_name"].to_numpy()
    if "annot_name" not in info.columns:
        return gtf
    annot = info["annot_name"].to_numpy()
    return np.where(annot != "", annot, gtf)


# --------------------------------------------------------------------------
# Cells
# --------------------------------------------------------------------------

def as_csr(X):
    return X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))


def per_cell_qc(X, is_mito, is_rrna):
    """Total, mitochondrial and rRNA UMIs and detected genes per cell, on the full matrix."""
    X = as_csr(X)
    total = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
    mito = np.asarray(X[:, np.flatnonzero(is_mito)].sum(axis=1)).ravel() if is_mito.any() else np.zeros_like(total)
    rrna = np.asarray(X[:, np.flatnonzero(is_rrna)].sum(axis=1)).ravel() if is_rrna.any() else np.zeros_like(total)
    n_genes = np.diff(X.indptr)

    with np.errstate(divide="ignore", invalid="ignore"):
        pct_mito = np.where(total > 0, 100.0 * mito / total, 0.0)
        pct_rrna = np.where(total > 0, 100.0 * rrna / total, 0.0)

    return pd.DataFrame({
        "total_umis": total,
        "mito_umis": mito,
        "rrna_umis": rrna,
        "n_genes": n_genes,
        "pct_mito": pct_mito,
        "pct_rrna": pct_rrna,
    })


def doublet_mode(obs, removed=False):
    """
    ``annotated`` when the calls are in obs, ``removed`` when the matrix was already
    doublet-filtered, ``absent`` when detection was off or a caller failed. The
    report shows a doublet percentage only in the first case: 0% would be a claim.
    """
    if removed:
        return "removed"
    return "annotated" if DOUBLET_COL in obs.columns else "absent"


def fingerprint(barcodes, groups, var_names):
    """
    A hash of the assignment and the gene axis, which a selection is bound to.

    Built from sorted ``barcode<TAB>group`` lines, so it does not depend on the
    order cells were written in, only on which cell went where.
    """
    h = hashlib.sha256()
    for bc, grp in sorted(zip(map(str, barcodes), map(str, groups))):
        h.update(f"{bc}\t{grp}\n".encode())
    h.update(b"#genes\n")
    for g in map(str, var_names):
        h.update(f"{g}\n".encode())
    return "sha256:" + h.hexdigest()


# --------------------------------------------------------------------------
# Groups
# --------------------------------------------------------------------------

def group_order(groups):
    """Real metacells in Metacell2's own order (natural sort on the name), pseudo-groups last."""
    def natural(name):
        return [(0, int(c), "") if c.isdigit() else (1, 0, c) for c in re.split(r"(\d+)", name)]

    names = pd.unique(pd.Series(groups, dtype=str))
    real = sorted((g for g in names if g not in PSEUDO_GROUPS), key=natural)
    return real + [g for g in PSEUDO_GROUPS if g in set(names)]


def group_indicator(groups, order):
    """A groups x cells 0/1 matrix, so group sums are one sparse product."""
    position = {g: i for i, g in enumerate(order)}
    rows = np.array([position[g] for g in map(str, groups)], dtype=np.int64)
    cols = np.arange(len(rows))
    return sp.csr_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(len(order), len(rows)))


def marker_indices(sums, usable, n_markers=N_MARKERS):
    """
    The genes most enriched in each metacell over the mean of all metacells, as
    gene positions.

    Enrichment is log2 of the gene's fraction in the metacell over its mean fraction,
    on genes with at least MARKER_MIN_UMIS in that metacell so a single UMI in a small
    metacell cannot top the list. Rows are densified in chunks, never all at once.
    """
    sums = as_csr(sums)
    totals = np.asarray(sums.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    fractions = sp.diags(1.0 / totals) @ sums
    mean_frac = np.asarray(fractions.mean(axis=0)).ravel()

    markers = []
    for start in range(0, sums.shape[0], 256):
        block_frac = fractions[start:start + 256].toarray()
        block_sums = sums[start:start + 256].toarray()
        score = np.log2((block_frac + MARKER_EPS) / (mean_frac + MARKER_EPS))
        score[:, ~usable] = -np.inf
        score[block_sums < MARKER_MIN_UMIS] = -np.inf
        for row in score:
            top = np.argsort(-row)[:n_markers]
            markers.append([int(j) for j in top if np.isfinite(row[j])])
    return markers


def enrichment_stats(sums, usable):
    """
    Per metacell (row), how distinct its expression programme is: the highest log2 fold
    change of any gene over that gene's median metacell, and the number of genes above
    FC_LOG2_CUTOFF. The genes eligible are the markers' (usable, at least MARKER_MIN_UMIS
    in the metacell); a metacell with none has None and 0. Over the median, as the
    report's marker heatmap is, so one strong peak does not raise every gene's background.
    Columns are densified in chunks for the medians, rows for the scores.
    """
    sums = as_csr(sums)
    n, n_genes = sums.shape
    totals = np.asarray(sums.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    fractions = (sp.diags(1.0 / totals) @ sums).tocsr()

    by_gene = fractions.tocsc()
    median = np.zeros(n_genes)
    for start in range(0, n_genes, 512):
        median[start:start + 512] = np.median(by_gene[:, start:start + 512].toarray(), axis=0)

    max_lfc, n_enriched = [], []
    for start in range(0, n, 256):
        block_frac = fractions[start:start + 256].toarray()
        block_sums = sums[start:start + 256].toarray()
        score = np.log2((block_frac + MARKER_EPS) / (median + MARKER_EPS))
        score[:, ~usable] = -np.inf
        score[block_sums < MARKER_MIN_UMIS] = -np.inf
        top = score.max(axis=1) if n_genes else np.full(len(score), -np.inf)
        max_lfc += [float(v) if np.isfinite(v) else None for v in top]
        n_enriched += [int(k) for k in (score > FC_LOG2_CUTOFF).sum(axis=1)]
    return max_lfc, n_enriched


def cp10k(sums):
    """Each row scaled to 10,000 UMIs; an empty row stays empty."""
    sums = as_csr(sums)
    totals = np.asarray(sums.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    return sp.diags(1e4 / totals) @ sums


def specificity(sums):
    """
    The tissue-specificity index tau of every gene over the given metacells (rows):
    0 for a gene expressed evenly across them, 1 for one expressed in a single one.

        tau = sum_i (1 - x_i / max x) / (n - 1),   x = log1p(CP10k)

    which is (n - sum x / max x) / (n - 1), so the matrix is never densified. None
    for a gene with no UMI in any of them, or with fewer than two metacells.
    """
    n = sums.shape[0]
    if n < 2:
        return [None] * sums.shape[1]
    x = cp10k(sums).tocsr()
    x.data = np.log1p(x.data)
    peak = np.asarray(x.max(axis=0).todense()).ravel()
    total = np.asarray(x.sum(axis=0)).ravel()
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = (n - total / peak) / (n - 1)
    return [_r(t, 3) if p > 0 else None for t, p in zip(tau, peak)]


def _unit_rows(M):
    """Rows centred and scaled to unit length, so a dot product is Pearson r; a constant row stays 0."""
    M = M - M.mean(axis=1, keepdims=True)
    norm = np.sqrt((M * M).sum(axis=1, keepdims=True))
    return np.divide(M, norm, out=np.zeros_like(M), where=norm > 1e-12)


def project_cells(X, groups, order, sums, umap, usable, n_genes=PROJECT_N_GENES,
                  n_near=PROJECT_N_NEAR, top_k=PROJECT_TOP_K, own_weight=PROJECT_OWN_WEIGHT, chunk=None):
    """
    Each cell's position on Metacell2's UMAP of the metacells, as an (n_cells, 2) float
    array (NaN where a cell cannot be placed), or None without a UMAP of at least two
    metacells. Metacell2 lays out only the metacells; the cells are placed the way
    metacell1 and MCView do, so that they share the metacells' coordinates:

      - genes: the n_genes whose log2 fraction varies most across the real metacells
        (usable genes only, i.e. not mitochondrial)
      - profiles: log2(CP10k + 1) on those genes, for the cells and the metacells; r is
        Pearson's between a cell and a metacell
      - a grouped cell is compared with the n_near metacells nearest its own on the UMAP,
        and lands at own_weight x its own metacell + the rest x the mean of the top_k most
        similar of them, weighted by r^2 (r > 0)
      - a cell of a pseudo-group (no metacell) is compared with every metacell and lands at
        the weighted mean of its top_k; with no positive r it is not placed

    Work is in chunks of cells, never a dense cells x genes matrix.
    """
    if umap is None:
        return None
    real = [i for i, g in enumerate(order) if g not in PSEUDO_GROUPS and g in umap.index]
    if len(real) < 2:
        return None
    coords = umap.loc[[order[i] for i in real], ["x", "y"]].to_numpy(dtype=float)
    keep = np.isfinite(coords).all(axis=1)
    real = [i for i, k in zip(real, keep) if k]
    coords = coords[keep]
    n_real = len(real)
    if n_real < 2:
        return None

    # The genes: most variable log2 fraction across the metacells
    frac = cp10k(as_csr(sums)[real]).toarray() / 1e4
    lf = np.log2(frac + MARKER_EPS)
    var = lf.var(axis=0)
    var[~np.asarray(usable, dtype=bool)] = -1
    var[frac.sum(axis=0) <= 0] = -1
    genes = np.argsort(-var)[:min(n_genes, int((var >= 0).sum()))]
    if len(genes) < 2:
        return None
    M = _unit_rows(np.log2(1e4 * frac[:, genes] + 1).astype(np.float32))

    # Each metacell's nearest on the UMAP, itself first
    near_k = min(n_near, n_real)
    near = np.empty((n_real, near_k), dtype=np.int64)
    for start in range(0, n_real, 1024):
        d = ((coords[start:start + 1024, None, :] - coords[None, :, :]) ** 2).sum(axis=2)
        part = np.argpartition(d, near_k - 1, axis=1)[:, :near_k]
        near[start:start + 1024] = np.take_along_axis(part, np.argsort(np.take_along_axis(d, part, axis=1), axis=1), axis=1)

    position = {g: k for k, g in enumerate(order[i] for i in real)}
    own = np.array([position.get(str(g), -1) for g in groups], dtype=np.int64)
    X = as_csr(X)
    totals = np.asarray(X.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    n = X.shape[0]
    out = np.full((n, 2), np.nan)
    if chunk is None:
        chunk = max(64, int(2e7 // (near_k * len(genes))))

    def place(cand, r):
        # cand, r: (cells, m) candidate metacells and their r; the top_k by r, weighted by r^2
        k = min(top_k, cand.shape[1])
        top = np.argpartition(-r, k - 1, axis=1)[:, :k]
        rt = np.take_along_axis(r, top, axis=1)
        w = np.where(rt > 0, rt * rt, 0.0)
        ct = coords[np.take_along_axis(cand, top, axis=1)]
        wsum = w.sum(axis=1)
        mean = np.einsum("ck,ckd->cd", w, ct) / np.where(wsum > 0, wsum, 1.0)[:, None]
        return mean, wsum > 0

    for start in range(0, n, chunk):
        idx = np.arange(start, min(n, start + chunk))
        block = X[idx][:, genes].toarray().astype(np.float32)
        Z = _unit_rows(np.log2(1e4 * block / totals[idx, None] + 1).astype(np.float32))
        o = own[idx]
        grouped = o >= 0
        if grouped.any():
            g = np.flatnonzero(grouped)
            cand = near[o[g]]
            r = np.einsum("cg,cng->cn", Z[g], M[cand])
            mean, ok = place(cand, r)
            ownxy = coords[o[g]]
            out[idx[g]] = np.where(ok[:, None], own_weight * ownxy + (1 - own_weight) * mean, ownxy)
        if (~grouped).any():
            p = np.flatnonzero(~grouped)
            r = Z[p] @ M.T
            cand = np.broadcast_to(np.arange(n_real), r.shape)
            mean, ok = place(cand, r)
            out[idx[p[ok]]] = mean[ok]
    return out


def _r(value, digits=4):
    """A float for the JSON, NaN and inf as null."""
    if value is None:
        return None
    value = float(value)
    return round(value, digits) if math.isfinite(value) else None


def summarize_groups(adata, info, qc, mode, umap=None):
    """
    One record per group:

        id, pseudo, n_cells, umis, median_umis, mito_pct (pooled: mito UMIs over all
        UMIs of the group), median_cell_mito_pct, rrna_pct, n_doublets, doublet_pct
        (null unless the calls are annotated), alpha_hat_mean (null without CellSweep),
        x, y (Metacell2's UMAP, null when not computed), markers, max_lfc and
        n_genes_lfc1 (see enrichment_stats; null for a pseudo-group)
    """
    groups = adata.obs[METACELL_COL].astype(str).to_numpy()
    order = group_order(groups)
    ind = group_indicator(groups, order)

    n_cells = np.asarray(ind.sum(axis=1)).ravel()
    umis = ind @ qc["total_umis"].to_numpy()
    mito = ind @ qc["mito_umis"].to_numpy()
    rrna = ind @ qc["rrna_umis"].to_numpy()

    is_doublet = None
    if mode == "annotated":
        is_doublet = (adata.obs[DOUBLET_COL].astype(str).str.lower() == "doublet").to_numpy().astype(float)
        n_doublets = ind @ is_doublet

    alpha = None
    if ALPHA_COL in adata.obs.columns:
        alpha = pd.to_numeric(adata.obs[ALPHA_COL], errors="coerce").to_numpy(dtype=float)

    sums = ind @ as_csr(adata.X)
    real = [i for i, g in enumerate(order) if g not in PSEUDO_GROUPS]
    usable = ~info["is_mito"].to_numpy()
    names = display_names(info)
    labels = np.where(names != "", names, info.index.to_numpy())
    marker_idx = dict(zip(real, marker_indices(sums[real], usable))) if real else {}
    markers = {i: [str(labels[j]) for j in idx] for i, idx in marker_idx.items()}
    enrichment = dict(zip(real, zip(*enrichment_stats(sums[real], usable)))) if real else {}

    cell_mito = qc["pct_mito"].to_numpy()
    cell_umis = qc["total_umis"].to_numpy()
    members = pd.Series(np.arange(len(groups))).groupby(groups).apply(np.asarray)

    records = []
    for i, g in enumerate(order):
        idx = members[g]
        rec = {
            "id": g,
            "pseudo": g in PSEUDO_GROUPS,
            "n_cells": int(n_cells[i]),
            "umis": _r(umis[i], 2),
            "median_umis": _r(np.median(cell_umis[idx]), 2),
            "mito_pct": _r(100.0 * mito[i] / umis[i]) if umis[i] > 0 else 0.0,
            "median_cell_mito_pct": _r(np.median(cell_mito[idx])),
            "rrna_pct": _r(100.0 * rrna[i] / umis[i]) if umis[i] > 0 else 0.0,
            "n_doublets": int(n_doublets[i]) if is_doublet is not None else None,
            "doublet_pct": _r(100.0 * n_doublets[i] / n_cells[i]) if is_doublet is not None else None,
            "alpha_hat_mean": _r(np.nanmean(alpha[idx])) if alpha is not None and np.isfinite(alpha[idx]).any() else None,
            "x": None,
            "y": None,
            "markers": markers.get(i, []),
            "max_lfc": _r(enrichment[i][0], 3) if i in enrichment else None,
            "n_genes_lfc1": enrichment[i][1] if i in enrichment else None,
        }
        if umap is not None and g in umap.index:
            rec["x"], rec["y"] = _r(umap.loc[g, "x"]), _r(umap.loc[g, "y"])
        records.append(rec)

    return records, order, sums, marker_idx


def summarize_cells(adata, qc, order, mode, xy=None):
    """
    Per-cell arrays in obs order, all aligned to ``barcodes``:

        barcodes, group (index into the metacell records), umis, n_genes, mito_umis,
        rrna_umis (rounded to 2 decimals: EM counts are fractional), doublet (1 for a
        consensus doublet, null unless the calls are annotated), alpha (CellSweep's
        alpha_hat, null without it), doublet_callers (which tools called the cell a
        doublet: 1 Scrublet, 2 scDblFinder, 3 both, 0 neither; null for a cell no tool
        evaluated, and the whole array null without the tools' calls), scrublet_score
        and scdblfinder_score (each tool's score, null without it), published (1 for a cell
        of the sample's published list, 0 for one not in it, null for a pooled member
        without a list; absent without any list) and published_annotations (the list's
        annotations, see published_annotations), x and y (the cell's place on Metacell2's
        UMAP, see project_cells; null where it has none, and absent without a UMAP)

    The report filters single cells on these and re-sums each metacell over the cells
    it keeps; ``apply_metacell_filter.py`` takes the barcodes it excludes as listed.
    """
    position = {g: i for i, g in enumerate(order)}
    groups = adata.obs[METACELL_COL].astype(str).to_numpy()

    doublet = None
    if mode == "annotated":
        doublet = [int(v) for v in (adata.obs[DOUBLET_COL].astype(str).str.lower() == "doublet")]
    alpha = None
    if ALPHA_COL in adata.obs.columns:
        alpha = [_r(v) for v in pd.to_numeric(adata.obs[ALPHA_COL], errors="coerce")]

    callers, scores = None, {}
    if mode == "annotated":
        present = {name: bit for name, bit in CALLER_BITS.items() if f"{name}_call" in adata.obs.columns}
        if present:
            bits = np.zeros(adata.n_obs, dtype=int)
            evaluated = np.zeros(adata.n_obs, dtype=bool)
            for name, bit in present.items():
                call = adata.obs[f"{name}_call"].astype(object)
                evaluated |= call.notna().to_numpy()
                bits |= np.where(call.astype(str).str.lower() == "doublet", bit, 0)
            callers = [int(b) if e else None for b, e in zip(bits, evaluated)]
        for name in CALLER_BITS:
            if f"{name}_score" in adata.obs.columns:
                scores[name] = [_r(v) for v in pd.to_numeric(adata.obs[f"{name}_score"], errors="coerce")]

    out = {
        "barcodes": [str(b) for b in adata.obs_names],
        "group": [position[g] for g in groups],
        "umis": [_r(v, 2) for v in qc["total_umis"]],
        "n_genes": [int(v) for v in qc["n_genes"]],
        "mito_umis": [_r(v, 2) for v in qc["mito_umis"]],
        "rrna_umis": [_r(v, 2) for v in qc["rrna_umis"]],
        "doublet": doublet,
        "alpha": alpha,
        "doublet_callers": callers,
        "scrublet_score": scores.get("scrublet"),
        "scdblfinder_score": scores.get("scdblfinder"),
    }
    if xy is not None:
        out["x"] = [_r(v, 3) for v in xy[:, 0]]
        out["y"] = [_r(v, 3) for v in xy[:, 1]]
    if PUBLISHED_COL in adata.obs.columns:
        out["published"] = [None if pd.isna(v) else int(bool(v)) for v in adata.obs[PUBLISHED_COL].astype(object)]
        out["published_annotations"] = published_annotations(adata)
    return out


def published_annotations(adata):
    """
    The published list's annotations, coded to keep the report small:
    ``{column: {categories: [...], codes: [index or null per cell], colours: [hex per
    category] or null}}``, keyed by the list's own column name (cell_type, not
    published_cell_type). Colours are the list's palette (uns['published_<column>_colors']).
    """
    out = {}
    for name in adata.obs.columns:
        if not name.startswith(PUBLISHED_PREFIX):
            continue
        values = adata.obs[name]
        if not isinstance(values.dtype, pd.CategoricalDtype):
            values = values.astype("category")
        categories = [str(c) for c in values.cat.categories]
        colours = adata.uns.get(f"{name}_colors")
        colours = [str(c) for c in colours] if colours is not None and len(colours) == len(categories) else None
        out[name[len(PUBLISHED_PREFIX):]] = {
            "categories": categories,
            "codes": [None if c < 0 else int(c) for c in values.cat.codes],
            "colours": colours,
        }
    return out


def published_list_info(uns):
    """
    How the published cell list matched (published_barcodes.annotate's uns entry), summed
    over a pooled group's members (merge_group_h5ad.py keeps each as
    'published_barcodes:<sample>'); None without a list.
    """
    infos = [v for k, v in uns.items() if k == "published_barcodes" or k.startswith("published_barcodes:")]
    infos = [i for i in infos if isinstance(i, dict)]
    if not infos:
        return None
    def total(key):
        return int(sum(int(i.get(key, 0) or 0) for i in infos))

    return {"n_listed": total("n_listed"), "n_in_object": total("n_in_object")}


def published_missed(uns, annotations, members=None):
    """
    The listed cells the object lacks (published_barcodes.annotate's 'not_in_object'):
    ``{barcodes, member, annotations: {column: codes}}``, barcodes as the list spells them
    ('<sample>:<barcode>' in a pooled group, as its cells are named), member each one's
    index into ``members`` (None for a plain sample), and codes indices into the
    categories of ``annotations`` (summarize_cells' published_annotations, extended in
    place with any category only these cells have). None without a list, or for a list
    annotated before the missed cells were recorded.
    """
    if annotations is None:
        return None
    if members:
        entries = [(k, m["sample"], uns.get(f"{PUBLISHED_UNS}:{m['sample']}")) for k, m in enumerate(members)]
    else:
        entries = [(None, None, uns.get(PUBLISHED_UNS))]

    index = {col: {c: i for i, c in enumerate(a["categories"])} for col, a in annotations.items()}
    barcodes, member = [], []
    codes = {col: [] for col in annotations}
    recorded = False
    for k, sample, entry in entries:
        block = entry.get(PUBLISHED_NOT_IN_OBJECT) if isinstance(entry, dict) else None
        if not isinstance(block, dict) or "barcode" not in block:
            continue
        recorded = True
        own = [str(b) for b in block["barcode"]]
        barcodes += [f"{sample}:{b}" for b in own] if sample is not None else own
        if k is not None:
            member += [k] * len(own)
        for col, a in annotations.items():
            values = block.get(col)
            if values is None or len(values) != len(own):
                codes[col] += [None] * len(own)
                continue
            for v in values:
                v = "" if v is None else str(v)
                if not v:
                    codes[col].append(None)
                    continue
                if v not in index[col]:
                    index[col][v] = len(a["categories"])
                    a["categories"].append(v)
                    if a.get("colours") is not None:
                        a["colours"].append(PUBLISHED_EXTRA_COLOUR)
                codes[col].append(index[col][v])
    if not recorded:
        return None
    return {"barcodes": barcodes, "member": member if members else None, "annotations": codes}


def expression_profiles(sums, order, marker_idx, total_umi, n_top=N_PROFILED_GENES,
                        n_variable=N_VARIABLE_GENES):
    """
    CP10k of the genes the report can show and correlate across metacells: every marker,
    the n_top genes with most UMIs, and the n_variable genes whose log1p(CP10k) varies most
    across the real metacells among those with VARIABLE_MIN_UMIS_PER_METACELL UMIs per
    metacell on average. The most expressed genes alone are mostly housekeeping, ribosomal
    and mitochondrial; the variable ones carry the programmes (cell types, stress, ambient)
    whose co-expression the report looks for. Most of these genes are in most metacells, so
    each is stored dense and as small integers, the summary's largest block kept compact:

        mc      the real metacells (indices into the metacell records), shared
        genes   gene positions
        max     each gene's highest CP10k over those metacells
        q       per gene, log1p(CP10k) in each metacell as a percentage of log1p(max), rounded

    so CP10k = expm1(q / 100 * log1p(max)). On the log scale a marker's low values elsewhere
    keep their order of magnitude, where a linear percentage of its peak would round them
    all to 0. Computed on all cells of each metacell, before any cell is filtered.
    """
    real = [i for i, g in enumerate(order) if g not in PSEUDO_GROUPS]
    top = [int(j) for j in np.argsort(-np.asarray(total_umi))[:n_top] if total_umi[j] > 0]
    if not real:
        return {"mc": [], "genes": [], "max": [], "q": []}

    x = cp10k(sums[real]).tocsc()
    # Variance of log1p(CP10k) per gene; log1p keeps the zeros, so the matrix stays sparse
    logx = x.copy()
    logx.data = np.log1p(logx.data)
    mean = np.asarray(logx.mean(axis=0)).ravel()
    var = np.asarray(logx.multiply(logx).mean(axis=0)).ravel() - mean ** 2
    umis = np.asarray(as_csr(sums[real]).sum(axis=0)).ravel()
    var[umis < VARIABLE_MIN_UMIS_PER_METACELL * len(real)] = -np.inf
    variable = [int(j) for j in np.argsort(-var)[:n_variable] if np.isfinite(var[j]) and var[j] > 0]

    genes = sorted(set(top).union(variable, *marker_idx.values()))
    if not genes:
        return {"mc": [], "genes": [], "max": [], "q": []}
    peaks, levels = [], []
    for start in range(0, len(genes), 512):
        block = x[:, genes[start:start + 512]].toarray()
        peak = block.max(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            q = np.where(peak > 0, np.rint(100.0 * np.log1p(block) / np.log1p(peak)), 0).astype(int)
        peaks += [_r(p, 2) for p in peak]
        levels += [col.tolist() for col in q.T]
    return {"mc": real, "genes": genes, "max": peaks, "q": levels}


def summarize_genes(adata, info, tau=None):
    """
    Per-gene arrays, all aligned to ``ids``:

        ids, names, mito, rrna, pfam (domain lists), total_umi, n_cells,
        ambient_hat (null where CellSweep gave none, or everywhere without it),
        tau (specificity over the real metacells, see specificity)
    """
    X = as_csr(adata.X)
    total = np.asarray(X.sum(axis=0)).ravel()
    n_cells = np.bincount(X.indices, minlength=X.shape[1])

    ambient = None
    if AMBIENT_VAR_COL in adata.var.columns:
        ambient = [_r(v, 6) for v in pd.to_numeric(adata.var[AMBIENT_VAR_COL], errors="coerce")]

    return {
        "ids": list(info.index),
        "names": [str(n) for n in display_names(info)],
        "mito": [int(v) for v in info["is_mito"]],
        "rrna": [int(v) for v in info["is_rrna"]],
        "pfam": list(info["pfam"]),
        "total_umi": [_r(v, 2) for v in total],
        "n_cells": [int(v) for v in n_cells],
        "ambient_hat": ambient,
        "tau": tau,
    }


def summarize_members(adata, order):
    """
    ``(members, cell_member, member_counts)`` for a pooled group, or ``(None, None, None)``
    for a plain sample: the members in the order merge_group_h5ad.py pooled them, each
    cell's index into them, and per group (in ``order``) its cells per member.
    """
    if MEMBER_COL not in adata.obs.columns:
        return None, None, None

    col = adata.obs[MEMBER_COL]
    if isinstance(col.dtype, pd.CategoricalDtype):
        names = [str(c) for c in col.cat.categories]
    else:
        names = list(dict.fromkeys(col.astype(str)))
    ids = dict(zip(names, names))
    recorded = adata.uns.get(MEMBERS_UNS)
    if isinstance(recorded, dict) and "sample" in recorded and "id" in recorded:
        ids.update({str(s): str(i) for s, i in zip(recorded["sample"], recorded["id"])})

    position = {n: k for k, n in enumerate(names)}
    cell_member = np.array([position[str(v)] for v in col.astype(str)], dtype=int)
    groups = adata.obs[METACELL_COL].astype(str).to_numpy()
    group_pos = {g: i for i, g in enumerate(order)}
    counts = np.zeros((len(order), len(names)), dtype=int)
    np.add.at(counts, (np.array([group_pos[g] for g in groups], dtype=int), cell_member), 1)

    totals = np.bincount(cell_member, minlength=len(names))
    members = [{"sample": n, "id": ids[n], "n_cells": int(totals[k])} for k, n in enumerate(names)]
    return members, [int(v) for v in cell_member], [[int(v) for v in row] for row in counts]


def cell_positions(adata, info, order, sums, umap):
    """
    The cells' places on the UMAP: obsm[CELL_UMAP_OBSM] where the object has them (an
    object re-summarised), else projected (project_cells) and stored there, so the cells
    h5ad written after keeps them. None without a UMAP.
    """
    xy = adata.obsm[CELL_UMAP_OBSM] if CELL_UMAP_OBSM in adata.obsm else None
    if xy is not None and np.asarray(xy).shape == (adata.n_obs, 2):
        return np.asarray(xy, dtype=float)
    xy = project_cells(adata.X, adata.obs[METACELL_COL].astype(str).to_numpy(), order, sums, umap,
                       ~info["is_mito"].to_numpy())
    if xy is not None:
        adata.obsm[CELL_UMAP_OBSM] = xy
        logger.info(f"Placed {int(np.isfinite(xy[:, 0]).sum())} of {adata.n_obs} cells on the metacells' UMAP")
    return xy


def build_summary(adata, info, how, sample_id, mapping_method, removed=False, umap=None,
                  status="ok", reason=None, params=None):
    """The report's payload for one sample (see the module docstring)."""
    qc = per_cell_qc(adata.X, info["is_mito"].to_numpy(), info["is_rrna"].to_numpy())
    mode = doublet_mode(adata.obs, removed=removed)
    groups, order, sums, marker_idx = summarize_groups(adata, info, qc, mode, umap=umap)
    fp = fingerprint(adata.obs_names, adata.obs[METACELL_COL], adata.var_names)
    real = [i for i, g in enumerate(order) if g not in PSEUDO_GROUPS]
    genes = summarize_genes(adata, info, tau=specificity(sums[real]) if real else None)

    members, cell_member, member_counts = summarize_members(adata, order)
    cells = summarize_cells(adata, qc, order, mode, xy=cell_positions(adata, info, order, sums, umap))
    if members is not None:
        cells["member"] = cell_member
        for rec, row in zip(groups, member_counts):
            rec["member_counts"] = row
    missed = published_missed(adata.uns, cells.get("published_annotations"), members)
    if missed is not None:
        cells["published_missed"] = missed

    return {
        "schema": SUMMARY_SCHEMA,
        "schema_version": SUMMARY_VERSION,
        "sample": {
            "id": sample_id,
            "mapping_method": mapping_method,
            "status": status,
            "reason": reason,
            "doublet_mode": mode,
            "doublet_method": str(adata.uns[DOUBLET_METHOD_UNS]) if DOUBLET_METHOD_UNS in adata.uns else None,
            # The callers whose calls the consensus holds: one when the other could not run
            "doublet_callers_ran": ([name for name in CALLER_BITS if f"{name}_call" in adata.obs.columns]
                                    if mode == "annotated" else None),
            "ambient_available": ALPHA_COL in adata.obs.columns,
            "fingerprint": fp,
            "n_cells": int(adata.n_obs),
            "n_genes": int(adata.n_vars),
            "n_metacells": sum(1 for g in order if g not in PSEUDO_GROUPS),
            "total_umis": _r(qc["total_umis"].sum(), 2),
            "mito_pct": _r(100.0 * qc["mito_umis"].sum() / qc["total_umis"].sum()) if qc["total_umis"].sum() > 0 else 0.0,
            "gene_match": how,
            "params": params or {},
            "members": members,
            "published_list": published_list_info(adata.uns),
        },
        "metacells": groups,
        "cells": cells,
        "genes": genes,
        "expression": expression_profiles(sums, order, marker_idx, genes["total_umi"]),
    }


def skipped_summary(sample_id, mapping_method, reason, n_cells=None, params=None):
    """A sample that produced no metacells, so the report can say why instead of leaving it out."""
    return {
        "schema": SUMMARY_SCHEMA,
        "schema_version": SUMMARY_VERSION,
        "sample": {
            "id": sample_id, "mapping_method": mapping_method, "status": "skipped",
            "reason": reason, "n_cells": n_cells, "params": params or {},
        },
        "metacells": [],
        "cells": None,
        "genes": None,
        "expression": None,
    }


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, separators=(",", ":"), allow_nan=False)


# --------------------------------------------------------------------------
# Standalone
# --------------------------------------------------------------------------

def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout)])

    parser = argparse.ArgumentParser(
        description="Summarise a cells h5ad with obs['metacell'] for the metacell filtering report."
    )
    parser.add_argument("--cells_h5ad", required=True, help="Cells h5ad carrying obs['metacell']")
    parser.add_argument("--gene_table", required=True, help="build_gene_table.py output")
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--mapping_method", default="")
    parser.add_argument("--doublets_removed", action="store_true",
                        help="The matrix was doublet-filtered (params.perform_doublet_filtering)")
    parser.add_argument("--output", required=True, help="Output summary JSON")
    args = parser.parse_args()

    import anndata as ad

    adata = ad.read_h5ad(args.cells_h5ad)
    if METACELL_COL not in adata.obs.columns:
        raise SystemExit(f"{args.cells_h5ad} has no obs['{METACELL_COL}'] to summarise")

    umap = None
    if "mc_umap" in adata.uns:
        umap = pd.DataFrame(adata.uns["mc_umap"]).set_index("id")

    info, how = gene_info(adata.var_names, load_gene_table(args.gene_table))
    summary = build_summary(adata, info, how, args.sample_id, args.mapping_method,
                            removed=args.doublets_removed, umap=umap)
    write_json(args.output, summary)
    logger.info(f"Wrote {args.output}: {summary['sample']['n_metacells']} metacells")


if __name__ == "__main__":
    main()
