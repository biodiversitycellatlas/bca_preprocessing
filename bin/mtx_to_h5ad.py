#!/usr/bin/env python3
"""
Packs the cell-called count-matrix triplet into the published .h5ad, merging in
whatever the detections upstream produced.

This is the last step of the filtering chain, not the first: doublet detection,
optional doublet filtering and ambient-RNA denoising all work on the triplet, and
their results converge here so that one object per sample and mapper carries all of
them instead of a succession of partial h5ads.

    X                                    counts from the triplet, doublet-filtered
                                         when params.perform_doublet_filtering ran
    obs['sample_id']                     always
    obs['doublet_status']                --doublet_results, the Combine_Results.R
                                         consensus (singlet / doublet)
    obs['scrublet_call' / 'scdblfinder_call' /
        'scrublet_score' / 'scdblfinder_score'],
    uns['doublet_method']                --doublet_results; each tool's own call and
                                         score, and the consensus rule
    uns['doublets_removed'],             --doublets_removed: the consensus doublets were
    uns['n_doublets_removed']            taken out of the matrix upstream, so every cell
                                         left reads 'singlet'; how many went
    layers['cellsweep']                  --cellsweep_h5ad, CellSweep's denoised counts
    obs['is_empty' / 'celltype' /        --cellsweep_h5ad; a barcode CellSweep called
        'alpha_hat' /                    empty is absent from it and reads empty here.
        'contamination_fraction']        celltype is the Leiden input ('unclustered' for
                                         a cell the clustering's filters left out)
    obs['cellsweep_celltype']            --cellsweep_h5ad, the cell type CellSweep fitted
                                         the cell to (its z_hat, by name)
    uns['cellsweep_beta']                --cellsweep_h5ad, its global contamination beta
    var['ambient_hat']                   --cellsweep_h5ad
    obs['in_published_list']             --published_barcodes, the sample's list of the
                                         cells a publication kept (published_barcodes.py)
    obs['published_<column>'],           --published_barcodes, the list's own annotations
    uns['published_<column>_colors']     (cell type etc.), NA for unlisted cells, and
                                         their palette where the list gives one
    uns['published_barcodes']            --published_barcodes; how the list matched

Every annotation input is optional; without either, this is the plain triplet ->
h5ad conversion.

CellSweep runs on the unfiltered matrix, with this matrix's barcodes as its cells, and
returns only those (the empty droplets it learnt the ambient profile from are left
out), so its barcode axis is normally this object's. Without that cell call (alevin-
fry's full matrix when cells are not re-called) its own knee decides, and a barcode it
called empty reads empty here. Its results are merged by name -- never by position,
since a positional merge that silently slipped would produce an object of exactly the
right shape carrying the wrong numbers.
"""

import argparse
import logging
import sys

import scipy.sparse as sp

import doublet_calls
import mtx_io
import published_barcodes

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)]
)
logger = logging.getLogger("MtxToH5ad")

# CellSweep's per-cell and per-gene results, as they are named in its own output
CS_OBS_COLS = ["is_empty", "celltype", "alpha_hat", "contamination_fraction"]
CS_VAR_COLS = ["ambient_hat"]

# Its fitted cell type (1-based rows of the names in uns), carried as a label
CS_Z_COL = "z_hat"
CS_NAMES_KEY = "celltype_names"
CS_FINAL_CELLTYPE_COL = "cellsweep_celltype"

# Its global (bulk) contamination fraction, beta, renamed into the pipeline's namespace
CS_BETA_KEY = "beta_hat"
CS_BETA_UNS = "cellsweep_beta"

# The celltype of a barcode CellSweep called empty, as run_cellsweep.py labels it
EMPTY_LABEL = "empty"


def denoised_layer(adata, cs):
    """
    CellSweep's denoised counts, on `adata`'s axes.

    CellSweep returns only the barcodes it did not call empty, so its counts are
    normally scattered onto this object's axes -- by name, never by position, since
    a positional merge that slipped would give a layer of exactly the right shape
    carrying the wrong cells' counts. Only when no barcode was called empty do the
    axes match, and its matrix is taken as it stands.
    """
    if cs.obs_names.equals(adata.obs_names) and cs.var_names.equals(adata.var_names):
        logger.info("CellSweep's axes match the count matrix; taking its counts as they are")
        return cs.X

    # Scatter onto this object's axes. The empty droplets and any gene CellSweep
    # dropped stay zero in the layer, which a sparse matrix stores for free.
    sub = cs[:, cs.var_names.isin(adata.var_names)]
    coo = sp.coo_matrix(sub.X)
    rows = adata.obs_names.get_indexer(sub.obs_names)[coo.row]
    cols = adata.var_names.get_indexer(sub.var_names)[coo.col]

    logger.info(
        f"Denoised counts placed for {sub.n_obs} / {adata.n_obs} barcodes and "
        f"{sub.n_vars} / {adata.n_vars} genes"
    )

    return sp.coo_matrix(
        (coo.data, (rows, cols)), shape=adata.shape
    ).tocsr()


def merge_cellsweep(adata, cellsweep_h5ad):
    """
    Lift CellSweep's denoised counts into a layer and its annotations into obs/var,
    aligned to `adata`'s axes by name.
    """
    import anndata as ad

    logger.info(f"Loading CellSweep results from {cellsweep_h5ad}")
    cs = ad.read_h5ad(cellsweep_h5ad)
    cs.var_names_make_unique()

    unknown = cs.obs_names.difference(adata.obs_names)
    if len(unknown):
        raise ValueError(
            f"{len(unknown)} of CellSweep's {cs.n_obs} barcodes are absent from the count "
            f"matrix (e.g. {list(unknown[:3])}); the two are not describing the same sample."
        )

    adata.layers["cellsweep"] = denoised_layer(adata, cs)

    # CellSweep returns only the barcodes it did not call empty (run_cellsweep.py passes
    # keep_empties=False), so every other barcode was called empty: is_empty True and
    # celltype 'empty', as run_cellsweep.py labels it. No ambient fraction was estimated
    # for them, so alpha_hat and contamination_fraction stay NaN rather than a value a
    # mean would pick up.
    for col in CS_OBS_COLS:
        if col not in cs.obs:
            logger.warning(f"CellSweep output carries no obs['{col}']; skipped")
            continue

        s = cs.obs[col]
        if col == "is_empty":
            s = s.reindex(adata.obs_names, fill_value=True)
        elif col == "celltype":
            s = s.astype("category")
            if EMPTY_LABEL not in s.cat.categories:
                s = s.cat.add_categories([EMPTY_LABEL])
            s = s.reindex(adata.obs_names).fillna(EMPTY_LABEL)
        else:
            s = s.reindex(adata.obs_names)
        adata.obs[col] = s

    for col in CS_VAR_COLS:
        if col in cs.var:
            adata.var[col] = cs.var[col].reindex(adata.var_names)
        else:
            logger.warning(f"CellSweep output carries no var['{col}']; skipped")

    final = fitted_celltype(cs)
    if final is not None:
        final = final.reindex(adata.obs_names).fillna(EMPTY_LABEL)
        adata.obs[CS_FINAL_CELLTYPE_COL] = final
        if "celltype" in adata.obs:
            called = ~adata.obs["is_empty"].astype(bool) if "is_empty" in adata.obs else slice(None)
            moved = (adata.obs.loc[called, "celltype"].astype(str) != final[called].astype(str)).sum()
            logger.info(f"CellSweep fitted {int(moved)} cells to another cell type than their Leiden cluster")

    if CS_BETA_KEY in cs.uns:
        adata.uns[CS_BETA_UNS] = float(cs.uns[CS_BETA_KEY])
    else:
        logger.warning(f"CellSweep output carries no uns['{CS_BETA_KEY}']; skipped")

    return adata


def fitted_celltype(cs):
    """
    The cell type CellSweep fitted each of its barcodes to, by name: its ``obs['z_hat']``
    is the 1-based row of ``uns['celltype_names']`` (-1 for an empty droplet). Its burn-in
    may move a cell away from its input cluster, and the denoised counts were computed
    against this one. None when either half is missing.
    """
    import numpy as np
    import pandas as pd

    if CS_Z_COL not in cs.obs or CS_NAMES_KEY not in cs.uns:
        logger.warning(f"CellSweep output carries no obs['{CS_Z_COL}'] or uns['{CS_NAMES_KEY}']; "
                       f"obs['{CS_FINAL_CELLTYPE_COL}'] skipped")
        return None

    names = [str(n) for n in np.asarray(cs.uns[CS_NAMES_KEY]).ravel()]
    z = pd.to_numeric(cs.obs[CS_Z_COL], errors="coerce").to_numpy()
    valid = np.isfinite(z) & (z >= 1)
    if (z[valid] > len(names)).any():
        raise ValueError(
            f"CellSweep's obs['{CS_Z_COL}'] reaches {int(z[valid].max())}, but uns['{CS_NAMES_KEY}'] "
            f"names only {len(names)} cell types"
        )

    labels = np.full(len(z), EMPTY_LABEL, dtype=object)
    labels[valid] = [names[int(k) - 1] for k in z[valid]]
    categories = list(dict.fromkeys(names + [EMPTY_LABEL]))
    return pd.Series(pd.Categorical(labels, categories=categories), index=cs.obs_names)


def write_versions(path, process):
    import platform

    import anndata as ad
    import scanpy as sc

    with open(path, "w") as f:
        f.write(f'"{process}":\n')
        f.write(f"    python: {platform.python_version()}\n")
        f.write(f"    anndata: {ad.__version__}\n")
        f.write(f"    scanpy: {sc.__version__}\n")


def main():
    parser = argparse.ArgumentParser(description="Pack a count-matrix triplet into an annotated h5ad.")
    parser.add_argument("--mtx", type=str, required=True, help="Count matrix (mtx)")
    parser.add_argument("--barcodes", type=str, required=True, help="Barcode axis of --mtx")
    parser.add_argument("--features", type=str, required=True, help="Feature axis of --mtx")
    parser.add_argument("--sample_id", type=str, required=True, help="Written to .obs['sample_id']")
    parser.add_argument("--output_h5ad", type=str, required=True, help="Output path for the h5ad")
    parser.add_argument("--doublet_results", type=str, default=None,
                        help="Optional Combine_Results.R '_w_combined_assignments.tsv' output; "
                             "its consensus calls become obs['doublet_status']")
    parser.add_argument("--doublet_method", type=str, default=None,
                        help="Consensus method name used in Combine_Results.R (e.g. AnySinglet). "
                             "Required with --doublet_results")
    parser.add_argument("--doublets_removed", action="store_true",
                        help="The matrix was doublet-filtered upstream (params.perform_doublet_filtering); "
                             "recorded in uns with the number removed. Needs --doublet_results")
    parser.add_argument("--cellsweep_h5ad", type=str, default=None,
                        help="Optional CellSweep '_cs_full.h5ad'; its denoised counts and "
                             "ambient-RNA annotations are merged in")
    parser.add_argument("--published_barcodes", type=str, default=None,
                        help="Optional list of the cells a publication kept for this sample (the "
                             "samplesheet's 'published_barcodes'); marks them in "
                             "obs['in_published_list'] and carries the list's annotations")
    parser.add_argument("--published_min_match", type=float, default=0.5,
                        help="Warn when fewer of the listed cells than this share are in the object")
    parser.add_argument("--compression", type=str, default="gzip",
                        help="HDF5 compression for the output ('gzip', 'lzf', or 'none'). "
                             "gzip is the interoperable default; lzf writes several times "
                             "faster for ~15%% more disk but is only readable through h5py")
    parser.add_argument("--versions_yml", type=str, default=None, help="Optional versions.yml path")
    parser.add_argument("--process_name", type=str, default="MTX_TO_H5AD", help="Name for versions.yml")
    args = parser.parse_args()

    if args.doublet_results and not args.doublet_method:
        parser.error("--doublet_method is required when --doublet_results is given")
    if args.doublets_removed and not args.doublet_results:
        parser.error("--doublets_removed needs --doublet_results, to count what was removed")

    adata = mtx_io.read_triplet_anndata(
        args.mtx, args.barcodes, args.features, sample_id=args.sample_id
    )
    logger.info(f"Read {adata.n_obs} barcodes x {adata.n_vars} genes")

    if args.doublet_results:
        logger.info(f"Loading consensus doublet calls from {args.doublet_results}")
        combined = doublet_calls.read_combined_results(args.doublet_results)
        barcodes = doublet_calls.doublet_barcodes(combined, args.doublet_method, source=args.doublet_results)
        adata = doublet_calls.annotate(adata, barcodes)
        adata = doublet_calls.annotate_callers(adata, combined, args.doublet_method)
        if args.doublets_removed:
            # The calls were made on this matrix before the doublets were taken out of it,
            # so the consensus doublets absent from it are the ones removed
            n_removed = len(set(barcodes) - set(adata.obs_names))
            adata.uns["doublets_removed"] = True
            adata.uns["n_doublets_removed"] = n_removed
            logger.info(f"{n_removed} consensus doublets were removed from this matrix upstream")

    if args.cellsweep_h5ad:
        adata = merge_cellsweep(adata, args.cellsweep_h5ad)

    if args.published_barcodes:
        try:
            plist = published_barcodes.read_list(args.published_barcodes)
            adata = published_barcodes.annotate(adata, plist, min_match=args.published_min_match)
        except published_barcodes.ListError as err:
            logger.error(str(err))
            sys.exit(2)

    compression = None if args.compression.lower() in ("", "none", "null") else args.compression
    adata.write_h5ad(args.output_h5ad, compression=compression)
    logger.info(f"Wrote {args.output_h5ad} (compression: {compression or 'none'})")

    if args.versions_yml:
        write_versions(args.versions_yml, args.process_name)


if __name__ == "__main__":
    main()
