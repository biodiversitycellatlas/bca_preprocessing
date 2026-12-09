#!/usr/bin/env python3
"""
Handles empty droplet detection, automated cell typing via Leiden clustering,
and ambient RNA denoising using the Cellsweep tool.

Reads the raw count-matrix triplet directly, like every other step of the
filtering workflow: MTX_TO_H5AD now runs last, after this, and packs the denoised
counts alongside the raw ones.

Doublet detection happens upstream on the cell-called matrix (Scrublet +
scDblFinder consensus). Exactly one of two things arrives here, on
params.perform_doublet_filtering:

  false (default)  the unfiltered triplet plus --doublet_results, whose calls are
                   annotated and projected onto the UMAP but left in the matrix
  true             a triplet DOUBLET_FILTER has already removed them from, and no
                   --doublet_results

CellSweep's own guidance is to drop doublets before denoising; keeping them and
only annotating them is the conservative default here, and removal stays opt-in
(see bin/filter_doublets.py).

Which barcodes are cells and which are empty droplets comes from --called_barcodes: the
pipeline's own cell call (the cell-called matrix's barcodes). Every other barcode of the
raw matrix is an empty droplet, the material the ambient profile is estimated from, as
SoupX does with a filtered and a raw matrix. CellSweep takes obs['is_empty'] as it is
given, so every called cell is denoised and gets an alpha_hat. Without --called_barcodes
(alevin-fry's full matrix when the pipeline does not re-call cells: that matrix is the
cell call already, with no empty droplets around it) CellSweep's own knee-plot threshold
draws the line instead.

The one object written, --cs_full_h5ad, holds the barcodes not called empty: CellSweep
fits its model on every barcode but returns only those (keep_empties=False). Nothing
here filters cells beyond that. MTX_TO_H5AD lifts the denoised counts and annotations
into the cell-called object, and any cut on alpha_hat is left to the analysis.
"""

import argparse
import logging
import sys

# A file-only backend, before anything imports pyplot. cellsweep's plotting helpers call
# plt.show() (plot_histogram by default); with a DISPLAY set -- a desktop, WSLg, an ssh -X
# session -- matplotlib otherwise picks an interactive backend, and show() opens a window
# and waits in its event loop until someone closes it, hanging the task until its wall time.
import matplotlib
matplotlib.use("Agg")

import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from cellsweep import denoise_count_matrix
from cellsweep.utils import visualization_utils as cs_utils

import doublet_calls
import mtx_io
from doublet_calls import DOUBLET_COL


# Configure Logging. Before importing build_gene_table, whose own basicConfig is then a no-op.
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)]
)
logger = logging.getLogger("CellSweep")

import build_gene_table  # noqa: E402
import metacell_qc_summary as qcs  # noqa: E402

# Principal components used for the Leiden neighbour graph. The clustering needs more
# cells and genes than this left after filtering, or PCA cannot produce them.
N_PCS = 50

# Exit status for a matrix with too few cells to cluster. Distinct from a crash, so
# that the log says why; the module's error_optional label skips the sample either way.
EXIT_TOO_FEW_CELLS = 3

# obs['celltype'] of a barcode without a Leiden cluster: an empty droplet, or a called cell
# the clustering's gene or MT filter left out (fitted by CellSweep as a cell type of its own)
EMPTY_LABEL = "empty"
UNCLUSTERED_LABEL = "unclustered"


class TooFewCellsError(Exception):
    pass


class CellCallMismatchError(Exception):
    pass


def mark_called_cells(adata, called_barcodes):
    """
    obs['is_empty'] from the pipeline's cell call: a barcode is a cell exactly when the
    cell-called matrix holds it. Matched by name, so the order of either file is irrelevant.
    """
    called = pd.Index(mtx_io.read_barcodes(called_barcodes))
    present = called.isin(adata.obs_names)
    if not present.any():
        raise CellCallMismatchError(
            f"none of the {len(called)} called barcodes in {called_barcodes} is in the raw matrix; "
            "the two do not describe the same sample"
        )
    if not present.all():
        logger.warning(
            f"{int((~present).sum())} of {len(called)} called barcodes are absent from the raw matrix "
            f"(e.g. {list(called[~present][:3])}); they are left out"
        )

    adata.obs["is_empty"] = ~adata.obs_names.isin(called)
    n_cells = int((~adata.obs["is_empty"]).sum())
    logger.info(
        f"Pipeline cell call: {n_cells} cells, {adata.n_obs - n_cells} barcodes treated as empty droplets"
    )
    return adata


def detect_empty_droplets(adata, expected_cells, image_prefix):
    """
    Identify empty droplets using the knee-plot method. Used only without a cell call
    to follow (see the module docstring).
    """
    logger.info("Running empty droplet detection (knee plot; no cell call given)...")

    knee_path = f"{image_prefix}knee_plot.png"
    umi_cutoff = cs_utils.knee_plot(
        adata,
        expected_cells=expected_cells,
        out_path=knee_path,
        show=False
    )

    adata = cs_utils.infer_empty_droplets(
        adata,
        method="threshold",
        umi_cutoff=umi_cutoff
    )
    return adata


def mito_genes(var_names, gtf, mt_contigs):
    """
    Which features are mitochondrial, aligned to ``var_names``: the genes on
    ``params.mt_contig``, decided and matched the way the metacell gene table does it.
    """
    genes, _aliases = build_gene_table.parse_gtf(gtf)
    is_mito = build_gene_table.flag_mito(genes, mt_contigs)
    table = build_gene_table.build_table(genes, is_mito, dict.fromkeys(genes, False), {})
    info, how = qcs.gene_info(var_names, table)

    flags = info["is_mito"].to_numpy()
    logger.info(
        f"{int(flags.sum())} mitochondrial features on {' '.join(mt_contigs) or '(no contig)'} "
        f"({how['match_rate']:.1%} of features matched a GTF gene)"
    )
    if not mt_contigs:
        logger.warning("No mitochondrial contig given (mt_contig is empty); the MT filter will remove no cells.")
    elif not flags.any():
        logger.warning(
            f"No features found on the mitochondrial contig(s) {mt_contigs}; the MT filter will remove no cells. "
            "Check mt_contig against the GTF's sequence names."
        )
    return flags


def assign_clusters(adata, min_genes, max_mt_percent, is_mito):
    """
    Perform clustering to provide CellSweep with biological groups.
    """
    logger.info("Assigning preliminary cell types via Leiden clustering...")

    adata_celltype = adata[~adata.obs["is_empty"]].copy()
    adata_celltype.var["mt"] = is_mito
    n_non_empty = adata_celltype.n_obs

    if min_genes is not None:
        sc.pp.filter_cells(adata_celltype, min_genes=min_genes)
    n_min_genes = adata_celltype.n_obs

    sc.pp.filter_genes(adata_celltype, min_cells=1)

    if max_mt_percent is not None:
        sc.pp.calculate_qc_metrics(adata_celltype, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
        adata_celltype = adata_celltype[adata_celltype.obs.pct_counts_mt < max_mt_percent, :].copy()
        logger.info(
            f"MT filter: {n_min_genes - adata_celltype.n_obs} of {n_min_genes} cells "
            f"at or above {max_mt_percent}% MT excluded from clustering"
        )
    n_below_mt = adata_celltype.n_obs

    if adata_celltype.n_obs <= N_PCS or adata_celltype.n_vars <= N_PCS:
        raise TooFewCellsError(
            f"{adata_celltype.n_obs} cells x {adata_celltype.n_vars} genes left to cluster, "
            f"more than {N_PCS} of each are needed "
            f"({n_non_empty} non-empty barcodes, {n_min_genes} with >= {min_genes} genes, "
            f"{n_below_mt} below {max_mt_percent}% MT)"
        )

    # Standard Scanpy preprocessing for clustering
    adata_celltype.layers["counts"] = adata_celltype.X.copy()
    sc.pp.normalize_total(adata_celltype, target_sum=1e4)
    sc.pp.log1p(adata_celltype)
    sc.pp.highly_variable_genes(adata_celltype, n_top_genes=2000)
    sc.tl.pca(adata_celltype, svd_solver="arpack", random_state=42)
    sc.pp.neighbors(adata_celltype, n_neighbors=15, n_pcs=N_PCS)

    sc.tl.leiden(adata_celltype, flavor="igraph", n_iterations=2, resolution=1.0, random_state=42)

    # Every barcode without a cluster is labelled, apart: the empty droplets, and the called
    # cells the filters above left out. CellSweep reads only is_empty to tell the two apart
    # and fits the left-out cells as one more cell type, so their label must not read as empty.
    leiden = adata_celltype.obs["leiden"]
    labels = leiden.astype(object).reindex(adata.obs.index)
    unlabelled = labels.isna().to_numpy()
    is_empty = adata.obs["is_empty"].to_numpy(dtype=bool)
    labels[unlabelled & is_empty] = EMPTY_LABEL
    labels[unlabelled & ~is_empty] = UNCLUSTERED_LABEL
    adata.obs["celltype"] = pd.Categorical(
        labels, categories=list(leiden.cat.categories) + [UNCLUSTERED_LABEL, EMPTY_LABEL]
    )

    n_unclustered = int((unlabelled & ~is_empty).sum())
    if n_unclustered:
        logger.info(f"{n_unclustered} called cells left out of the clustering are labelled '{UNCLUSTERED_LABEL}'")

    return adata


def generate_visualizations(adata_cs, image_prefix):
    """
    Generate QC plots for the denoising results.
    """
    logger.info("Generating diagnostic visualizations...")

    cs_utils.plot_histogram(
        adata_cs,
        col="alpha_hat",
        out_path=f"{image_prefix}alpha_hat_dist.png",
        kind="cdf",
        show=False
    )

    cs_utils.plot_histogram(
        adata_cs, adata_df="var", col="ambient_hat",
        out_path=f"{image_prefix}ambient_hat_histogram.png", kind="pdf", ylog=True,
        show=False
    )
    cs_utils.print_top_ambient_genes(adata_cs, top_n=20, out_path=f"{image_prefix}top_ambient_genes.csv")


def generate_noise_boxplot(adata_cs, image_prefix):
    plt.figure(figsize=(10, 6))
    sns.boxplot(data=adata_cs.obs, x='celltype', y='alpha_hat', palette='viridis')
    plt.title('Ambient Fraction by Cluster')
    plt.savefig(f"{image_prefix}contamination_by_cluster.png")
    plt.close('all')


def compare_umaps(adata, image_prefix):
    """
    Manifold comparison (Raw vs. CellSweep-denoised counts), plus a projection of the
    consensus doublets onto the denoised embedding when they were annotated.
    """
    logger.info("Computing UMAPs for comparison...")
    cell_mask = ~adata.obs['celltype'].isin([EMPTY_LABEL, UNCLUSTERED_LABEL])
    ad_plot = adata[cell_mask].copy()

    # Raw Embedding (from raw layer)
    ad_raw = ad_plot.copy()
    ad_raw.X = ad_raw.layers['raw']
    sc.pp.normalize_total(ad_raw)
    sc.pp.log1p(ad_raw)
    sc.pp.pca(ad_raw)
    sc.pp.neighbors(ad_raw)
    sc.tl.umap(ad_raw)

    # Denoised Embedding (current X)
    sc.pp.pca(ad_plot)
    sc.pp.neighbors(ad_plot)
    sc.tl.umap(ad_plot)

    has_doublets = DOUBLET_COL in ad_plot.obs
    n_panels = 3 if has_doublets else 2
    fig, axes = plt.subplots(1, n_panels, figsize=(7 * n_panels, 6))
    sc.pl.umap(ad_raw, color='celltype', title='Raw Counts', show=False, ax=axes[0])
    sc.pl.umap(ad_plot, color='celltype', title='Denoised Counts', show=False, ax=axes[1])

    if has_doublets:
        n_doublets = int((ad_plot.obs[DOUBLET_COL] == 'doublet').sum())
        # `groups` greys out the singlets and draws the doublets on top of them, but needs
        # a non-empty group -- fall back to a plain two-colour scatter when none are left
        # (e.g. when they were already dropped by params.perform_doublet_filtering).
        sc.pl.umap(
            ad_plot,
            color=DOUBLET_COL,
            groups=['doublet'] if n_doublets > 0 else None,
            palette={'singlet': 'lightgrey', 'doublet': '#d62728'},
            title=f'Consensus doublets (n={n_doublets})',
            show=False,
            ax=axes[2]
        )

    plt.tight_layout()
    plt.savefig(f"{image_prefix}umap_comparison.png", dpi=150)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Run CellSweep denoising on scRNA-seq data.")
    parser.add_argument("--mtx", type=str, required=True, help="Raw count matrix (mtx)")
    parser.add_argument("--barcodes", type=str, required=True, help="Barcode axis of --mtx")
    parser.add_argument("--features", type=str, required=True, help="Feature axis of --mtx")
    parser.add_argument("--sample_id", type=str, default=None, help="Written to .obs['sample_id']")
    parser.add_argument("--expected_cells", type=int, required=True,
                        help="Expected number of cells, for the knee plot used without --called_barcodes")
    parser.add_argument("--called_barcodes", type=str, default=None,
                        help="The pipeline's cell call (the cell-called matrix's barcodes.tsv): these "
                             "barcodes are the cells, every other one an empty droplet")
    parser.add_argument("--cs_full_h5ad", type=str, required=True,
                        help="Output path for the denoised object (the barcodes not called empty)")
    parser.add_argument("--image_prefix", type=str, default="", help="Prefix for output PNGs")
    parser.add_argument("--min-genes", type=int, default=10, help="Minimum number of genes")
    parser.add_argument("--max-mt-percent", type=int, default=25, help="Maximum percentage of MT content, scale 0 to 100.")
    parser.add_argument("--gtf", type=str, required=True,
                        help="Reference GTF the matrix was counted against; locates the mitochondrial genes")
    parser.add_argument("--mt_contig", nargs="*", default=[],
                        help="Mitochondrial contig names (params.mt_contig, space-separated)")
    parser.add_argument("--threads", type=int, default=1, help="Threads for CellSweep")
    parser.add_argument("--doublet_results", type=str, default=None,
                        help="Optional Combine_Results.R '_w_combined_assignments.tsv' output; "
                             "its consensus doublets are annotated and projected onto the UMAP")
    parser.add_argument("--doublet_method", type=str, default=None,
                        help="Consensus method name used in Combine_Results.R (e.g. AnySinglet). "
                             "Required with --doublet_results")
    args = parser.parse_args()

    if args.doublet_results and not args.doublet_method:
        parser.error("--doublet_method is required when --doublet_results is given")

    # params.mt_contig may arrive as one quoted argument ("chrM M MT") or as words
    args.mt_contig = [c for arg in args.mt_contig for c in arg.split()]

    # 1. Load Data
    adata = mtx_io.read_triplet_anndata(args.mtx, args.barcodes, args.features, sample_id=args.sample_id)
    is_mito = mito_genes(adata.var_names, args.gtf, args.mt_contig)

    # 1b. Annotate (do not remove) the consensus doublets called upstream
    doublet_barcodes = None
    if args.doublet_results:
        logger.info(f"Loading consensus doublet calls from {args.doublet_results}")
        doublet_barcodes = doublet_calls.read_doublet_barcodes(args.doublet_results, args.doublet_method)
        adata = doublet_calls.annotate(adata, doublet_barcodes)

    # 2. Split cells from empty droplets: the pipeline's cell call, else CellSweep's knee
    if args.called_barcodes:
        adata = mark_called_cells(adata, args.called_barcodes)
    else:
        adata = detect_empty_droplets(adata, args.expected_cells, args.image_prefix)

    # 3. Cluster Cells (biological grouping for CellSweep)
    try:
        adata = assign_clusters(adata, args.min_genes, args.max_mt_percent, is_mito)
    except TooFewCellsError as e:
        logger.error(
            f"Too few cells for CellSweep in {args.sample_id}: {e}. "
            "Skipping ambient RNA removal; the sample continues without denoised counts."
        )
        sys.exit(EXIT_TOO_FEW_CELLS)

    # 4. Run CellSweep Denoising
    logger.info("Starting CellSweep denoising (this may take a few minutes)...")
    log_file = f"{args.image_prefix}cellsweep_run.log"

    # keep_empties=False is CellSweep's default, but MTX_TO_H5AD relies on it: a barcode
    # absent from this output is one called empty. Passed explicitly so a changed default
    # cannot quietly change what that absence means.
    adata_cs = denoise_count_matrix(
        adata,
        adata_out=args.cs_full_h5ad,
        log_file=log_file,
        threads=args.threads,
        keep_empties=False
    )
    generate_noise_boxplot(adata_cs, args.image_prefix)

    if doublet_barcodes is not None:
        adata_cs = doublet_calls.annotate(adata_cs, doublet_barcodes)

    # denoise_count_matrix() wrote --cs_full_h5ad itself, before the annotation above and
    # before CellSweep's own columns were complete. MTX_TO_H5AD reads this file to lift the
    # denoised counts and annotations into the published object, so the copy on disk has to
    # be the finished one.
    logger.info(f"Re-writing {args.cs_full_h5ad} with the final annotations")
    adata_cs.write_h5ad(args.cs_full_h5ad)

    # 5. Diagnostics
    generate_visualizations(adata_cs, args.image_prefix)
    compare_umaps(adata_cs, args.image_prefix)

    logger.info("CellSweep complete. Output files written.")


if __name__ == "__main__":
    main()
