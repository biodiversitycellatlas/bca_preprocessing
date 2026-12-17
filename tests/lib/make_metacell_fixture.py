#!/usr/bin/env python3
"""
Build a synthetic sample whose metacell assignment is planted, for
tests/checks/metacell_filtering.sh.

Metacell2 itself is not needed: the cells h5ad carries the planted assignment in
``obs['mc_truth']``, which ``run_metacells.py --metacell_obs_col mc_truth`` takes
instead of grouping. Everything downstream of the grouping -- the per-metacell QC,
the gene matching, the CellSweep annotations, the report and the apply step -- then
runs on numbers known by construction.

    group      cells   per-cell counts                    doublets    alpha_hat
    M0.1       30      PROFILES['M0.1'] x (1 + c % 3)     cells 0-2   0.01
    M1.2       30      mito-rich                          none        0.02
    M2.3       30      ...                                cells 0-19  0.03
    __outliers__  5
    __excluded__  5

Each cell's counts are its group's profile times (1 + c % 3), c the cell's index
within the group, so the per-cell mito percentages vary within a group and the
pooled one is not simply their mean. Expected values are recomputed from the dense
matrix, never through the code under test.

The gene axis carries the awkward cases the matching has to handle:

    MT-CO1, MT-ND1          on chrM: mitochondrial
    RRNA1                   biotype rRNA
    GENE003                 domains keyed by transcript id, with a version suffix
    GENE004                 domains keyed by protein id, accession with a version
    LOC5-AS1                a gene id with '-', which alevin-fry reduces to 'LOC5'
    GENE009                 no UMI anywhere
    GENE010                 named '</script><script>alert(1)'
    GENE011                 one UMI, named like the report's placeholder

cells.h5ad is the cell-called object without CellSweep's results, cells_cs.h5ad the
same with them (alpha_hat, is_empty, celltype, ambient_hat, layers['cellsweep']), as
MTX_TO_H5AD writes it. S1_starsolo_CellReads.stats gives every called cell its reads
(cell_reads), for the per-cell saturation.

Usage: make_metacell_fixture.py OUTDIR
"""

import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

# gene_id, gene_name, chrom, biotype
GENES = [
    ("GENE001", "Actb", "chr1", "protein_coding"),
    ("GENE002", "Gapdh", "chr1", "protein_coding"),
    ("GENE003", "Rpl3", "chr2", "protein_coding"),
    ("GENE004", "H2a", "chr2", "protein_coding"),
    ("LOC5-AS1", "", "chr3", "lncRNA"),
    ("MT-CO1", "mt-Co1", "chrM", "protein_coding"),
    ("MT-ND1", "mt-Nd1", "chrM", "protein_coding"),
    ("RRNA1", "Rn45s", "chr4", "rRNA"),
    ("GENE009", "Silent", "chr5", "protein_coding"),
    ("GENE010", "</script><script>alert(1)", "chr5", "protein_coding"),
    ("GENE011", "__REPORT_DATA_PLACEHOLDER__", "chr5", "protein_coding"),
]
GENE_IDS = [g[0] for g in GENES]

# var['gene_name'] of the cell-called object, as MTX_TO_H5AD carries it over from
# features.tsv: the GTF's names, except a blank the gene table fills, a name the gene
# table lacks (LOC5-AS1 has none in the GTF) and one the two disagree on
GIVEN_NAMES = {"GENE003": "", "LOC5-AS1": "Loc5as1", "GENE004": "H2a.z"}

MITO_GENES = ["MT-CO1", "MT-ND1"]
RRNA_GENES = ["RRNA1"]
ZERO_GENE = "GENE009"
SCRIPT_GENE = "GENE010"
LOW_GENE = "GENE011"

# Expected domains after build_gene_table.py has resolved and cleaned them
EXPECTED_DOMAINS = {"GENE003": ["Ribosomal_L3"], "GENE004": ["PF00125"]}

# The same for the other annotation formats build_gene_table.py detects: per file,
# the format, the domains and annotation names per gene, and rows read / resolved
ANNOTATION_FORMAT_CASES = {
    "annot_headerless3.tsv": {
        "format": "headerless",
        "domains": {"GENE001": ["Actin"], "GENE002": ["Gp_dh_C", "Gp_dh_N"], "GENE004": ["Histone"]},
        "names": {"GENE001": "ACTB", "GENE003": "RPL3", "GENE004": "H2AZ1"},
        "rows": (6, 5),
    },
    "annot_headerless2.tsv": {
        "format": "headerless",
        "domains": {"GENE001": ["Actin"], "GENE003": ["Ribosomal_L3"]},
        "names": {},
        "rows": (3, 3),
    },
    "annot_emapper.tsv": {
        "format": "emapper",
        "domains": {"GENE001": ["Actin"], "GENE003": ["Ribosomal_L3"], "GENE004": ["Histone", "Histone_H2A_C"]},
        "names": {"GENE001": "ACTB", "GENE003": "RPL3"},
        "rows": (3, 3),
    },
    "annot_pfamscan.txt": {
        "format": "pfamscan",
        "domains": {"GENE003": ["Ribosomal_L3"], "GENE004": ["Histone", "Histone_H2A_C"]},
        "names": {},
        "rows": (4, 3),
    },
}

MT_CONTIG = ["chrM", "MT"]

GROUPS = ["M0.1", "M1.2", "M2.3"]
CELLS_PER_GROUP = 30
N_OUTLIERS = 5
N_EXCLUDED = 5
N_EMPTY = 20

# Counts per gene, in GENE_IDS order (GENE009-011 are set separately)
PROFILES = {
    "M0.1":         [20, 10, 8, 2, 3, 2, 1, 1],
    "M1.2":         [5, 20, 4, 6, 0, 10, 5, 0],
    "M2.3":         [10, 10, 10, 0, 5, 1, 0, 4],
    "__outliers__": [3, 3, 0, 0, 0, 0, 0, 0],
    "__excluded__": [1, 1, 0, 0, 0, 0, 0, 0],
}
DOUBLETS = {"M0.1": 3, "M1.2": 0, "M2.3": 20, "__outliers__": 0, "__excluded__": 0}
ALPHA = {"M0.1": 0.01, "M1.2": 0.02, "M2.3": 0.03, "__outliers__": 0.5, "__excluded__": 0.9}

# The report shows the called-cell values; the whole-BAM ones differ, so showing
# them instead would fail the assertion
FC_MT_FRACTION = 0.0123
FC_RRNA_FRACTION = 0.0456
FC_MT_BAM_FRACTION = 0.0321
FC_RRNA_BAM_FRACTION = 0.0654
FC_ANTISENSE_FRACTION = 0.0789


def given_names():
    return [GIVEN_NAMES.get(g[0], g[1]) for g in GENES]


def expected_names():
    """run_metacells.py's var['gene_name']: the matrix's own name, the gene table's where it has none."""
    return [given or g[1] for given, g in zip(given_names(), GENES)]


def group_sizes():
    sizes = {g: CELLS_PER_GROUP for g in GROUPS}
    sizes["__outliers__"] = N_OUTLIERS
    sizes["__excluded__"] = N_EXCLUDED
    return sizes


def cells():
    """(barcode, group, index within group), in the order the cells h5ad holds them."""
    out = []
    n = 0
    for g, size in group_sizes().items():
        for c in range(size):
            out.append((f"BC{n:04d}", g, c))
            n += 1
    return out


def barcodes():
    return [bc for bc, _, _ in cells()]


def groups():
    return [g for _, g, _ in cells()]


def counts():
    """Cells x genes raw counts, dense."""
    rows = []
    for _, g, c in cells():
        row = [v * (1 + c % 3) for v in PROFILES[g]] + [0, 0, 0]
        row[GENE_IDS.index(SCRIPT_GENE)] = 1 if c % 5 == 0 else 0
        rows.append(row)
    X = np.array(rows, dtype=np.float64)
    X[0, GENE_IDS.index(LOW_GENE)] = 1
    return X


def doublet_status():
    return ["doublet" if c < DOUBLETS[g] else "singlet" for _, g, c in cells()]


# The tools' own calls behind the AnySinglet consensus: both call the consensus doublets,
# and Scrublet alone also calls the last cell, which the consensus keeps
def scdblfinder_call():
    return doublet_status()


def scrublet_call():
    calls = doublet_status()
    return calls[:-1] + ["doublet"]


def doublet_callers():
    return [int(a == "doublet") | 2 * int(b == "doublet") for a, b in zip(scrublet_call(), scdblfinder_call())]


def scrublet_score():
    return [round(0.01 * (i + 1), 4) for i in range(len(barcodes()))]


def scdblfinder_score():
    return [round(1 - 0.01 * (i + 1), 4) for i in range(len(barcodes()))]


def alpha_hat():
    return [ALPHA[g] for g in groups()]


# CellSweep's global contamination fraction, as MTX_TO_H5AD carries it in uns
CS_BETA = 0.01


def ambient_hat(j):
    return round(0.001 * (j + 1), 6)


def denoised(X):
    """CellSweep's denoised counts: deterministic, and different from the raw ones."""
    return np.floor(X / 2)


def _mito_columns():
    return [GENE_IDS.index(g) for g in MITO_GENES]


def expected_mito_pct(group):
    """Pooled over the group's cells, from the dense counts: mito UMIs over all UMIs."""
    X = counts()
    rows = [i for i, g in enumerate(groups()) if g == group]
    total = X[rows].sum()
    return 100.0 * X[np.ix_(rows, _mito_columns())].sum() / total if total else 0.0


def expected_cell_mito_pct():
    X = counts()
    total = X.sum(axis=1)
    return np.where(total > 0, 100.0 * X[:, _mito_columns()].sum(axis=1) / np.where(total > 0, total, 1), 0.0)


def expected_doublet_pct(group):
    return 100.0 * DOUBLETS[group] / group_sizes()[group]


def expected_tau():
    """The specificity of every gene over the real metacells, from the dense counts:
    tau = sum(1 - x / max x) / (n - 1), x = log1p(CP10k); None for a gene with no UMI."""
    X = counts()
    sums = np.array([X[[i for i, g in enumerate(groups()) if g == grp]].sum(axis=0) for grp in GROUPS])
    x = np.log1p(1e4 * sums / sums.sum(axis=1, keepdims=True))
    peak = x.max(axis=0)
    return [float((1 - x[:, j] / peak[j]).sum() / (len(GROUPS) - 1)) if peak[j] > 0 else None
            for j in range(X.shape[1])]


def expected_enrichment():
    """Per real metacell, from the dense counts: the highest log2 fold change over the gene's
    median metacell (fractions, eps 1e-5) of a non-mito gene with at least 5 UMIs in it, and
    how many such genes are above log2 FC 1."""
    X = counts()
    sums = np.array([X[[i for i, g in enumerate(groups()) if g == grp]].sum(axis=0) for grp in GROUPS])
    frac = sums / sums.sum(axis=1, keepdims=True)
    score = np.log2((frac + 1e-5) / (np.median(frac, axis=0) + 1e-5))
    eligible = (sums >= 5) & ~np.isin(GENE_IDS, MITO_GENES)
    out = {}
    for k, grp in enumerate(GROUPS):
        s = score[k][eligible[k]]
        out[grp] = (float(s.max()) if s.size else None, int((s > 1).sum()))
    return out


def doublet_barcodes():
    return [bc for bc, d in zip(barcodes(), doublet_status()) if d == "doublet"]


def write_gtf(path):
    with open(path, "w") as fh:
        fh.write("#!genome-build fixture\n")
        for i, (gid, name, chrom, biotype) in enumerate(GENES):
            start, end = 1000 * (i + 1), 1000 * (i + 1) + 500
            name_attr = f' gene_name "{name}";' if name else ""
            fh.write(f'{chrom}\tfixture\tgene\t{start}\t{end}\t.\t+\t.\tgene_id "{gid}";{name_attr} gene_biotype "{biotype}";\n')
            tx = f"TX{i + 1:03d}"
            fh.write(f'{chrom}\tfixture\ttranscript\t{start}\t{end}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tx}";{name_attr} gene_biotype "{biotype}";\n')
            fh.write(f'{chrom}\tfixture\tCDS\t{start}\t{end}\t.\t+\t0\tgene_id "{gid}"; transcript_id "{tx}"; protein_id "PROT{i + 1:03d}";\n')


def write_annotation(path):
    # eggNOG-mapper style: '#query' header, transcript/protein keys, '-' for none
    rows = [
        ("TX003.1", "Ribosomal_L3"),      # transcript id, version suffix on the key
        ("PROT004", "PF00125.27"),        # protein id, versioned accession
        ("GENE001", "-"),                 # resolves, but no domain
        ("UNKNOWN_KEY", "Foo"),           # resolves to nothing
    ]
    with open(path, "w") as fh:
        fh.write("#query\tPFAMs\n")
        for key, dom in rows:
            fh.write(f"{key}\t{dom}\n")


def write_annotation_headerless3(path):
    # <sp>_long.pep.annotations.csv style: id, name, '/'-separated architecture with a
    # trailing '/'; empty names, id-only rows and a name without domains
    lines = [
        "GENE001\tACTB\tActin/",
        "TX002\t\tGp_dh_N/Gp_dh_C/",
        "PROT004\tH2AZ1\tHistone/Histone/",
        "GENE009",
        "UNKNOWN_KEY\tFOO\tFoo/",
        "GENE003\tRPL3\t",
    ]
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def write_annotation_headerless2(path):
    # <sp>_long.pep.pfamscan_archs.csv style: id, architecture; id-only rows
    with open(path, "w") as fh:
        fh.write("GENE001\tActin\nGENE009\nTX003\tRibosomal_L3\n")


def write_annotation_emapper(path):
    # eggNOG-mapper 2.x: '##' preamble and footer around a '#query' table of 21 columns
    cols = ["#query", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl", "COG_category",
            "Description", "Preferred_name", "GOs", "EC", "KEGG_ko", "KEGG_Pathway", "KEGG_Module",
            "KEGG_Reaction", "KEGG_rclass", "BRITE", "KEGG_TC", "CAZy", "BiGG_Reaction", "PFAMs"]
    rows = [("PROT001", "ACTB", "Actin"), ("TX003.1", "RPL3", "Ribosomal_L3"),
            ("PROT004", "-", "Histone,Histone_H2A_C")]
    with open(path, "w") as fh:
        fh.write("## Mon Nov 10 12:00:00 2026\n## emapper-2.1.12\n## command: emapper.py -i fixture.fasta\n##\n")
        fh.write("\t".join(cols) + "\n")
        for key, name, pfam in rows:
            fields = ["-"] * len(cols)
            fields[0], fields[8], fields[20] = key, name, pfam
            fh.write("\t".join(fields) + "\n")
        fh.write("## 3 queries scanned\n## Total time (seconds): 1.0\n")


def write_annotation_pfamscan(path):
    # pfam_scan.pl: comment block, whitespace-aligned columns, one row per hit
    with open(path, "w") as fh:
        fh.write("# pfam_scan.pl,  run at Wed May  3 15:24:15 2023\n#\n")
        fh.write("# <seq id> <alignment start> <alignment end> <envelope start> <envelope end> <hmm acc> "
                 "<hmm name> <type> <hmm start> <hmm end> <hmm length> <bit score> <E-value> <significance> <clan>\n\n")
        fh.write("PROT004          3    243      3    243 PF00125.27  Histone           Family     1   233   233    240.7   1.5e-71   1 No_clan\n")
        fh.write("PROT004        251    300    250    301 PF16211.8   Histone_H2A_C     Domain     1    50    50     60.0   1e-10     1 No_clan\n")
        fh.write("TX003.1         10    100     10    100 PF00297.25  Ribosomal_L3      Family     1    90    90     99.6   1e-28     1 CL0107\n")
        fh.write("UNKNOWN_KEY      1     10      1     10 PF00001.1   Foo               Family     1    10    10      5.0   1         1 No_clan\n")


def write_metrics(outdir, sample_id):
    with open(os.path.join(outdir, f"{sample_id}_mt_rrna_metrics.txt"), "w") as fh:
        fh.write("Metric,Count\n")
        # Metric names carry commas and are quoted, as calculate_read_metrics.py writes them
        fh.write(f'"Percentage of rRNA reads (of mapped reads, primary alignment)",{FC_RRNA_BAM_FRACTION:.4f}\n')
        fh.write(f'"Percentage of mtDNA reads (of mapped reads, primary alignment)",{FC_MT_BAM_FRACTION:.4f}\n')
        fh.write(f'"Percentage of rRNA reads (of mapped reads, primary alignment, called cells)",{FC_RRNA_FRACTION:.4f}\n')
        fh.write(f'"Percentage of mtDNA reads (of mapped reads, primary alignment, called cells)",{FC_MT_FRACTION:.4f}\n')
    with open(os.path.join(outdir, f"{sample_id}_antisense_metrics.txt"), "w") as fh:
        fh.write("Metric,Count\n")
        fh.write(f"Percentage of antisense reads (of reads assigned to genes),{FC_ANTISENSE_FRACTION:.4f}\n")


def cell_reads():
    """The reads STARsolo counted into the matrix for each called cell (countedU): three per
    UMI plus the cell's position, so no two cells share a saturation."""
    X = counts()
    return [int(3 * X[i].sum() + i) for i in range(X.shape[0])]


def write_cellreads(path):
    """A STARsolo CellReads.stats: its pass-list row, every called cell, and empty droplets."""
    X = counts()
    cols = ["CB", "cbMatch", "cbPerfect", "exonic", "intronic", "mito", "genomicNoGene",
            "countedU", "countedM", "nGenesUnique", "nGenesMulti", "nUMIunique", "nUMImulti"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        fh.write("CBnotInPasslist\t500\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n")
        for i, (bc, reads) in enumerate(zip(barcodes(), cell_reads())):
            umis, genes = int(X[i].sum()), int((X[i] > 0).sum())
            fh.write(f"{bc}\t{reads}\t{reads}\t{reads}\t0\t0\t0\t{reads}\t0\t{genes}\t0\t{umis}\t0\n")
        for i in range(N_EMPTY):
            fh.write(f"EMPTY{i:03d}\t2\t2\t2\t0\t0\t0\t2\t0\t1\t0\t1\t0\n")


def cell_mt_rrna_reads():
    """
    (mapped, mtDNA, rRNA) reads per called cell, as CALC_READ_METRICS' barcode reads give
    them: twice the counted reads mapped, and a share of them, different for every cell, on
    the mitochondrial contig and in the rRNA regions.

    The mtDNA reads follow the cell's mitochondrial share of its UMIs (plus a few reads, so
    no two cells are alike): the report takes a metacell's mito share from the reads when
    it has them, and the planted mito-rich group (M1.2, 30 %) has to stay mito-rich there.
    """
    X = counts()
    mito = X[:, _mito_columns()].sum(axis=1)
    umis = X.sum(axis=1)
    return [(2 * r, min(2 * r, int(2 * r * mito[i] / umis[i]) + i % 3 if umis[i] else i % 3), (i % 5 + 1) * r // 20)
            for i, r in enumerate(cell_reads())]


def write_barcode_reads(path):
    """A CALC_READ_METRICS <id>_barcode_reads.tsv.gz: the unassigned row, every called cell, empty droplets."""
    import gzip
    with gzip.open(path, "wt") as fh:
        fh.write("CB\tMappedReads\tMTReads\trRNAReads\n")
        fh.write("-\t9000\t0\t300\n")
        for bc, (mapped, mt, rrna) in zip(barcodes(), cell_mt_rrna_reads()):
            fh.write(f"{bc}\t{mapped}\t{mt}\t{rrna}\n")
        for i in range(N_EMPTY):
            fh.write(f"EMPTY{i:03d}\t3\t0\t1\n")


SMOKE_TYPES = 4
SMOKE_CELLS_PER_TYPE = 150
SMOKE_GENES = 300


def write_mc2_smoke(outdir):
    """
    A dataset Metacell2 can actually group, for the mc2_smoke case: four cell types,
    each with its own 30 marker genes over a shared background, Poisson counts. The
    planted fixture above is far too small for Metacell2 to select any gene on.
    """
    import anndata as ad

    rng = np.random.default_rng(11)
    # ~5,000 UMIs per cell: Metacell2 also sizes metacells by UMIs (run_metacells.py's
    # default target is 30,000), so much shallower cells give too few metacells to lay out
    base = 8 * rng.gamma(0.6, 1.0, SMOKE_GENES)
    rows, labels = [], []
    for t in range(SMOKE_TYPES):
        profile = base.copy()
        profile[20 + 30 * t: 50 + 30 * t] *= 25
        profile[:2] = 24.0                                  # two mitochondrial genes
        for _ in range(SMOKE_CELLS_PER_TYPE):
            rows.append(rng.poisson(profile * rng.uniform(0.7, 1.4)))
            labels.append(f"type{t}")
    ids = [f"MT-S{j}" if j < 2 else f"SMK{j:04d}" for j in range(SMOKE_GENES)]
    obs = pd.DataFrame({"truth": labels}, index=pd.Index([f"SC{i:05d}" for i in range(len(rows))]))
    ad.AnnData(X=sp.csr_matrix(np.array(rows, dtype=np.float32)), obs=obs,
               var=pd.DataFrame(index=pd.Index(ids))).write_h5ad(os.path.join(outdir, "mc2_cells.h5ad"))

    table = pd.DataFrame({
        "gene_id": ids, "gene_name": ids, "chrom": ["chrM" if j < 2 else "chr1" for j in range(SMOKE_GENES)],
        "biotype": "protein_coding", "is_mito": [int(j < 2) for j in range(SMOKE_GENES)], "is_rrna": 0, "pfam": "",
    })
    table.to_csv(os.path.join(outdir, "mc2_gene_table.tsv"), sep="\t", index=False)


def main(outdir):
    import anndata as ad

    os.makedirs(outdir, exist_ok=True)
    write_gtf(os.path.join(outdir, "genes.gtf"))
    write_annotation(os.path.join(outdir, "pfam.tsv"))
    write_annotation_headerless3(os.path.join(outdir, "annot_headerless3.tsv"))
    write_annotation_headerless2(os.path.join(outdir, "annot_headerless2.tsv"))
    write_annotation_emapper(os.path.join(outdir, "annot_emapper.tsv"))
    write_annotation_pfamscan(os.path.join(outdir, "annot_pfamscan.txt"))
    write_metrics(outdir, "S1_starsolo")
    write_cellreads(os.path.join(outdir, "S1_starsolo_CellReads.stats"))
    write_barcode_reads(os.path.join(outdir, "S1_starsolo_barcode_reads.tsv.gz"))

    X = counts()
    bcs = barcodes()
    var = pd.DataFrame({"gene_name": given_names()}, index=pd.Index(GENE_IDS))

    # The cell-called object, as MTX_TO_H5AD writes it, plus the planted assignment
    obs = pd.DataFrame(index=pd.Index(bcs))
    obs["sample_id"] = "S1"
    obs["doublet_status"] = pd.Categorical(doublet_status(), categories=["singlet", "doublet"])
    obs["scrublet_call"] = pd.Categorical(scrublet_call(), categories=["singlet", "doublet"])
    obs["scdblfinder_call"] = pd.Categorical(scdblfinder_call(), categories=["singlet", "doublet"])
    obs["scrublet_score"] = scrublet_score()
    obs["scdblfinder_score"] = scdblfinder_score()
    obs["mc_truth"] = groups()
    ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var.copy(), uns={"doublet_method": "AnySinglet"}).write_h5ad(
        os.path.join(outdir, "cells.h5ad"))

    # The same without doublet calls, for the 'absent' mode
    no_calls = ["doublet_status", "scrublet_call", "scdblfinder_call", "scrublet_score", "scdblfinder_score"]
    ad.AnnData(X=sp.csr_matrix(X), obs=obs.drop(columns=no_calls), var=var.copy()).write_h5ad(
        os.path.join(outdir, "cells_nodoublets.h5ad"))

    # The same with CellSweep's results, as MTX_TO_H5AD writes them now that CellSweep
    # runs on the cell call: every called cell a cell (is_empty False) with its own
    # alpha_hat and denoised row, ambient_hat per gene
    cs = ad.read_h5ad(os.path.join(outdir, "cells.h5ad"))
    cs.obs["is_empty"] = False
    cs.obs["celltype"] = "fixture"
    cs.obs["alpha_hat"] = alpha_hat()
    cs.obs["contamination_fraction"] = [(1 - CS_BETA) * a + CS_BETA for a in alpha_hat()]
    cs.obs["cellsweep_celltype"] = "fixture"
    cs.var["ambient_hat"] = [ambient_hat(j) for j in range(len(GENE_IDS))]
    cs.uns["cellsweep_beta"] = CS_BETA
    cs.layers["cellsweep"] = sp.csr_matrix(denoised(X))
    cs.write_h5ad(os.path.join(outdir, "cells_cs.h5ad"))

    write_mc2_smoke(outdir)

    print(f"Fixture written to {outdir}: {len(bcs)} called cells, {len(GENE_IDS)} genes")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
