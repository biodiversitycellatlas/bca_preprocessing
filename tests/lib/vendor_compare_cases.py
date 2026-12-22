#!/usr/bin/env python3
"""
Cases for tests/checks/vendor_compare.sh: bin/vendor_compare.py on each vendor pipeline's
matrix, generated with STARsolo's matrix of the same cells, and the BD Rhapsody row of
bin/dashboard_mappingstats.py. Drop-seq tools' own cases are in dropseq_tools_cases.py.

Each vendor names its cells its own way; the STARsolo matrix is written with the barcodes
those names must become, so a case passes only when every cell is lined up:

  cellranger   'AAAC...-1'                -> 'AAAC...'
  splitpipe    wells (bc1_well, bc2/3_wind) -> '<T bc1 of the well>_<bc2>_<bc3>'
  rhapsody     Cell_Index                  -> '<CLS1>_<CLS2>_<CLS3>' (96 and 384 per segment)

Prints one 'OK|BAD|SKIP <tab> case <tab> detail' line per case.

usage: vendor_compare_cases.py BIN_DIR WORKDIR
"""
import gzip
import json
import os
import random
import subprocess
import sys
import zipfile

BIN, WORKDIR = sys.argv[1], sys.argv[2]
rng = random.Random(11)
results = []


def report(name, ok, detail=""):
    detail = " | ".join(str(detail).replace("\t", " ").splitlines())
    results.append(f"{'OK' if ok else 'BAD'}\t{name}\t{detail}")


def run(*args, cwd=WORKDIR):
    return subprocess.run([sys.executable, os.path.join(BIN, "vendor_compare.py"), *args], cwd=cwd,
                          capture_output=True, text=True)


def write(path, text, gz=False):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with (gzip.open(path, "wt") if gz else open(path, "w")) as f:
        f.write(text)


def seqs(n, length):
    out = set()
    while len(out) < n:
        out.add("".join(rng.choice("ACGT") for _ in range(length)))
    return sorted(out)


def write_mex(directory, barcodes, features, counts, gz=False, cells_by_rows=False):
    """counts[gene][cell]; features as (id, name, type) tuples."""
    suffix = ".gz" if gz else ""
    write(os.path.join(directory, f"barcodes.tsv{suffix}"), "".join(b + "\n" for b in barcodes), gz=gz)
    write(os.path.join(directory, f"features.tsv{suffix}"), "".join("\t".join(f) + "\n" for f in features), gz=gz)
    entries = [(g + 1, c + 1, x) for g, row in enumerate(counts) for c, x in enumerate(row) if x]
    if cells_by_rows:
        entries = [(c, g, x) for g, c, x in entries]
        size = f"{len(barcodes)} {len(features)}"
    else:
        size = f"{len(features)} {len(barcodes)}"
    write(os.path.join(directory, f"matrix.mtx{suffix}"), "%%MatrixMarket matrix coordinate integer general\n%\n"
          f"{size} {len(entries)}\n" + "".join(f"{a} {b} {x}\n" for a, b, x in entries), gz=gz)


def counts_for(n_genes, n_cells, scale=1):
    return [[(rng.randint(0, 30) if rng.random() < 0.7 else 0) * scale for _ in range(n_cells)] for _ in range(n_genes)]


def load(prefix):
    try:
        with open(os.path.join(WORKDIR, f"{prefix}_vs_starsolo.json")) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def starsolo(name, barcodes, gene_ids, counts, names=None):
    directory = os.path.join(WORKDIR, name)
    names = names or gene_ids
    write_mex(directory, barcodes, [(g, n, "Gene Expression") for g, n in zip(gene_ids, names)], counts, gz=True)
    return directory


GENES = [f"ENSG{i:05d}" for i in range(12)]
NAMES = [f"Gene{i}" for i in range(12)]

# ---------------------------------------------------------------------------
# Cell Ranger: '-1' suffix, an antibody feature left out, genes by gene_id
# ---------------------------------------------------------------------------
cr_cells = seqs(6, 16)
cr_counts = counts_for(len(GENES), 6)
cr_dir = os.path.join(WORKDIR, "cr", "filtered_feature_bc_matrix")
write_mex(cr_dir, [b + "-1" for b in cr_cells],
          [(g, n, "Gene Expression") for g, n in zip(GENES, NAMES)] + [("CD3", "CD3_TotalSeqB", "Antibody Capture")],
          cr_counts + [[1000] * 6], gz=True)
# STARsolo: five of the six cells, twice the counts, and one cell of its own
st_cr = starsolo("st_cr", cr_cells[:5] + ["T" * 16],
                 GENES, [[2 * x for x in row[:5]] + [7] for row in cr_counts])
proc = run("--pipeline", "cellranger", "--vendor", cr_dir, "--starsolo", st_cr,
           "--sample_id", "CR1", "--run_id", "CR1_starsolo")
res = load("CR1_starsolo_cellranger")
cells = res.get("cells", {})
report("cellranger_cells", proc.returncode == 0 and cells == {"vendor": 6, "starsolo": 6, "both": 5, "both_not_exact": 0,
                                                             "vendor_only": 1, "starsolo_only": 1},
       f"{cells} {proc.stderr.strip()[-300:]}")
pc, pg = res.get("umis_per_cell", {}), res.get("umis_per_gene", {})
# The antibody's 1,000 UMIs per cell would make the ratio far from 0.5 if counted
report("cellranger_counts", pc.get("median_ratio_vendor_to_starsolo") == 0.5 and pc.get("pearson_log10") == 1.0
       and pg.get("gene_key") == "gene_id" and pg.get("spearman") == 1.0, f"{pc} {pg}")

# ---------------------------------------------------------------------------
# split-pipe: cells named by wells, a cells x genes matrix, genes by gene_id
# ---------------------------------------------------------------------------
WELLS = [f"{r}{c}" for r in "AB" for c in range(1, 5)]       # 8 round-1 wells
T_BC, R_BC = seqs(8, 8), seqs(16, 8)[8:]
wells_csv = os.path.join(WORKDIR, "sp", "bc_data_n8_R1.csv")
write(wells_csv, "bci,sequence,uid,well,stype\n" + "".join(
    f"{i + 1},{T_BC[i]},T{i},{w},T\n{i + 9},{R_BC[i]},R{i},{w},R\n" for i, w in enumerate(WELLS)))
BC2, BC3 = seqs(96, 8), seqs(96, 8)
bc2_list = os.path.join(WORKDIR, "sp", "bc_data_v1.txt")
write(bc2_list, "".join(b + "\n" for b in BC2))
bc3_csv = os.path.join(WORKDIR, "sp", "bc_data_R3_v4.csv")          # a table: the A/C/G/T field is the barcode
write(bc3_csv, "bci,sequence,uid,well,stype\n" + "".join(f"{i + 1},{b},u{i},X{i},L\n" for i, b in enumerate(BC3)))
# The mappers' round-1 list: the T barcodes, in another order than the wells
bc1_list = os.path.join(WORKDIR, "sp", "bc1_T.txt")
write(bc1_list, "".join(b + "\n" for b in reversed(T_BC)))

sp_wells = set()
while len(sp_wells) < 7:
    sp_wells.add((rng.randrange(8), rng.randrange(96), rng.randrange(96)))
sp_cells = [(f"{w1 + 1:02d}_{w2 + 1:02d}_{w3 + 1:02d}__s1", WELLS[w1], w1, w2, w3) for w1, w2, w3 in sorted(sp_wells)]
sp_dir = os.path.join(WORKDIR, "sp", "all-sample", "DGE_filtered")
write(os.path.join(sp_dir, "all_genes.csv"), "gene_id,gene_name,genome\n" + "".join(
    f"{g},{n},hg38\n" for g, n in zip(GENES, NAMES)))
write(os.path.join(sp_dir, "cell_metadata.csv"),
      "bc_wells,sample,species,gene_count,tscp_count,mread_count,bc1_wind,bc2_wind,bc3_wind,bc1_well,bc2_well,bc3_well\n" + "".join(
          f"{name},s1,hg38,0,0,0,{w1 + 1},{w2 + 1},{w3 + 1},{well},X,X\n" for name, well, w1, w2, w3 in sp_cells))
sp_counts = counts_for(len(GENES), len(sp_cells))
entries = [(c + 1, g + 1, x) for g, row in enumerate(sp_counts) for c, x in enumerate(row) if x]
write(os.path.join(sp_dir, "count_matrix.mtx"), "%%MatrixMarket matrix coordinate integer general\n%\n"
      f"{len(sp_cells)} {len(GENES)} {len(entries)}\n" + "".join(f"{a} {b} {x}\n" for a, b, x in entries))
sp_barcodes = [f"{T_BC[w1]}_{BC2[w2]}_{BC3[w3]}" for _n, _w, w1, w2, w3 in sp_cells]
st_sp = starsolo("st_sp", sp_barcodes, GENES, sp_counts)
proc = run("--pipeline", "splitpipe", "--vendor", sp_dir, "--starsolo", st_sp, "--sample_id", "SP1",
           "--run_id", "SP1_starsolo", "--whitelist", bc1_list, bc2_list, bc3_csv, "--wells", wells_csv)
res = load("SP1_starsolo_splitpipe")
cells = res.get("cells", {})
report("splitpipe_wells", proc.returncode == 0 and cells.get("both") == 7 and cells.get("vendor_only") == 0
       and cells.get("starsolo_only") == 0, f"{cells} {proc.stderr.strip()[-300:]}")
pc = res.get("umis_per_cell", {})
report("splitpipe_cells_by_rows", pc.get("median_ratio_vendor_to_starsolo") == 1.0 and pc.get("pearson_log10") == 1.0
       and res.get("umis_per_gene", {}).get("spearman") == 1.0, f"{pc}")
tsv = os.path.join(WORKDIR, "SP1_starsolo_splitpipe_vs_starsolo.tsv")
rows = []
if os.path.exists(tsv):
    with open(tsv) as f:
        header = next(f).rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
report("splitpipe_tsv", len(rows) == 7 and {r["cell_vendor"] for r in rows} == {c[0] for c in sp_cells}
       and all(r["barcode_vendor"] == r["barcode_starsolo"] for r in rows), f"{rows[:2]}")
proc = run("--pipeline", "splitpipe", "--vendor", sp_dir, "--starsolo", st_sp, "--sample_id", "SP1",
           "--run_id", "SP1_nocollapse", "--whitelist", bc1_list, bc2_list, bc3_csv, "--wells", wells_csv,
           "--bc1_not_collapsed")
res = load("SP1_nocollapse_splitpipe")
report("splitpipe_not_collapsed_note", proc.returncode == 0 and any("parse_collapse_bc1" in n for n in res.get("notes", [])),
       f"{res.get('notes')}")

# ---------------------------------------------------------------------------
# BD Rhapsody: Cell_Index through the three cell label lists, a zipped MEX, genes by name
# ---------------------------------------------------------------------------
def rhapsody_case(n):
    cls = [seqs(n, 9) for _ in range(3)]
    wl = []
    for k, lst in enumerate(cls):
        path = os.path.join(WORKDIR, f"bd{n}", f"cell_key{k + 1}.txt")
        write(path, "".join(b + "\n" for b in lst))
        wl.append(path)
    picks = {(n - 1, n - 1, n - 1), (0, 0, 0)}                        # both ends of the index
    while len(picks) < 10:
        picks.add((rng.randrange(n), rng.randrange(n), rng.randrange(n)))
    picks = sorted(picks)
    index = [str((i1 * n + i2) * n + i3 + 1) for i1, i2, i3 in picks]
    barcodes = [f"{cls[0][i1]}_{cls[1][i2]}_{cls[2][i3]}" for i1, i2, i3 in picks]
    counts = counts_for(len(GENES), len(picks))
    mex = os.path.join(WORKDIR, f"bd{n}", "mex")
    write_mex(mex, index + [str(n ** 3 + 5)], [(nm, nm, "Gene Expression") for nm in NAMES],
              [row + [3] for row in counts], gz=True)          # and one index past the end
    zpath = os.path.join(WORKDIR, f"bd{n}", f"S{n}_RSEC_MolsPerCell_MEX.zip")
    with zipfile.ZipFile(zpath, "w") as zf:
        for f in os.listdir(mex):
            zf.write(os.path.join(mex, f), f"S{n}_RSEC_MolsPerCell_MEX/{f}")
    st = starsolo(f"st_bd{n}", barcodes, GENES, counts, names=NAMES)
    return zpath, st, wl, len(picks)


for n in (96, 384):
    zpath, st, wl, n_cells = rhapsody_case(n)
    workdir = os.path.join(WORKDIR, f"run_bd{n}")
    os.makedirs(workdir, exist_ok=True)
    proc = run("--pipeline", "rhapsody", "--vendor", zpath, "--starsolo", st, "--sample_id", f"BD{n}",
               "--whitelist", *wl, cwd=workdir)
    try:
        with open(os.path.join(workdir, f"BD{n}_rhapsody_vs_starsolo.json")) as f:
            res = json.load(f)
    except (OSError, ValueError):
        res = {}
    cells = res.get("cells", {})
    pg = res.get("umis_per_gene", {})
    report(f"rhapsody_index_{n}", proc.returncode == 0 and cells.get("both") == n_cells
           and cells.get("vendor_only") == 1 and cells.get("starsolo_only") == 0
           and pg.get("gene_key") == "gene_name" and pg.get("genes_in_both", 0) > 0 and pg.get("spearman") == 1.0,
           f"{cells} {pg} {proc.stderr.strip()[-300:]}")
    if n == 96:
        # The lists in the wrong order: few cells match, and the JSON and the log say so
        proc = run("--pipeline", "rhapsody", "--vendor", zpath, "--starsolo", st, "--sample_id", "BDwrong",
                   "--whitelist", wl[2], wl[1], wl[0], cwd=workdir)
        try:
            with open(os.path.join(workdir, "BDwrong_rhapsody_vs_starsolo.json")) as f:
                res = json.load(f)
        except (OSError, ValueError):
            res = {}
        bm = res.get("barcode_match", {})
        report("poor_match_diagnosed", proc.returncode == 0 and bm.get("fraction_smaller_set_found", 1) < 0.5
               and bm.get("diagnosis") and "WARNING\t" in proc.stdout, f"{bm} {proc.stdout[-200:]}")

# ---------------------------------------------------------------------------
# Two STARsolo runs of one sample (e.g. GeneExt with geneext_downstream = "both")
# ---------------------------------------------------------------------------
for run_id in ("CR1_starsolo", "CR1_geneext_starsolo"):
    run("--pipeline", "cellranger", "--vendor", cr_dir, "--starsolo", st_cr, "--sample_id", "CR1", "--run_id", run_id)
a, b = load("CR1_starsolo_cellranger"), load("CR1_geneext_starsolo_cellranger")
report("named_by_run", a.get("starsolo_run") == "CR1_starsolo" and b.get("starsolo_run") == "CR1_geneext_starsolo"
       and a.get("sample_id") == b.get("sample_id") == "CR1", f"{a.get('starsolo_run')} {b.get('starsolo_run')}")

# The dashboard lists each STARsolo run with the vendor pipelines it was compared with
sys.path.insert(0, BIN)
try:
    import generate_dashboard as gd
    payload = gd.parse_vendor_compare([os.path.join(WORKDIR, f) for f in
                                       ("CR1_starsolo_cellranger_vs_starsolo.json",
                                        "CR1_geneext_starsolo_cellranger_vs_starsolo.json",
                                        "SP1_starsolo_splitpipe_vs_starsolo.json", "missing.json")])
    report("dashboard_payload", sorted(payload) == ["CR1_geneext_starsolo", "CR1_starsolo", "SP1_starsolo"]
           and payload["CR1_starsolo"][0]["pipeline"] == "Cell Ranger"
           and payload["SP1_starsolo"][0]["cells"].get("both") == 7, f"{ {k: len(v) for k, v in payload.items()} }")
except ImportError as e:
    results.append(f"SKIP\tdashboard_payload\tgenerate_dashboard.py does not import: {e}")

# ---------------------------------------------------------------------------
# Mapping statistics: bin/dashboard_mappingstats.py reads BDrhapsody_pipeline/<sample>/
# ---------------------------------------------------------------------------
try:
    import pandas  # noqa: F401
    have_pandas = True
except ImportError:
    have_pandas = False
if not have_pandas:
    results.append("SKIP\tmappingstats_rhapsody\tdashboard_mappingstats.py needs pandas")
else:
    sample = os.path.join(WORKDIR, "stats", "BDrhapsody_pipeline", "BD1")
    write(os.path.join(sample, "sample_Metrics_Summary.csv"), "\n".join([
        "####################",
        "## BD Rhapsody Sequence Analysis Pipeline Version 2.2.1",
        "####################",
        "## Sequencing Quality ##",
        "Library,Total_Reads_in_FASTQ,Pass_Filter_Reads,Pct_Q30_Bases_in_Cell_Label_UMI",
        "L1_R1.fastq.gz,1200000,1150000,93.1",
        "Combined_stats,2400000,2300000,93.0",
        "",
        "## Library Quality ##",
        "Bioproduct_Type,Pct_Reads_Aligned_Uniquely,Sequencing_Saturation",
        "mRNA,81.25,62.5",
        "",
        "## Cells RSEC ##",
        "Bioproduct_Type,Total_Cells,Mean_Reads_per_Cell,Median_Molecules_per_Cell,Median_Bioproducts_per_Cell,Total_Bioproducts_Detected",
        "mRNA,3000,800,1500,900,18000",
        "",
        "## Cells DBEC ##",
        "Bioproduct_Type,Total_Cells,Median_Molecules_per_Cell",
        "mRNA,2900,1400",
    ]) + "\n")
    out = os.path.join(WORKDIR, "mapping_stats.tsv")
    proc = subprocess.run([sys.executable, os.path.join(BIN, "dashboard_mappingstats.py"),
                           os.path.join(WORKDIR, "stats"), "-o", out], cwd=WORKDIR, capture_output=True, text=True)
    row = {}
    if proc.returncode == 0 and os.path.exists(out):
        with open(out) as f:
            header = next(f).rstrip("\n").split("\t")
            rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
        row = next((r for r in rows if r.get("Sample") == "BD1"), {})
    want = {"Software": "BDrhapsody_pipeline", "N reads/sample": "2400000", "N cells": "3000",
            "Mean Reads per Cell": "800", "Median UMI Counts per Cell": "1500", "Median Genes per Cell": "900",
            "Total Genes Detected": "18000"}
    got = {k: row.get(k) for k in list(want) + ["% uniquely mapped reads", "Saturation"]}
    report("mappingstats_rhapsody", all(got[k] == v for k, v in want.items())
           and str(got["% uniquely mapped reads"]).startswith("81.25") and str(got["Saturation"]).startswith("62.5"),
           f"got {got} ({proc.stderr.strip()[-200:]})")

print("\n".join(results))
