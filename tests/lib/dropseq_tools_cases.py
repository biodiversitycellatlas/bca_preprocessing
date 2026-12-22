#!/usr/bin/env python3
"""
Cases for tests/checks/dropseq_tools.sh: the pipeline's own scripts around Drop-seq tools,
run on generated inputs whose answers are known.

  bin/dropseq_tools_knee.py     the number of cells from reads per barcode
  bin/dropseq_tools_gtf.py      a GTF given the names Drop-seq tools needs
  bin/vendor_compare.py         Drop-seq tools' count matrix against STARsolo's

Prints one 'OK|BAD <tab> case <tab> detail' line per case.

usage: dropseq_tools_cases.py BIN_DIR WORKDIR
"""
import gzip
import json
import os
import random
import subprocess
import sys

BIN, WORKDIR = sys.argv[1], sys.argv[2]
sys.path.insert(0, BIN)
rng = random.Random(7)
results = []


def report(name, ok, detail=""):
    detail = " | ".join(str(detail).replace("\t", " ").splitlines())
    results.append(f"{'OK' if ok else 'BAD'}\t{name}\t{detail}")


def run(script, *args, cwd=WORKDIR):
    return subprocess.run([sys.executable, os.path.join(BIN, script), *args], cwd=cwd,
                          capture_output=True, text=True)


def write(path, text, gz=False):
    with (gzip.open(path, "wt") if gz else open(path, "w")) as f:
        f.write(text)


# ---------------------------------------------------------------------------
# Knee
# ---------------------------------------------------------------------------
# 1,000 cells of about 2,000 reads (log-normal), then 60,000 empty beads whose reads fall
# from 60 to 1 along the rank, as ambient RNA does
CELLS = 1000


def histogram(n_cells=CELLS, n_empty=60000, extra_singletons=0):
    counts = [max(150, int(rng.lognormvariate(7.6, 0.45))) for _ in range(n_cells)]
    counts += [max(1, int(60 * (1 - i / n_empty) ** 3)) for i in range(n_empty)]
    counts += [1] * extra_singletons
    counts.sort(reverse=True)
    return counts


def write_histogram(name, counts, header=True):
    path = os.path.join(WORKDIR, f"{name}.txt.gz")
    lines = ["## BamTagHistogram INPUT=final.bam TAG=XC", "#reads\tbarcode"] if header else []
    lines += [f"{c}\tBC{i:08d}" for i, c in enumerate(counts)]
    write(path, "\n".join(lines) + "\n", gz=True)
    return path


def knee_run(name, counts, *args):
    path = write_histogram(name, counts)
    proc = run("dropseq_tools_knee.py", "--histogram", path, "--sample_id", name, *args)
    result = None
    if proc.returncode == 0:
        with open(os.path.join(WORKDIR, f"{name}_knee.json")) as f:
            result = json.load(f)
        with open(os.path.join(WORKDIR, f"{name}_num_cells.txt")) as f:
            result["_file"] = int(f.read().strip())
    return proc, result


proc, k = knee_run("knee", histogram(), "--expected_cells", str(CELLS))
ok = k is not None and abs(k["num_cells"] - CELLS) <= 0.15 * CELLS
report("knee_known", ok, f"{k and k['num_cells']} cells for {CELLS} ({proc.stderr.strip()[-200:]})")
report("knee_outputs", k is not None and k["_file"] == k["num_cells"] and k["method"] == "knee"
       and k["barcodes"] == CELLS + 60000 and k["curve"] and not k["warnings"] and "WARNING" not in proc.stdout,
       f"{k and {key: k[key] for key in ('method', 'barcodes', 'warnings')}}")

# Ten times more one-read barcodes: a chord across the curve would move, this knee does not
_, k_tail = knee_run("knee_tail", histogram(extra_singletons=500000), "--expected_cells", str(CELLS))
report("knee_tail_free", k is not None and k_tail is not None and abs(k_tail["num_cells"] - k["num_cells"]) <= 0.05 * CELLS,
       f"{k and k['num_cells']} vs {k_tail and k_tail['num_cells']} with 500,000 more one-read barcodes")

proc, k_fixed = knee_run("knee_fixed", histogram(), "--expected_cells", str(CELLS), "--num-cells", "750")
report("knee_fixed", k_fixed is not None and k_fixed["num_cells"] == 750 and k_fixed["_file"] == 750
       and k_fixed["method"] == "fixed", f"{k_fixed and k_fixed['num_cells']}")

proc, k_far = knee_run("knee_far", histogram(), "--expected_cells", "5000")
report("knee_far_warning", k_far is not None and k_far["warnings"] and "WARNING\t" in proc.stdout
       and "far from the 5000 expected" in proc.stdout, proc.stdout.strip()[-200:])

proc, k_few = knee_run("knee_few", [5] * 2000, "--expected_cells", "300")
report("knee_too_few", k_few is not None and k_few["num_cells"] == 300 and "too few barcodes" in proc.stdout,
       f"{k_few and k_few['num_cells']}: {proc.stdout.strip()[-200:]}")

proc = run("dropseq_tools_knee.py", "--histogram", write_histogram("knee_empty", [], header=True), "--sample_id", "knee_empty")
report("knee_empty_fails", proc.returncode != 0, f"exit {proc.returncode}")

# ---------------------------------------------------------------------------
# GTF
# ---------------------------------------------------------------------------
from dropseq_tools_gtf import gene_names, parse_attributes  # noqa: E402

GTF = "\n".join([
    "#!genome-build test",
    # exon-only transcriptome-style records with IDs only
    'c1\tsrc\texon\t1\t500\t.\t+\t.\tgene_id "g1"; transcript_id "t1";',
    'c2\tsrc\texon\t1\t400\t.\t+\t.\tgene_id "g2"; transcript_id "t2";',
    # a gene record and a transcript with names given
    'c3\tsrc\tgene\t1\t900\t.\t-\t.\tgene_id "g3"; gene_name "Actb";',
    'c3\tsrc\ttranscript\t1\t900\t.\t-\t.\tgene_id "g3"; gene_name "Actb"; transcript_id "t3"; transcript_name "Actb-201";',
    'c3\tsrc\texon\t1\t900\t.\t-\t.\tgene_id "g3"; gene_name "Actb"; transcript_id "t3"; transcript_name "Actb-201";',
    # one name for two genes on different contigs, and a comma in a name
    'c4\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "g4"; gene_name "Dup"; transcript_id "t4";',
    'c5\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "g5"; gene_name "Dup"; transcript_id "t5";',
    'c6\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "g6"; gene_name "A,B"; transcript_id "t6";',
    # one gene whose isoforms are contigs of their own, as in a transcriptome used as a genome
    'c7\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "g7"; transcript_id "t7a";',
    'c8\tsrc\texon\t1\t280\t.\t+\t.\tgene_id "g7"; transcript_id "t7b";',
]) + "\n"
gtf_in = os.path.join(WORKDIR, "in.gtf.gz")
write(gtf_in, GTF, gz=True)
proc = run("dropseq_tools_gtf.py", "--gtf", gtf_in, "--out", "out.gtf", "--names", "names.tsv", "--log", "gtf.log")
report("gtf_runs", proc.returncode == 0, proc.stderr.strip()[-200:])
records = []
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "out.gtf")) as f:
        lines = f.read().splitlines()
    records = [(line.split("\t")[2], parse_attributes(line.split("\t")[8])) for line in lines if not line.startswith("#")]
    report("gtf_unchanged_rest", len(lines) == len(GTF.splitlines()) and lines[0] == "#!genome-build test"
           and [line.split("\t")[:8] for line in lines[1:]] == [line.split("\t")[:8] for line in GTF.splitlines()[1:]],
           "header, line count and the first 8 columns kept")
by_gene = {}
for feature, attrs in records:
    by_gene.setdefault(attrs["gene_id"], []).append((feature, attrs))
report("gtf_names_filled", records != [] and all(
    a.get("gene_name") == gid and a.get("transcript_name") == a["transcript_id"]
    for gid in ("g1", "g2") for _, a in by_gene.get(gid, [])), f"{by_gene.get('g1')}")
report("gtf_names_kept", records != [] and all(
    a.get("gene_name") == "Actb" and (f == "gene" or a.get("transcript_name") == "Actb-201") and (f != "gene" or "transcript_name" not in a)
    for f, a in by_gene.get("g3", [])), f"{by_gene.get('g3')}")
report("gtf_shared_name", records != [] and by_gene["g4"][0][1]["gene_name"] == "Dup__g4"
       and by_gene["g5"][0][1]["gene_name"] == "Dup__g5", f"{by_gene.get('g4')} {by_gene.get('g5')}")
report("gtf_comma", records != [] and by_gene["g6"][0][1]["gene_name"] == "A_B", f"{by_gene.get('g6')}")
names = {}
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "names.tsv")) as f:
        next(f)
        names = {r[0]: r[1] for r in (line.rstrip("\n").split("\t") for line in f)}
expected_names = {"g1": "g1", "g2": "g2", "g3": "Actb", "g4": "Dup__g4", "g5": "Dup__g5", "g6": "A_B", "g7": "g7"}
report("gtf_names_table", names == expected_names, f"{names}")
report("gtf_rule_shared", gene_names([("g1", None), ("g3", "Actb"), ("g4", "Dup"), ("g5", "Dup"), ("g6", "A,B"), ("g2", ""), ("g7", None)])
       == expected_names, "gene_names() gives the GTF's names")
log, log_warnings = {}, []
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "gtf.log")) as f:
        for line in f:
            if line.startswith("WARNING"):
                log_warnings.append(line.strip())
            else:
                key, value = line.rstrip("\n").split("\t", 1)
                log[key] = value
report("gtf_log", log.get("records") == "10" and log.get("genes") == "7" and log.get("gene_name_missing") == "4"
       and log.get("gene_name_changed") == "3" and log.get("transcript_name_missing") == "7"
       and log.get("genes_renamed_shared_name") == "2", f"{log}")
report("gtf_several_contigs", log.get("genes_on_several_contigs") == "1" and len(log_warnings) == 1
       and "1 of 7 genes" in log_warnings[0] and "g7" in log_warnings[0], f"{log.get('genes_on_several_contigs')} {log_warnings}")

# ---------------------------------------------------------------------------
# Compare
# ---------------------------------------------------------------------------
PREFIX = "ACGTACGTACG"
# Drop-seq tools: two cells in both, one repaired (11 bases + N), one only its own
ds_cells = ["AAAAAAAAAAAA", "CCCCCCCCCCCC", PREFIX + "N", "GGGGGGGGGGGG"]
# STARsolo: the same cells, the repaired one with a stand-in base, and one only its own
st_cells = ["AAAAAAAAAAAA", "CCCCCCCCCCCC", PREFIX + "T", "TTTTTTTTTTTT"]
# Genes: STARsolo's features (gene_id, gene_name; a missing name written as the ID)
features = [("g1", "g1"), ("g3", "Actb"), ("g4", "Dup"), ("g5", "Dup"), ("g7", "Zero")]
ds_names = ["g1", "Actb", "Dup__g4", "Dup__g5"]
# UMIs[gene][cell]; STARsolo counts twice as many for every cell in both. The cells only one
# called have counts that would reorder the genes if they were summed in, and Zero has none
ds_counts = [[5, 1, 8, 2], [40, 3, 20, 1], [0, 2, 9, 0], [1, 1, 3, 100]]
st_counts = [[10, 2, 16, 500], [80, 6, 40, 0], [0, 4, 18, 1], [2, 2, 6, 0], [0, 0, 0, 0]]


def write_inputs(gz):
    suffix = ".gz" if gz else ""
    dge = os.path.join(WORKDIR, f"cmp{'_gz' if gz else ''}.dge.txt{suffix}")
    write(dge, "GENE\t" + "\t".join(ds_cells) + "\n" + "".join(
        f"{n}\t" + "\t".join(str(x) for x in row) + "\n" for n, row in zip(ds_names, ds_counts)), gz=gz)
    st = os.path.join(WORKDIR, f"starsolo{'_gz' if gz else ''}")
    os.makedirs(st, exist_ok=True)
    write(os.path.join(st, f"barcodes.tsv{suffix}"), "\n".join(st_cells) + "\n", gz=gz)
    write(os.path.join(st, f"features.tsv{suffix}"), "".join(f"{g}\t{n}\tGene Expression\n" for g, n in features), gz=gz)
    entries = [(gi + 1, ci + 1, x) for gi, row in enumerate(st_counts) for ci, x in enumerate(row) if x]
    write(os.path.join(st, f"matrix.mtx{suffix}"), "%%MatrixMarket matrix coordinate real general\n%\n"
          f"{len(features)} {len(st_cells)} {len(entries)}\n" + "".join(f"{g} {c} {x}\n" for g, c, x in entries), gz=gz)
    return dge, st


dge, st = write_inputs(gz=False)
proc = run("vendor_compare.py", "--pipeline", "dropseqtools", "--vendor", dge, "--starsolo", st, "--sample_id", "cmp")
report("compare_runs", proc.returncode == 0, proc.stderr.strip()[-200:])
res = {}
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "cmp_dropseqtools_vs_starsolo.json")) as f:
        res = json.load(f)
cells = res.get("cells", {})
report("compare_cells", cells == {"vendor": 4, "starsolo": 4, "both": 3, "both_not_exact": 1,
                                  "vendor_only": 1, "starsolo_only": 1}
       and res.get("barcode_match", {}).get("matched_on") == "exact+N-prefix", f"{cells} {res.get('barcode_match')}")
per_cell = res.get("umis_per_cell", {})
report("compare_per_cell", per_cell.get("cells_compared") == 3 and per_cell.get("pearson_log10") == 1.0
       and per_cell.get("spearman") == 1.0 and per_cell.get("median_ratio_vendor_to_starsolo") == 0.5, f"{per_cell}")
per_gene = res.get("umis_per_gene", {})
report("compare_genes", per_gene.get("cells_summed") == 3 and per_gene.get("genes_in_both") == 4
       and per_gene.get("genes_vendor") == 4 and per_gene.get("genes_starsolo") == 4
       and per_gene.get("spearman") == 1.0 and per_gene.get("pearson_log10p1", 0) > 0.99, f"{per_gene}")
rows = []
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "cmp_dropseqtools_vs_starsolo.tsv")) as f:
        header = next(f).rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
repaired = [r for r in rows if r["cell_vendor"] == PREFIX + "N"]
report("compare_tsv", len(rows) == 5 and sorted(r["called_by"] for r in rows) == ["both", "both", "both", "starsolo", "vendor"]
       and repaired and repaired[0]["barcode_starsolo"] == PREFIX + "T" and repaired[0]["umis_vendor"] == "40"
       and repaired[0]["umis_starsolo"] == "80", f"{rows}")

dge_gz, st_gz = write_inputs(gz=True)
proc = run("vendor_compare.py", "--pipeline", "dropseqtools", "--vendor", dge_gz, "--starsolo", st_gz, "--sample_id", "cmp_gz")
res_gz = {}
if proc.returncode == 0:
    with open(os.path.join(WORKDIR, "cmp_gz_dropseqtools_vs_starsolo.json")) as f:
        res_gz = json.load(f)
report("compare_gz", proc.returncode == 0 and res_gz.get("cells") == res.get("cells")
       and res_gz.get("umis_per_gene") == res.get("umis_per_gene"), proc.stderr.strip()[-200:])

# ---------------------------------------------------------------------------
# Mapping statistics: bin/dashboard_mappingstats.py reads DropSeqTools_pipeline/<sample>/
# ---------------------------------------------------------------------------
try:
    import pandas  # noqa: F401
    have_pandas = True
except ImportError:
    have_pandas = False
if not have_pandas:
    results.append("SKIP\tmappingstats\tdashboard_mappingstats.py needs pandas")
else:
    sample = os.path.join(WORKDIR, "stats", "DropSeqTools_pipeline", "S1")
    os.makedirs(sample, exist_ok=True)
    write(os.path.join(sample, "star.Log.final.out"), "\n".join([
        "                          Number of input reads |\t9000",
        "                      Average input read length |\t60",
        "                                    UNIQUE READS:",
        "                   Uniquely mapped reads number |\t6300",
        "                        Uniquely mapped reads % |\t70.00%",
        "                                 MULTI-MAPPING READS:",
        "             % of reads mapped to multiple loci |\t12.50%",
    ]) + "\n")
    # DigitalExpression's summary: a Picard metrics file
    write(os.path.join(sample, "S1.dge.summary.txt"),
          "## htsjdk.samtools.metrics.StringHeader\n# DigitalExpression INPUT=final.bam\n\n## METRICS CLASS\torg.broadinstitute.dropseqrna.barnyard.DigitalExpression$DESummary\n"
          "CELL_BARCODE\tNUM_GENIC_READS\tNUM_TRANSCRIPTS\tNUM_GENES\n"
          "AAAAAAAAAAAA\t900\t300\t200\nCCCCCCCCCCCC\t600\t100\t80\nGGGGGGGGGGGG\t300\t50\t40\n\n")
    out = os.path.join(WORKDIR, "mapping_stats.tsv")
    proc = run("dashboard_mappingstats.py", os.path.join(WORKDIR, "stats"), "-o", out)
    row = {}
    if proc.returncode == 0 and os.path.exists(out):
        with open(out) as f:
            header = next(f).rstrip("\n").split("\t")
            rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
        row = next((r for r in rows if r.get("Sample") == "S1"), {})
    want = {"Software": "DropSeqTools_pipeline", "N reads/sample": "9000", "N cells": "3",
            "Median UMI Counts per Cell": "100", "Median Genes per Cell": "80", "Mean Reads per Cell": "3000"}
    got = {k: row.get(k) for k in list(want) + ["% uniquely mapped reads", "% multi-mapped reads"]}
    report("mappingstats", all(got[k] == v for k, v in want.items())
           and str(got["% uniquely mapped reads"]).startswith("70") and str(got["% multi-mapped reads"]).startswith("12.5"),
           f"got {got} ({proc.stderr.strip()[-200:]})")

print("\n".join(results))
