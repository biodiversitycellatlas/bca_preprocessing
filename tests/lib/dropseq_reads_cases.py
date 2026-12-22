#!/usr/bin/env python3
"""
Cases for tests/checks/dropseq_barcodes.sh: run bin/dropseq_barcodes.py on generated Drop-seq
reads 1 whose beads are known (normal beads, a bead that missed its last synthesis cycle, a
bead with a fixed UMI base elsewhere, background barcodes) and assert on the rewritten read 1,
the barcode list, the synthesis table and the log. Prints one 'OK|BAD <tab> case <tab> detail'
line per case.

usage: dropseq_reads_cases.py SCRIPT WORKDIR
"""
import gzip
import os
import random
import subprocess
import sys

SCRIPT, WORKDIR = sys.argv[1], sys.argv[2]
rng = random.Random(11)
BASES = "ACGT"
results = []


def rand_seq(n):
    return "".join(rng.choice(BASES) for _ in range(n))


def report(name, ok, detail=""):
    results.append(f"{'OK' if ok else 'BAD'}\t{name}\t{detail}")


# The beads: 30 normal cells, one bead without its 12th barcode base (its reads carry the first
# UMI base at position 12 and a poly-T base at position 20), one bead whose UMIs have a fixed G
# at position 4, and background barcodes of a few reads each
NORMAL = [rand_seq(12) for _ in range(30)]
PREFIX = rand_seq(11)
OTHER = rand_seq(12)


def make_reads(name, length=20, tail="N", extra=None):
    """Write <name>_R1.fastq.gz; return [(read name, kind, sequence, quality, true UMI)]."""
    records = []

    def add(kind, seq, qual=None, true_umi=None):
        seq = (seq + tail * length)[:length] if len(seq) < length else seq[:length]
        qual = qual if qual is not None else "E" * len(seq)
        records.append((kind, seq, qual[:len(seq)], true_umi))

    for barcode in NORMAL:
        for _ in range(150):
            umi = rand_seq(8)
            add("normal", barcode + umi, true_umi=umi)
    for _ in range(600):
        umi = rand_seq(8)
        # the bead's 11 nt barcode, then the UMI, then the poly-T
        add("missing", PREFIX + umi + "T", true_umi=umi)
    for _ in range(200):
        umi = rand_seq(3) + "G" + rand_seq(4)
        add("other", OTHER + umi, true_umi=umi)
    for _ in range(2000):
        add("background", rand_seq(20))
    for _ in range(50):
        umi = rand_seq(8)
        add("low_quality", rng.choice(NORMAL) + umi, qual="E" * 5 + "#" + "E" * 26)
    for _ in range(50):
        add("n_in_umi", rng.choice(NORMAL) + rand_seq(4) + "N" + rand_seq(3))
    for _ in range(20):
        add("short", rand_seq(15)[:15], qual="E" * 15)
    for item in extra or []:
        add(*item)
    # the short reads must stay short: rewrite them without the tail
    records = [(k, s[:15], q[:15], u) if k == "short" else (k, s, q, u) for k, s, q, u in records]
    rng.shuffle(records)
    path = os.path.join(WORKDIR, f"{name}_R1.fastq.gz")
    out = []
    with gzip.open(path, "wt") as fh:
        for i, (kind, seq, qual, true_umi) in enumerate(records):
            fh.write(f"@r{i} 1:N:0\n{seq}\n+\n{qual}\n")
            out.append((f"@r{i} 1:N:0", kind, seq, qual, true_umi))
    return path, out


def run(name, fastq, *extra):
    out = os.path.join(WORKDIR, name)
    proc = subprocess.run([sys.executable, SCRIPT, "--sample_id", name, "--fq_bc", fastq,
                           "--output", out, *extra], capture_output=True, text=True)
    result = {"proc": proc, "log": {}, "warnings": [], "reads": [], "list": [], "table": {}}
    log_path = os.path.join(out, f"{name}_dropseq_barcodes.log")
    if os.path.exists(log_path):
        lines = open(log_path).read().splitlines()
        result["log"] = {line.split("\t")[0]: line.split("\t")[1] for line in lines if "\t" in line}
        result["warnings"] = [line for line in lines if line.startswith("WARNING\t")]
    fq = os.path.join(out, f"{name}_dropseq_BC_UMI.fastq.gz")
    if os.path.exists(fq):
        lines = gzip.open(fq, "rt").read().splitlines()
        result["reads"] = [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]
    wl = os.path.join(out, f"{name}_dropseq_barcodes.txt")
    if os.path.exists(wl):
        result["list"] = open(wl).read().split()
    table = os.path.join(out, f"{name}_dropseq_synthesis.tsv")
    if os.path.exists(table):
        rows = [line.split("\t") for line in open(table).read().splitlines()]
        result["table"] = {row[0]: dict(zip(rows[0], row)) for row in rows[1:]}
    return result


# ---- 32 nt reads 1 with an N tail, as Fincher et al. 2018 uploaded them ----
fq32, truth32 = make_reads("long", length=32, tail="N")
res = run("long", fq32, "--num-barcodes", "100")
reads = res["reads"]
kinds = {header: (kind, seq, true_umi) for header, kind, seq, _, true_umi in truth32}

report("runs", res["proc"].returncode == 0, res["proc"].stderr[-300:])
report("same_records",
       [r[0] for r in reads] == [t[0] for t in truth32],
       f"{len(reads)} records written for {len(truth32)} read")
report("trimmed_20", all(len(s) == 20 and len(q) == 20 for _, s, q in reads),
       f"lengths {sorted({len(s) for _, s, _ in reads})}")

normal_ok = all(seq == kinds[h][1][:20] for h, seq, _ in reads if kinds[h][0] == "normal")
report("normal_unchanged", normal_ok, "a normal bead's read 1 was changed")

# The bead without its 12th base: its four barcodes become one, and the UMI is the bead's own again
missing_reads = [(seq, kinds[h][2]) for h, seq, _ in reads if kinds[h][0] == "missing"]
written = {seq[:12] for seq, _ in missing_reads}
umis_ok = all(seq[12:] == true_umi for seq, true_umi in missing_reads)
stand_in_ok = len(written) == 1 and next(iter(written))[:11] == PREFIX
report("repair_merges", stand_in_ok, f"the bead's reads were written as {sorted(written)[:5]}")
report("repair_umi", umis_ok, "a repaired read's UMI is not the bead's UMI")
flagged = {b: row for b, row in res["table"].items() if b[:11] == PREFIX}
report("table_missing_base",
       len(flagged) == 4 and all(r["class"] == "missing_base" and r["dropseq_name"] == PREFIX + "N"
                                 and r["fixed_positions"] == "8T" and r["written_as"] in written
                                 for r in flagged.values()),
       f"rows for the bead: {[(b, r['class'], r['dropseq_name']) for b, r in flagged.items()]}")

# The bead with a fixed G at UMI position 4: masked
other_reads = [seq for h, seq, _ in reads if kinds[h][0] == "other"]
report("other_fixed_masked", other_reads and all(seq[11] == "N" for seq in other_reads)
       and res["table"].get(OTHER, {}).get("class") == "other_fixed"
       and res["table"][OTHER]["fixed_positions"] == "4G",
       f"class {res['table'].get(OTHER, {}).get('class')}, first read {other_reads[:1]}")

# Quality and N masking, short reads
lowq = [seq for h, seq, _ in reads if kinds[h][0] in ("low_quality", "n_in_umi")]
report("quality_masked", lowq and all("N" in seq[:12] for seq in lowq), f"{lowq[:2]}")
short = [seq for h, seq, _ in reads if kinds[h][0] == "short"]
report("short_masked", short and all(seq == "N" * 20 for seq in short), f"{short[:2]}")

# The list: every barcode written, sorted, once, none with an N
listed = res["list"]
expected = sorted({seq[:12] for _, seq, _ in reads if "N" not in seq[:12]})
report("barcode_list", listed == expected and all("N" not in b for b in listed)
       and next(iter(written)) in listed and not any(b in listed for b in flagged if b not in written),
       f"{len(listed)} listed, {len(expected)} expected")
report("log_counts", res["log"].get("barcodes_missing_base") == "4" and res["log"].get("repaired_prefixes") == "1"
       and res["log"].get("reads_masked_short") == "20",
       f"{ {k: res['log'].get(k) for k in ('barcodes_missing_base', 'repaired_prefixes', 'reads_masked_short')} }")
report("no_warning", not res["warnings"], f"{res['warnings']}")

# ---- 20 nt reads 1, repair off ----
fq20, truth20 = make_reads("plain", length=20)
res = run("plain", fq20, "--num-barcodes", "100", "--no-repair")
kinds = {header: (kind, seq) for header, kind, seq, _, _ in truth20}
reads = res["reads"]
unchanged = all(seq == kinds[h][1] for h, seq, _ in reads if kinds[h][0] in ("normal", "missing", "other", "background"))
report("no_repair_unchanged", res["proc"].returncode == 0 and unchanged, res["proc"].stderr[-300:])
report("no_repair_reports", sum(r["class"] == "missing_base" for r in res["table"].values()) == 4
       and res["log"].get("repair") == "off" and res["log"].get("reads_repaired") == "0",
       f"{res['log'].get('repair')}, {res['log'].get('reads_repaired')}")
lowq = [seq for h, seq, _ in reads if kinds[h][0] in ("low_quality", "n_in_umi")]
report("no_repair_still_masks", lowq and all("N" in seq[:12] for seq in lowq), f"{lowq[:2]}")

# ---- expected cells: --num-barcodes defaults to twice it ----
res = run("expected", fq20, "--expected_cells", "20")
report("num_from_expected", res["log"].get("barcodes_candidates") == "40", f"{res['log'].get('barcodes_candidates')}")
res = run("nothing", fq20)
report("needs_a_number", res["proc"].returncode != 0, "ran without --num-barcodes or --expected_cells")

# ---- warnings: the cDNA read given as read 1, and random barcodes ----
path = os.path.join(WORKDIR, "swapped_R1.fastq.gz")
with gzip.open(path, "wt") as fh:
    for i in range(12000):
        seq = rand_seq(63)
        fh.write(f"@s{i}\n{seq}\n+\n{'E' * 63}\n")
res = run("swapped", path, "--num-barcodes", "100")
report("warn_long_read1", any("as a cDNA read is" in w for w in res["warnings"]), f"{res['warnings']}")
report("warn_random", any("look random" in w for w in res["warnings"]), f"{res['warnings']}")

print("\n".join(results))
