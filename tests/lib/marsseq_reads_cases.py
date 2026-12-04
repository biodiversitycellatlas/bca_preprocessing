#!/usr/bin/env python3
"""
Cases for tests/checks/marsseq_reads.sh: run bin/marsseq_build_reads.py on generated
MARS-seq read pairs whose pool barcode, well barcode, UMI and cDNA are known, and assert on
the rebuilt reads and the log. Prints one 'OK|BAD <tab> case <tab> detail' line per case.

usage: marsseq_reads_cases.py SCRIPT WORKDIR
"""
import gzip
import os
import random
import subprocess
import sys

SCRIPT, WORKDIR = sys.argv[1], sys.argv[2]
rng = random.Random(7)
BASES = "ACGT"


def rand_seq(n):
    return "".join(rng.choice(BASES) for _ in range(n))


POOLS = [rand_seq(4) for _ in range(16)]
WELLS = [rand_seq(7) for _ in range(96)]


def make_pairs(name, n, r1_lengths, r2_lengths, pool_at=5, random_pool=False, random_well=False):
    """Write <name>_R1/_R2.fastq.gz: read 1 = 5 nt + pool (4) + cDNA, read 2 = well (7) + UMI (8) + poly-T."""
    truth = []
    p1, p2 = (os.path.join(WORKDIR, f"{name}_R{i}.fastq.gz") for i in (1, 2))
    with gzip.open(p1, "wt") as f1, gzip.open(p2, "wt") as f2:
        for i in range(n):
            l1, l2 = rng.choice(r1_lengths), rng.choice(r2_lengths)
            pool = rand_seq(4) if random_pool else rng.choice(POOLS)
            well = rand_seq(7) if random_well else rng.choice(WELLS)
            umi = rand_seq(8)
            head = rand_seq(pool_at)
            body = rand_seq(max(0, l1 - pool_at - 4))
            s1 = (head + pool + body)[:l1]
            s2 = (well + umi + "T" * 20)[:l2]
            f1.write(f"@r{i} 1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@r{i} 2\n{s2}\n+\n{'F' * len(s2)}\n")
            truth.append((s1, s2))
    return p1, p2, truth


def run(name, p1, p2, d1, d2, *extra):
    out = os.path.join(WORKDIR, name)
    proc = subprocess.run([sys.executable, SCRIPT, "--sample_id", name, "--fq1", p1, "--fq2", p2,
                           "--read1-design", d1, "--read2-design", d2, "--output", out, *extra],
                          capture_output=True, text=True)
    log_path = os.path.join(out, f"{name}_marsseq_reformat.log")
    log = dict(line.split("\t", 1) for line in open(log_path).read().splitlines() if "\t" in line) if os.path.exists(log_path) else {}
    warnings = [line for line in open(log_path).read().splitlines() if line.startswith("WARNING\t")] if os.path.exists(log_path) else []

    def reads(kind):
        path = os.path.join(out, f"{name}_marsseq_{kind}.fastq.gz")
        if not os.path.exists(path):
            return []
        with gzip.open(path, "rt") as f:
            lines = f.read().splitlines()
        return [(lines[i], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]

    return proc, log, warnings, reads("cDNA"), reads("BC_UMI")


def report(case, ok, detail=""):
    print(f"{'OK' if ok else 'BAD'}\t{case}\t{detail}")


# open_ended: reads of mixed lengths, all kept with '5I4BM' / '7W8R'; cDNA = read 1 from base 10, barcode read 19 nt
p1, p2, truth = make_pairs("open", 3000, [50, 56, 59, 60, 77, 80], [15, 17, 20, 32])
proc, log, warnings, cdna, bcumi = run("open", p1, p2, "5I4BM", "7W8R")
ok = (proc.returncode == 0 and len(cdna) == len(truth) == len(bcumi) and not warnings
      and all(c[1] == s1[9:] and len(c[2]) == len(c[1]) for c, (s1, _) in zip(cdna, truth))
      and all(b[1] == s1[5:9] + s2[:15] and len(b[2]) == 19 for b, (s1, s2) in zip(bcumi, truth)))
report("open_ended", ok, f"rc={proc.returncode}, kept {len(cdna)} of {len(truth)}, warnings {warnings}")

# barcode_list: <id>_marsseq_barcodes.txt is every pool + well barcode written, sorted, once each,
# and none with an N (an N in the well or pool part leaves the barcode off the list)
listed = open(os.path.join(WORKDIR, "open", "open_marsseq_barcodes.txt")).read().split()
want = sorted({s1[5:9] + s2[:7] for s1, s2 in truth})
p1n, p2n, _ = make_pairs("withn", 50, [60], [15])
with gzip.open(p2n, "rt") as f:
    lines = f.read().splitlines()
lines[1] = "N" + lines[1][1:]
with gzip.open(p2n, "wt") as f:
    f.write("\n".join(lines) + "\n")
run("withn", p1n, p2n, "5I4BM", "7W8R")
listed_n = open(os.path.join(WORKDIR, "withn", "withn_marsseq_barcodes.txt")).read().split()
ok = listed == want and log.get("cell_barcodes_listed") == str(len(want)) and listed_n and not any("N" in b for b in listed_n)
report("barcode_list", ok, f"{len(listed)} listed, want {len(want)}; with an N: {[b for b in listed_n if 'N' in b]}")

# min_cdna: a 30 nt read 1 leaves 21 nt of cDNA: dropped at the default 25, kept at 20
p1, p2, truth = make_pairs("short", 200, [30], [15])
proc, log, *_ = run("short_default", p1, p2, "5I4BM", "7W8R")
proc2, log2, *_ = run("short_20", p1, p2, "5I4BM", "7W8R", "--min-cdna-length", "20")
ok = proc.returncode == 1 and log.get("read_pairs_written") == "0" and proc2.returncode == 0 and log2.get("read_pairs_written") == "200"
report("min_cdna", ok, f"default rc={proc.returncode} written={log.get('read_pairs_written')}; 20: rc={proc2.returncode} written={log2.get('read_pairs_written')}")

# fixed_design: an old fixed design still needs every base (59 nt), cuts the cDNA to 45 and drops shorter pairs
p1, p2, truth = make_pairs("fixed", 1000, [56, 59, 70], [20])
proc, log, warnings, cdna, bcumi = run("fixed", p1, p2, "5I4B45M5I", "7W8R5I")
long_enough = [t for t in truth if len(t[0]) >= 59]
ok = (proc.returncode == 0 and len(cdna) == len(long_enough)
      and all(c[1] == s1[9:54] for c, (s1, _) in zip(cdna, long_enough))
      and int(log.get("read_pairs_skipped_too_short", -1)) == len(truth) - len(long_enough))
report("fixed_design", ok, f"rc={proc.returncode}, kept {len(cdna)}, want {len(long_enough)}")

# dropped_warning: the drop above is over 5%, so the log says so, naming the read lengths seen
ok = any("too short for the designs" in w and "read 1 is 56-70 nt, its design needs 59" in w for w in warnings)
report("dropped_warning", ok, f"warnings {warnings}")

# barcode_checks: barcodes at the right place give no warning; a random pool position, or random
# well barcodes, do once there are 10,000 pairs
p1, p2, _ = make_pairs("good", 12000, [60], [15])
_, _, w_good, *_ = run("good", p1, p2, "5I4BM", "7W8R")
p1, p2, _ = make_pairs("badpool", 12000, [60], [15], random_pool=True)
_, _, w_pool, *_ = run("badpool", p1, p2, "5I4BM", "7W8R")
p1, p2, _ = make_pairs("badwell", 12000, [60], [15], random_well=True)
_, _, w_well, *_ = run("badwell", p1, p2, "5I4BM", "7W8R")
ok = (not w_good and any("batch barcode" in w for w in w_pool) and not any("cell barcode" in w for w in w_pool)
      and any("cell barcode" in w for w in w_well) and not any("batch barcode" in w for w in w_well))
report("barcode_checks", ok, f"good {w_good}; random pool {w_pool}; random well {w_well}")

# few_pairs: under 10,000 pairs the barcode checks stay quiet (too few to judge)
p1, p2, _ = make_pairs("fewbad", 2000, [60], [15], random_pool=True, random_well=True)
_, _, w_few, *_ = run("fewbad", p1, p2, "5I4BM", "7W8R")
report("few_pairs", not w_few, f"warnings {w_few}")

# bad_designs: only the last segment may be open-ended, and only an M or I one
p1, p2, _ = make_pairs("designs", 10, [60], [15])
bad = []
for d1, d2 in (("5I4B45M", "7W8"), ("5I4BM", "7WR"), ("5IB45M", "7W8R"), ("5I4B", "7W8R")):
    proc, *_ = run("designs", p1, p2, d1, d2)
    if proc.returncode == 0:
        bad.append(f"{d1}/{d2}")
report("bad_designs", not bad, f"accepted: {bad}" if bad else "")

# out_of_sync: read names that differ stop the run
p1, p2, _ = make_pairs("sync", 10, [60], [15])
with gzip.open(p2, "rt") as f:
    lines = f.read().splitlines()
lines[0] = "@other 2"
with gzip.open(p2, "wt") as f:
    f.write("\n".join(lines) + "\n")
proc, *_ = run("sync", p1, p2, "5I4BM", "7W8R")
report("out_of_sync", proc.returncode != 0 and "out of sync" in proc.stderr, f"rc={proc.returncode}")
