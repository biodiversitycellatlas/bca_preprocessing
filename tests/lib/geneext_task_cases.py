#!/usr/bin/env python3
"""
Cases for tests/checks/geneext_task.sh: the steps of the GENE_EXT task around GeneExt.

  bin/geneext_task.py add-transcripts   transcript records for a GTF of exons only
  bin/geneext_task.py outcome           the task's exit status from GeneExt's
  modules/local/tools/geneext/main.nf   the task's script itself, run with a stand-in for
                                        GeneExt that behaves as GeneExt does

Prints one 'OK|BAD <tab> case <tab> detail' line per case.

usage: geneext_task_cases.py PROJECT_ROOT WORKDIR
"""
import gzip
import os
import re
import subprocess
import sys
import textwrap

ROOT, WORKDIR = sys.argv[1], sys.argv[2]
BIN = os.path.join(ROOT, "bin")
TASK = os.path.join(BIN, "geneext_task.py")
MODULE = os.path.join(ROOT, "modules", "local", "tools", "geneext", "main.nf")
results = []

# What GeneExt printed in the S. mediterranea run that stopped (dd_Smed_v6.gtf, exons only),
# as rich wrapped it: a wrapped line keeps its trailing space (written as ' \n' here, so an
# editor that trims trailing whitespace cannot take it away).
SMED_STDOUT = (
    "      Gene model adjustment for improved single-cell RNA-seq data quantification\n"
    "\n"
    "\n"
    "╭──────────────────╮\n"
    "│ Preflight checks │\n"
    "╰──────────────────╯\n"
    'Genome annotation warning: Could not find "transcript" features in \n'
    "ref_input/dd_Smed_v6.gtf! Trying to fix ...\n"
    "Missing 'transcript' or 'mRNA' features in the genome annotation file \n"
    "ref_input/dd_Smed_v6.gtf! Fix genome annotation file (e.g. with gffread)\n"
)
SMED_COMPLAINT = ("Missing 'transcript' or 'mRNA' features in the genome annotation file "
                  "ref_input/dd_Smed_v6.gtf! Fix genome annotation file (e.g. with gffread)")

# A GTF of exons only, as dd_Smed_v6.gtf: tx1 has two exons out of order, tx2 is a second
# isoform of gene g1 on another contig (a transcriptome used as a genome), tx3 is on the
# minus strand, and a comment line and a gene record without transcript_id sit among them.
EXONS_ONLY = (
    "#!genome-build test\n"
    'c1\tsrc\texon\t500\t900\t.\t+\t.\tgene_id "g1"; transcript_id "tx1"; gene_name "G one";\n'
    'c1\tsrc\texon\t100\t300\t.\t+\t.\tgene_id "g1"; transcript_id "tx1"; gene_name "G one";\n'
    'c2\tsrc\texon\t1\t400\t.\t+\t.\tgene_id "g1"; transcript_id "tx2"; gene_name "G one";\n'
    "c3\tother\tgene\t10\t700\t.\t-\t.\tgene_id \"g2\";\n"
    'c3\tother\texon\t10\t200\t.\t-\t.\tgene_id "g2"; transcript_id "tx3"; transcript_name "T3";\n'
    'c3\tother\tCDS\t50\t700\t.\t-\t0\tgene_id "g2"; transcript_id "tx3"; transcript_name "T3";\n'
)


def report(name, ok, detail=""):
    detail = " | ".join(str(detail).replace("\t", " ").splitlines())
    results.append(f"{'OK' if ok else 'BAD'}\t{name}\t{detail}")


def write(path, text, gz=False):
    with (gzip.open(path, "wt") if gz else open(path, "w")) as f:
        f.write(text)


def read(path):
    with open(path) as f:
        return f.read()


def task(*args):
    return subprocess.run([sys.executable, TASK, *args], cwd=WORKDIR, capture_output=True, text=True)


def gtf_records(text):
    return [line.split("\t") for line in text.splitlines() if line and not line.startswith("#")]


def attrs(field):
    return dict(re.findall(r'(\S+) "([^"]*)"', field))


def guard(name, fn):
    try:
        fn()
    except Exception as e:  # a crash in one case must not hide the others
        report(name, False, f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------------------
# add-transcripts
# ---------------------------------------------------------------------------

def add_cases():
    gtf_in, gtf_out = os.path.join(WORKDIR, "exons.gtf"), os.path.join(WORKDIR, "exons.tx.gtf")
    write(gtf_in, EXONS_ONLY)
    r = task("add-transcripts", gtf_in, gtf_out)
    if r.returncode != 0 or not os.path.exists(gtf_out):
        report("add_runs", False, f"exit {r.returncode}: {r.stderr.strip()}")
        return
    report("add_runs", True)
    out = read(gtf_out)
    added = [cols for cols in gtf_records(out) if cols[2] == "transcript"]
    by_key = {(attrs(c[8])["transcript_id"], c[0]): c for c in added}

    # Spans: tx1 from its lowest start to its highest end, in the order given; tx3 over its
    # exon and its CDS; source and strand from the transcript's records
    want = {("tx1", "c1"): ("100", "900", "+", "src"), ("tx2", "c2"): ("1", "400", "+", "src"),
            ("tx3", "c3"): ("10", "700", "-", "other")}
    got = {k: (c[3], c[4], c[6], c[1]) for k, c in by_key.items()}
    report("add_spans", got == want and len(added) == 3, f"got {got}")

    a1, a3 = attrs(by_key[("tx1", "c1")][8]), attrs(by_key[("tx3", "c3")][8])
    report("add_attributes",
           a1 == {"gene_id": "g1", "transcript_id": "tx1", "gene_name": "G one"}
           and a3 == {"gene_id": "g2", "transcript_id": "tx3", "transcript_name": "T3"},
           f"tx1 {a1}, tx3 {a3}")

    # Every input line, unchanged and in order, once the added records are taken out; each
    # added record right before its transcript's first record
    kept = [line for line in out.splitlines(keepends=True)
            if not (line.split("\t")[2:3] == ["transcript"])]
    lines = out.splitlines()
    placed = all(
        i + 1 < len(lines) and lines[i + 1].split("\t")[0] == lines[i].split("\t")[0]
        and f'transcript_id "{attrs(lines[i].split(chr(9))[8])["transcript_id"]}"' in lines[i + 1]
        for i, line in enumerate(lines) if line.split("\t")[2:3] == ["transcript"])
    report("add_unchanged_rest", "".join(kept) == EXONS_ONLY and placed,
           "input lines kept, each transcript before its first record" if placed else out)

    # A transcript_id on two contigs gets a record on each, with a WARNING
    split_in = os.path.join(WORKDIR, "split.gtf")
    write(split_in, EXONS_ONLY.replace('c2\tsrc\texon\t1\t400\t.\t+\t.\tgene_id "g1"; transcript_id "tx2"',
                                       'c2\tsrc\texon\t1\t400\t.\t+\t.\tgene_id "g1"; transcript_id "tx1"'))
    r = task("add-transcripts", split_in, split_in + ".out")
    split = [c for c in gtf_records(read(split_in + ".out")) if c[2] == "transcript"] if r.returncode == 0 else []
    report("add_split",
           r.returncode == 0 and sorted(c[0] for c in split if 'transcript_id "tx1"' in c[8]) == ["c1", "c2"]
           and "WARNING: 1 transcript_ids have records on several contigs" in r.stdout,
           r.stdout.strip() or r.stderr.strip())

    # A gzipped GTF gives the same records
    gz_in = os.path.join(WORKDIR, "exons.gtf.gz")
    write(gz_in, EXONS_ONLY, gz=True)
    r = task("add-transcripts", gz_in, os.path.join(WORKDIR, "gz.tx.gtf"))
    report("add_gz", r.returncode == 0 and read(os.path.join(WORKDIR, "gz.tx.gtf")) == out,
           r.stderr.strip())

    # A GTF with transcript records, or mRNA records (GeneExt renames those itself), is left
    # as it is: nothing is written
    for name, ftype in (("add_kept_transcript", "transcript"), ("add_kept_mrna", "mRNA")):
        has_in = os.path.join(WORKDIR, f"{ftype}.gtf")
        has_out = has_in + ".out"
        write(has_in, EXONS_ONLY + f'c4\tsrc\t{ftype}\t1\t50\t.\t+\t.\tgene_id "g4"; transcript_id "tx4";\n')
        r = task("add-transcripts", has_in, has_out)
        report(name, r.returncode == 0 and not os.path.exists(has_out),
               f"exit {r.returncode}, output {'written' if os.path.exists(has_out) else 'not written'}")

    # No transcript_id anywhere: nothing to build from, a clear stop
    none_in = os.path.join(WORKDIR, "genes_only.gtf")
    none_out = none_in + ".out"
    write(none_in, "c1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id \"g1\";\n"
                   "c1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id \"g1\";\n")
    r = task("add-transcripts", none_in, none_out)
    report("add_unfixable",
           r.returncode == 1 and not os.path.exists(none_out) and "no 'transcript' or 'mRNA' records" in r.stderr
           and "transcript_id" in r.stderr and "perform_geneext = false" in r.stderr,
           f"exit {r.returncode}: {r.stderr.strip()}")


# ---------------------------------------------------------------------------
# outcome
# ---------------------------------------------------------------------------

def outcome(name, rc, stdout="", stderr="", gtf=None):
    d = os.path.join(WORKDIR, "outcome_" + name)
    os.makedirs(d, exist_ok=True)
    write(os.path.join(d, "out"), stdout)
    write(os.path.join(d, "err"), stderr)
    gtf_path = os.path.join(d, "geneext.gtf")
    if gtf is not None:
        write(gtf_path, gtf)
    return task("outcome", "--rc", str(rc), "--stdout", os.path.join(d, "out"),
                "--stderr", os.path.join(d, "err"), "--gtf", gtf_path, "--memory", "6 GB")


def outcome_cases():
    r = outcome("ok", 0, SMED_STDOUT.replace(SMED_COMPLAINT, "Done."), gtf="c1\tsrc\tgene\n")
    report("outcome_ok", r.returncode == 0 and not r.stderr, f"exit {r.returncode}: {r.stderr.strip()}")

    # The bug: GeneExt complains and exits 0 without its output. Its complaint comes back on
    # one line, unwrapped, with the warning before it
    r = outcome("complaint", 0, SMED_STDOUT)
    lines = r.stderr.splitlines()
    report("outcome_complaint",
           r.returncode == 1 and lines[0].startswith("[ERROR] GeneExt stopped without writing")
           and f"    {SMED_COMPLAINT}" in lines
           and any(line.strip().startswith('Genome annotation warning: Could not find "transcript" features in ref_input')
                   for line in lines)
           and "SIGKILL" not in r.stderr,
           f"exit {r.returncode}: {r.stderr.strip()}")

    r = outcome("empty_gtf", 0, SMED_STDOUT, gtf="")
    report("outcome_empty_gtf", r.returncode == 1 and SMED_COMPLAINT in r.stderr, f"exit {r.returncode}")

    r = outcome("silent", 0, "")
    report("outcome_silent", r.returncode == 1 and "GeneExt printed nothing" in r.stderr, r.stderr.strip())

    # An out-of-memory kill stays 137, so the task is retried with more memory
    r = outcome("oom", 1, stderr="subprocess.CalledProcessError: Command 'macs2 callpeak' died with <Signals.SIGKILL: 9>.\n")
    report("outcome_oom", r.returncode == 137 and "out of memory at 6 GB" in r.stderr,
           f"exit {r.returncode}: {r.stderr.strip()}")

    r = outcome("fail", 2, stderr="Traceback ...\nValueError: something else\n")
    report("outcome_fail", r.returncode == 2 and "SIGKILL" not in r.stderr, f"exit {r.returncode}: {r.stderr.strip()}")


# ---------------------------------------------------------------------------
# The task's script, from the module
# ---------------------------------------------------------------------------

STUB_GENEEXT = r'''
import os, sys
args = sys.argv[1:]
gtf, out = args[args.index("-g") + 1], args[args.index("-o") + 1]
mode = os.environ["STUB_MODE"]
types = {line.split("\t")[2] for line in open(gtf) if line.count("\t") >= 8 and not line.startswith("#")}
print("╭──────────────────╮\n│ Preflight checks │\n╰──────────────────╯", flush=True)
if mode == "geneext":
    # GeneExt's own preflight: no transcript or mRNA records, a complaint and exit 0
    if not types & {"transcript", "mRNA"}:
        print('Genome annotation warning: Could not find "transcript" features in \n%s! Trying to fix ...' % gtf)
        print("Missing 'transcript' or 'mRNA' features in the genome annotation file \n%s! Fix genome "
              "annotation file (e.g. with gffread)" % gtf)
        sys.exit(0)
    open(out, "w").write(open(gtf).read())
elif mode == "complain":
    sys.stdout.write(os.environ["STUB_TEXT"])
elif mode == "oom":
    sys.stderr.write("subprocess.CalledProcessError: Command 'macs2' died with <Signals.SIGKILL: 9>.\n")
    sys.exit(1)
'''


def module_script():
    """The module's script block, with Nextflow's interpolation done for this test."""
    text = read(MODULE)
    body = text.split("script:", 1)[1].split('"""', 2)[1]
    values = {
        "${projectDir}": os.path.join(WORKDIR, "project"),
        "${ref_gtf}": "ref_input/annotation.gtf",
        "${bam_file}": "merged_genome.bam",
        "${bam_index}": "merged_genome.bam.bai",
        "${task.cpus}": "2",
        "${task.memory}": "6 GB",
        "${task.process}": "GENE_EXT",
        "${subsamplebam}": "",
    }
    for k, v in values.items():
        body = body.replace(k, v)
    left = re.findall(r"(?<!\\)\$\{[^}]*\}", body)
    if left:
        raise ValueError(f"interpolations the test does not know: {left}")
    # Nextflow strips the script's common indentation, which <<-END_VERSIONS relies on
    return textwrap.dedent(body.replace("\\\\", "\\").replace("\\$", "$"))


def run_task(name, mode, gtf_text):
    d = os.path.join(WORKDIR, "task_" + name)
    os.makedirs(os.path.join(d, "ref_input"), exist_ok=True)
    write(os.path.join(d, "ref_input", "annotation.gtf"), gtf_text)
    write(os.path.join(d, ".command.sh"), module_script())
    shim = os.path.join(WORKDIR, "shim")
    if not os.path.exists(os.path.join(shim, "python")):
        os.makedirs(shim, exist_ok=True)
        os.symlink(sys.executable, os.path.join(shim, "python"))
    env = dict(os.environ, STUB_MODE=mode, STUB_TEXT=SMED_STDOUT, PATH=os.pathsep.join([BIN, shim, os.environ.get("PATH", "")]))
    # Nextflow runs a task's script with bash -ue
    r = subprocess.run(["bash", "-ue", ".command.sh"], cwd=d, env=env, capture_output=True, text=True)
    return r, d


def task_cases():
    stub = os.path.join(WORKDIR, "project", "submodules", "GeneExt", "geneext.py")
    os.makedirs(os.path.dirname(stub), exist_ok=True)
    write(stub, STUB_GENEEXT)

    # The S. mediterranea case: exons only. Transcripts are added, and GeneExt runs
    r, d = run_task("exons_only", "geneext", EXONS_ONLY)
    written = os.path.join(d, "geneext.gtf")
    report("task_exons_only",
           r.returncode == 0 and os.path.exists(written) and os.path.exists(os.path.join(d, "versions.yml"))
           and sum(c[2] == "transcript" for c in gtf_records(read(written))) == 3,
           f"exit {r.returncode}: {r.stderr.strip()[-300:]}")

    # GeneExt's complaint, exit 0, no output: the task stops with exit 1 and quotes it. (An
    # exons-only GTF no longer gets here, so the stand-in prints the Smed run's text as it is.)
    r, d = run_task("complaint", "complain", EXONS_ONLY)
    report("task_complaint",
           r.returncode == 1 and f"    {SMED_COMPLAINT}" in r.stderr.splitlines()
           and "[ERROR] GeneExt stopped without writing geneext.gtf" in r.stderr
           and not os.path.exists(os.path.join(d, "versions.yml")),
           f"exit {r.returncode}: {r.stderr.strip()[-300:]}")

    r, d = run_task("oom", "oom", EXONS_ONLY)
    report("task_oom", r.returncode == 137 and "out of memory at 6 GB" in r.stderr,
           f"exit {r.returncode}: {r.stderr.strip()[-300:]}")

    # The script Nextflow echoes on a failure must not read as if a step had been killed:
    # the out-of-memory message lives in bin/geneext_task.py, not in the script
    report("task_script_text", "SIGKILL" not in module_script() and "[ERROR]" not in module_script(),
           "no error message text in the task's script")


guard("add_runs", add_cases)
guard("outcome_ok", outcome_cases)
guard("task_exons_only", task_cases)
print("\n".join(results))
