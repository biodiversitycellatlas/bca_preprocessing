#!/usr/bin/env bash
# description: Check the GENE_EXT task around GeneExt (transcripts for a GTF of exons only, a clear stop)
#
# GeneExt needs 'transcript' (or 'mRNA') records. Given a GTF of exons only, such as the
# S. mediterranea dd_Smed_v6.gtf, it printed a complaint and exited 0 without its output, so
# Nextflow reported only "Missing output file(s) geneext.gtf". The task now adds a transcript
# record per transcript_id (bin/geneext_task.py add-transcripts), and stops with GeneExt's
# complaint quoted when GeneExt exits 0 without writing geneext.gtf (bin/geneext_task.py
# outcome). A GTF without any transcript_id is refused at startup (lib/GtfCheck.groovy).
#
# The task's script is taken from modules/local/tools/geneext/main.nf and run with a
# stand-in for GeneExt. No GeneExt, no container, no sequencing data and no cluster are
# needed; the startup check needs nextflow, and is skipped without it.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

CASES="$TESTS_DIR/lib/geneext_task_cases.py"
PYTHON="${BCA_PYTHON:-}"
KEEP=0

usage() {
    cat <<USAGE
Usage: tests/run_tests.sh geneext_task [-- OPTIONS]
       tests/checks/geneext_task.sh [OPTIONS]

Validate the steps of the GENE_EXT task around GeneExt.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else python3).
  --keep          Keep the generated inputs and outputs for inspection.
  -h, --help      Show this message.

Cases:
  add_runs              add-transcripts succeeds on a GTF of exons only
  add_spans             one transcript record per transcript_id, from its lowest start to
                        its highest end, with its records' source and strand
  add_attributes        gene_id, transcript_id and the names are carried over
  add_unchanged_rest    every input line kept in order, each transcript before its first record
  add_split             a transcript_id on two contigs gets a record on each, with a WARNING
  add_gz                a gzipped GTF gives the same records
  add_kept_transcript   a GTF with transcript records is used as it is
  add_kept_mrna         a GTF with mRNA records is used as it is (GeneExt renames them)
  add_unfixable         no transcript_id anywhere: exit 1, with what to do
  outcome_ok            GeneExt wrote its GTF: exit 0
  outcome_complaint     GeneExt exited 0 without its GTF: exit 1, its complaint quoted unwrapped
  outcome_empty_gtf     an empty GTF is no GTF
  outcome_silent        no output at all still gives a message
  outcome_oom           an out-of-memory kill gives 137, for the retry with more memory
  outcome_fail          another failure keeps GeneExt's exit status
  task_exons_only       the module's script on a GTF of exons only: GeneExt gets transcripts
  task_complaint        the module's script when GeneExt complains: exit 1, complaint quoted
  task_oom              the module's script on an out-of-memory kill: exit 137
  task_script_text      no error message in the script Nextflow echoes on a failure
  startup               lib/GtfCheck.groovy: which GTFs are refused at startup (needs nextflow)
USAGE
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --python)  PYTHON="${2:?--python needs a value}"; shift 2 ;;
        --keep)    KEEP=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

log_header "geneext_task"

if [[ -z "$PYTHON" ]]; then
    have_cmd python3 && PYTHON=python3
fi
if [[ -z "$PYTHON" ]] || ! have_cmd "$PYTHON"; then
    record SKIP "python" "python3 not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/geneext_task"
rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

# --------------------------------------------------------------------------
# bin/geneext_task.py and the module's script
# --------------------------------------------------------------------------

OUT="$WORKDIR/cases.txt"
if ! "$PYTHON" "$CASES" "$PROJECT_ROOT" "$WORKDIR" >"$OUT" 2>"$WORKDIR/cases.err"; then
    record FAIL "cases" "the case runner failed: $(tail -n 3 "$WORKDIR/cases.err" | tr '\n' ' ')"
fi

while IFS=$'\t' read -r status name detail; do
    case "$status" in
        OK)   record PASS "$name" ;;
        SKIP) record SKIP "$name" "$detail" ;;
        *)    record FAIL "$name" "$detail" ;;
    esac
done <"$OUT"

for name in add_runs add_spans add_attributes add_unchanged_rest add_split add_gz add_kept_transcript \
            add_kept_mrna add_unfixable outcome_ok outcome_complaint outcome_empty_gtf outcome_silent \
            outcome_oom outcome_fail task_exons_only task_complaint task_oom task_script_text; do
    grep -q $'\t'"$name"$'\t' "$OUT" || record FAIL "$name" "case did not run"
done

# --------------------------------------------------------------------------
# Case: startup (lib/GtfCheck.groovy, as mapping_workflow.nf calls it)
# --------------------------------------------------------------------------

if ! have_cmd nextflow; then
    record SKIP "startup" "nextflow not found"
    finish_check
    exit 0
fi

NF_DIR="$WORKDIR/startup"
mkdir -p "$NF_DIR"
ln -s "$PROJECT_ROOT/lib" "$NF_DIR/lib"
printf 'c1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' >"$NF_DIR/exons.gtf"
printf '#c\nc1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' >"$NF_DIR/transcripts.gtf"
printf 'c1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=m1;Parent=g1\n' >"$NF_DIR/mrna.gff"
printf 'c1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "g1";\nc1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "g1"; gene_name "transcript_id";\n' \
    >"$NF_DIR/genes_only.gtf"
gzip -c "$NF_DIR/exons.gtf" >"$NF_DIR/exons.gtf.gz"
gzip -c "$NF_DIR/genes_only.gtf" >"$NF_DIR/genes_only.gtf.gz"
cat >"$NF_DIR/main.nf" <<'NF'
// [label, file, refused]
def cases = [
    ['exons with transcript_id',   'exons.gtf',          false],
    ['transcript records',         'transcripts.gtf',    false],
    ['mRNA records',               'mrna.gff',           false],
    ['exons with transcript_id gz','exons.gtf.gz',       false],
    ['no transcript_id',           'genes_only.gtf',     true],
    ['no transcript_id gz',        'genes_only.gtf.gz',  true],
]
cases.each { label, name, refused ->
    def problem = GtfCheck.geneextProblem(file("${projectDir}/${name}"))
    def ok = refused ? (problem?.contains("none of its 2 records carries a transcript_id") && problem.contains('perform_geneext = false'))
                     : problem == null
    println "${ok ? 'OK' : 'BAD'}\tstartup\t${label}: ${problem}"
}
NF

LOG="$BCA_TEST_LOGDIR/geneext_task_startup.log"
if (cd "$NF_DIR" && run_logged "$LOG" nextflow -q run main.nf); then
    ok=$(grep -c -P "^OK\tstartup\t" "$LOG" || true)
    bad=$(grep -P "^BAD\tstartup\t" "$LOG" | head -2 | tr '\n' ' ' || true)
    if [[ -n "$bad" ]]; then
        record FAIL "startup" "$bad"
    elif [[ "$ok" -eq 6 ]]; then
        record PASS "startup" "6 of 6 GTFs accepted or refused as expected"
    else
        record FAIL "startup" "expected 6 results, got $ok; see geneext_task_startup.log"
    fi
else
    record FAIL "startup" "nextflow run failed, see geneext_task_startup.log"
fi

finish_check
