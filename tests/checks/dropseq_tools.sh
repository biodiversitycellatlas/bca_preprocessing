#!/usr/bin/env bash
# description: Check the scripts around Drop-seq tools (knee, GTF names, comparison with STARsolo)
#
# The Drop-seq tools vendor pipeline (perform_dropseq_tools) runs three of this pipeline's own
# scripts: bin/dropseq_tools_knee.py picks the number of cells from the reads per barcode,
# bin/dropseq_tools_gtf.py gives every GTF record the gene and transcript names Drop-seq tools
# needs, and bin/vendor_compare.py compares its count matrix with STARsolo's. This
# check runs each on generated inputs whose answers are known, and the Drop-seq tools row of
# bin/dashboard_mappingstats.py.
#
# No sequencing data, no Drop-seq tools, no STAR and no cluster are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

BIN_DIR="$PROJECT_ROOT/bin"
CASES="$TESTS_DIR/lib/dropseq_tools_cases.py"
PYTHON="${BCA_PYTHON:-}"
KEEP=0

usage() {
    cat <<USAGE
Usage: tests/run_tests.sh dropseq_tools [-- OPTIONS]
       tests/checks/dropseq_tools.sh [OPTIONS]

Validate the scripts the Drop-seq tools vendor pipeline runs, on generated inputs.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else python3).
  --keep          Keep the generated inputs and outputs for inspection.
  -h, --help      Show this message.

Cases:
  knee_known         1,000 cells above 60,000 empty beads: the knee is within 15% of 1,000
  knee_outputs       the JSON and the number file agree; no warning for a clean curve
  knee_tail_free     500,000 more one-read barcodes leave the knee where it was
  knee_fixed         --num-cells replaces the knee
  knee_far_warning   a knee far from --expected_cells gives a WARNING
  knee_too_few       no barcode with enough reads: the expected number, with a WARNING
  knee_empty_fails   an empty histogram stops the script
  gtf_runs           the GTF script succeeds on a gzipped GTF
  gtf_unchanged_rest comments, line count and the first 8 columns are kept
  gtf_names_filled   missing gene_name / transcript_name become the IDs
  gtf_names_kept     names already given are kept, and gene records get no transcript_name
  gtf_shared_name    one name on two genes becomes name__gene_id
  gtf_comma          a comma in a name becomes _
  gtf_names_table    the table of names written next to the reference
  gtf_rule_shared    the comparison script's rule gives the same names
  gtf_log            the log's counts
  gtf_several_contigs a gene on several contigs, which Drop-seq tools skips, is counted with a WARNING
  compare_runs       the comparison script succeeds
  compare_cells      cells called by both, by one only, and a repaired barcode (N / X) matched
  compare_per_cell   per-cell UMI correlation and median ratio
  compare_genes      per-gene correlation over the cells both called, genes matched by name
  compare_tsv        the per-cell table, the repaired barcode in both names
  compare_gz         gzipped matrices give the same answer
  mappingstats       dashboard_mappingstats.py's Drop-seq tools row, from STAR's log and the
                     DGE summary (skipped without pandas)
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

log_header "dropseq_tools"

if [[ -z "$PYTHON" ]]; then
    have_cmd python3 && PYTHON=python3
fi
if [[ -z "$PYTHON" ]] || ! have_cmd "$PYTHON"; then
    record SKIP "python" "python3 not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/dropseq_tools"
rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

OUT="$WORKDIR/cases.txt"
if ! "$PYTHON" "$CASES" "$BIN_DIR" "$WORKDIR" >"$OUT" 2>"$WORKDIR/cases.err"; then
    record FAIL "cases" "the case runner failed: $(tail -n 3 "$WORKDIR/cases.err" | tr '\n' ' ')"
fi

while IFS=$'\t' read -r status name detail; do
    case "$status" in
        OK)   record PASS "$name" ;;
        SKIP) record SKIP "$name" "$detail" ;;
        *)    record FAIL "$name" "$detail" ;;
    esac
done <"$OUT"

for name in knee_known knee_outputs knee_tail_free knee_fixed knee_far_warning knee_too_few knee_empty_fails \
            gtf_runs gtf_unchanged_rest gtf_names_filled gtf_names_kept gtf_shared_name gtf_comma \
            gtf_names_table gtf_rule_shared gtf_log gtf_several_contigs \
            compare_runs compare_cells compare_per_cell compare_genes compare_tsv compare_gz mappingstats; do
    grep -q $'\t'"$name"$'\t' "$OUT" || record FAIL "$name" "case did not run"
done

finish_check
