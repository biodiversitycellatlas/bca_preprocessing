#!/usr/bin/env bash
# description: Check the Drop-seq barcode read preparation (bin/dropseq_barcodes.py)
#
# DROPSEQ_BARCODES rewrites read 1 of a Drop-seq sample: trimmed to its 12 nt barcode and
# 8 nt UMI, beads that missed their last barcode synthesis cycle repaired into one barcode,
# beads with another fixed UMI base and low-quality barcodes masked, and every barcode
# written listed for STARsolo. This check generates reads 1 of known beads and tests each.
#
# No sequencing data, no STAR and no cluster are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

TOOL="$PROJECT_ROOT/bin/dropseq_barcodes.py"
CASES="$TESTS_DIR/lib/dropseq_reads_cases.py"
PYTHON="${BCA_PYTHON:-}"
KEEP=0

usage() {
    cat <<USAGE
Usage: tests/run_tests.sh dropseq_barcodes [-- OPTIONS]
       tests/checks/dropseq_barcodes.sh [OPTIONS]

Validate the Drop-seq barcode read preparation against generated reads 1.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else python3).
  --keep          Keep the generated reads and outputs for inspection.
  -h, --help      Show this message.

Cases:
  runs, same_records     the script succeeds and writes one record per input record, in order
  trimmed_20             32 nt reads 1 with an N tail come out 20 nt long
  normal_unchanged       reads of normal beads are written as read
  repair_merges          the four barcodes of a bead without its 12th base become one
  repair_umi             a repaired read's UMI is the bead's own UMI again
  table_missing_base     the table names those barcodes missing_base, with the Drop-seq name prefix+N
  other_fixed_masked     a bead with another fixed UMI base gets an N in its barcode
  quality_masked         a barcode base below quality 10, or an N in the UMI, masks the read
  short_masked           a read 1 under 20 nt is written as 20 N's
  barcode_list           the list is every barcode written, sorted, once each, none with an N
  log_counts, no_warning the log's counts; clean reads give no warning
  no_repair_*            --no-repair reports the classes but changes no barcode, and still masks
  num_from_expected      the judged barcodes default to twice --expected_cells
  needs_a_number         without --num-barcodes or --expected_cells the script stops
  warn_long_read1        a cDNA read given as read 1 gives a WARNING
  warn_random            random barcodes give a WARNING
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

log_header "dropseq_barcodes"

if [[ -z "$PYTHON" ]]; then
    have_cmd python3 && PYTHON=python3
fi
if [[ -z "$PYTHON" ]] || ! have_cmd "$PYTHON"; then
    record SKIP "python" "python3 not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/dropseq_barcodes"
rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

OUT="$WORKDIR/cases.txt"
if ! "$PYTHON" "$CASES" "$TOOL" "$WORKDIR" >"$OUT" 2>"$WORKDIR/cases.err"; then
    record FAIL "cases" "the case runner failed: $(tail -n 3 "$WORKDIR/cases.err" | tr '\n' ' ')"
fi

while IFS=$'\t' read -r status name detail; do
    if [[ "$status" == "OK" ]]; then record PASS "$name"; else record FAIL "$name" "$detail"; fi
done <"$OUT"

for name in runs same_records trimmed_20 normal_unchanged repair_merges repair_umi table_missing_base \
            other_fixed_masked quality_masked short_masked barcode_list log_counts no_warning \
            no_repair_unchanged no_repair_reports no_repair_still_masks num_from_expected needs_a_number \
            warn_long_read1 warn_random; do
    grep -q $'\t'"$name"$'\t' "$OUT" || record FAIL "$name" "case did not run"
done

finish_check
