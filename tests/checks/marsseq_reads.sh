#!/usr/bin/env bash
# description: Check the MARS-seq read rebuild (bin/marsseq_build_reads.py)
#
# MARSSEQ_BUILD_READS cuts read 1 into ignored bases, the pool (batch) barcode and the cDNA,
# and read 2 into the well barcode and the UMI, by the protocol's designs. Public MARS-seq
# uploads come in many read lengths, so the default designs end open-ended ('5I4BM') or
# leave out the poly-T after the UMI ('7W8R'). This check generates read pairs of known
# content and lengths and tests the slicing, the length rules and the log's warnings.
#
# No sequencing data, no STAR and no cluster are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

TOOL="$PROJECT_ROOT/bin/marsseq_build_reads.py"
CASES="$TESTS_DIR/lib/marsseq_reads_cases.py"
PYTHON="${BCA_PYTHON:-}"
KEEP=0

usage() {
    cat <<EOF
Usage: tests/run_tests.sh marsseq_reads [-- OPTIONS]
       tests/checks/marsseq_reads.sh [OPTIONS]

Validate the MARS-seq read rebuild against generated read pairs.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else python3).
  --keep          Keep the generated reads and outputs for inspection.
  -h, --help      Show this message.

Cases:
  open_ended       '5I4BM' / '7W8R' keep reads of every length: cDNA is read 1 from base 10,
                   the barcode read pool (4) + well (7) + UMI (8), with matching qualities
  barcode_list     the barcode list (STARsolo's whitelist) is every pool + well barcode written,
                   sorted, once each, none with an N
  min_cdna         an open-ended cDNA shorter than --min-cdna-length (25) drops the pair
  fixed_design     a fixed design ('5I4B45M5I') still needs all its bases and cuts the cDNA
  dropped_warning  over 5% of pairs too short gives a WARNING naming the read lengths seen
  barcode_checks   a random pool position or random well barcodes give a WARNING (10,000+ pairs)
  few_pairs        under 10,000 pairs the barcode checks stay quiet
  bad_designs      open-ended barcode/UMI segments, or a missing segment, stop the script
  out_of_sync      read names that differ between the reads stop the script
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --python)  PYTHON="${2:?--python needs a value}"; shift 2 ;;
        --keep)    KEEP=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

log_header "marsseq_reads"

if [[ -z "$PYTHON" ]]; then
    have_cmd python3 && PYTHON=python3
fi
if [[ -z "$PYTHON" ]] || ! have_cmd "$PYTHON"; then
    record SKIP "python" "python3 not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/marsseq_reads"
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

for name in open_ended barcode_list min_cdna fixed_design dropped_warning barcode_checks few_pairs bad_designs out_of_sync; do
    grep -q $'\t'"$name"$'\t' "$OUT" || record FAIL "$name" "case did not run"
done

finish_check
