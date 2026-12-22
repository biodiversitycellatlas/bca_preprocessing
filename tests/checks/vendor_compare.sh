#!/usr/bin/env bash
# description: Check the comparison of every vendor pipeline's cells with STARsolo's (bin/vendor_compare.py)
#
# VENDOR_COMPARE lines up the cells a vendor pipeline called with those of each STARsolo run of
# the same sample. Each vendor names its cells its own way: Cell Ranger by barcode + '-1',
# split-pipe by wells, BD Rhapsody by Cell_Index, Drop-seq tools by barcode (its own cases are in
# the dropseq_tools check). This check writes each vendor's matrix next to a STARsolo matrix
# whose barcodes are what those names must become, and the BD Rhapsody row of
# bin/dashboard_mappingstats.py.
#
# No sequencing data, no vendor pipeline, no STAR and no cluster are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

BIN_DIR="$PROJECT_ROOT/bin"
CASES="$TESTS_DIR/lib/vendor_compare_cases.py"
PYTHON="${BCA_PYTHON:-}"
KEEP=0

usage() {
    cat <<USAGE
Usage: tests/run_tests.sh vendor_compare [-- OPTIONS]
       tests/checks/vendor_compare.sh [OPTIONS]

Validate bin/vendor_compare.py for every vendor pipeline, on generated inputs.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else python3).
  --keep          Keep the generated inputs and outputs for inspection.
  -h, --help      Show this message.

Cases:
  cellranger_cells             '-1' left off the barcodes; cells called by both and by one only
  cellranger_counts            an Antibody Capture feature is not counted; genes by gene_id
  splitpipe_wells              wells become barcodes: the round-1 well's T barcode (well CSV),
                               bc2 and bc3 by their index in a plain list and a table
  splitpipe_cells_by_rows      count_matrix.mtx read as cells x genes
  splitpipe_tsv                the per-cell table: split-pipe's name and both barcodes
  splitpipe_not_collapsed_note without parse_collapse_bc1 the JSON says only the T part matches
  rhapsody_index_96            Cell_Index through three lists of 96 cell labels, from a zipped MEX;
                               an index past the end stays unmatched; genes by name
  rhapsody_index_384           the same with 384 cell labels (enhanced beads)
  poor_match_diagnosed         the cell label lists in the wrong order: few cells match, and the
                               JSON and a WARNING say why
  named_by_run                 two STARsolo runs of one sample give two outputs
  dashboard_payload            generate_dashboard.py lists each STARsolo run with its comparisons
  mappingstats_rhapsody        dashboard_mappingstats.py's BD Rhapsody row, from its metrics
                               summary (skipped without pandas)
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

log_header "vendor_compare"

if [[ -z "$PYTHON" ]]; then
    have_cmd python3 && PYTHON=python3
fi
if [[ -z "$PYTHON" ]] || ! have_cmd "$PYTHON"; then
    record SKIP "python" "python3 not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/vendor_compare"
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

for name in cellranger_cells cellranger_counts splitpipe_wells splitpipe_cells_by_rows splitpipe_tsv \
            splitpipe_not_collapsed_note rhapsody_index_96 rhapsody_index_384 poor_match_diagnosed \
            named_by_run dashboard_payload mappingstats_rhapsody; do
    grep -q $'\t'"$name"$'\t' "$OUT" || record FAIL "$name" "case did not run"
done

finish_check
