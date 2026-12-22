#!/usr/bin/env bash
# description: Check that every process has a stub block that names each of its outputs
#
# `nextflow run -stub-run` replaces each process script by its `stub:` block, so a
# process without one runs its real script (and fails without its tool). The
# combinatorial stub-run tier needs every process to have one.
#
# Fails: any process in modules/ or subworkflows/ without a `stub:` block.
# Warns (best effort, not a failure): an `emit:` output whose file name (the longest
# literal piece of its glob, ignoring ${...} and * parts) does not occur in the stub.
# The stub builds some names in Groovy, so a warning may be a false alarm.
#
# Static: reads the .nf files only, no Nextflow, containers or data are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

usage() {
    cat <<EOF
Usage: tests/run_tests.sh stub_coverage [-- OPTIONS]
       tests/checks/stub_coverage.sh [OPTIONS]

Fail any process without a stub: block; warn on outputs the stub does not mention.

Options:
  -q, --quiet     Report only failures and warnings, not each passing process.
  -h, --help      Show this message.
EOF
}

QUIET=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        -q|--quiet) QUIET=1; shift ;;
        -h|--help)  usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

log_header "stub_coverage"

# analyse FILE -- one line per process: NAME<TAB>HAS_STUB<TAB>MISSING (comma-separated
# literal pieces of the outputs the stub does not mention, empty when all are)
analyse() {
    awk '
    function flush(   i, n, parts, m, best, j, quoted, q, missing, s) {
        if (name == "") return
        missing = ""
        if (hasstub) {
            for (i = 1; i <= nout; i++) {
                best = ""
                n = split(outs[i], quoted, "\034")
                for (q = 1; q <= n; q++) {
                    s = quoted[q]
                    gsub(/\$\{[^}]*\}/, "\001", s)
                    gsub(/\$[A-Za-z_][A-Za-z_0-9.]*/, "\001", s)
                    gsub(/[*?{}\[\],]/, "\001", s)
                    gsub(/\//, "\001", s)
                    m = split(s, parts, "\001")
                    for (j = 1; j <= m; j++) {
                        if (length(parts[j]) > length(best)) best = parts[j]
                    }
                }
                if (length(best) >= 3 && index(stubtext, best) == 0) {
                    missing = missing (missing == "" ? "" : ",") best
                }
            }
        }
        printf "%s\t%d\t%s\n", name, hasstub, missing
        name = ""
    }
    /^[ \t]*process[ \t]+[A-Za-z_0-9]+[ \t]*\{/ {
        flush()
        name = $2; hasstub = 0; nout = 0; mode = ""; stubtext = ""
        next
    }
    name == "" { next }
    /^[ \t]*output:/ { mode = "out"; next }
    /^[ \t]*stub:/   { mode = "stub"; hasstub = 1; next }
    /^[ \t]*(script|shell|exec|when|input):/ { mode = ""; next }
    mode == "stub" { stubtext = stubtext "\n" $0; next }
    mode == "out" && /emit:/ {
        line = $0; sub(/\/\/.*/, "", line)
        packed = ""
        while (match(line, /"[^"]*"/)) {
            packed = packed (packed == "" ? "" : "\034") substr(line, RSTART + 1, RLENGTH - 2)
            line = substr(line, RSTART + RLENGTH)
        }
        if (packed != "") outs[++nout] = packed
    }
    END { flush() }
    ' "$1"
}

nf_files="$(grep -rlE '^[[:space:]]*process[[:space:]]+[A-Za-z_0-9]+[[:space:]]*\{' \
    --include='*.nf' "$PROJECT_ROOT/modules" "$PROJECT_ROOT/subworkflows" 2>/dev/null | sort)"

total=0; missing_stub=0; warned=0
while IFS= read -r nf; do
    [[ -n "$nf" ]] || continue
    rel="${nf#"$PROJECT_ROOT"/}"
    while IFS=$'\t' read -r name has_stub missing; do
        [[ -n "$name" ]] || continue
        total=$((total + 1))
        if [[ "$has_stub" -ne 1 ]]; then
            missing_stub=$((missing_stub + 1))
            record FAIL "$name" "no stub: block in $rel"
            continue
        fi
        if [[ -n "$missing" ]]; then
            warned=$((warned + 1))
            log_warn "$name ($rel): the stub does not mention: $missing"
        fi
        if [[ "$QUIET" -eq 1 ]]; then
            printf '%s\t%s\t%s\t%s\n' "$BCA_CHECK_NAME" PASS "$name" "" >>"$BCA_TEST_RESULTS"
        else
            record PASS "$name"
        fi
    done < <(analyse "$nf")
done <<<"$nf_files"

log_info ""
log_info "$total process(es), $missing_stub without a stub, $warned with output names the stub does not mention (warnings)"

finish_check
