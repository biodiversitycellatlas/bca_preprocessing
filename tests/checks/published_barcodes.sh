#!/usr/bin/env bash
# description: Check that a publication's cell list annotates the h5ad and the report, or becomes the cell call
#
# The samplesheet's 'published_barcodes' column gives each sample the cells a
# publication kept. Under every cellfilter_method it marks those cells in the h5ad
# (obs['in_published_list']) and carries the list's annotations; under
# cellfilter_method = 'published_barcodes' it is the cell call itself. Every way this
# goes wrong is quiet: a '-1' suffix or a library prefix left on the list matches no
# cell, so every cell reads 'not in the list'; a subset by position keeps the right
# number of the wrong cells; an annotation joined by position types the wrong cells.
#
# tests/lib/make_published_fixture.py therefore writes counts that identify their own
# cell, and the same list in every form the pipeline reads; the cases assert on
# barcodes and values, by name. The report's own script is run through
# tests/lib/report_harness.js (needs node) on the metacell fixture, to check the
# colourings and what the export holds. With Nextflow, the pipeline's channels are
# resolved (-preview) on the 10x example for each version asked for, in both modes,
# and the samplesheet checks are made to fail.
#
# No sequencing data, no mapper and no cluster are needed.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

LIST_TOOL="$PROJECT_ROOT/bin/published_barcodes.py"
STAR_FILTER="$PROJECT_ROOT/bin/secondderiv_filter_matrices.py"
ALEVIN_FILTER="$PROJECT_ROOT/bin/secondderiv_alevin.py"
H5AD_TOOL="$PROJECT_ROOT/bin/mtx_to_h5ad.py"
MERGE_TOOL="$PROJECT_ROOT/bin/merge_group_h5ad.py"
GENE_TABLE_TOOL="$PROJECT_ROOT/bin/build_gene_table.py"
RUN_TOOL="$PROJECT_ROOT/bin/run_metacells.py"
REPORT_TOOL="$PROJECT_ROOT/bin/generate_filtering_report.py"
APPLY_TOOL="$PROJECT_ROOT/bin/apply_metacell_filter.py"
TEMPLATE="$PROJECT_ROOT/bin/filtering_report.html"
FIXTURE_GEN="$TESTS_DIR/lib/make_published_fixture.py"
MC_FIXTURE_GEN="$TESTS_DIR/lib/make_metacell_fixture.py"
HARNESS="$TESTS_DIR/lib/report_harness.js"

PYTHON="${BCA_PYTHON:-}"
NODE=""
NXF_VERSIONS=""
SKIP_NEXTFLOW=0
KEEP=0

usage() {
    cat <<EOF
Usage: tests/run_tests.sh published_barcodes [-- OPTIONS]
       tests/checks/published_barcodes.sh [OPTIONS]

Validate the published cell lists: reading them, the cell call they make, the h5ad
and report annotations, and the pipeline's handling of the samplesheet column.

Options:
  --python PATH         Python interpreter with numpy, pandas, scipy and anndata
                        (default: \$BCA_PYTHON, else python3, else python).
  --node PATH           JavaScript runtime for the report's own script (default:
                        node on PATH; without one the report_js cases are skipped).
  --nxf-versions LIST   Comma-separated Nextflow versions to resolve the pipeline
                        with, e.g. 25.10.9,26.10.3 (default: every version under
                        \$NXF_HOME/framework). Each must be installed, see
                        tests/README.md, nextflow_versions.
  --no-nextflow         Skip the Nextflow cases.
  --keep                Keep the generated fixtures and outputs for inspection.
  -h, --help            Show this message.

Cases:
  help              the tools start and print usage
  read.<form>       every form of the list reads as the same cells: plain, gzipped,
                    TSV with '-1' suffixes and CRLF, R's write.table (header one
                    field short, quoted), quoted CSV; annotations kept by column
  read.colours      R colour names become hex, paired with the first annotation
  read.bad_*        a duplicate, a ragged row and an empty file fail, saying why;
                    an unreadable or ambiguous colour column only loses its palette
  match.*           exact, '_'-insensitive (split-pool barcodes) and a prefixed GEO
                    table, which fails naming both libraries' prefixes
  cells.starsolo    the cell call keeps exactly the listed cells with UMIs, in
                    matrix order, each with its own counts; the statistics say so
  cells.em          the same on a multi-gene (EM) matrix, fractional counts kept
  cells.alevin      the same on alevin-fry's cells x USA layout
  cells.min_match   too few listed cells in the matrix stops it, writing nothing
  h5ad.annotate     obs['in_published_list'], the list's cell types by name (NA
                    when unlisted), their R palette in uns, and the counts
  h5ad.filtered     on the cells the list called, every cell is listed
  h5ad.no_match     a list matching no cell fails rather than annotating nothing
  pooled            a pooled group keeps both members' lists: flags, the joined
                    categories in order, the palette, each member's counts
  report_payload    the summary and the report carry the list per cell
  report_js.*       the page offers the list and its annotations as colourings, its
                    card counts the cells, and 'keep only listed cells' exports the
                    others as 'not_published' (needs node)
  apply             apply_metacell_filter.py removes those cells
  nextflow.<ver>.*  -preview in both modes (the cell call is SUBSET_PUBLISHED_CELLS
                    only in filter mode), and a sample without a list or a list
                    that does not exist stops the run, naming it
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --python)       PYTHON="${2:?--python needs a value}"; shift 2 ;;
        --node)         NODE="${2:?--node needs a value}"; shift 2 ;;
        --nxf-versions) NXF_VERSIONS="${2:?--nxf-versions needs a value}"; shift 2 ;;
        --no-nextflow)  SKIP_NEXTFLOW=1; shift ;;
        --keep)         KEEP=1; shift ;;
        -h|--help)      usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

# --------------------------------------------------------------------------
# Pre-flight
# --------------------------------------------------------------------------

log_header "published_barcodes"

if [[ -z "$PYTHON" ]]; then
    if have_cmd python3; then PYTHON="python3"
    elif have_cmd python; then PYTHON="python"
    fi
fi

HAVE_PYTHON=1
if [[ -z "$PYTHON" ]] || ! "$PYTHON" -c 'import numpy, pandas, scipy, anndata' >/dev/null 2>&1; then
    HAVE_PYTHON=0
    record SKIP "python" "a python with numpy, pandas, scipy and anndata is needed (--python or \$BCA_PYTHON)"
fi

HAVE_NODE=0
if [[ -z "$NODE" ]] && have_cmd node; then NODE="node"; fi
[[ -n "$NODE" ]] && "$NODE" -e '0' >/dev/null 2>&1 && HAVE_NODE=1

WORKDIR="$BCA_TEST_LOGDIR/published_barcodes"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

FIX="$WORKDIR/fixture"

# assert NAME PYTHON_EXPR DETAIL [PATH...]
#
# PYTHON_EXPR is evaluated with the fixture as F, bin/published_barcodes.py as pb and a
# few readers in scope, and must yield (ok, message). Paths arrive as A[0], A[1], ...
assert() {
    local name="$1" expr="$2" detail="${3:-}"; shift 3 || shift $#
    local out
    if out="$("$PYTHON" -c "
import sys, json, gzip, logging
LIB, BIN, W, A = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
sys.path.insert(0, LIB)
sys.path.insert(0, BIN)
logging.disable(logging.CRITICAL)
import numpy as np, pandas as pd, scipy.io as sio
import mtx_io
import published_barcodes as pb
import make_published_fixture as F
import make_metacell_fixture as M

def refusal(path):
    'The reason read_list refuses a list, or None when it reads it.'
    try:
        pb.read_list(path)
    except pb.ListError as err:
        return str(err)
    return None

def load(path):
    with open(path) as fh:
        return json.load(fh)

def lines(path):
    with mtx_io.open_text(path) as fh:
        return [l.strip() for l in fh if l.strip()]

def read_h5ad(path):
    import anndata as ad
    return ad.read_h5ad(path)

def star_filtered(d):
    'The filtered STARsolo directory as (cells x genes dense, barcodes).'
    m = sio.mmread(mtx_io.resolve(d, mtx_io.MATRIX_FILE)).toarray().T
    return m, lines(mtx_io.resolve(d, mtx_io.BARCODES_FILE))

def values_of(bcs, scale=1.0):
    'The fixture counts of these barcodes, cells x genes.'
    index = {F.barcode(i): i for i in range(F.N_BARCODES)}
    return np.array([[F.value(index[b], j) * scale for j in range(F.N_GENES)] for b in bcs])

ok, msg = ($expr)
print(('PASS' if ok else 'FAIL') + '\t' + str(msg))
" "$TESTS_DIR/lib" "$PROJECT_ROOT/bin" "$WORKDIR" "$@" 2>&1)"; then
        local last="${out##*$'\n'}"
        local status="${last%%$'\t'*}" msg="${last#*$'\t'}"
        if [[ "$status" == "PASS" ]]; then
            record PASS "$name" "${detail:-$msg}"
        else
            record FAIL "$name" "$msg"
        fi
    else
        record FAIL "$name" "assertion crashed: $(printf '%s' "$out" | tail -3 | tr '\n' ' ')"
    fi
}

# step NAME LOGNAME CMD... -- run a command; on failure record it, show the log and stop
step() {
    local name="$1" logname="$2"; shift 2
    if run_logged "$BCA_TEST_LOGDIR/published_barcodes_${logname}.log" "$@"; then
        return 0
    fi
    record FAIL "$name" "see published_barcodes_${logname}.log"
    tail_log "$BCA_TEST_LOGDIR/published_barcodes_${logname}.log"
    finish_check
    exit 1
}

# refuses NAME LOGNAME PATTERN CMD... -- the command must exit 2 and log PATTERN
refuses() {
    local name="$1" logname="$2" pattern="$3"; shift 3
    local log="$BCA_TEST_LOGDIR/published_barcodes_${logname}.log"
    local status=0
    run_logged "$log" "$@" || status=$?
    if [[ "$status" -eq 2 ]] && grep -qE "$pattern" "$log"; then
        return 0
    fi
    record FAIL "$name" "expected exit 2 and /$pattern/ in published_barcodes_${logname}.log, got exit $status"
    return 1
}

python_cases() {
    # ----------------------------------------------------------------------
    # help and fixture
    # ----------------------------------------------------------------------
    local tool
    for tool in "$LIST_TOOL" "$H5AD_TOOL" "$MERGE_TOOL"; do
        step "help.$(basename "$tool")" "help_$(slugify "$(basename "$tool")")" "$PYTHON" "$tool" --help
    done
    step "help.filter" help_filter "$PYTHON" "$STAR_FILTER" filter --help
    step "help.alevin" help_alevin "$PYTHON" "$ALEVIN_FILTER" filter --help
    record PASS "help" "the tools print usage"

    # Nextflow runs bin/ scripts by their shebang, so a script without its execute bit fails
    # only in a real run (exit 126); the cases above call them through the interpreter
    local not_exec=()
    for tool in "$LIST_TOOL" "$PROJECT_ROOT/bin/r_colours.py" "$H5AD_TOOL" "$MERGE_TOOL" "$STAR_FILTER" "$ALEVIN_FILTER"; do
        [[ -x "$tool" ]] || not_exec+=("$(basename "$tool")")
    done
    if (( ${#not_exec[@]} )); then
        record FAIL "executable" "not executable, so Nextflow cannot run them: ${not_exec[*]}"
        return 1
    fi
    record PASS "executable" "the bin/ scripts the modules run are executable"

    step "fixture" fixture "$PYTHON" "$FIXTURE_GEN" "$FIX"
    record PASS "fixture" "raw and called matrices of both mappers, the list in every form"

    # ----------------------------------------------------------------------
    # Reading the list
    # ----------------------------------------------------------------------
    local form
    for form in list_plain.txt list_plain.txt.gz list_suffix.tsv list_geo.tsv.gz list_quoted.csv; do
        assert "read.$form" \
            "((lambda p: (p.barcodes == F.listed_barcodes()
                          and all(p.annotations.loc[b, 'cell_type'] == t for b, t, *_ in F._rows())
                              if 'cell_type' in p.annotations.columns else p.annotations.shape[1] == 0,
                          f'{len(p.barcodes)} barcodes, annotations {list(p.annotations.columns)}'))(pb.read_list(A[0])))" \
            "$(F_DESC="$form" "$PYTHON" -c "import sys; sys.path.insert(0, '$TESTS_DIR/lib'); import make_published_fixture as F, os; print(F.LIST_FORMS[os.environ['F_DESC']])") reads as the listed cells" \
            "$FIX/$form"
    done

    assert "read.annotations" \
        "((lambda p: (list(p.annotations.columns) == ['cell_type', 'broad_cell_type']
                      and all(p.annotations.loc[b, 'broad_cell_type'] == br for b, _, br, _ in F._rows())
                      and p.n_suffix_stripped == len(F.listed_barcodes()),
                      f'columns {list(p.annotations.columns)}, {p.n_suffix_stripped} suffixes stripped'))(pb.read_list(A[0])))" \
        "R's header one field short: every header field an annotation; the colour column kept apart" \
        "$FIX/list_geo.tsv.gz"

    assert "read.colours" \
        "((lambda p: (p.colours == {'cell_type': {t: h for t, (_, h) in F.R_COLOURS.items()}},
                      p.colours))(pb.read_list(A[0])))" \
        "R colour names to hex, as the palette of the first annotation" \
        "$FIX/list_geo.tsv.gz"

    assert "read.bad_colour" \
        "((lambda p, q: (p.colours == {} and q.colours == {} and 'color' not in p.annotations.columns
                         and list(q.annotations.columns) == ['cell_type'],
                         'palettes dropped, annotations kept'))(pb.read_list(A[0]), pb.read_list(A[1])))" \
        "a value that is no colour, or two colours for one category, loses only the palette" \
        "$FIX/bad_colour.tsv" "$FIX/bad_ambiguous_colour.tsv"

    assert "read.bad_duplicate" \
        "((lambda e: (e is not None and F.listed_barcodes()[0] in e and 'several libraries' in e, e))(refusal(A[0])))" \
        "a barcode listed twice once its '-1' suffix is gone fails, naming it and why" \
        "$FIX/bad_duplicate.txt"
    assert "read.bad_ragged" \
        "((lambda e: (e is not None and 'line 3' in e, e))(refusal(A[0])))" \
        "a row with fewer fields fails, naming its line" \
        "$FIX/bad_ragged.tsv"
    assert "read.bad_empty" \
        "((lambda e: (e is not None and 'empty' in e, e))(refusal(A[0])))" \
        "a list without barcodes fails" \
        "$FIX/empty.txt"

    # ----------------------------------------------------------------------
    # Matching
    # ----------------------------------------------------------------------
    assert "match.exact" \
        "((lambda m: (m.matched_on == 'exact' and set(m.to_axis) == {F.barcode(i) for i in F.LISTED}
                      and all(k == v for k, v in m.to_axis.items()),
                      f'{m.n_found} of {m.n_listed}, {m.matched_on}'))(pb.match(F.listed_barcodes(), F.barcodes())))" \
        "the listed cells on the axis, found as they are"

    # STARsolo joins a split-pool barcode's segments with '_', alevin-fry concatenates them
    assert "match.separator" \
        "((lambda axis, listed: (lambda m, n: (
            m.matched_on == 'separator-insensitive' and m.to_axis == dict(zip(listed, axis[:4]))
            and n.matched_on == 'separator-insensitive' and n.to_axis == dict(zip(axis[:4], listed)),
            f'{m.matched_on}: {m.n_found} and {n.n_found} of 4'))(pb.match(listed, axis), pb.match(axis[:4], listed)))(
                [b[:8] + '_' + b[8:12] + '_' + b[12:] for b in F.barcodes()],
                [b for b in F.barcodes()[:4]]))" \
        "'_'-joined and concatenated barcodes match both ways, in the axis's spelling"

    refuses "match.prefixed" match_prefixed "H23_1_ACME_10x_10kc_.*H1H23_5_ACME_10x_10kc_|H1H23_5_ACME_10x_10kc_.*H23_1_ACME_10x_10kc_" \
        "$PYTHON" "$LIST_TOOL" cells --list "$FIX/bad_prefixed.tsv" --barcodes "$FIX/raw/barcodes.tsv.gz" \
        --output "$WORKDIR/prefixed_cells.txt" --report "$WORKDIR/prefixed_match.json" \
    && if [[ -e "$WORKDIR/prefixed_cells.txt" ]]; then
        record FAIL "match.prefixed" "a refused list still wrote its cells"
    else
        record PASS "match.prefixed" "a GEO table with its library prefixes stops the run, naming both prefixes"
    fi

    # ----------------------------------------------------------------------
    # The cell call: cellfilter_method = 'published_barcodes'
    # ----------------------------------------------------------------------
    step "cells.run" cells "$PYTHON" "$LIST_TOOL" cells --list "$FIX/list_geo.tsv.gz" \
        --barcodes "$FIX/raw/barcodes.tsv.gz" --output "$WORKDIR/cells.txt" \
        --report "$WORKDIR/S1_published_match.json" --sample S1 --min_match 0.5
    assert "cells.match_report" \
        "((lambda r, c: (r['n_listed'] == len(F.listed_barcodes()) and r['n_found'] == len(F.LISTED)
                         and r['not_found_examples'] == F.NOT_ON_AXIS and r['n_suffix_stripped'] == r['n_listed']
                         and c == [b for b in F.barcodes() if b in {F.barcode(i) for i in F.LISTED}],
                         f\"{r['n_found']} of {r['n_listed']} found, {len(c)} named\"))(load(A[0]), lines(A[1])))" \
        "the cells named in matrix order, those not on the axis reported by name" \
        "$WORKDIR/S1_published_match.json" "$WORKDIR/cells.txt"

    step "cells.starsolo.run" cells_starsolo "$PYTHON" "$STAR_FILTER" filter --dir "$FIX/raw" \
        --matrix matrix.mtx.gz --cells "$WORKDIR/cells.txt" --outdir "$WORKDIR/star_filtered" \
        --stats "$WORKDIR/S1_published_statistics.json" --cellreads "$FIX/CellReads.stats"
    assert "cells.starsolo" \
        "((lambda fm, s: (fm[1] == F.kept_barcodes() and np.array_equal(fm[0], values_of(F.kept_barcodes()))
                          and s['cell_call'] == 'published_barcodes' and s['umi_threshold_applied'] is None
                          and s['estimated_cells'] == len(F.kept_barcodes())
                          and s['n_listed_without_counts'] == len(F.ZERO_COUNT) and s['n_listed_not_on_axis'] == 0
                          and 'fraction_unique_reads_in_cells' in s,
                          f\"{len(fm[1])} cells kept, {s['n_listed_without_counts']} without UMIs left out\"))(
            star_filtered(A[0]), load(A[1])))" \
        "exactly the listed cells with UMIs, in matrix order, each with its own counts; no cutoff in the statistics" \
        "$WORKDIR/star_filtered" "$WORKDIR/S1_published_statistics.json"

    # The filter sees only the cells found, so the list's length and the barcodes the sample
    # lacks are added from the match report, as SUBSET_PUBLISHED_CELLS does
    cp "$WORKDIR/S1_published_statistics.json" "$WORKDIR/S1_merged_statistics.json"
    step "cells.stats.run" cells_stats "$PYTHON" "$LIST_TOOL" stats \
        --report "$WORKDIR/S1_published_match.json" --stats "$WORKDIR/S1_merged_statistics.json"
    assert "cells.stats" \
        "((lambda s, before: (s['n_listed'] == len(F.listed_barcodes()) and s['n_listed_not_on_axis'] == len(F.NOT_ON_AXIS)
                              and s['n_listed_without_counts'] == len(F.ZERO_COUNT) and s['matched_on'] == 'exact'
                              and all(s[k] == v for k, v in before.items() if k != 'n_listed_not_on_axis'),
                              f\"{s['n_listed']} listed, {s['n_listed_not_on_axis']} not on the axis, \"
                              f\"{s['n_listed_without_counts']} without UMIs\"))(load(A[0]), load(A[1])))" \
        "the statistics gain the list's length and the listed barcodes the sample lacks, the rest unchanged" \
        "$WORKDIR/S1_merged_statistics.json" "$WORKDIR/S1_published_statistics.json"

    step "cells.em.run" cells_em "$PYTHON" "$STAR_FILTER" filter --dir "$FIX/raw" \
        --matrix UniqueAndMult-EM.mtx.gz --cells "$WORKDIR/cells.txt" --outdir "$WORKDIR/star_filtered_em" \
        --stats "$WORKDIR/S1_em_statistics.json"
    assert "cells.em" \
        "((lambda fm: (fm[1] == F.kept_barcodes() and np.allclose(fm[0], values_of(F.kept_barcodes(), 1.25)),
                       f'{len(fm[1])} cells, fractional counts kept'))(star_filtered(A[0])))" \
        "the multi-gene matrix subset to the same cells, its fractional counts intact" \
        "$WORKDIR/star_filtered_em"

    step "cells.alevin.cells" cells_alevin_list "$PYTHON" "$LIST_TOOL" cells --list "$FIX/list_suffix.tsv" \
        --barcodes "$FIX/alevin/quants_mat_rows.txt" --output "$WORKDIR/cells_alevin.txt"
    step "cells.alevin.run" cells_alevin "$PYTHON" "$ALEVIN_FILTER" filter -d "$FIX/alevin" \
        --cells "$WORKDIR/cells_alevin.txt" -o "$WORKDIR/alevin_filtered" -s "$WORKDIR/S1_af_statistics.json"
    assert "cells.alevin" \
        "((lambda m, rows, cols, s: (rows == F.kept_barcodes() and np.array_equal(m[:, :F.N_GENES], values_of(rows))
                                     and cols[:F.N_GENES] == F.GENES and m.shape[1] == 3 * F.N_GENES
                                     and s['cell_call'] == 'published_barcodes' and s['umi_threshold_applied'] is None
                                     and s['n_listed_without_counts'] == len(F.ZERO_COUNT),
                                     f'{len(rows)} cells x {m.shape[1]} USA columns'))(
            sio.mmread(A[0] + '/quants_mat.mtx').toarray(), lines(A[0] + '/quants_mat_rows.txt'),
            lines(A[0] + '/quants_mat_cols.txt'), load(A[1])))" \
        "alevin-fry's cells x USA matrix keeps the same cells, every USA column" \
        "$WORKDIR/alevin_filtered" "$WORKDIR/S1_af_statistics.json"

    # 16 of the 18 listed barcodes are on the axis: 0.95 asks for more
    if refuses "cells.min_match" cells_min_match "published_barcodes_min_match = 0.95" \
            "$PYTHON" "$LIST_TOOL" cells --list "$FIX/list_plain.txt" --barcodes "$FIX/raw/barcodes.tsv.gz" \
            --output "$WORKDIR/cells_strict.txt" --min_match 0.95; then
        if [[ -e "$WORKDIR/cells_strict.txt" ]]; then
            record FAIL "cells.min_match" "a refused list still wrote its cells"
        else
            record PASS "cells.min_match" "below published_barcodes_min_match the run stops, writing nothing"
        fi
    fi

    # ----------------------------------------------------------------------
    # The h5ad: annotate mode on the pipeline's own cell call, and filter mode
    # ----------------------------------------------------------------------
    step "h5ad.annotate.run" h5ad_annotate "$PYTHON" "$H5AD_TOOL" \
        --mtx "$FIX/called/matrix.mtx.gz" --barcodes "$FIX/called/barcodes.tsv.gz" \
        --features "$FIX/called/features.tsv.gz" --sample_id S1_starsolo --output_h5ad "$WORKDIR/S1_annotated.h5ad" \
        --compression none --published_barcodes "$FIX/list_geo.tsv.gz"
    assert "h5ad.annotate" \
        "((lambda a: (lambda listed, types: (
            list(a.obs['in_published_list']) == [b in listed for b in a.obs_names]
            and all((a.obs.loc[b, 'published_cell_type'] == types[b]) if b in listed
                    else pd.isna(a.obs.loc[b, 'published_cell_type']) for b in a.obs_names)
            and list(a.obs['published_cell_type'].cat.categories) == F.list_categories()
            and list(a.uns['published_cell_type_colors']) == [F.R_COLOURS[t][1] for t in F.list_categories()]
            and 'published_broad_cell_type_colors' not in a.uns and 'published_color' not in a.obs
            and a.uns['published_barcodes']['n_listed'] == len(F.listed_barcodes())
            and a.uns['published_barcodes']['n_in_object'] == len(F.called_and_listed())
            and np.array_equal(np.asarray(a.X.todense()), values_of(list(a.obs_names))),
            f\"{int(a.obs['in_published_list'].sum())} of {a.n_obs} called cells listed, \"
            f\"{a.uns['published_barcodes']['n_listed_not_in_object']} listed not called\"))(
                set(F.called_and_listed()), {b: t for b, t, *_ in F._rows()}))(read_h5ad(A[0])))" \
        "the listed cells flagged and typed by name, NA otherwise; R's palette in category order; the counts" \
        "$WORKDIR/S1_annotated.h5ad"

    step "h5ad.filtered.run" h5ad_filtered "$PYTHON" "$H5AD_TOOL" \
        --mtx "$WORKDIR/star_filtered/matrix.mtx.gz" --barcodes "$WORKDIR/star_filtered/barcodes.tsv.gz" \
        --features "$WORKDIR/star_filtered/features.tsv.gz" --sample_id S1_starsolo \
        --output_h5ad "$WORKDIR/S1_filtered.h5ad" --compression none --published_barcodes "$FIX/list_plain.txt.gz"
    assert "h5ad.filtered" \
        "((lambda a: (list(a.obs_names) == F.kept_barcodes() and bool(a.obs['in_published_list'].all())
                      and not any(c.startswith('published_') for c in a.obs.columns),
                      f'{a.n_obs} cells, all listed'))(read_h5ad(A[0])))" \
        "filter mode's object: every cell listed; a plain list adds no annotation columns" \
        "$WORKDIR/S1_filtered.h5ad"

    if refuses "h5ad.no_match" h5ad_no_match "carry a prefix" "$PYTHON" "$H5AD_TOOL" \
            --mtx "$FIX/called/matrix.mtx.gz" --barcodes "$FIX/called/barcodes.tsv.gz" \
            --features "$FIX/called/features.tsv.gz" --sample_id S1_starsolo \
            --output_h5ad "$WORKDIR/S1_nomatch.h5ad" --published_barcodes "$FIX/bad_prefixed.tsv"; then
        if [[ -e "$WORKDIR/S1_nomatch.h5ad" ]]; then
            record FAIL "h5ad.no_match" "an object was written although the list matched no cell"
        else
            record PASS "h5ad.no_match" "a list matching no called cell fails with the likely reason, writing nothing"
        fi
    fi

    # ----------------------------------------------------------------------
    # A pooled filtering_report group: one member with the full list, one with only
    # its gland cells (fewer categories, the same palette), one without a list
    # ----------------------------------------------------------------------
    "$PYTHON" - "$FIX" "$WORKDIR" <<'EOF' > "$BCA_TEST_LOGDIR/published_barcodes_pooled_lists.log" 2>&1
import sys
fix, work = sys.argv[1], sys.argv[2]
rows = [l for l in open(f"{fix}/list_suffix.tsv", newline="").read().splitlines() if l]
with open(f"{work}/list_gland.tsv", "w") as fh:
    fh.write(rows[0] + "\n" + "".join(r + "\n" for r in rows[1:] if r.endswith("gland_1")))
EOF
    for member in S2:list_gland.tsv S3:; do
        local name="${member%%:*}" list="${member#*:}"
        step "pooled.$name" "pooled_$name" "$PYTHON" "$H5AD_TOOL" \
            --mtx "$FIX/called/matrix.mtx.gz" --barcodes "$FIX/called/barcodes.tsv.gz" \
            --features "$FIX/called/features.tsv.gz" --sample_id "${name}_starsolo" \
            --output_h5ad "$WORKDIR/${name}.h5ad" --compression none \
            ${list:+--published_barcodes "$WORKDIR/$list"}
    done
    "$PYTHON" -c "
import anndata as ad, sys
a = ad.read_h5ad(sys.argv[1]); a.uns['published_cell_type_colors'] = ['#CD6600']; a.write_h5ad(sys.argv[1])
" "$WORKDIR/S2.h5ad"
    step "pooled.merge" pooled_merge "$PYTHON" "$MERGE_TOOL" --group_id G_starsolo \
        --member S1_starsolo S1 "$WORKDIR/S1_annotated.h5ad" \
        --member S2_starsolo S2 "$WORKDIR/S2.h5ad" \
        --member S3_starsolo S3 "$WORKDIR/S3.h5ad" \
        --output "$WORKDIR/G_pooled.h5ad" --compression none
    assert "pooled" \
        "((lambda a: (lambda flag, types, gland: (
            all(pd.isna(flag[f'S3:{b}']) for b in F.called_barcodes())
            and all(bool(flag[f'S1:{b}']) == (b in set(F.called_and_listed())) for b in F.called_barcodes())
            and all(bool(flag[f'S2:{b}']) == (b in gland) for b in F.called_barcodes())
            and list(a.obs['published_cell_type'].cat.categories) == F.list_categories()
            and all(pd.isna(types[f'S3:{b}']) for b in F.called_barcodes())
            and all(types[f'S2:{b}'] == 'gland_1' for b in gland)
            and list(a.uns['published_cell_type_colors']) == [F.R_COLOURS[t][1] for t in F.list_categories()]
            and a.uns['published_barcodes:S1']['n_listed'] == len(F.listed_barcodes())
            and 'published_barcodes:S3' not in a.uns,
            f\"flags {str(a.obs['in_published_list'].dtype)}, categories {list(a.obs['published_cell_type'].cat.categories)}\"))(
                a.obs['in_published_list'], a.obs['published_cell_type'],
                {b for b, t, *_ in F._rows() if t == 'gland_1'} & set(F.called_barcodes())))(read_h5ad(A[0])))" \
        "each member's flags, NA for the member without a list; categories in list order and their joined palette" \
        "$WORKDIR/G_pooled.h5ad"

    # ----------------------------------------------------------------------
    # The report, on the metacell fixture: S1_starsolo with a list, S1_alevinfry without
    # ----------------------------------------------------------------------
    local MC="$WORKDIR/mc_fixture" OUT="$WORKDIR/mc"
    mkdir -p "$OUT"
    step "report.fixture" mc_fixture "$PYTHON" "$MC_FIXTURE_GEN" "$MC"
    step "report.gene_table" gene_table "$PYTHON" "$GENE_TABLE_TOOL" \
        --gtf "$MC/genes.gtf" --mt_contig chrM MT --rrna_pattern rRNA \
        --annotation "$MC/pfam.tsv" --annotation_id_col query --annotation_pfam_col PFAMs \
        --output "$WORKDIR/gene_table.tsv" --stats "$WORKDIR/gene_table_stats.json"
    "$PYTHON" -c "
import sys; sys.path.insert(0, sys.argv[1])
import make_metacell_fixture as M, make_published_fixture as F
F.write_mc_list(sys.argv[2], M.barcodes(), M.groups())
" "$TESTS_DIR/lib" "$WORKDIR/mc_list.tsv"
    "$PYTHON" -c "
import sys, logging; sys.path.insert(0, sys.argv[1])
logging.disable(logging.CRITICAL)
import anndata as ad, published_barcodes as pb
a = ad.read_h5ad(sys.argv[2]); pb.annotate(a, pb.read_list(sys.argv[3])); a.write_h5ad(sys.argv[4])
" "$PROJECT_ROOT/bin" "$MC/cells_cs.h5ad" "$WORKDIR/mc_list.tsv" "$WORKDIR/cells_cs_published.h5ad"

    step "report.run_metacells.S1_starsolo" run_S1_starsolo "$PYTHON" "$RUN_TOOL" \
        --cells_h5ad "$WORKDIR/cells_cs_published.h5ad" --gene_table "$WORKDIR/gene_table.tsv" \
        --sample_id S1_starsolo --mapping_method fixture --prefix "$OUT/S1_starsolo" \
        --metacell_obs_col mc_truth --compression none
    step "report.run_metacells.S1_alevinfry" run_S1_alevinfry "$PYTHON" "$RUN_TOOL" \
        --cells_h5ad "$MC/cells_cs.h5ad" --gene_table "$WORKDIR/gene_table.tsv" \
        --sample_id S1_alevinfry --mapping_method fixture --prefix "$OUT/S1_alevinfry" \
        --metacell_obs_col mc_truth --compression none

    local REPORT="$WORKDIR/filtering_report.html"
    step "report.run" report "$PYTHON" "$REPORT_TOOL" --template "$TEMPLATE" \
        --summaries "$OUT/S1_starsolo_mc_summary.json" "$OUT/S1_alevinfry_mc_summary.json" \
        --max_mito_pct 20 --max_doublet_pct 50 --min_gene_umis 2 --pfam_presets '^Ribosomal;^PF00125' \
        --version test --gene_table_stats "$WORKDIR/gene_table_stats.json" \
        --logo "$PROJECT_ROOT/assets/bca_logo.svg" --output "$REPORT"

    assert "report_payload" \
        "((lambda s, a, d: (lambda c, ann, listed: (
            c['published'] == [int(b in listed) for b in c['barcodes']]
            and [ann['categories'][k] if k is not None else None for k in ann['codes']]
                == [F.mc_cell_type(g) if b in listed else None for b, g in zip(c['barcodes'], M.groups())]
            and ann['colours'] is None and s['sample']['published_list']['n_listed'] == len(listed)
            and 'published' not in a['cells'] and a['sample']['published_list'] is None
            and {x['id']: x['cells']['published'] for x in d['samples']} == {'S1_starsolo': c['published'], 'S1_alevinfry': None},
            f\"{sum(c['published'])} of {len(c['published'])} cells listed; types {ann['categories']}\"))(
                s['cells'], s['cells']['published_annotations']['cell_type'], set(F.mc_listed(M.barcodes()))))(
            load(A[0]), load(A[1]),
            json.loads(__import__('re').search(r'<script id=\"report-data\" type=\"application/json\">(.*?)</script>',
                                               open(A[2]).read(), __import__('re').S).group(1))))" \
        "per cell: listed or not, and the list's cell type by name; the sample without a list has neither" \
        "$OUT/S1_starsolo_mc_summary.json" "$OUT/S1_alevinfry_mc_summary.json" "$REPORT"

    if [[ "$HAVE_NODE" -eq 0 ]]; then
        record SKIP "report_js" "no node: the report's own script was not run"
        return 0
    fi

    # The choices of metacell_filtering.sh (the harness replays drags on them), plus
    # 'keep only listed cells' on S1_starsolo
    local CHOICES="$WORKDIR/choices.json" SELECTION="$WORKDIR/selection.json" PANEL="$WORKDIR/panel.json"
    cat >"$CHOICES" <<'EOF'
{"samples": {"S1_starsolo": {"maxMito": 20, "maxDoublet": 70, "minMedianUmis": 1, "minFcGenes": 0,
                             "cells": {"excludeDoublets": true, "onlyPublished": true},
                             "genes": {"pfam": ["PF00125", "Ribosomal_L3"], "pfamKeep": ["GENE003"]}},
             "S1_alevinfry": {"maxMito": null, "maxDoublet": null, "blacklist": ["M0.1", "__excluded__"]}},
 "genes": {"minUmis": 2, "pfam": ["PF00125"], "manual": "Actb"}}
EOF
    if run_logged "$BCA_TEST_LOGDIR/published_barcodes_report_js.log" "$NODE" "$HARNESS" "$REPORT" "$CHOICES" "$PANEL" \
            && sed -n '/^{/,$p' "$BCA_TEST_LOGDIR/published_barcodes_report_js.log" >"$SELECTION" && [[ -s "$SELECTION" ]]; then
        record PASS "report_js.run" "the page renders every colouring of both samples and exports"
    else
        record FAIL "report_js.run" "see published_barcodes_report_js.log"
        tail_log "$BCA_TEST_LOGDIR/published_barcodes_report_js.log"
        return 0
    fi

    assert "report_js.colourings" \
        "((lambda p: (lambda s, a, listed: (
            'published' in s and 'pub:cell_type' in s and 'published' not in a and 'pub:cell_type' not in a
            and s['published'] == [f'In the published list ({len(listed)})', f'Not in the list ({len(M.barcodes()) - len(listed)})']
            and sorted(s['pub:cell_type']) == sorted(
                [f'{t} ({n})' for t, n in __import__('collections').Counter(
                    F.mc_cell_type(g) for b, g in zip(M.barcodes(), M.groups()) if b in listed).items()]
                + [f'Not in the list ({len(M.barcodes()) - len(listed)})']),
            f\"S1_starsolo: {sorted(k for k in s if not k.startswith('_'))}; S1_alevinfry: {sorted(k for k in a if not k.startswith('_'))}\"))(
                p['colourings']['S1_starsolo'], p['colourings']['S1_alevinfry'], set(F.mc_listed(M.barcodes()))))(load(A[0])))" \
        "'Published list' and 'Published: cell type' offered where there is a list, each cell in its group" \
        "$PANEL"

    assert "report_js.card" \
        "((lambda c, listed: (c is not None and c[0]['y'][:2] == ['In the published list', 'Not in the list']
                              and c[0]['x'][0] + c[1]['x'][0] == len(listed)
                              and c[1]['x'][1] == len(M.barcodes()) - len(listed)
                              and c[0]['x'][1] == 0,
                              f\"kept {c[0]['x']}, excluded {c[1]['x']}\"))(
            load(A[0])['colourings']['S1_starsolo']['_published_card'], set(F.mc_listed(M.barcodes()))))" \
        "the card counts the listed cells and the others, every unlisted cell excluded" \
        "$PANEL"

    assert "report_js.cells" \
        "((lambda s: (lambda got, listed, doublets: (
            got == {b: r for b in M.barcodes()
                    for r in [(['doublet'] if b in doublets else []) + ([] if b in listed else ['not_published'])] if r}
            and s['samples']['S1_starsolo']['cell_rules']['only_published'] is True
            and s['samples']['S1_alevinfry']['cell_rules']['only_published'] is False
            and s['samples']['S1_alevinfry']['excluded_cells'] == {},
            f'{len(got)} cells excluded, {sum(\"not_published\" in r for r in got.values())} as not_published'))(
                s['samples']['S1_starsolo']['excluded_cells'], set(F.mc_listed(M.barcodes())), set(M.doublet_barcodes())))(
            load(A[0])))" \
        "every unlisted cell exported as 'not_published', with the doublets; the rule recorded, off without a list" \
        "$SELECTION"

    # ----------------------------------------------------------------------
    # The apply step drops what the page excluded
    # ----------------------------------------------------------------------
    step "apply.run" apply "$PYTHON" "$APPLY_TOOL" --cells_h5ad "$OUT/S1_starsolo_mc2_cells.h5ad" \
        --selection "$SELECTION" --sample_id S1_starsolo --outdir "$WORKDIR/final" --compression none
    assert "apply" \
        "((lambda a, s: (set(a.obs_names).isdisjoint(s['samples']['S1_starsolo']['excluded_cells'])
                         and bool(a.obs['in_published_list'].all()),
                         f'{a.n_obs} cells kept, all listed'))(read_h5ad(A[0]), load(A[1])))" \
        "the final object holds listed cells only" \
        "$WORKDIR/final/S1_starsolo_final.h5ad" "$SELECTION"
}

# --------------------------------------------------------------------------
# Nextflow: the pipeline's channels resolved on the 10x example, in both modes
# --------------------------------------------------------------------------

nextflow_cases() {
    if [[ "$SKIP_NEXTFLOW" -eq 1 ]]; then
        record SKIP "nextflow" "--no-nextflow"
        return 0
    fi
    if ! have_cmd nextflow; then
        record SKIP "nextflow" "nextflow not found"
        return 0
    fi
    local versions=()
    if [[ -n "$NXF_VERSIONS" ]]; then
        IFS=',' read -r -a versions <<<"$NXF_VERSIONS"
    else
        local fw="${NXF_HOME:-$HOME/.nextflow}/framework"
        [[ -d "$fw" ]] && mapfile -t versions < <(ls "$fw" | sort -V)
    fi
    if [[ ${#versions[@]} -eq 0 ]]; then
        record SKIP "nextflow" "no Nextflow version installed under \$NXF_HOME/framework"
        return 0
    fi

    local ex="$PROJECT_ROOT/examples/10x" nf="$WORKDIR/nextflow"
    mkdir -p "$nf"
    printf 'AAACCCAAGAAACACT-1\nAAACCCAAGAAACCAT-1\n' >"$nf/list.txt"
    local head="sample,fastq_cDNA,fastq_BC_UMI,expected_cells,published_barcodes"
    local row="spis_10x,$ex/test_data/spis_10x_R2.fastq.gz,$ex/test_data/spis_10x_R1.fastq.gz,30"
    printf '%s\n%s,list.txt\n' "$head" "$row" >"$nf/with_list.csv"
    printf '%s\n%s,\n' "$head" "$row" >"$nf/without_list.csv"
    printf '%s\n%s,missing_list.txt\n' "$head" "$row" >"$nf/missing_list.csv"

    local v
    for v in "${versions[@]}"; do
        if [[ ! -d "${NXF_HOME:-$HOME/.nextflow}/framework/$v" ]]; then
            record FAIL "nextflow.$v" "Nextflow $v is not installed (NXF_VER=$v nextflow -version installs it)"
            continue
        fi
        local run="$nf/$v"
        mkdir -p "$run"
        # preview MODE SHEET LOGNAME -- resolve the pipeline; the DAG names its processes
        preview() {
            (cd "$run" && env NXF_VER="$v" nextflow -q run "$PROJECT_ROOT/main.nf" -preview \
                -profile conda,test -c "$ex/conf/spis_10x_parameters.config" \
                --input "$nf/$2" --outdir "$run/out" --cellfilter_method "$1" --perform_metacells true \
                -with-dag "$run/dag_$3.mmd")
        }
        local mode
        for mode in second_derivative published_barcodes; do
            local log="$BCA_TEST_LOGDIR/published_barcodes_nextflow_${v}_${mode}.log"
            if run_logged "$log" preview "$mode" with_list.csv "$mode"; then
                local dag="$run/dag_$mode.mmd"
                local want_subset=0
                [[ "$mode" == published_barcodes ]] && want_subset=1
                if [[ "$(grep -c 'SUBSET_PUBLISHED_CELLS' "$dag" || true)" -ge "$want_subset" ]] \
                        && { [[ "$want_subset" -eq 1 ]] || ! grep -q 'SUBSET_PUBLISHED_CELLS' "$dag"; } \
                        && { [[ "$want_subset" -eq 0 ]] || ! grep -q 'FILTER_MATRICES' "$dag"; } \
                        && grep -q 'MTX_TO_H5AD' "$dag"; then
                    record PASS "nextflow.$v.$mode" "resolves; the cell call is $([[ $want_subset -eq 1 ]] && echo SUBSET_PUBLISHED_CELLS || echo FILTER_MATRICES)"
                else
                    record FAIL "nextflow.$v.$mode" "unexpected processes in $(basename "$dag")"
                fi
            else
                record FAIL "nextflow.$v.$mode" "-preview failed, see $(basename "$log")"
            fi
        done

        local log="$BCA_TEST_LOGDIR/published_barcodes_nextflow_${v}_without_list.log"
        if ! run_logged "$log" preview published_barcodes without_list.csv without_list \
                && grep -q "no list is given for: spis_10x" "$log"; then
            record PASS "nextflow.$v.without_list" "filter mode with a sample lacking a list stops, naming it"
        else
            record FAIL "nextflow.$v.without_list" "see $(basename "$log")"
        fi
        log="$BCA_TEST_LOGDIR/published_barcodes_nextflow_${v}_missing_list.log"
        if ! run_logged "$log" preview second_derivative missing_list.csv missing_list \
                && grep -q "'published_barcodes' = 'missing_list.txt' not found" "$log"; then
            record PASS "nextflow.$v.missing_list" "a list that does not exist stops the run, naming it"
        else
            record FAIL "nextflow.$v.missing_list" "see $(basename "$log")"
        fi
    done
}

if [[ "$HAVE_PYTHON" -eq 1 ]]; then
    python_cases
fi
nextflow_cases

finish_check
