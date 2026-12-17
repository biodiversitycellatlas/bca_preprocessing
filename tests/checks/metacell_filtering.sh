#!/usr/bin/env bash
# description: Check the metacell QC, the filtering report and the selection it exports, end to end
#
# The metacell filtering is a loop through a browser: run_metacells.py summarises each
# metacell, filtering_report.html turns the user's thresholds and lists into a
# selection, and apply_metacell_filter.py writes the matrices that selection asks for.
# Every link fails silently. A mito percentage computed after the mitochondrial genes
# were excluded reads 0 everywhere; an annotation lifted by position lands on the
# wrong cells; a selection applied to a regrouped sample keeps a plausible set of the
# wrong cells. None of it raises.
#
# tests/lib/make_metacell_fixture.py therefore plants the assignment (so Metacell2
# itself is not needed) and every number the report shows, and the cases assert on
# those values. Where a JavaScript runtime is available, the report's own script is
# run by tests/lib/report_harness.js to produce the selection, so the apply step is
# checked against what the page really exports.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

GENE_TABLE_TOOL="$PROJECT_ROOT/bin/build_gene_table.py"
SUMMARY_TOOL="$PROJECT_ROOT/bin/metacell_qc_summary.py"
RUN_TOOL="$PROJECT_ROOT/bin/run_metacells.py"
REPORT_TOOL="$PROJECT_ROOT/bin/generate_filtering_report.py"
APPLY_TOOL="$PROJECT_ROOT/bin/apply_metacell_filter.py"
TEMPLATE="$PROJECT_ROOT/bin/filtering_report.html"
FIXTURE_GEN="$TESTS_DIR/lib/make_metacell_fixture.py"
HARNESS="$TESTS_DIR/lib/report_harness.js"

PYTHON="${BCA_PYTHON:-}"
NODE="${BCA_NODE:-}"
KEEP=0

usage() {
    cat <<EOF
Usage: tests/run_tests.sh metacell_filtering [-- OPTIONS]
       tests/checks/metacell_filtering.sh [OPTIONS]

Validate the metacell summaries, the filtering report and the apply step.

Options:
  --python PATH   Python interpreter to use (default: \$BCA_PYTHON, else
                  python3, else python). Needs numpy, pandas, scipy, anndata.
  --node PATH     JavaScript runtime for the report's script (default: \$BCA_NODE,
                  else node). Without one the report_js cases are skipped and the
                  selection is built in Python instead.
  --keep          Keep the generated fixtures and outputs for inspection.
  -h, --help      Show this message.

Cases:
  help                  the tools start and print usage
  gene_table            mito by contig, rRNA by biotype, domains via transcript and
                        protein ids with versions stripped
  match_genes           gene id, gene name and alevin-fry's cut id all match
  summary_qc            pooled mito %, doublet % and the mean alpha_hat per metacell
  summary_cells         the per-cell arrays the cell level filters on, in obs order
  summary_tau           gene specificity over the real metacells
  summary_expression    the markers' metacell profiles, in CP10k
  summary_modes         doublet % is null, not 0, when calls are absent or removed
  cells_h5ad            the per-cell annotations and CellSweep's layer carried by barcode
  fingerprint           the fingerprint is stable and stored with the cells
  report_escape         every JSON block parses; no gene name can close the script
  report_template       a filled report is refused as the template, and the report is
                        never written over its (symlinked) template
  report_payload        one shared gene universe; featureCounts as percentages,
                        called cells preferred, borrowed from STARsolo for alevin-fry;
                        per-cell reads and saturation from CellReads.stats
  report                featureCounts falls back to whole BAM, ignores legacy rows,
                        and pairs GeneExt runs; a CellReads.stats of other barcodes is unused
  report_js             the page's own filtering at the cell, metacell and gene levels
                        yields the expected selection and survives a download -> load
                        round trip
  apply_keep            exactly the kept metacells' cells less the excluded cells,
                        counts unchanged
  apply_genes           listed and unexpressed genes dropped, or flagged
  apply_guards          a stale fingerprint, unknown metacell or cell, or absent sample fails
  mc2_smoke             Metacell2 groups the fixture, deterministically (needs metacells)
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --python)  PYTHON="${2:?--python needs a value}"; shift 2 ;;
        --node)    NODE="${2:?--node needs a value}"; shift 2 ;;
        --keep)    KEEP=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

# --------------------------------------------------------------------------
# Pre-flight
# --------------------------------------------------------------------------

log_header "metacell_filtering"

if [[ -z "$PYTHON" ]]; then
    if have_cmd python3; then PYTHON="python3"
    elif have_cmd python; then PYTHON="python"
    fi
fi

if [[ -z "$PYTHON" ]] || ! "$PYTHON" -c 'import sys; sys.exit(0)' >/dev/null 2>&1; then
    record SKIP "python" "no usable python interpreter found"
    finish_check
    exit 0
fi

if ! "$PYTHON" -c 'import numpy, pandas, scipy, anndata, h5py' >/dev/null 2>&1; then
    record SKIP "python" "numpy, pandas, scipy, anndata and h5py are needed"
    finish_check
    exit 0
fi

if [[ -z "$NODE" ]] && have_cmd node; then NODE="node"; fi
HAVE_NODE=0
[[ -n "$NODE" ]] && "$NODE" -e 'process.exit(0)' >/dev/null 2>&1 && HAVE_NODE=1

WORKDIR="$BCA_TEST_LOGDIR/metacell_filtering"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

# assert NAME PYTHON_EXPR DETAIL [PATH...]
#
# As in annotated_h5ad.sh: PYTHON_EXPR yields (ok, message), with the fixture module
# and bin/ importable, and paths passed as A[0], A[1], ... so a Windows interpreter
# under Git Bash receives them converted.
assert() {
    local name="$1" expr="$2" detail="${3:-}"; shift 3 || shift $#
    local out
    if out="$("$PYTHON" -c "
import sys, json
LIB, BIN, W, A = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
sys.path.insert(0, LIB)
sys.path.insert(0, BIN)
import numpy as np, pandas as pd
import metacell_qc_summary as qcs
import make_metacell_fixture as F

def load(path):
    with open(path, encoding='utf-8') as fh:
        return json.load(fh)

def read_h5ad(path):
    import anndata as ad
    return ad.read_h5ad(path)

def dense(m):
    return np.asarray(m.todense()) if hasattr(m, 'todense') else np.asarray(m)

def mc(summary, group):
    return next(r for r in summary['metacells'] if r['id'] == group)

def close(a, b, tol=1e-3):
    return a is not None and b is not None and abs(a - b) <= tol

ok, msg = ($expr)
print(('PASS' if ok else 'FAIL') + '\t' + str(msg))
" "$TESTS_DIR/lib" "$PROJECT_ROOT/bin" "$WORKDIR" "$@" 2>&1)"; then
        local status="${out%%$'\t'*}" msg="${out#*$'\t'}"
        if [[ "$status" == "PASS" ]]; then
            record PASS "$name" "${detail:-$msg}"
        else
            record FAIL "$name" "$msg"
        fi
    else
        record FAIL "$name" "assertion crashed: $(printf '%s' "$out" | tail -3 | tr '\n' ' ')"
    fi
}

# step NAME LOG COMMAND... -- run a tool; a failure ends the check, since every later
# case reads what it wrote.
step() {
    local name="$1" logname="$2"; shift 2
    if run_logged "$BCA_TEST_LOGDIR/metacell_filtering_${logname}.log" "$@"; then
        return 0
    fi
    record FAIL "$name" "see metacell_filtering_${logname}.log"
    tail_log "$BCA_TEST_LOGDIR/metacell_filtering_${logname}.log"
    finish_check
    exit 1
}

# --------------------------------------------------------------------------
# Case: help
# --------------------------------------------------------------------------

HELP_OK=1
for tool in "$GENE_TABLE_TOOL" "$SUMMARY_TOOL" "$RUN_TOOL" "$REPORT_TOOL" "$APPLY_TOOL"; do
    name="$(basename "$tool")"
    if ! run_logged "$BCA_TEST_LOGDIR/metacell_filtering_help_$(slugify "$name").log" "$PYTHON" "$tool" --help; then
        record FAIL "help.$name" "--help failed"
        HELP_OK=0
    fi
done
if [[ "$HELP_OK" -eq 1 ]]; then
    record PASS "help" "5 tools print usage"
else
    finish_check
    exit 1
fi

# --------------------------------------------------------------------------
# Fixture and the gene table
# --------------------------------------------------------------------------

FIX="$WORKDIR/fixture"
step "fixture" fixture "$PYTHON" "$FIXTURE_GEN" "$FIX"
record PASS "fixture" "planted assignment, raw object, GTF and domain annotation written"

step "gene_table.run" gene_table "$PYTHON" "$GENE_TABLE_TOOL" \
    --gtf "$FIX/genes.gtf" --mt_contig chrM MT --rrna_pattern rRNA \
    --annotation "$FIX/pfam.tsv" --annotation_id_col query --annotation_pfam_col PFAMs \
    --output "$WORKDIR/gene_table.tsv" --stats "$WORKDIR/gene_table_stats.json"

assert "gene_table.flags" \
    "((lambda t: (sorted(t.gene_id[t.is_mito]) == sorted(F.MITO_GENES) and list(t.gene_id[t.is_rrna]) == F.RRNA_GENES
                  and list(t.gene_id) == F.GENE_IDS,
                  f'mito {list(t.gene_id[t.is_mito])}, rRNA {list(t.gene_id[t.is_rrna])}'))(qcs.load_gene_table(A[0])))" \
    "chrM genes are mitochondrial, the rRNA biotype is rRNA, GTF order kept" \
    "$WORKDIR/gene_table.tsv"

assert "gene_table.domains" \
    "((lambda t: ({g: d for g, d in zip(t.gene_id, t.pfam) if d} == F.EXPECTED_DOMAINS,
                  f\"domains {({g: d for g, d in zip(t.gene_id, t.pfam) if d})}\"))(qcs.load_gene_table(A[0])))" \
    "a versioned transcript key and a protein key resolve; PF00125.27 -> PF00125" \
    "$WORKDIR/gene_table.tsv"

assert "gene_table.stats" \
    "((lambda s: (s['annotation_rows'] == 4 and s['annotation_rows_resolved'] == 3
                  and s['unresolved_examples'] == ['UNKNOWN_KEY'] and s['n_mito'] == 2,
                  f\"{s['annotation_rows_resolved']} / {s['annotation_rows']} rows resolved\"))(load(A[0])))" \
    "the unresolvable key is counted and named" \
    "$WORKDIR/gene_table_stats.json"

# The annotation formats taken as they come, with the default column arguments:
# header-less TSVs (id, [name,] domain architecture), eggNOG-mapper with its '##'
# preamble and footer, raw pfam_scan.pl output
for annot in annot_headerless3.tsv annot_headerless2.tsv annot_emapper.tsv annot_pfamscan.txt; do
    stem="${annot%.*}"
    step "gene_table.$stem.run" "gene_table_$stem" "$PYTHON" "$GENE_TABLE_TOOL" \
        --gtf "$FIX/genes.gtf" --mt_contig chrM MT --annotation "$FIX/$annot" \
        --output "$WORKDIR/gene_table_$stem.tsv" --stats "$WORKDIR/gene_table_$stem.json"
    assert "gene_table.$stem" \
        "((lambda t, s, c: (s['annotation_format'] == c['format']
                            and {g: d for g, d in zip(t.gene_id, t.pfam) if d} == c['domains']
                            and {g: n for g, n in zip(t.gene_id, t.annot_name) if n} == c['names']
                            and (s['annotation_rows'], s['annotation_rows_resolved']) == c['rows']
                            and list(t.gene_name) == [g[1] for g in F.GENES],
                            f\"{s['annotation_format']}: domains {({g: d for g, d in zip(t.gene_id, t.pfam) if d})}, \"
                            f\"names {({g: n for g, n in zip(t.gene_id, t.annot_name) if n})}, \"
                            f\"{s['annotation_rows_resolved']} / {s['annotation_rows']} rows\"))(
            qcs.load_gene_table(A[0]), load(A[1]), F.ANNOTATION_FORMAT_CASES['$annot']))" \
        "detected as $(printf '%s' "$annot" | sed -E 's/annot_([a-z]+)[0-9]?\..*/\1/'); domains, annotation names and row counts as planted, GTF names untouched" \
        "$WORKDIR/gene_table_$stem.tsv" "$WORKDIR/gene_table_$stem.json"
done

# The report shows the annotation's name where there is one, the GTF's otherwise
assert "gene_table.display_names" \
    "((lambda n: (list(n[:4]) == ['ACTB', 'Gapdh', 'RPL3', 'H2AZ1'], f'names {list(n[:4])}'))(
        qcs.display_names(qcs.gene_info(F.GENE_IDS, qcs.load_gene_table(A[0]))[0])))" \
    "annotation names first, GTF names for the rest" \
    "$WORKDIR/gene_table_annot_headerless3.tsv"

# A forced format whose columns the file lacks fails instead of reading no domains
if run_logged "$BCA_TEST_LOGDIR/metacell_filtering_gene_table_badcol.log" "$PYTHON" "$GENE_TABLE_TOOL" \
        --gtf "$FIX/genes.gtf" --annotation "$FIX/annot_emapper.tsv" --annotation_format table \
        --output "$WORKDIR/gene_table_badcol.tsv" --stats "$WORKDIR/gene_table_badcol.json" \
    || ! grep -q "Column 'gene_id' not found" "$BCA_TEST_LOGDIR/metacell_filtering_gene_table_badcol.log"; then
    record FAIL "gene_table.missing_column" "a 'table' read of a file without a gene_id column did not fail on it"
else
    record PASS "gene_table.missing_column" "a 'table' read without the id column fails, naming it"
fi

# An annotation made for another gene set matches no id at all: that fails, naming ids of
# both, instead of a report whose PFAM panel just says no annotation was given
printf 'Acrmil_XM_029323402.2\t\tLipase_3/\nAcrmil_XM_029323403.2\tKLHL20\tBTB/BACK/TLD/\n' > "$WORKDIR/annot_other_geneset.tsv"
if run_logged "$BCA_TEST_LOGDIR/metacell_filtering_gene_table_nomatch.log" "$PYTHON" "$GENE_TABLE_TOOL" \
        --gtf "$FIX/genes.gtf" --annotation "$WORKDIR/annot_other_geneset.tsv" \
        --output "$WORKDIR/gene_table_nomatch.tsv" --stats "$WORKDIR/gene_table_nomatch.json" \
    || ! grep -q "None of the 2 ids of the domain annotation .*Acrmil_XM_029323402.2.* of .*genes.gtf (e.g. GENE001" \
            "$BCA_TEST_LOGDIR/metacell_filtering_gene_table_nomatch.log"; then
    record FAIL "gene_table.no_match" "an annotation matching no GTF id did not fail with ids of both"
else
    record PASS "gene_table.no_match" "an annotation matching no GTF id fails, naming ids of the annotation and the GTF"
fi

# alevin-fry's ids are the GTF id cut at its first '-'; a name-only axis matches by name
assert "match_genes" \
    "((lambda r: (list(r[0]) == [0, 1, 4, -1] and r[1]['gene_id'] == 1 and r[1]['gene_name'] == 1
                  and r[1]['cut_id'] == 1 and r[1]['unmatched'] == 1,
                  f'rows {list(r[0])}, {r[1]}'))(
        qcs.match_genes(['GENE001', 'Gapdh', 'LOC5', 'NOT_A_GENE'], qcs.load_gene_table(A[0]))))" \
    "gene id, then gene name, then the cut id" \
    "$WORKDIR/gene_table.tsv"

# --------------------------------------------------------------------------
# run_metacells.py on the planted assignment
# --------------------------------------------------------------------------

OUT="$WORKDIR/mc"
mkdir -p "$OUT"
for sid in S1_starsolo S1_alevinfry; do
    step "run_metacells.$sid" "run_$sid" "$PYTHON" "$RUN_TOOL" \
        --cells_h5ad "$FIX/cells_cs.h5ad" \
        --gene_table "$WORKDIR/gene_table.tsv" --sample_id "$sid" --mapping_method fixture \
        --prefix "$OUT/$sid" --metacell_obs_col mc_truth --compression none
done
step "run_metacells.removed" run_removed "$PYTHON" "$RUN_TOOL" \
    --cells_h5ad "$FIX/cells.h5ad" --gene_table "$WORKDIR/gene_table.tsv" --sample_id S1_removed \
    --prefix "$OUT/S1_removed" --metacell_obs_col mc_truth --doublets_removed --compression none
step "run_metacells.absent" run_absent "$PYTHON" "$RUN_TOOL" \
    --cells_h5ad "$FIX/cells_nodoublets.h5ad" --gene_table "$WORKDIR/gene_table.tsv" --sample_id S1_absent \
    --prefix "$OUT/S1_absent" --metacell_obs_col mc_truth --compression none
record PASS "run_metacells" "summaries and h5ads written for four samples"

SUMMARY="$OUT/S1_starsolo_mc_summary.json"

# Pooled over the group's UMIs, on the full matrix -- not after excluding mito genes
assert "summary_qc.mito" \
    "((lambda s: (all(close(mc(s, g)['mito_pct'], F.expected_mito_pct(g)) for g in F.PROFILES),
                  {g: mc(s, g)['mito_pct'] for g in F.PROFILES}))(load(A[0])))" \
    "pooled mito % per group equals the planted profile" \
    "$SUMMARY"

assert "summary_qc.doublets" \
    "((lambda s: (all(close(mc(s, g)['doublet_pct'], F.expected_doublet_pct(g)) for g in F.PROFILES)
                  and s['sample']['doublet_mode'] == 'annotated',
                  {g: mc(s, g)['doublet_pct'] for g in F.PROFILES}))(load(A[0])))" \
    "doublet % per group equals the planted calls" \
    "$SUMMARY"

# alpha_hat comes with the cell-called object, as MTX_TO_H5AD writes it
assert "summary_qc.ambient" \
    "((lambda s: (all(close(mc(s, g)['alpha_hat_mean'], F.ALPHA[g], 1e-9) for g in F.PROFILES)
                  and s['sample']['ambient_available'],
                  {g: mc(s, g)['alpha_hat_mean'] for g in F.PROFILES}))(load(A[0])))" \
    "alpha_hat carried from the cell-called object" \
    "$SUMMARY"

assert "summary_qc.groups" \
    "((lambda s: ([r['id'] for r in s['metacells']] == F.GROUPS + ['__outliers__', '__excluded__']
                  and [r['pseudo'] for r in s['metacells']] == [False] * 3 + [True] * 2
                  and s['sample']['n_metacells'] == 3
                  and [r['n_cells'] for r in s['metacells']] == [F.group_sizes()[g] for g in F.PROFILES],
                  [r['id'] for r in s['metacells']]))(load(A[0])))" \
    "real metacells in order, pseudo-groups last and flagged" \
    "$SUMMARY"

assert "summary_qc.markers" \
    "((lambda s: (mc(s, 'M0.1')['markers'][0] == 'Actb' and not any(m.startswith('mt-') for r in s['metacells'] for m in r['markers']),
                  {r['id']: r['markers'] for r in s['metacells'] if not r['pseudo']}))(load(A[0])))" \
    "the most enriched gene leads; mitochondrial genes are never markers" \
    "$SUMMARY"

# Over the median metacell, every gene eligible; the pseudo-groups have none
assert "summary_qc.enrichment" \
    "((lambda s, e: (all(close(mc(s, g)['max_lfc'], e[g][0]) and mc(s, g)['n_genes_lfc1'] == e[g][1] for g in F.GROUPS)
                     and all(mc(s, g)['max_lfc'] is None and mc(s, g)['n_genes_lfc1'] is None for g in ('__outliers__', '__excluded__')),
                     {g: (mc(s, g)['max_lfc'], mc(s, g)['n_genes_lfc1'], e.get(g)) for g in F.PROFILES}))(load(A[0]), F.expected_enrichment()))" \
    "max log2 FC and genes above log2 FC 1 per metacell equal the dense computation" \
    "$SUMMARY"

# The per-cell arrays the cell level filters on, in obs order, each cell pointing at its group
assert "summary_cells" \
    "((lambda s: (lambda c, X: (
        c['barcodes'] == F.barcodes()
        and [s['metacells'][g]['id'] for g in c['group']] == F.groups()
        and np.allclose(c['umis'], X.sum(axis=1)) and c['n_genes'] == list((X > 0).sum(axis=1))
        and np.allclose(c['mito_umis'], X[:, [F.GENE_IDS.index(g) for g in F.MITO_GENES]].sum(axis=1))
        and np.allclose(c['rrna_umis'], X[:, [F.GENE_IDS.index(g) for g in F.RRNA_GENES]].sum(axis=1))
        and c['doublet'] == [int(d == 'doublet') for d in F.doublet_status()]
        and np.allclose(c['alpha'], F.alpha_hat()) and s['schema_version'] == 1,
        f\"{len(c['barcodes'])} cells, {sum(c['doublet'])} doublets\"))(s['cells'], F.counts()))(load(A[0])))" \
    "barcodes, groups, UMIs, genes, mito and rRNA UMIs, doublet calls and alpha per cell" \
    "$SUMMARY"

# Each doublet tool's own call (as bits) and score, and the consensus rule they were combined by
assert "summary_cells.callers" \
    "((lambda s: (s['cells']['doublet_callers'] == F.doublet_callers()
                  and np.allclose(s['cells']['scrublet_score'], F.scrublet_score())
                  and np.allclose(s['cells']['scdblfinder_score'], F.scdblfinder_score())
                  and s['sample']['doublet_method'] == 'AnySinglet',
                  f\"callers {s['cells']['doublet_callers']}\"))(load(A[0])))" \
    "which tools called each cell, their scores, and the consensus method" \
    "$SUMMARY"

# Specificity over the real metacells: GENE011 lies in one metacell only (tau 1), the
# silent gene has none
assert "summary_tau" \
    "((lambda s: (lambda t, e: (
        all((a is None and b is None) or close(a, b) for a, b in zip(t, e))
        and t[F.GENE_IDS.index(F.LOW_GENE)] == 1.0 and t[F.GENE_IDS.index(F.ZERO_GENE)] is None,
        dict(zip(F.GENE_IDS, t))))(s['genes']['tau'], F.expected_tau()))(load(A[0])))" \
    "tau from log1p(CP10k) of the real metacells; 1 for a one-metacell gene, null for a silent one" \
    "$SUMMARY"

# Every marker has a metacell profile, over real metacells only: log1p(CP10k) as a
# percentage of the gene's peak, so to 0.5 % of log1p(peak)
assert "summary_expression" \
    "((lambda s: (lambda e, X: (lambda cp: (
        {F.GENES[j][1] or F.GENE_IDS[j] for j in e['genes']} >= {m for r in s['metacells'] for m in r['markers']}
        and [s['metacells'][i]['id'] for i in e['mc']] == F.GROUPS
        and all(len(q) == len(e['mc']) and max(q) == 100 for q in e['q'])
        and all(abs(q / 100 * np.log1p(e['max'][k]) - np.log1p(cp[g][j])) <= 0.005 * np.log1p(e['max'][k]) + 1e-3
                for k, j in enumerate(e['genes']) for g, q in zip(F.GROUPS, e['q'][k])),
        f\"{len(e['genes'])} genes profiled\"))(
            {g: 1e4 * X[[i for i, x in enumerate(F.groups()) if x == g]].sum(axis=0)
                / X[[i for i, x in enumerate(F.groups()) if x == g]].sum() for g in F.GROUPS}))(
        s['expression'], F.counts()))(load(A[0])))" \
    "the markers' profiles, real metacells only, CP10k on a log1p scale of each gene's peak" \
    "$SUMMARY"

assert "summary_modes" \
    "((lambda r, a: (r['sample']['doublet_mode'] == 'removed' and a['sample']['doublet_mode'] == 'absent'
                     and all(x['doublet_pct'] is None for x in r['metacells'] + a['metacells'])
                     and not r['sample']['ambient_available'],
                     f\"{r['sample']['doublet_mode']} / {a['sample']['doublet_mode']}\"))(load(A[0]), load(A[1])))" \
    "removed and absent calls give null, never 0 %" \
    "$OUT/S1_removed_mc_summary.json" "$OUT/S1_absent_mc_summary.json"

assert "cells_h5ad" \
    "((lambda a: (list(a.obs['metacell'].astype(str)) == F.groups()
                  and np.allclose(a.obs['alpha_hat'].to_numpy(dtype=float), F.alpha_hat())
                  and np.array_equal(dense(a.layers['cellsweep']), F.denoised(F.counts()))
                  and np.array_equal(dense(a.X), F.counts())
                  and np.allclose(a.obs['pct_mito'], F.expected_cell_mito_pct())
                  and list(a.var['is_mito']) == [g in F.MITO_GENES for g in F.GENE_IDS],
                  'obs, layer and var follow the barcode and gene'))(read_h5ad(A[0])))" \
    "X raw, CellSweep's layer and QC on their own cells" \
    "$OUT/S1_starsolo_mc2_cells.h5ad"

# The matrix's symbols survive, the gene table fills only the blank, and the one name
# the two disagree on is reported rather than silently replaced
assert "gene_names" \
    "((lambda a, log: (list(a.var['gene_name']) == F.expected_names()
                       and '1 filled from the gene table, 1 named differently' in log
                       and 'GENE004: H2a.z / H2a' in log,
                       f\"var gene_name {list(a.var['gene_name'])}\"))(
        read_h5ad(A[0]), open(A[1]).read()))" \
    "the matrix's names kept, blanks filled, the disagreement logged" \
    "$OUT/S1_starsolo_mc2_cells.h5ad" "$BCA_TEST_LOGDIR/metacell_filtering_run_S1_starsolo.log"

assert "fingerprint" \
    "((lambda a, s, s2: (a.uns['mc_fingerprint'] == s['sample']['fingerprint'] == s2['sample']['fingerprint']
                         == qcs.fingerprint(a.obs_names[::-1], a.obs['metacell'].astype(str)[::-1], a.var_names)
                         and qcs.fingerprint(F.barcodes(), ['M1.2'] + F.groups()[1:], F.GENE_IDS) != s['sample']['fingerprint'],
                         s['sample']['fingerprint'][:23]))(read_h5ad(A[0]), load(A[1]), load(A[2])))" \
    "order-independent, stored with the cells, changed by one reassigned cell" \
    "$OUT/S1_starsolo_mc2_cells.h5ad" "$SUMMARY" "$OUT/S1_alevinfry_mc_summary.json"

# --------------------------------------------------------------------------
# The report
# --------------------------------------------------------------------------

REPORT="$WORKDIR/filtering_report.html"
step "report.run" report "$PYTHON" "$REPORT_TOOL" \
    --template "$TEMPLATE" \
    --summaries "$OUT/S1_starsolo_mc_summary.json" "$OUT/S1_alevinfry_mc_summary.json" \
    --mt_rrna_metrics "$FIX/S1_starsolo_mt_rrna_metrics.txt" \
    --antisense_metrics "$FIX/S1_starsolo_antisense_metrics.txt" \
    --cellreads_stats "S1_starsolo=$FIX/S1_starsolo_CellReads.stats" \
    --barcode_reads "S1_starsolo=$FIX/S1_starsolo_barcode_reads.tsv.gz" \
    --max_mito_pct 20 --max_doublet_pct 50 --min_gene_umis 2 \
    --pfam_presets '^Ribosomal;^PF00125' --version test \
    --gene_table_stats "$WORKDIR/gene_table_stats.json" \
    --logo "$PROJECT_ROOT/assets/bca_logo.svg" --output "$REPORT"

# The gene table's statistics travel with the report, so it can say why a sample has no domains
assert "report_annotation" \
    "((lambda a: (a is not None and a['annotation'] == 'pfam.tsv' and a['annotation_rows'] == 4
                  and a['annotation_rows_resolved'] == 3 and a['unresolved_examples'] == ['UNKNOWN_KEY']
                  and a['gtf_id_examples'][0] == F.GENE_IDS[0],
                  f'annotation {a}'))(json.loads(__import__('re').search(
        r'<script id=\"report-data\" type=\"application/json\">(.*?)</script>',
        open(A[0], encoding='utf-8').read(), __import__('re').S).group(1))['annotation']))" \
    "the payload carries the annotation's file name, row counts and example ids" \
    "$REPORT"

assert "report_escape" \
    "((lambda html: (lambda blocks: (
        len(blocks) == 1 and all(json.loads(b) is not None for b in blocks)
        and '<script>alert' not in html and html.count('</script>') == 3
        and '__REPORT_DATA_PLACEHOLDER__' in json.loads(blocks[0])['universes'][0]['names']
        and 'class=\"logo\"' in html and 'src=\"data:image/svg+xml;base64,' in html
        and '__LOGO_PLACEHOLDER__' not in html,
        f'{len(blocks)} JSON block, logo inlined, {len(html)} bytes'))(
            __import__('re').findall(r'<script id=\"report-data\" type=\"application/json\">(.*?)</script>', html, __import__('re').S)))(
        open(A[0], encoding='utf-8').read()))" \
    "the payload parses, the logo is inlined; neither the script name nor the placeholder name broke out" \
    "$REPORT"

# The module once staged the template under the report's own name, so the report was
# written through the symlink over bin/filtering_report.html, and every later run
# silently re-published the first run's report. Both halves are refused now.
TEMPLATE_OK=1
set +e
run_logged "$BCA_TEST_LOGDIR/metacell_filtering_template_filled.log" "$PYTHON" "$REPORT_TOOL" \
    --template "$REPORT" --output "$WORKDIR/refilled.html"
rc=$?
set -e
if [[ "$rc" -eq 0 || -e "$WORKDIR/refilled.html" ]]; then
    record FAIL "report_template.filled" "a filled report was accepted as the template (exit $rc)"
    TEMPLATE_OK=0
fi
mkdir -p "$WORKDIR/tmpl" "$WORKDIR/stage"
cp "$TEMPLATE" "$WORKDIR/tmpl/filtering_report.html"
TEMPLATE_DETAIL="a filled report is refused as the template"
if ln -s "$WORKDIR/tmpl/filtering_report.html" "$WORKDIR/stage/filtering_report.html" 2>/dev/null \
        && [[ -L "$WORKDIR/stage/filtering_report.html" ]]; then
    set +e
    run_logged "$BCA_TEST_LOGDIR/metacell_filtering_template_self.log" "$PYTHON" "$REPORT_TOOL" \
        --template "$WORKDIR/stage/filtering_report.html" --output "$WORKDIR/stage/filtering_report.html"
    rc=$?
    set -e
    if [[ "$rc" -eq 0 ]] || ! cmp -s "$TEMPLATE" "$WORKDIR/tmpl/filtering_report.html"; then
        record FAIL "report_template.self" "the report was written over its symlinked template (exit $rc)"
        TEMPLATE_OK=0
    fi
    TEMPLATE_DETAIL+="; writing over a symlinked template is refused"
else
    TEMPLATE_DETAIL+="; symlinks unavailable, the self-overwrite case is not run"
fi
[[ "$TEMPLATE_OK" -eq 1 ]] && record PASS "report_template" "$TEMPLATE_DETAIL"

PAYLOAD_EXPR="json.loads(__import__('re').search(r'<script id=\"report-data\" type=\"application/json\">(.*?)</script>', open(A[0], encoding='utf-8').read(), __import__('re').S).group(1))"

assert "report_payload.universe" \
    "((lambda p: (len(p['universes']) == 1 and [s['universe'] for s in p['samples']] == [0, 0]
                  and F.ZERO_GENE not in p['universes'][0]['ids'] and p['universes'][0]['n_unexpressed'] == 1
                  and sorted(p['domains']) == ['PF00125', 'Ribosomal_L3'],
                  f\"{len(p['universes'])} universe of {len(p['universes'][0]['ids'])} genes\"))($PAYLOAD_EXPR))" \
    "both samples share one gene axis; the silent gene is left out" \
    "$REPORT"

assert "report_payload.featurecounts" \
    "((lambda p: (lambda fc: (
        close(fc['S1_starsolo']['mt_reads_pct'], 100 * F.FC_MT_FRACTION)
        and close(fc['S1_starsolo']['rrna_reads_pct'], 100 * F.FC_RRNA_FRACTION)
        and close(fc['S1_starsolo']['antisense_pct'], 100 * F.FC_ANTISENSE_FRACTION)
        and fc['S1_starsolo']['mt_reads_scope'] == 'called cells'
        and fc['S1_starsolo']['rrna_reads_scope'] == 'called cells'
        and not fc['S1_starsolo']['from_other_mapper']
        and fc['S1_alevinfry']['source_id'] == 'S1_starsolo' and fc['S1_alevinfry']['from_other_mapper'],
        fc))({s['id']: s['featurecounts'] for s in p['samples']}))($PAYLOAD_EXPR))" \
    "fractions shown as %, called cells preferred, alevin-fry labelled as borrowing STARsolo's" \
    "$REPORT"

# Each cell's reads and saturation from STARsolo's CellReads.stats, joined by barcode; the
# alevin-fry run of the same sample borrows them, labelled so
assert "report_payload.cell_reads" \
    "((lambda p: (lambda c: (
        c['S1_starsolo']['reads'] == F.cell_reads() and c['S1_starsolo']['reads_source'] == 'S1_starsolo'
        and all(close(sat, 1 - u / r, 1e-4) for sat, u, r in zip(c['S1_starsolo']['saturation'], c['S1_starsolo']['umis'], F.cell_reads()))
        and c['S1_alevinfry']['reads'] == F.cell_reads() and c['S1_alevinfry']['reads_source'] == 'S1_starsolo'
        and c['S1_starsolo']['barcodes'] == F.barcodes(),
        f\"{len(c['S1_starsolo']['reads'])} cells with reads\"))({s['id']: s['cells'] for s in p['samples']}))($PAYLOAD_EXPR))" \
    "reads per cell, saturation 1 - UMIs / reads; borrowed by the alevin-fry run" \
    "$REPORT"

# The raw barcodes behind the "UMIs per cell" card: every barcode of the CellReads.stats with
# a UMI, empty droplets too, binned on log10 UMIs; the not-in-passlist row left out
assert "report_payload.raw_umi_hist" \
    "((lambda p: (lambda c: (lambda h: (
        h['n_barcodes'] == len(F.barcodes()) + F.N_EMPTY and sum(h['counts']) == h['n_barcodes']
        and h['counts'][0] == F.N_EMPTY + sum(1 for row in F.counts() if row.sum() == 1)
        and h['source'] == 'S1_starsolo' and c['S1_alevinfry']['raw_umi_hist']['n_barcodes'] == h['n_barcodes'],
        {k: h[k] for k in ('n_barcodes', 'source', 'step')}))(c['S1_starsolo']['raw_umi_hist']))(
        {s['id']: s['cells'] for s in p['samples']}))($PAYLOAD_EXPR))" \
    "every raw barcode with a UMI binned, empty droplets in the first bin; borrowed by the alevin-fry run" \
    "$REPORT"

# Each cell's place on the metacells' UMAP (project_cells): with the planted groups far apart,
# every grouped cell lands nearest its own metacell, and every cell is placed
assert "project_cells" \
    "((lambda X, g: (lambda order: (lambda c: (lambda xy: (
        np.isfinite(xy).all()
        and all(min(c, key=lambda k: (xy[i, 0] - c[k][0]) ** 2 + (xy[i, 1] - c[k][1]) ** 2) == g[i]
                for i in range(len(g)) if g[i] in c),
        f'{int(np.isfinite(xy).all(axis=1).sum())} of {len(g)} cells placed'))(
        qcs.project_cells(X, g, order, qcs.group_indicator(g, order) @ X,
                          pd.DataFrame({'x': [c[k][0] for k in F.GROUPS], 'y': [c[k][1] for k in F.GROUPS]}, index=F.GROUPS),
                          np.ones(X.shape[1], bool))))(
        dict(zip(F.GROUPS, [(0, 0), (10, 0), (0, 10)]))))(qcs.group_order(g)))(
        __import__('scipy.sparse').sparse.csr_matrix(F.counts()), np.asarray(F.groups(), dtype=object)))" \
    "each cell placed among the metacells most like it, nearest its own" \
    ""

# Each cell's mapped, mtDNA and rRNA reads from CALC_READ_METRICS' barcode reads, joined by
# barcode: the only source of a cell's rRNA share, as rRNA regions are never counted genes.
# The alevin-fry run borrows them as it borrows the reads.
assert "report_payload.cell_mt_rrna" \
    "((lambda p: (lambda c: (
        [list(t) for t in zip(c['S1_starsolo']['mapped_reads'], c['S1_starsolo']['mt_reads'], c['S1_starsolo']['rrna_reads'])]
            == [list(t) for t in F.cell_mt_rrna_reads()]
        and c['S1_starsolo']['mt_rrna_source'] == 'S1_starsolo'
        and c['S1_alevinfry']['rrna_reads'] == c['S1_starsolo']['rrna_reads']
        and c['S1_alevinfry']['mt_rrna_source'] == 'S1_starsolo'
        and p['reference']['mt_contig'] is not None and 'gtf_contigs' in p['reference'],
        f\"{len(c['S1_starsolo']['rrna_reads'])} cells with rRNA reads\"))({s['id']: s['cells'] for s in p['samples']}))($PAYLOAD_EXPR))" \
    "mapped, mtDNA and rRNA reads per cell, borrowed by the alevin-fry run; the gene table's mt_contig carried" \
    "$REPORT"

# A pooled group's cells are looked up in their own member's barcode reads, under the
# barcode without the '<sample>:' prefix; a member without a file leaves its cells None
assert "report.group_mt_rrna" \
    "((lambda g: (lambda r: (r[0] == [F.cell_mt_rrna_reads()[0][0], None, F.cell_mt_rrna_reads()[1][0]]
                            and r[2][1] is None and r[3] == 'S1_starsolo', str(r)))(
        (__import__('logging').disable(__import__('logging').CRITICAL),
         g.group_cell_mt_rrna([{'id': 'S1_starsolo'}, {'id': 'S2_starsolo'}],
                              ['S1:' + F.barcodes()[0], 'S2:X', 'S1:' + F.barcodes()[1]], [0, 1, 0],
                              {'S1_starsolo': A[0]}, {}))[1]))(
        __import__('generate_filtering_report')))" \
    "each member's cells in its own file; a member without one stays None" \
    "$FIX/S1_starsolo_barcode_reads.tsv.gz"

# A CellReads.stats holding too few of a sample's cells names barcodes another way: unused.
# The tool logs to stdout, which would land before the verdict, so logging is off here.
assert "report.cell_reads_match" \
    "((lambda g: (lambda r: (r == (None, None, None), str(r)))(
        (__import__('logging').disable(__import__('logging').CRITICAL),
         g.cell_reads_for('S1_starsolo', ['BC0000', 'AAAC-1', 'AAAG-1'], {'S1_starsolo': A[0]}, {}))[1]))(
        __import__('generate_filtering_report')))" \
    "below 90 % of the cells found, no per-cell reads" \
    "$FIX/S1_starsolo_CellReads.stats"

# Without called-cell rows the whole-BAM value is shown and labelled so. A file from
# an earlier version is not read at all: its mtDNA row counted alignment records and
# its rRNA row had another denominator, so showing them under the new label would mislead
assert "report.featurecounts_scope" \
    "((lambda g: (lambda cells, bam: (
        g.pick_scoped({bam: '0.0100'}, cells, bam) == (1.0, 'whole BAM')
        and g.pick_scoped({cells: 'N/A', bam: '0.0200'}, cells, bam) == (2.0, 'whole BAM')
        and g.pick_scoped({'Percentage of mtDNA reads (of mapped reads)': '0.5',
                           'Percentage of rRNA reads (of uniquely mapped reads)': '0.5'}, cells, bam) == (None, None),
        'whole-BAM fallback labelled; legacy rows ignored'))(*g.FC_KEYS['mt_reads_pct']))(
        __import__('generate_filtering_report')))" \
    "whole BAM when no called-cell value; no legacy alias"

# The GeneExt alevin-fry run borrows from the STARsolo run on the same extended
# annotation, not from the standard one
assert "report.geneext_alevinfry" \
    "((lambda g: (lambda fc: (
        g.base_id('S1_geneext_alevinfry') == 'S1' and g.base_id('S1_subsampled_starsolo') == 'S1'
        and fc('S1_geneext_alevinfry')['source_id'] == 'S1_geneext_starsolo'
        and fc('S1_alevinfry')['source_id'] == 'S1_starsolo',
        f\"{fc('S1_geneext_alevinfry')['source_id']}, {fc('S1_alevinfry')['source_id']}\"))(
            lambda sid: g.featurecounts_for(sid, {'S1_starsolo': '', 'S1_geneext_starsolo': ''}, {})))(
        __import__('generate_filtering_report')))" \
    "_geneext_alevinfry pairs with _geneext_starsolo"

# In 'alevin_subsampled_starsolo' mode the GeneExt STARsolo run is the subsampled one
assert "report.geneext_subsampled" \
    "((lambda g: (lambda fc: (
        g.base_id('S1_geneext_subsampled_starsolo') == 'S1'
        and fc('S1_geneext_alevinfry')['source_id'] == 'S1_geneext_subsampled_starsolo',
        f\"{g.base_id('S1_geneext_subsampled_starsolo')}, {fc('S1_geneext_alevinfry')['source_id']}\"))(
            lambda sid: g.featurecounts_for(sid, {'S1_subsampled_starsolo': '', 'S1_geneext_subsampled_starsolo': ''}, {})))(
        __import__('generate_filtering_report')))" \
    "_geneext_alevinfry pairs with _geneext_subsampled_starsolo"

# The samplesheet's expected cells reach the sample they belong to; a sample whose row
# gives none carries null
assert "report.expected_cells" \
    "((lambda g: (lambda p: (
        p == {'S1_starsolo': 5000, 'a=b_alevinfry': 300}
        and [s['expected_cells'] for s in g.build_payload(
            [{'sample': {'id': 'S1_starsolo'}}, {'sample': {'id': 'S2_starsolo'}}], {}, {}, {}, {}, p)['samples']] == [5000, None],
        str(p)))(g.parse_expected_cells(['S1_starsolo=5000', 'a=b_alevinfry=300'])))(
        __import__('generate_filtering_report')))" \
    "id=n pairs parsed (id may hold '='), unlisted sample null"

# A METACELL2 input without a summary (its task failed and was ignored) is listed as
# failed, with the reason and a pool's members, instead of missing from the report.
# The tool logs a warning per failed id to stdout, so logging is off here.
assert "report.failed_listed" \
    "((lambda g: (lambda att: (lambda s: (lambda p: (
        att == {'S1_starsolo': ('starsolo', []), 'G_starsolo': ('starsolo', ['A_starsolo', 'B_starsolo'])}
        and [x['sample']['id'] for x in s] == ['G_starsolo', 'S1_starsolo']
        and s[1]['sample']['status'] == 'ok'
        and s[0]['sample']['status'] == 'failed' and s[0]['sample']['reason'] == g.FAILED_REASON
        and [m['id'] for m in s[0]['sample']['members']] == ['A_starsolo', 'B_starsolo']
        and [x['status'] for x in p['samples']] == ['failed', 'ok']
        and g.add_failed([], g.parse_attempted([])) == [],
        str([(x['id'], x['status']) for x in p['samples']])))(
            g.build_payload(s, {}, {}, {}, {})))(
            (__import__('logging').disable(__import__('logging').CRITICAL),
             g.add_failed([{'schema': g.SUMMARY_SCHEMA, 'sample': {'id': 'S1_starsolo', 'status': 'ok'},
                            'metacells': [], 'genes': None}], att))[1]))(
            g.parse_attempted(['S1_starsolo=starsolo:', 'G_starsolo=starsolo:A_starsolo,B_starsolo'])))(
        __import__('generate_filtering_report')))" \
    "a failed input listed as 'failed' with its reason and members; none attempted, none added"

# --------------------------------------------------------------------------
# The selection: from the page's own script when possible
#
# Choices, S1_starsolo: the cell level excludes the 23 doublets (M0.1's first 3, M2.3's
# first 20); mito > 20 % excludes M1.2 (30 %); doublets > 70 % keeps M2.3 and M0.1,
# whose doublets are gone. S1_alevinfry: thresholds off, outliers kept, M0.1
# blacklisted. Genes: fewer than 2 UMIs (GENE011), domain PF00125 (GENE004), and
# Actb by name; S1_starsolo also excludes Ribosomal_L3 but keeps its gene, GENE003.
# --------------------------------------------------------------------------

CHOICES="$WORKDIR/choices.json"
cat >"$CHOICES" <<'EOF'
{"samples": {"S1_starsolo": {"maxMito": 20, "maxDoublet": 70, "minMedianUmis": 1, "minFcGenes": 0,
                             "cells": {"excludeDoublets": true},
                             "genes": {"pfam": ["PF00125", "Ribosomal_L3"], "pfamKeep": ["GENE003"]}},
             "S1_alevinfry": {"maxMito": null, "maxDoublet": null, "blacklist": ["M0.1", "__excluded__"]}},
 "genes": {"minUmis": 2, "pfam": ["PF00125"], "manual": "Actb"}}
EOF

SELECTION="$WORKDIR/selection.json"
if [[ "$HAVE_NODE" -eq 1 ]]; then
    PANEL="$WORKDIR/summary_panel.json"
    if run_logged "$BCA_TEST_LOGDIR/metacell_filtering_report_js.log" "$NODE" "$HARNESS" "$REPORT" "$CHOICES" "$PANEL" \
            && sed -n '/^{/,$p' "$BCA_TEST_LOGDIR/metacell_filtering_report_js.log" >"$SELECTION" \
            && [[ -s "$SELECTION" ]]; then
        record PASS "report_js.run" "the page initialises, renders every tab and exports"
    else
        record FAIL "report_js.run" "see metacell_filtering_report_js.log"
        tail_log "$BCA_TEST_LOGDIR/metacell_filtering_report_js.log"
        finish_check
        exit 1
    fi

    assert "report_js.metacells" \
        "((lambda s: (s['samples']['S1_starsolo']['keep_metacells'] == ['M0.1', 'M2.3']
                      and s['samples']['S1_alevinfry']['keep_metacells'] == ['M1.2', 'M2.3', '__outliers__']
                      and not any('whitelist' in v for v in s['samples'].values()),
                      {k: v['keep_metacells'] for k, v in s['samples'].items()}))(load(A[0])))" \
        "thresholds, the blacklist and the outlier toggle; no whitelist in the export" \
        "$SELECTION"

    # Only the cell level's own exclusions are listed: the cells of an excluded pseudo-group
    # leave with it
    assert "report_js.cells" \
        "((lambda s: (s['samples']['S1_starsolo']['excluded_cells'] == {b: ['doublet'] for b in F.doublet_barcodes()}
                      and s['samples']['S1_alevinfry']['excluded_cells'] == {}
                      and s['samples']['S1_starsolo']['cell_rules']['exclude_doublets'] is True
                      and s['samples']['S1_starsolo']['metacell_rules']['max_mito_pct'] == 20
                      and s['samples']['S1_starsolo']['metacell_rules']['min_median_umis'] == 1
                      and s['samples']['S1_starsolo']['metacell_rules']['min_fc_genes'] == 0
                      and s['samples']['S1_starsolo']['metacell_rules']['min_max_log2fc'] is None,
                      f\"{len(s['samples']['S1_starsolo']['excluded_cells'])} cells excluded\"))(load(A[0])))" \
        "the doublets excluded by barcode, with why; cell and metacell rules apart" \
        "$SELECTION"

    assert "report_js.genes" \
        "((lambda s: (s['samples']['S1_starsolo']['excluded_genes'] == {'GENE001': ['manual'], 'GENE004': ['pfam:PF00125'], 'GENE011': ['min_umi']}
                      and s['samples']['S1_starsolo']['gene_rules']['pfam_exclude'] == ['PF00125', 'Ribosomal_L3']
                      and s['samples']['S1_starsolo']['gene_rules']['pfam_keep'] == ['GENE003']
                      and s['samples']['S1_alevinfry']['gene_rules']['pfam_keep'] == []
                      and not any('min_cells' in v['gene_rules'] for v in s['samples'].values())
                      and s['schema_version'] == 1
                      and s['samples']['S1_starsolo']['gene_rules']['min_total_umis'] == 2
                      and s['samples']['S1_starsolo']['fingerprint'].startswith('sha256:'),
                      s['samples']['S1_starsolo']['excluded_genes']))(load(A[0])))" \
        "minimum UMIs, ticked domain and a gene given by name; a gene kept despite its ticked domain" \
        "$SELECTION"

    # The summary panel shows the first sample, S1_alevinfry: the cell level keeps all 100
    # cells; the metacell level drops __excluded__ (5) and M0.1 (30, blacklisted); M1.2, M2.3
    # and the 5 outliers stay. Of the 10 expressed genes, GENE001, GENE004 and GENE011 go.
    assert "report_js.summary" \
        "((lambda p: (all(x in p['stats'] for x in ('Called cells', '>100<', 'Metacells', 'Outlier cells', 'UMIs per cell'))
                      and not any(x in p['stats'] for x in ('Doublet calls', 'Ambient RNA'))
                      and all(x in p['settings'] for x in ('Cell level', 'Metacell level', 'Gene level', 'Blacklist',
                                                            '>1 metacell + 1 pseudo-group<', 'PFAM domains', '>1 domain<', '>≥ 2<',
                                                            '>all off<'))
                      and not any(x in p['settings'] for x in ('excludes', 'Outlier cells', 'Ungrouped cells'))
                      and all(x in p['totals'] for x in ('65 included<span class=\"sub\">35 excluded</span>'
                                                          '<span class=\"sub\">0 by cell filters · 35 with their metacell',
                                                          '2 included<span class=\"sub\">1 excluded',
                                                          '65 included<span class=\"sub\">35 excluded',
                                                          '7 included<span class=\"sub\">3 excluded',
                                                          '% of UMIs kept'))
                      and 'UMIs in excluded genes' not in p['totals'],
                      'statistics, the three settings tables and running totals'))(load(A[0])))" \
        "both columns of the summary panel, with totals across the levels" \
        "$PANEL"

    # Neither a metacell nor a gene a setting excludes can be blacklisted, by any route; a
    # kept metacell can
    assert "report_js.blacklist_blocked" \
        "((lambda b: (b == {'metacell': True, 'gene': True, 'kept_allowed': True, 'matching': ['GENE002'], 'matching_skips_excluded': True}, b))(load(A[0])['blocked']))" \
        "M1.2 (high mito) and GENE011 (below min. UMIs) stay off the blacklist; M2.3 (kept) goes on; a regex search blacklists the kept genes it matches" \
        "$PANEL"

    # A line dragged in the QC matrix sets its threshold from its own axis alone (rounded to
    # 0.1 %): across, from x; along, from y; on the cells' log axis the ends' geometric mean
    # (4 and 9: 6). The rank plot's line sets the minimum in UMIs; a bar click at
    # log10(UMIs + 1) = 2 means 99 UMIs. On the UMIs-per-cell histogram (log10 axis) the
    # second line is the maximum: dragged to 2 it is 100 UMIs; the first, the minimum,
    # dragged to 1.5 is 32.
    assert "report_js.drag" \
        "((lambda d: (d['mito'] == 12.4 and d['mitoAlong'] == 15.1 and d['size'] == 6
                      and d['rank'] == 50 and d['click'] == 99
                      and d['cellMax'] == 100 and d['cellMin'] == 32, d))(load(A[0])['drag']))" \
        "dragging the threshold lines and clicking a bar move the thresholds, each line its own" \
        "$PANEL"

    # The co-expression views: the r cut-off line drags and clamps on the curve; a curve point,
    # a heatmap square and the finder (by name) open their gene; the band's upper end drags
    # and the lower pushes it; a gene let go stays let go, and a plot cleared meanwhile binds
    # its events again; the selected domain's head button takes it off the blacklist and puts
    # it back; the gene table's top co-expressed genes are the curve's first; r is Pearson's;
    # a top gene's bar over one metacell is its CP10k there, over two their mean, with the
    # UMIs that makes; blacklisting the module adds kept genes only
    assert "report_js.coexpression" \
        "((lambda c: (c == {'cut': 0.46, 'fallback': True, 'clamped': 1, 'curve_cut': 0.33, 'curve_open': True,
                            'pearson': True, 'heatmap': True, 'pick': True, 'table': True,
                            'band': True, 'domain': True, 'shares': True, 'module': True, 'deselect': True,
                            'rebind': True},
                       c))(load(A[0])['coexp']))" \
        "co-expressed genes, curve and heatmap over every real metacell when too few are kept" \
        "$PANEL"

    # With no gene open (the default) the genes by total UMIs take the curve's place, the
    # heatmap's genes circled; a box over genes narrows the heatmap and the domains to them,
    # Reset gives every gene back; a finder expression lists the matching domains' genes
    assert "report_js.gene_views" \
        "((lambda v: (v == {'default_none': True, 'gene_open': True, 'highlight': True, 'range': True,
                            'reset': True, 'regex': True, 'map_apart': True}, v))(load(A[0])['gene_views']))" \
        "no gene open by default; total UMIs per gene picks the heatmap's genes and their domains" \
        "$PANEL"

    # The cell scatter counts the cells inside its window, all of them unzoomed
    assert "report_js.cells_in_view" \
        "((lambda v: (v['all_inside'] and v['zoomed'] == v['direct'] and 0 < v['zoomed'] < v['shown']
                      and v['text'] == f\"{v['zoomed']:,} of {v['shown']:,} cells in view\", v))(load(A[0])['in_view']))" \
        "the cell scatter says how many cells its window shows" \
        "$PANEL"

    # The QC plot's colourings: the status by default, then every metric it offers; the
    # pooled-free fixture offers no member colouring and, without a list, no annotation
    assert "report_js.qc_colourings" \
        "((lambda q: (all(c['status'] and not any(k == 'member' or k.startswith('pub:') for k in c)
                          and sum(k.startswith('m:') for k in c) >= 4
                          and all(len(c[k]) >= 1 for k in c) for c in q.values()) and len(q) > 0,
                      {s: sorted(c) for s, c in q.items()}))(load(A[0])['qc_colourings']))" \
        "the QC plot colours by status or by any of its metrics" \
        "$PANEL"

    assert "report_js.qc_legend" \
        "((lambda q: (len(q) > 0 and all(q.values()), q))(load(A[0])['qc_legend']))" \
        "a group hidden from the QC plot's legend stays hidden through a redraw, and shows again" \
        "$PANEL"

    # The marker heatmap's fold-change view: without an annotation it keeps the enrichment
    # view's rows and columns, its values the fold change over the gene's median metacell
    assert "report_js.heatmap_fc" \
        "((lambda h: (len(h) > 0 and all(not v['annotated'] and v['same_as_lfc'] and v['fc_direct']
                                         for v in h.values()), h))(load(A[0])['heatmap_fc']))" \
        "the fold-change heatmap without an annotation: the markers, as fold change" \
        "$PANEL"

    # The metacells' per-caller doublet shares, whitelist share and cells filtered match a
    # direct count; the UMIs card has the raw barcodes behind it; the heatmap a strip of the
    # cells filtered; the co-expression bars their sum
    assert "report_js.views" \
        "((lambda v: (len(v) > 0 and all(x['per_caller'] and x['filtered'] and x['whitelist'] and x['filtered_rule']
                                         and x['raw_background'] and x['heat_filtered_strip'] and x['heat_strip_iff_filtered'] and x['coexp_sum']
                                         for x in v.values()), v))(load(A[0])['views']))" \
        "per-caller doublets, whitelist and filtered cells per metacell; raw barcodes and sum drawn; the filtered strip and its key only while cells are filtered" \
        "$PANEL"

    # The marker heatmap's columns are clustered (average linkage on 1 - r): three groups
    # planted at interleaved positions come out as three runs, and each sample's columns are
    # its real metacells, reordered
    assert "report_js.heatmap_clustered" \
        "((lambda h: (h['planted_runs'] == 3 and h['planted_all'] and len(h['samples']) > 0
                      and all(v == {'clustered': True, 'same_set': True} for v in h['samples'].values()), h))(load(A[0])['heatmap']))" \
        "the marker heatmap orders the metacells by average-linkage clustering" \
        "$PANEL"

    # Every sample has its own settings at each level. With S1_starsolo's gene level pending,
    # the selection holds S1_alevinfry alone and the export table shows its genes kept as
    # pending. Opening the gene tab with S1_starsolo selected applies its gene level only.
    # Applying S1_alevinfry's settings to all copies the mito threshold (33) and the minimum
    # UMIs (7) and applies every level, while S1_starsolo keeps its own blacklists.
    assert "report_js.flow" \
        "((lambda f: (f['with_pending'] == ['S1_alevinfry'] and f['export_pending'] == 1
                      and f['visited'] == {'cells': False, 'metacells': False, 'genes': True}
                      and f['applied'] == {'maxMito': 33, 'minUmis': 7, 'set': {'cells': True, 'metacells': True, 'genes': True}, 'kept_blacklist': True},
                      f))(load(A[0])['flow']))" \
        "per-sample levels: a pending level leaves its sample out, a visit applies it, Apply to all keeps blacklists" \
        "$PANEL"
else
    record SKIP "report_js" "no JavaScript runtime (pass --node, or set BCA_NODE); selection built in Python"
    "$PYTHON" - "$SUMMARY" "$OUT/S1_alevinfry_mc_summary.json" "$SELECTION" "$TESTS_DIR/lib" <<'PYEOF'
import json, sys
s1, s2, out, lib = sys.argv[1:5]
sys.path.insert(0, lib)
import make_metacell_fixture as F
fp = lambda p: json.load(open(p))["sample"]["fingerprint"]
excluded = {"GENE001": ["manual"], "GENE004": ["pfam:PF00125"], "GENE011": ["min_umi"]}
rules = {"min_total_umis": 2}
json.dump({"schema": "bca_metacell_selection", "schema_version": 1,
           "samples": {"S1_starsolo": {"fingerprint": fp(s1), "keep_metacells": ["M0.1", "M2.3"], "excluded_genes": excluded, "gene_rules": rules,
                                       "excluded_cells": {b: ["doublet"] for b in F.doublet_barcodes()}},
                       "S1_alevinfry": {"fingerprint": fp(s2), "keep_metacells": ["M1.2", "M2.3", "__outliers__"], "excluded_genes": excluded, "gene_rules": rules,
                                        "excluded_cells": {}}}},
          open(out, "w"))
PYEOF
fi

# --------------------------------------------------------------------------
# The apply step
# --------------------------------------------------------------------------

FINAL="$WORKDIR/final"
step "apply.run" apply "$PYTHON" "$APPLY_TOOL" \
    --cells_h5ad "$OUT/S1_starsolo_mc2_cells.h5ad" --selection "$SELECTION" \
    --sample_id S1_starsolo --outdir "$FINAL" --compression none
FLAGGED="$WORKDIR/final_flag"
step "apply.run_flag" apply_flag "$PYTHON" "$APPLY_TOOL" \
    --cells_h5ad "$OUT/S1_starsolo_mc2_cells.h5ad" --selection "$SELECTION" \
    --sample_id S1_starsolo --outdir "$FLAGGED" --gene_mode flag --compression none

# The kept metacells' cells, less the doublets the cell level excludes: M0.1's 27 and M2.3's 10
KEPT_EXPR="[i for i, (g, d) in enumerate(zip(F.groups(), F.doublet_status())) if g in ('M0.1', 'M2.3') and d != 'doublet']"
DROPPED_EXPR="['GENE001', 'GENE004', 'GENE011', F.ZERO_GENE]"

assert "apply_keep" \
    "((lambda m, keep: (lambda gi: (
        m[1] == [F.barcodes()[i] for i in keep]
        and np.array_equal(dense(m[0]), F.counts()[np.ix_(keep, gi)].T),
        f'{len(m[1])} cells x {m[0].shape[0]} genes'))(
            [j for j, g in enumerate(F.GENE_IDS) if g not in $DROPPED_EXPR]))(
        __import__('mtx_io').read_triplet(A[0] + '/matrix.mtx.gz', A[0] + '/barcodes.tsv.gz', A[0] + '/features.tsv.gz'), $KEPT_EXPR))" \
    "the kept metacells' cells in order, less the excluded cells, every count unchanged" \
    "$FINAL"

assert "apply_genes.drop" \
    "((lambda a, s: (sorted(set(F.GENE_IDS) - set(a.var_names)) == sorted($DROPPED_EXPR)
                     and s['genes_excluded'] == 4 and s['cells_kept'] == 37 and s['groups_kept'] == 2
                     and s['cells_excluded_cell_level'] == 23,
                     f\"dropped {sorted(set(F.GENE_IDS) - set(a.var_names))}\"))(
        read_h5ad(A[0] + '/S1_starsolo_final.h5ad'), load(A[0] + '/S1_starsolo_filter_summary.json')))" \
    "listed genes and the unexpressed one (by the min-UMI rule) are dropped" \
    "$FINAL"

assert "apply_genes.flag" \
    "((lambda a: (list(a.var_names) == F.GENE_IDS
                  and sorted(a.var_names[~a.var['pass_filter'].to_numpy(dtype=bool)]) == sorted($DROPPED_EXPR)
                  and a.var.loc[F.ZERO_GENE, 'exclusion_reasons'] == 'min_umi',
                  'full gene axis, decisions in var'))(read_h5ad(A[0] + '/S1_starsolo_final.h5ad')))" \
    "flag mode keeps every gene and records why" \
    "$FLAGGED"

assert "apply_metacell_sums" \
    "((lambda m: (list(m.obs_names) == ['M0.1', 'M2.3']
                  and np.allclose(dense(m.X)[0].sum(), F.counts()[[i for i in $KEPT_EXPR if F.groups()[i] == 'M0.1']][:, [j for j, g in enumerate(F.GENE_IDS) if g not in $DROPPED_EXPR]].sum()),
                  list(m.obs_names)))(read_h5ad(A[0] + '/S1_starsolo_final_metacells.h5ad')))" \
    "metacell x gene sums of the kept cells" \
    "$FINAL"

# A guard that passes silently is worse than none, so each must exit with its code
"$PYTHON" - "$SELECTION" "$WORKDIR" <<'PYEOF'
import json, sys
sel = json.load(open(sys.argv[1]))
stale = json.loads(json.dumps(sel)); stale["samples"]["S1_starsolo"]["fingerprint"] = "sha256:" + "0" * 64
json.dump(stale, open(sys.argv[2] + "/sel_stale.json", "w"))
unknown = json.loads(json.dumps(sel)); unknown["samples"]["S1_starsolo"]["keep_metacells"].append("M99.9")
json.dump(unknown, open(sys.argv[2] + "/sel_unknown.json", "w"))
other = json.loads(json.dumps(sel)); other["schema"] = "something_else"
json.dump(other, open(sys.argv[2] + "/sel_schema.json", "w"))
cell = json.loads(json.dumps(sel)); cell["samples"]["S1_starsolo"]["excluded_cells"]["BC9999"] = ["doublet"]
json.dump(cell, open(sys.argv[2] + "/sel_cell.json", "w"))
PYEOF

GUARDS_OK=1
for guard in stale:S1_starsolo unknown:S1_starsolo cell:S1_starsolo schema:S1_starsolo stale:S1_missing; do
    kind="${guard%%:*}" sid="${guard#*:}"
    set +e
    run_logged "$BCA_TEST_LOGDIR/metacell_filtering_guard_${kind}_${sid}.log" "$PYTHON" "$APPLY_TOOL" \
        --cells_h5ad "$OUT/S1_starsolo_mc2_cells.h5ad" --selection "$WORKDIR/sel_${kind}.json" \
        --sample_id "$sid" --outdir "$WORKDIR/guard_${kind}_${sid}" --compression none
    rc=$?
    set -e
    if [[ "$rc" -ne 2 ]]; then
        record FAIL "apply_guards.$kind.$sid" "exit $rc, expected 2"
        GUARDS_OK=0
    elif [[ -e "$WORKDIR/guard_${kind}_${sid}/matrix.mtx.gz" ]]; then
        record FAIL "apply_guards.$kind.$sid" "wrote a matrix despite refusing"
        GUARDS_OK=0
    fi
done
[[ "$GUARDS_OK" -eq 1 ]] && record PASS "apply_guards" "stale fingerprint, unknown metacell, unknown cell, foreign schema, absent sample: exit 2, nothing written"

# --------------------------------------------------------------------------
# Case: mc2_smoke -- the real grouping, where metacells is installed
# --------------------------------------------------------------------------

if ! "$PYTHON" -c 'import metacells' >/dev/null 2>&1; then
    record SKIP "mc2_smoke" "metacells is not importable (it runs in the METACELL2 environment)"
else
    SMOKE_OK=1
    for run in a b; do
        if ! run_logged "$BCA_TEST_LOGDIR/metacell_filtering_mc2_${run}.log" "$PYTHON" "$RUN_TOOL" \
                --cells_h5ad "$FIX/mc2_cells.h5ad" --gene_table "$FIX/mc2_gene_table.tsv" --sample_id mc2 \
                --prefix "$WORKDIR/mc2_${run}" --target_metacell_size 30 --min_cell_umis 50 --min_cells 100 \
                --random_seed 1 --cpus 2 --compression none; then
            record FAIL "mc2_smoke.run_$run" "see metacell_filtering_mc2_${run}.log"
            SMOKE_OK=0
        fi
    done
    if [[ "$SMOKE_OK" -eq 1 ]]; then
        # Metacells of a planted type should not straddle types: each holds one type's cells.
        # The UMI target is the script's default, which the summary must record.
        assert "mc2_smoke" \
            "((lambda a, b, c: (a['sample']['status'] == 'ok' and a['sample']['n_metacells'] >= F.SMOKE_TYPES
                                and a['sample']['params'].get('target_metacell_umis') == 30000
                                and a['sample']['params'].get('gene_selection_relaxed') in (True, False)
                                and a['sample']['fingerprint'] == b['sample']['fingerprint']
                                and all(len(set(g)) == 1 for m, g in
                                        pd.Series(c.obs['truth'].astype(str).to_numpy()).groupby(c.obs['metacell'].astype(str).to_numpy())
                                        if not m.startswith('__'))
                                and all(x['x'] is not None for x in a['metacells'] if not x['pseudo']),
                                f\"{a['sample']['n_metacells']} pure metacells with a UMAP, same fingerprint twice\"))(
                load(A[0]), load(A[1]), read_h5ad(A[2])))" \
            "Metacell2 recovers the planted types, the UMAP is computed, the same seed gives the same assignment, the UMI target is recorded" \
            "$WORKDIR/mc2_a_mc_summary.json" "$WORKDIR/mc2_b_mc_summary.json" "$WORKDIR/mc2_a_mc2_cells.h5ad"
    fi

    if run_logged "$BCA_TEST_LOGDIR/metacell_filtering_mc2_tiny.log" "$PYTHON" "$RUN_TOOL" \
            --cells_h5ad "$FIX/cells.h5ad" --gene_table "$WORKDIR/gene_table.tsv" --sample_id tiny \
            --prefix "$WORKDIR/tiny" --min_cells 100000 --compression none; then
        assert "mc2_smoke.skipped" \
            "((lambda s: (s['sample']['status'] == 'skipped' and s['sample']['reason'] and not __import__('os').path.exists(A[1]),
                          s['sample']['reason']))(load(A[0])))" \
            "too few cells: a 'skipped' summary, exit 0, no h5ad" \
            "$WORKDIR/tiny_mc_summary.json" "$WORKDIR/tiny_mc2_cells.h5ad"
    else
        record FAIL "mc2_smoke.skipped" "a sample with too few cells must exit 0"
    fi
fi

finish_check
