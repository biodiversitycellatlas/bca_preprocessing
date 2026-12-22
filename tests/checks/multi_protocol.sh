#!/usr/bin/env bash
# description: Check the protocols of a run and their whitelists (lib/Protocols.groovy)
#
# A samplesheet may give every sample its own protocol in a 'protocol' column; without it,
# the 'protocol' parameter is every sample's. The startup checks stop a run whose
# protocols cannot be read or cannot share it:
#   - with the column, every row needs a known protocol, the same in every row of a sample;
#   - without it, 'protocol' is required;
#   - a run of several protocols cannot use a string 'bc_whitelist' or a read-layout
#     setting (star_soloTypestring, alevin_*_geometry, ...), and only the variants of 10x,
#     BD Rhapsody and MARS-seq can be mixed;
#   - a 'bc_whitelist' map has protocols as keys and strings or lists as values.
# Each protocol reads its whitelist from its entry of a 'bc_whitelist' map, or, in a run of
# one protocol, from a string 'bc_whitelist'. One STAR index serves every sample, so protocols that ask
# for different index settings need them set; salmon builds one index per k-mer length.
# The settings come from conf/seqtech_parameters.config, read as the pipeline reads it.
#
# Needs nextflow, and is skipped without it.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

KEEP=0

usage() {
    cat <<EOF
Usage: tests/run_tests.sh multi_protocol [-- OPTIONS]
       tests/checks/multi_protocol.sh [OPTIONS]

Check lib/Protocols.groovy, and the protocol lists StarsoloMatrix and VendorPipelines take.

Options:
  --keep          Keep the generated project and outputs for inspection.
  -h, --help      Show this message.

Cases:
  legacy          no 'protocol' column: the parameter is every sample's, or the run stops
  column          the column gives each sample its protocol; incomplete or unknown ones stop
  shared          bc_whitelist, layout settings and non-mixable families in a run of several
  whitelist       a bc_whitelist map's entry per protocol, a string only in a run of one
  velocity        perform_velocity warns that MARS-seq samples get no Velocyto without the
                  rebuild's barcode list or a given whitelist
  indices         one STAR index (settings must agree), one salmon index per k-mer length
  matrices        the analysed STARsolo matrix of every protocol, multi-gene ones first
  vendor          vendor pipeline checks over the run's protocols
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --keep)    KEEP=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) log_error "unknown argument: $1"; usage >&2; exit 2 ;;
    esac
done

log_header "multi_protocol"

if ! have_cmd nextflow; then
    record SKIP "nextflow" "nextflow not found"
    finish_check
    exit 0
fi

WORKDIR="$BCA_TEST_LOGDIR/multi_protocol"
rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"
cleanup() { [[ "$KEEP" -eq 1 ]] || rm -rf "$WORKDIR"; }
trap cleanup EXIT

ln -s "$PROJECT_ROOT/lib" "$WORKDIR/lib"
cat >"$WORKDIR/nextflow.config" <<EOF
includeConfig "$PROJECT_ROOT/conf/seqtech_parameters.config"
EOF
cat >"$WORKDIR/main.nf" <<'NF'
def st = params.seqtech_parameters

// A samplesheet's rows from 'sample:protocol' pairs ('sample:' for an empty protocol)
def rows = { List pairs ->
    pairs.collect { pair ->
        def parts = pair.toString().split(':', -1)
        [sample: parts[0], protocol: parts.size() > 1 ? parts[1] : '']
    }
}

// Protocols.check: [case, label, params, rows, has column, error substrings, warning substrings, protocols or null]
def checks = [
    ['legacy', 'protocol for every sample', [protocol: '10xv3'], rows.call(['a', 'b']), false, [], [], ['10xv3']],
    ['legacy', 'bc_whitelist with one protocol', [protocol: 'splitseq_v1', bc_whitelist: 'wl.txt'], rows.call(['a']), false, [], [], ['splitseq_v1']],
    ['legacy', 'no protocol', [:], rows.call(['a']), false, ["No protocol given"], [], null],
    ['legacy', 'unknown protocol', [protocol: 'indrop'], rows.call(['a']), false, ["Unknown protocol 'indrop'"], [], null],

    ['column', 'two protocols', [:], rows.call(['a:10xv3', 'b:seqspec', 'a:10xv3']), true, [], [], ['10xv3', 'seqspec']],
    ['column', 'one protocol, bc_whitelist allowed', [bc_whitelist: 'wl.txt'], rows.call(['a:10xv3', 'b:10xv3']), true, [], [], ['10xv3']],
    ['column', 'parameter ignored', [protocol: '10xv2'], rows.call(['a:10xv3']), true, [], ["'protocol' = '10xv2' is ignored"], ['10xv3']],
    ['column', 'empty cell', [protocol: '10xv3'], rows.call(['a:10xv3', 'b:']), true, ["line 3 (b): the 'protocol' column is empty"], ["is ignored"], null],
    ['column', 'unknown protocol', [:], rows.call(['a:10xv3', 'b:indrop']), true, ["line 3 (b): Unknown protocol 'indrop'"], [], null],
    ['column', 'sample with two protocols', [:], rows.call(['a:10xv3', 'a:10xv2']), true, ["sample 'a' gives 'protocol' = '10xv3' in one row and '10xv2'"], [], null],

    ['shared', 'string bc_whitelist', [bc_whitelist: 'wl.txt'], rows.call(['a:10xv3', 'b:marsseq_v1']), true,
        ["'bc_whitelist' is one whitelist, but the samplesheet has several protocols", "bc_whitelist = ['10xv3': \"...\", 'marsseq_v1': \"...\"]"], [], null],
    ['shared', 'bc_whitelist map', [bc_whitelist: ['10xv3': 'a.txt', seqspec: ['b.txt', 'c.txt']]], rows.call(['a:10xv3', 'b:seqspec', 'c:marsseq_v1']), true,
        [], [], ['10xv3', 'marsseq_v1', 'seqspec']],
    ['shared', 'empty bc_whitelist map', [bc_whitelist: [:]], rows.call(['a:10xv3', 'b:marsseq_v1']), true, [], [], ['10xv3', 'marsseq_v1']],
    ['shared', 'layout setting', [star_soloTypestring: '--soloType CB_UMI_Simple', alevin_bc_geometry: '1[1-16]'], rows.call(['a:10xv3', 'b:seqspec']), true,
        ["'star_soloTypestring', 'alevin_bc_geometry' describe the read layout of one protocol"], [], null],
    ['shared', 'layout setting, one protocol', [star_soloTypestring: '--soloType CB_UMI_Simple'], rows.call(['a:10xv3', 'b:10xv3']), true, [], [], ['10xv3']],
    ['shared', 'two ScaleBio protocols', [:], rows.call(['a:scalebio_quantum_rna', 'b:scalebio_rna_v1_1']), true,
        ["Protocols scalebio_quantum_rna and scalebio_rna_v1_1 cannot share a run"], [], null],
    ['shared', 'two Parse protocols', [:], rows.call(['a:parse_biosciences_WT', 'b:parse_biosciences_WT_mini']), true, ["cannot share a run"], [], null],
    ['shared', 'mixable variants', [:], rows.call(['a:10xv2', 'b:10xv3', 'c:marsseq_v1', 'd:marsseq_v2', 'e:bd_rhapsody_v1', 'f:bd_rhapsody_enhancedbeads', 'g:scalebio_rna_v1_1', 'h:seqspec', 'i:dropseq']), true, [], [],
        ['10xv2', '10xv3', 'bd_rhapsody_enhancedbeads', 'bd_rhapsody_v1', 'dropseq', 'marsseq_v1', 'marsseq_v2', 'scalebio_rna_v1_1', 'seqspec']],
    ['whitelist', 'map entry of a protocol not in the run', [bc_whitelist: ['10xv3': 'a.txt', parse_biosciences_WT: 'wl.txt']], rows.call(['a:10xv3']), true,
        [], ["bc_whitelist['parse_biosciences_WT'] is set, but no sample of the samplesheet has protocol 'parse_biosciences_WT'"], ['10xv3']],
    ['whitelist', 'map with one protocol, no column', [protocol: 'splitseq_v1', bc_whitelist: [splitseq_v1: 'wl.txt']], rows.call(['a']), false, [], [], ['splitseq_v1']],
    ['whitelist', 'map key not a protocol', [bc_whitelist: ['10xV3': 'a.txt']], rows.call(['a:10xv3']), true,
        ["'bc_whitelist' has an entry for '10xV3', which is not a protocol"], [], null],
    ['whitelist', 'map value of another type', [bc_whitelist: ['10xv3': 5]], rows.call(['a:10xv3']), true,
        ["bc_whitelist['10xv3'] = 5: give the whitelist(s) as URLs or paths"], [], null],
    ['whitelist', 'bc_whitelist of another type', [bc_whitelist: true], rows.call(['a:10xv3']), true,
        ["'bc_whitelist' = true: give the whitelist(s)"], [], null],
    ['velocity', 'MARS-seq without the rebuild gets no Velocyto', [perform_velocity: true, perform_demultiplexing: false], rows.call(['a:10xv3', 'b:marsseq_v1', 'c:marsseq_v2']), true,
        [], ["with 'perform_demultiplexing' = false the marsseq_v1 and marsseq_v2 samples have no", "barcode list for STARsolo"], ['10xv3', 'marsseq_v1', 'marsseq_v2']],
    ['velocity', 'MARS-seq with the rebuild keeps it', [perform_velocity: true, perform_demultiplexing: true], rows.call(['b:marsseq_v1', 'c:marsseq_v2']), true, [], [], ['marsseq_v1', 'marsseq_v2']],
    ['velocity', 'MARS-seq with a given whitelist keeps it', [perform_velocity: true, perform_demultiplexing: false, bc_whitelist: [marsseq_v2: 'wl.txt']], rows.call(['c:marsseq_v2']), true, [], [], ['marsseq_v2']],
    ['velocity', 'Drop-seq without the barcode step gets no Velocyto', [perform_velocity: true, perform_demultiplexing: false], rows.call(['a:10xv3', 'b:dropseq']), true,
        [], ["with 'perform_demultiplexing' = false the dropseq samples have no", "barcode list for STARsolo"], ['10xv3', 'dropseq']],
    ['velocity', 'Drop-seq with the barcode step keeps it', [perform_velocity: true, perform_demultiplexing: true], rows.call(['b:dropseq']), true, [], [], ['dropseq']],
    ['velocity', 'Drop-seq with a given whitelist keeps it', [perform_velocity: true, perform_demultiplexing: false, bc_whitelist: [dropseq: 'wl.txt']], rows.call(['b:dropseq']), true, [], [], ['dropseq']],
    ['velocity', 'MARS-seq and Drop-seq warned together', [perform_velocity: true, perform_demultiplexing: false], rows.call(['a:marsseq_v1', 'b:dropseq']), true,
        [], ["the marsseq_v1 and dropseq samples have no"], ['dropseq', 'marsseq_v1']],
    ['velocity', 'other protocols keep it', [perform_velocity: true, perform_demultiplexing: false], rows.call(['a:10xv3', 'b:10xv2']), true, [], [], ['10xv2', '10xv3']],
]

checks.each { c ->
    def (name, label, p, sheet, has_column, want_errors, want_warnings, want_protocols) = c
    def got = Protocols.check(p + [seqtech_parameters: st], sheet, has_column)
    def problems = []
    [['error', got.errors, want_errors], ['warning', got.warnings, want_warnings]].each { kind, messages, wanted ->
        if (wanted.isEmpty() && messages) {
            problems << "unexpected ${kind}(s): ${messages}"
        }
        wanted.each { text ->
            if (!messages.any { message -> message.contains(text.toString()) }) {
                problems << "no ${kind} with \"${text}\" in ${messages}"
            }
        }
    }
    if (want_protocols != null && got.protocols != want_protocols) {
        problems << "protocols ${got.protocols}, want ${want_protocols}"
    }
    println "${problems ? 'BAD' : 'OK'}\t${name}\t${label}\t${problems.join('; ')}"
}

// [case, label, closure returning a list of problems]
def expect = { Object got, Object want -> got == want ? [] : ["got ${got}, want ${want}".toString()] }
def others = [
    ['whitelist', 'one protocol: string', {
        expect.call(Protocols.whitelist([bc_whitelist: ' a.txt  b.txt '], '10xv3', false), [tokens: ['a.txt', 'b.txt'], param: "'bc_whitelist'"]) }],
    ['whitelist', 'several: never a string', {
        expect.call(Protocols.whitelist([bc_whitelist: 'a.txt'], '10xv3', true), [tokens: [], param: "'bc_whitelist'"]) }],
    ['whitelist', 'one protocol: map entry', {
        expect.call(Protocols.whitelist([bc_whitelist: ['10xv3': 'c.txt', seqspec: 'd.txt']], '10xv3', false), [tokens: ['c.txt'], param: "bc_whitelist['10xv3']"]) }],
    ['whitelist', 'several: map entry as a string', {
        expect.call(Protocols.whitelist([bc_whitelist: [seqspec: ' https://x/y.txt https://x/z.txt ']], 'seqspec', true),
            [tokens: ['https://x/y.txt', 'https://x/z.txt'], param: "bc_whitelist['seqspec']"]) }],
    ['whitelist', 'several: map entry as a list', {
        expect.call(Protocols.whitelist([bc_whitelist: [splitseq_v1: ['bc1.txt', ' bc2.txt bc3.txt']]], 'splitseq_v1', true),
            [tokens: ['bc1.txt', 'bc2.txt', 'bc3.txt'], param: "bc_whitelist['splitseq_v1']"]) }],
    ['whitelist', 'map without the protocol', {
        expect.call(Protocols.whitelist([bc_whitelist: ['10xv3': 'a.txt']], 'marsseq_v1', true), [tokens: [], param: "bc_whitelist['marsseq_v1']"]) }],
    ['whitelist', 'no whitelist', {
        expect.call(Protocols.whitelist([:], 'marsseq_v1', false), [tokens: [], param: "'bc_whitelist'"]) }],

    ['velocity', 'generated barcode lists are not whitelists', {
        expect.call(Protocols.withoutGeneratedWhitelist(['x/s1_marsseq_barcodes.txt', 'y/s2_dropseq_barcodes.txt', 'z/737K-august-2016.txt']),
            ['z/737K-august-2016.txt']) }],

    ['indices', 'STAR: protocols agree', {
        def s = Protocols.starIndexSettings([seqtech_parameters: st], ['10xv3', 'seqspec'])
        expect.call([s.genomeSAindexNbases, s.genomeSAsparseD, s.error], [12, 3, null]) }],
    ['indices', 'STAR: sciRNAseq3 and 10x disagree', {
        def s = Protocols.starIndexSettings([seqtech_parameters: st], ['10xv3', 'sciRNAseq3'])
        s.error?.contains("'star_genomeSAindexNbases' (10xv3: 12, sciRNAseq3: 14)") && s.error.contains("'star_genomeSAsparseD'") ? [] : ["error: ${s.error}".toString()] }],
    ['indices', 'STAR: settings given', {
        def s = Protocols.starIndexSettings([seqtech_parameters: st, star_genomeSAindexNbases: 13, star_genomeSAsparseD: 2], ['10xv3', 'sciRNAseq3'])
        expect.call([s.genomeSAindexNbases, s.genomeSAsparseD, s.error], [13, 2, null]) }],
    ['indices', 'STAR: one protocol', {
        def s = Protocols.starIndexSettings([seqtech_parameters: st], ['sciRNAseq3'])
        expect.call([s.genomeSAindexNbases, s.genomeSAsparseD, s.error], [14, 1, null]) }],
    ['indices', 'salmon k per protocol', {
        expect.call(['10xv3', 'scalebio_quantum_rna', 'scalebio_rna_v1_1'].collect { p -> Protocols.salmonK([seqtech_parameters: st], p) }, [31, 23, 23]) }],
    ['indices', 'salmon k given', {
        expect.call(Protocols.salmonK([seqtech_parameters: st, salmon_index_k: 25], 'scalebio_quantum_rna'), 25) }],

    ['matrices', 'one protocol', {
        expect.call(StarsoloMatrix.rawFileNames([seqtech_parameters: st], ['10xv3']), 'UniqueAndMult-EM.mtx.gz') }],
    ['matrices', 'per protocol', {
        expect.call(StarsoloMatrix.rawFileName([seqtech_parameters: st, protocol: '10xv3'], 'scalebio_quantum_rna'), 'UniqueAndMult-PropUnique.mtx.gz') }],
    ['matrices', 'several, multi-gene first', {
        def sp = st + [custom_unique: [star_soloMultiMappers: 'Unique']]
        expect.call(StarsoloMatrix.rawFileNames([seqtech_parameters: sp], ['custom_unique', 'scalebio_quantum_rna', '10xv3']),
               'UniqueAndMult-EM.mtx.gz UniqueAndMult-PropUnique.mtx.gz matrix.mtx.gz') }],
    ['matrices', 'custom setting for all', {
        expect.call(StarsoloMatrix.rawFileNames([seqtech_parameters: st, star_soloMultiMappers: 'Unique'], ['10xv3', 'scalebio_quantum_rna']), 'matrix.mtx.gz') }],

    ['vendor', 'external, nothing enabled', {
        def got = VendorPipelines.check([run_method: 'external_pipeline_only'], null, ['10xv3', 'parse_biosciences_WT'])
        got.errors.size() == 1 && got.errors[0].contains("no vendor pipeline is enabled for protocols 10xv3, parse_biosciences_WT") ? [] : ["${got}".toString()] }],
    ['vendor', 'external, one of them enabled', {
        def got = VendorPipelines.check([run_method: 'external_pipeline_only', perform_cellranger: true], 'docker', ['10xv3', 'marsseq_v1'])
        expect.call(got, [errors: [], warnings: []]) }],
    ['vendor', 'settings of no protocol in the run', {
        def got = VendorPipelines.check([run_method: 'standard', rhapsody_installation: '/x'], 'docker', ['10xv3', 'marsseq_v1'])
        got.errors.isEmpty() && got.warnings.size() == 1 && got.warnings[0].contains("not for protocols 10xv3, marsseq_v1") ? [] : ["${got}".toString()] }],
    ['vendor', 'external, each protocol its own hint', {
        def got = VendorPipelines.check([run_method: 'external_pipeline_only'], null, ['10xv3', 'dropseq'])
        got.errors.size() == 1 && got.errors[0].contains("Set 'perform_cellranger = true' to run Cell Ranger; or Set 'perform_dropseq_tools = true' to run Drop-seq tools") \
            && !got.errors[0].contains('rhapsody') ? [] : ["${got}".toString()] }],
    ['vendor', 'no list reads the parameter', {
        def got = VendorPipelines.check([run_method: 'external_pipeline_only', protocol: 'marsseq_v1'])
        got.errors.size() == 1 && got.errors[0].contains("protocol 'marsseq_v1' has no vendor pipeline") ? [] : ["${got}".toString()] }],
]

others.each { c ->
    def (name, label, test) = c
    def problems = []
    try {
        problems = test.call()
    } catch (Exception e) {
        problems = ["${e.class.simpleName}: ${e.message}".toString()]
    }
    println "${problems ? 'BAD' : 'OK'}\t${name}\t${label}\t${problems.join('; ')}"
}
NF

LOG="$BCA_TEST_LOGDIR/multi_protocol.log"
if (cd "$WORKDIR" && run_logged "$LOG" nextflow -q run main.nf); then
    for case_name in legacy column shared whitelist velocity indices matrices vendor; do
        expected=$(grep -c "^\s*\['$case_name'," "$WORKDIR/main.nf" || true)
        ok=$(grep -c -P "^OK\t$case_name\t" "$LOG" || true)
        bad=$(grep -P "^BAD\t$case_name\t" "$LOG" | head -2 | tr '\n' ' ' || true)
        if [[ -n "$bad" ]]; then
            record FAIL "$case_name" "$bad"
        elif [[ "$ok" -eq "$expected" ]]; then
            record PASS "$case_name" "$ok of $expected as expected"
        else
            record FAIL "$case_name" "expected $expected results, got $ok; see multi_protocol.log"
        fi
    done
else
    record FAIL "run" "nextflow run failed, see multi_protocol.log"
fi

finish_check
