/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Sequencing protocols of a run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    A run maps every sample with the protocol in its samplesheet row ('protocol' column),
    or, for a samplesheet without that column, with 'protocol'. The protocol travels in
    meta.protocol; processes read their settings as
    params.seqtech_parameters[meta.protocol], workflow code through this class.

    - family(): protocols sharing one pre-processing subworkflow. Only the variants of
      MIXABLE_FAMILIES can be mixed in one run; the other families have run-wide inputs
      (ScaleBio's barcode preparation, Parse's well list, the one 'seqspec_file').
    - check(): the startup checks of the samplesheet's protocols and of the settings
      that cannot be shared by several protocols.
    - whitelist(): a protocol's whitelist tokens from 'bc_whitelist': a string (a run of
      one protocol), or a map from protocol to whitelist(s) (any run).

    Called from workflow code only: a bare 'params' in a process script is hashed by
    object identity and would break -resume (see MappingRateCheck).

    See "Several protocols in one run" in docs/SAMPLESHEET.md.
----------------------------------------------------------------------------------------
*/

class Protocols {

    // The pre-processing subworkflow each protocol runs through
    static final Map<String, List<String>> FAMILIES = [
        '10x'        : ['10xv2', '10xv3', '10xv4'],
        'oak'        : ['oak_v1'],
        'parse'      : ['parse_biosciences_WT_mini', 'parse_biosciences_WT'],
        'splitseq'   : ['splitseq_v1'],
        'bd_rhapsody': ['bd_rhapsody_v1', 'bd_rhapsody_enhancedbeads'],
        'sciRNAseq3' : ['sciRNAseq3'],
        'marsseq'    : ['marsseq_v1', 'marsseq_v2'],
        'dropseq'    : ['dropseq'],
        'scalebio'   : ['scalebio_quantum_rna', 'scalebio_rna_v1_1'],
        'seqspec'    : ['seqspec'],
    ]

    // Families whose variants differ only in per-sample settings, so they can share a run
    static final List<String> MIXABLE_FAMILIES = ['10x', 'bd_rhapsody', 'marsseq']

    // Settings that describe one protocol's read layout: set in a run of several protocols
    // they would be applied to the reads of every protocol, so such a run stops
    static final List<String> LAYOUT_OVERRIDES = [
        'star_soloTypestring', 'star_soloCBmatchWLtype',
        'alevin_bc_geometry', 'alevin_umi_geometry', 'alevin_read_geometry',
        'marsseq_read1_design', 'marsseq_read2_design',
    ]

    // The protocols without a whitelist whose pre-processing writes every barcode it wrote to
    // '<sample><suffix>': MARSSEQ_BUILD_READS and DROPSEQ_BARCODES. STARsolo takes the list as
    // the sample's whitelist (STAR's Velocyto crashes without one); it holds every barcode of
    // the reads, so the barcode check and alevin-fry (whose permit list it would replace) run
    // as without a whitelist.
    static final Map<String, String> GENERATED_WHITELIST_SUFFIXES = [
        'marsseq': '_marsseq_barcodes.txt',
        'dropseq': '_dropseq_barcodes.txt',
    ]

    /** A sample's whitelist files without a barcode list its pre-processing generated. */
    static List withoutGeneratedWhitelist(List files) {
        return (files ?: []).findAll { f -> !GENERATED_WHITELIST_SUFFIXES.values().any { suffix -> f.toString().endsWith(suffix) } }
    }

    /** Every protocol the pipeline supports, in the order of FAMILIES. */
    static List<String> all() {
        return FAMILIES.values().flatten() as List<String>
    }

    /** The family a protocol belongs to, or null for an unknown protocol. */
    static String family(Object protocol) {
        return FAMILIES.find { _family, members -> protocol?.toString() in members }?.key
    }

    /** The protocols of the run that belong to a family. */
    static List<String> ofFamily(List protocols, String name) {
        return protocols.findAll { protocol -> family(protocol) == name }.collect { protocol -> protocol.toString() }
    }

    /** A protocol's block in conf/seqtech_parameters.config, or [:] if it has none. */
    static Map settings(Map params, Object protocol) {
        return (params.seqtech_parameters?.get(protocol?.toString()) ?: [:]) as Map
    }

    /** One setting: the custom parameter when it is set, else the protocol's, else the fallback. */
    static Object setting(Map params, Object protocol, String key, Object fallback = null) {
        if (params[key] != null) {
            return params[key]
        }
        def value = settings(params, protocol)[key]
        return value != null ? value : fallback
    }

    /** The whitelist tokens (URLs or paths) of a value: a whitespace-separated string, or a list of them. */
    static List<String> whitelistTokens(Object value) {
        if (value instanceof Collection) {
            return value.collectMany { item -> item == null ? [] : item.toString().trim().tokenize() } as List<String>
        }
        return given(value) ? value.toString().trim().tokenize() : []
    }

    /**
    * The whitelist tokens (URLs or paths) of one protocol, and how messages name their
    * source, quoted ("'bc_whitelist'", "bc_whitelist['<protocol>']"). 'bc_whitelist' as a
    * map gives the protocol's entry (none without one); as a string, the whitelist of a run
    * of one protocol. A run of several protocols never reads a string 'bc_whitelist'
    * (check() stops it).
    */
    static Map whitelist(Map params, Object protocol, boolean multi) {
        def value = params.bc_whitelist
        if (value instanceof Map) {
            def key = protocol?.toString()
            return [tokens: whitelistTokens(value[key]), param: "bc_whitelist['${key}']".toString()]
        }
        return [tokens: multi ? [] : whitelistTokens(value), param: "'bc_whitelist'"]
    }

    /** The startup errors and warnings of 'bc_whitelist' for the run's protocols. */
    static Map checkWhitelist(Map params, List<String> protocols, List<String> known) {
        def errors   = []
        def warnings = []
        def value    = params.bc_whitelist
        def example  = { -> "bc_whitelist = [${protocols.collect { p -> "'${p}': \"...\"" }.join(', ')}]" }
        if (value instanceof Map) {
            value.each { key, entry ->
                def protocol = key?.toString()
                if (!(protocol in known)) {
                    errors << ("'bc_whitelist' has an entry for '${protocol}', which is not a protocol. Its keys are protocols:\n" +
                        "    ${known.join('\n    ')}").toString()
                } else if (entry != null && !(entry instanceof CharSequence) && !(entry instanceof Collection)) {
                    errors << ("bc_whitelist['${protocol}'] = ${entry}: give the whitelist(s) as URLs or paths, in a string\n" +
                        "separated by whitespace or in a list.").toString()
                } else if (!(protocol in protocols)) {
                    warnings << "bc_whitelist['${protocol}'] is set, but no sample of the samplesheet has protocol '${protocol}'; it is ignored.".toString()
                }
            }
        } else if (value != null && !(value instanceof CharSequence)) {
            errors << ("'bc_whitelist' = ${value}: give the whitelist(s) as URLs or paths separated by whitespace,\n" +
                "or, in a configuration file, as a map from protocol to whitelist(s).").toString()
        } else if (given(value) && protocols.size() > 1) {
            errors << ("'bc_whitelist' is one whitelist, but the samplesheet has several protocols (${protocols.join(', ')}).\n" +
                "Give each protocol its own, as a map in the configuration file:\n    ${example()}").toString()
        }
        return [errors: errors, warnings: warnings]
    }

    /**
    * The protocol of every sample, and the run's startup errors and warnings about them.
    *
    * rows: the samplesheet rows as maps; hasColumn: whether the samplesheet has a 'protocol'
    * column. Returns [bySample: [sample: protocol], protocols: [sorted distinct], errors, warnings].
    */
    static Map check(Map params, List<Map> rows, boolean hasColumn) {
        def errors    = []
        def warnings  = []
        // A protocol needs both its settings and a pre-processing (FAMILIES)
        def defined   = (params.seqtech_parameters ?: [:]).keySet().collect { key -> key.toString() }
        def known     = all().findAll { protocol -> protocol in defined }
        def bySample  = [:]
        def invalid   = { Object value ->
            "Unknown protocol '${value}'. Use one of:\n    ${known.join('\n    ')}\n" +
            "('seqspec' reads the layout of a protocol the pipeline does not support from 'seqspec_file')."
        }

        if (hasColumn) {
            if (given(params.protocol)) {
                warnings << ("The samplesheet has a 'protocol' column, so 'protocol' = '${params.protocol}' is ignored:\n" +
                    "each sample is mapped with the protocol of its row.").toString()
            }
            rows.eachWithIndex { row, idx ->
                def line     = idx + 2    // line 1 is the header
                def sample   = row.sample?.toString()?.trim()
                def protocol = row.protocol?.toString()?.trim()
                if (!sample) {
                    return
                }
                if (!protocol) {
                    errors << "samplesheet line ${line} (${sample}): the 'protocol' column is empty; with the column, every row needs its protocol".toString()
                    return
                }
                if (!(protocol in known)) {
                    errors << "samplesheet line ${line} (${sample}): ${invalid(protocol)}".toString()
                    return
                }
                if (bySample.containsKey(sample) && bySample[sample] != protocol) {
                    errors << "sample '${sample}' gives 'protocol' = '${bySample[sample]}' in one row and '${protocol}' in another".toString()
                    return
                }
                bySample[sample] = protocol
            }
        } else {
            if (!given(params.protocol)) {
                errors << ("No protocol given: set 'protocol' for all samples, or add a 'protocol' column to the samplesheet\n" +
                    "with the protocol of every row (see docs/SAMPLESHEET.md).").toString()
            } else if (!(params.protocol.toString() in known)) {
                errors << invalid(params.protocol).toString()
            } else {
                rows.each { row ->
                    def sample = row.sample?.toString()?.trim()
                    if (sample) {
                        bySample[sample] = params.protocol.toString()
                    }
                }
            }
        }

        def protocols = bySample.values().toSet().sort()
        def multi     = protocols.size() > 1

        if (multi && !errors) {
            def layout = LAYOUT_OVERRIDES.findAll { name -> given(params[name]) }
            if (layout) {
                errors << ("${layout.collect { name -> "'${name}'" }.join(', ')} describe${layout.size() == 1 ? 's' : ''} the read layout of one protocol, but the samplesheet\n" +
                    "has several (${protocols.join(', ')}), whose reads would all be read with it. Unset ${layout.size() == 1 ? 'it' : 'them'},\n" +
                    "or run the samples of each protocol separately.").toString()
            }
            protocols.groupBy { protocol -> family(protocol) }.each { fam, members ->
                if (members.size() > 1 && !(fam in MIXABLE_FAMILIES)) {
                    errors << ("Protocols ${members.join(' and ')} cannot share a run: their pre-processing takes run-wide inputs.\n" +
                        "Run their samples separately. Variants of ${MIXABLE_FAMILIES.join(', ')} can be mixed.").toString()
                }
            }
        }

        // 'bc_whitelist': a string for a run of one protocol, a map from protocol to whitelist(s)
        if (!errors) {
            def wl_check = checkWhitelist(params, protocols as List<String>, known)
            errors.addAll(wl_check.errors)
            warnings.addAll(wl_check.warnings)
        }

        // STAR crashes in Velocyto counting without a whitelist. MARS-seq and Drop-seq have none,
        // so STARsolo takes the barcodes their pre-processing wrote; without it there are none,
        // and STARSOLO_ALIGN leaves Velocyto out
        def generated_without = GENERATED_WHITELIST_SUFFIXES.keySet()
            .collectMany { fam -> ofFamily(protocols as List, fam) }
            .findAll { protocol -> !whitelist(params, protocol, multi).tokens }
        if (!errors && params.perform_velocity && params.perform_demultiplexing == false && generated_without) {
            warnings << ("'perform_velocity' is set, but with 'perform_demultiplexing' = false the ${generated_without.join(' and ')} samples have no\n" +
                "barcode list for STARsolo, which crashes in Velocyto counting without one, so they get no RNA-velocity matrices.").toString()
        }

        return [bySample: bySample, protocols: protocols, errors: errors, warnings: warnings]
    }

    /**
    * The STAR index settings for every protocol of the run: the custom parameter when set,
    * else the protocols' value. One index is built for the run, so protocols that ask for
    * different values (sciRNAseq3 against the others) need the parameter set.
    * Returns [genomeSAindexNbases, genomeSAsparseD, error (or null)].
    */
    static Map starIndexSettings(Map params, List protocols) {
        def resolved = [:]
        def problems = []
        ['star_genomeSAindexNbases', 'star_genomeSAsparseD'].each { key ->
            if (params[key]) {
                resolved[key] = params[key]
                return
            }
            def values = protocols.collect { protocol -> settings(params, protocol)[key] }.findAll { v -> v != null }.toSet()
            if (values.size() > 1) {
                problems << "'${key}' (${protocols.collect { p -> "${p}: ${settings(params, p)[key]}" }.join(', ')})".toString()
            }
            resolved[key] = values ? values.sort()[0] : null
        }
        def error = problems
            ? ("The run builds one STAR index for all samples, but its protocols ask for different index settings:\n    " +
               problems.join('\n    ') + "\nSet them in the configuration file for the run.").toString()
            : null
        return [genomeSAindexNbases: resolved.star_genomeSAindexNbases, genomeSAsparseD: resolved.star_genomeSAsparseD, error: error]
    }

    /** The salmon index k-mer length of a protocol: salmon_index_k, else the protocol's, else 31. */
    static Object salmonK(Map params, Object protocol) {
        return params.salmon_index_k ?: settings(params, protocol).salmon_index_k ?: 31
    }

    // A flag is given when true, a map or list when not empty, a value when it is not blank
    static boolean given(Object value) {
        if (value instanceof Boolean) {
            return value
        }
        if (value instanceof Map || value instanceof Collection) {
            return !value.isEmpty()
        }
        return value != null && value.toString().trim() as boolean
    }
}
