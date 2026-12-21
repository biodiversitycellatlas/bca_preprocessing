/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    STAR settings resolved from several sources
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The strand that is counted, and STAR's extra arguments: how they merge with the
    protocol's own, and which options the pipeline sets itself so they cannot be repeated.

    Both take the values they need rather than 'params': a bare 'params' in a process
    script is hashed by object identity and would break -resume (see MappingRateCheck).
----------------------------------------------------------------------------------------
*/

class StarSettings {

    /**
    * The options STARSOLO_ALIGN writes into STAR's command line itself, with what sets each.
    * STAR refuses an option given twice, so star_extraargs cannot repeat them; check() stops
    * the run when it does. The read layout (star_soloTypestring, or a seqspec file's) is not
    * here: options of star_extraargs replace the layout's own (bin/drop_star_options.sh).
    */
    static final Map<String, String> TEMPLATE_OPTIONS = [
        '--runThreadN'               : "the task's CPUs",
        '--readFilesIn'              : 'the samplesheet',
        '--genomeDir'                : "'star_index', or the index the run builds",
        '--readFilesCommand'         : 'the pipeline (gzipped FASTQs)',
        '--soloCBmatchWLtype'        : "'star_soloCBmatchWLtype'",
        '--soloUMIfiltering'         : "'star_soloUMIfiltering'",
        '--soloMultiMappers'         : "'star_soloMultiMappers'",
        '--soloUMIdedup'             : "'star_soloUMIdedup'",
        '--soloFeatures'             : "'star_soloFeatures' (and 'perform_velocity')",
        '--soloCBwhitelist'          : "'bc_whitelist'",
        '--soloCellReadStats'        : 'the pipeline',
        '--soloCellFilter'           : "'star_solocellfilter' and the samplesheet's 'expected_cells'",
        '--clipAdapterType'          : "'star_clipAdapterType'",
        '--outFilterScoreMin'        : "'star_outFilterScoreMin'",
        '--outSAMunmapped'           : "'star_outSAMunmapped'",
        '--outSAMattributes'         : "'star_outSAMattributes'",
        '--outSAMtype'               : "'star_generateBAM'",
        '--outFileNamePrefix'        : 'the pipeline',
        '--genomeChrSetMitochondrial': "'mt_contig'",
        '--limitBAMsortRAM'          : "'star_limitBAMsortRAM'",
        '--soloStrand'               : "'star_soloStrand'",
    ]

    /** The options (tokens starting with '--') of a STAR argument string, in order. */
    static List<String> options(Object args) {
        return (args ?: '').toString().tokenize().findAll { token -> token.startsWith('--') }
    }

    /**
    * The startup check of STAR's extra arguments: an option the pipeline already writes into
    * STAR's command line (TEMPLATE_OPTIONS) would be given twice, which STAR refuses only once
    * mapping starts. 'source' names where the arguments come from, for the message. Returns
    * the error, or null.
    */
    static String templateConflicts(Object args, String source) {
        def repeated = options(args).findAll { option -> TEMPLATE_OPTIONS.containsKey(option) }.unique()
        if (!repeated) {
            return null
        }
        return ("${source} repeats ${repeated.size() == 1 ? 'an option' : 'options'} the pipeline already gives STAR, which STAR refuses:\n" +
            repeated.collect { option -> "    ${option}: set through ${TEMPLATE_OPTIONS[option]}" }.join('\n') +
            "\nRemove ${repeated.size() == 1 ? 'it' : 'them'} from ${source}.").toString()
    }

    /**
    * The strand counted for a sample (STAR --soloStrand; alevin-fry and the antisense
    * metrics follow it): star_soloStrand when it is set. Otherwise 'Reverse' for a sample
    * read from an Ultima CRAM, whose reads are antisense to the gene, and 'Forward' for
    * every other sample.
    */
    static String strand(Object soloStrand, Object cramType, Object inputFormat) {
        if (soloStrand) {
            return soloStrand.toString()
        }
        return (cramType == 'ultima' && inputFormat == 'cram') ? 'Reverse' : 'Forward'
    }

    /**
    * Drop-seq tools' STRAND_STRATEGY for a STAR strand (strand()): the reads count on the
    * gene's strand (Forward), the opposite one (Reverse) or either (Unstranded).
    */
    static String dropseqToolsStrand(String soloStrand) {
        switch (soloStrand) {
            case 'Reverse':    return 'ANTISENSE'
            case 'Unstranded': return 'BOTH'
            default:           return 'SENSE'
        }
    }

    /**
    * STAR's extra arguments: the protocol's (conf/seqtech_parameters.config), then the
    * custom ones (star_extraargs). STAR refuses an option given twice, so a custom option
    * replaces the protocol's option of the same name, at its place, with all its values.
    */
    static String mergeArgs(Object protocolArgs, Object customArgs) {
        def merged = new LinkedHashMap<String, List<String>>()
        [protocolArgs, customArgs].each { args ->
            String option = null
            (args ?: '').toString().tokenize().each { token ->
                if (token.startsWith('--')) {
                    option = token
                    merged[option] = []
                } else if (option != null) {
                    merged[option] << token
                } else {
                    throw new IllegalArgumentException(
                        "star_extraargs must start with a STAR option ('--name value ...'), but starts with '${token}'.")
                }
            }
        }
        return merged.collect { option, values -> ([option] + values).join(' ') }.join(' ')
    }
}
