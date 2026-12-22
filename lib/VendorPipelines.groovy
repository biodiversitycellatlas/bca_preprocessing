/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Vendor pipelines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Which vendor pipeline a protocol has, which settings enable it, and the startup
    checks on those settings. A vendor pipeline only runs when it is enabled, so a
    missing or misspelt setting used to skip it without a word:

    - 'external_pipeline_only' with no vendor pipeline enabled, or a protocol that has
      none, pre-processed the reads, ran nothing else and reported success;
    - a 'splitpipe_installation' that does not exist skipped split-pipe silently;
    - 'splitpipe_installation' without 'splitpipe_conda_env' failed only at the task;
    - a vendor setting given for another protocol was ignored;
    - a vendor pipeline run under a profile it cannot run under (Cell Ranger without a
      container engine, split-pipe or BD Rhapsody with one) failed only at the task,
      or ran whatever was on the host PATH.

    check() returns the errors and warnings; PIPELINE_INITIALISATION reports them.
    Vendor pipelines are not rerun with 'post_mapping', so there their settings only
    give a warning. An unknown protocol is left to the protocol checks (lib/Protocols.groovy).
    In a run of several protocols every vendor pipeline of one of them is checked.

    See "External pipelines only" in docs/usage.md.

    Every vendor pipeline reports the same way: its subworkflow emits the files the mapping
    statistics read and the cells it called. statsPath() places each file where
    bin/dashboard_mappingstats.py looks for it, and translatesCells() says whether the
    pipeline names its cells by something other than their barcode, so that
    bin/vendor_compare.py needs the whitelist to line them up with STARsolo's.
----------------------------------------------------------------------------------------
*/

import java.nio.file.Files
import java.nio.file.Path

class VendorPipelines {

    // The protocols each vendor pipeline runs for, the settings that belong to it, and where
    // its results sit in the outdir: outdir/stats_dir ('{id}' is the sample), with the files
    // named in stats_subdirs one folder further down. translates_cells: its cells are named
    // by well (split-pipe) or by index (BD Rhapsody) rather than by barcode.
    static final Map<String, Map> PIPELINES = [
        cellranger: [
            name     : 'Cell Ranger',
            protocols: ['10xv2', '10xv3', '10xv4', 'oak_v1'],
            settings : ['perform_cellranger'],
            outdir   : 'CellRanger_pipeline',
            stats_dir: '{id}_count/outs',
        ],
        splitpipe: [
            name     : 'split-pipe',
            protocols: ['parse_biosciences_WT_mini', 'parse_biosciences_WT'],
            settings : ['splitpipe_installation', 'splitpipe_conda_env', 'splitpipe_demultiplex_script', 'splitpipe_kit'],
            outdir   : 'ParseBio_pipeline',
            stats_dir: '{id}',
            stats_subdirs  : ['sample_all_stats.csv': 'all-sample/report'],
            translates_cells: true,
        ],
        rhapsody: [
            name     : 'the BD Rhapsody pipeline',
            protocols: ['bd_rhapsody_v1', 'bd_rhapsody_enhancedbeads'],
            settings : ['rhapsody_installation'],
            outdir   : 'BDrhapsody_pipeline',
            stats_dir: '{id}',
            translates_cells: true,
        ],
        // 'dropseq_tools_bead_repair' is on by default, so it is not a sign the pipeline was asked for
        dropseqtools: [
            name     : 'Drop-seq tools',
            protocols: ['dropseq'],
            settings : ['perform_dropseq_tools', 'dropseq_tools_num_cells', 'dropseq_tools_dge_args'],
            outdir   : 'DropSeqTools_pipeline',
            stats_dir: '{id}',
        ],
    ]

    // Where a vendor pipeline's file sits under the outdir, as bin/dashboard_mappingstats.py
    // reads it, e.g. 'CellRanger_pipeline/S1_count/outs/metrics_summary.csv'
    static String statsPath(String pipeline, Map meta, String fileName) {
        def pipe = PIPELINES[pipeline]
        if (pipe == null) {
            throw new IllegalArgumentException("Unknown vendor pipeline '${pipeline}'")
        }
        def dir = pipe.stats_dir.toString().replace('{id}', meta.id.toString())
        def sub = (pipe.stats_subdirs ?: [:])[fileName]
        return [pipe.outdir, dir, sub, fileName].findAll { part -> part }.join('/')
    }

    // Whether bin/vendor_compare.py needs the sample's whitelist to name the pipeline's cells
    static boolean translatesCells(String pipeline) {
        return PIPELINES[pipeline]?.translates_cells as boolean
    }

    // What 'external_pipeline_only' asks a user to set, per vendor pipeline
    static final Map<String, String> ENABLE_HINTS = [
        cellranger  : "Set 'perform_cellranger = true' to run Cell Ranger",
        splitpipe   : "Set 'splitpipe_installation' and 'splitpipe_conda_env' to run split-pipe",
        rhapsody    : "Set 'rhapsody_installation' to run the BD Rhapsody pipeline",
        dropseqtools: "Set 'perform_dropseq_tools = true' to run Drop-seq tools",
    ]

    // Protocols the pipeline supports that have no vendor pipeline
    static final List<String> NO_VENDOR_PROTOCOLS = [
        'marsseq_v1', 'marsseq_v2', 'sciRNAseq3', 'scalebio_quantum_rna', 'scalebio_rna_v1_1', 'splitseq_v1', 'seqspec'
    ]

    // A flag is given when true, a path or name when it is not blank
    static boolean given(value) {
        if (value instanceof Boolean) {
            return value
        }
        return value != null && value.toString().trim() as boolean
    }

    static boolean pathExists(value) {
        def path = nextflow.Nextflow.file(value.toString().trim())
        return path instanceof Path && Files.exists(path)
    }

    // containerEngine is workflow.containerEngine: null when no container engine is enabled.
    // protocols are the run's (lib/Protocols.groovy); null reads the 'protocol' parameter.
    static Map check(Map params, String containerEngine = null, List protocols = null) {
        def errors   = []
        def warnings = []
        def run_protocols = (protocols != null ? protocols : [params.protocol])
            .findAll { p -> p != null }.collect { p -> p.toString() }
        def protocol_text = run_protocols.size() == 1 ? "protocol '${run_protocols[0]}'" : "protocols ${run_protocols.join(', ')}"
        def method   = params.run_method?.toString()

        def givenSettings = { String key ->
            PIPELINES[key].settings.findAll { name -> given(params[name]) }
        }

        // Nothing is rerun before the mapping results are read back in
        if (method == 'post_mapping') {
            def ignored = PIPELINES.keySet().collectMany { key -> givenSettings.call(key) }
            if (ignored) {
                warnings << (
                    "${ignored.collect { name -> "'${name}'" }.join(', ')} ${ignored.size() == 1 ? 'is' : 'are'} ignored with 'run_method' = 'post_mapping':\n" +
                    "vendor pipelines are not rerun, only everything after mapping is."
                ).toString()
            }
            return [errors: errors, warnings: warnings]
        }

        // An unknown protocol is left to the protocol checks (lib/Protocols.groovy)
        def unknown = run_protocols.findAll { p -> !(p in NO_VENDOR_PROTOCOLS) && !PIPELINES.any { _key, pipeline -> p in pipeline.protocols } }
        if (!run_protocols || unknown) {
            return [errors: errors, warnings: warnings]
        }

        // The vendor pipelines of the run's protocols
        def owned = PIPELINES.findAll { _key, pipeline -> run_protocols.any { p -> p in pipeline.protocols } }.keySet()

        // Settings of a vendor pipeline that no protocol of the run has
        PIPELINES.each { key, pipeline ->
            if (key in owned) {
                return
            }
            def stray = givenSettings.call(key)
            if (stray) {
                warnings << (
                    "${stray.collect { name -> "'${name}'" }.join(', ')} ${stray.size() == 1 ? 'is' : 'are'} ignored: ${stray.size() == 1 ? 'it belongs' : 'they belong'} to ${pipeline.name},\n" +
                    "which runs for ${pipeline.protocols.join(', ')}, not for ${protocol_text}."
                ).toString()
            }
        }

        // Each of the run's own vendor pipelines: is it enabled, and can it run?
        def enabled = [:]
        if ('cellranger' in owned) {
            enabled.cellranger = given(params.perform_cellranger)
        }
        if ('splitpipe' in owned && given(params.splitpipe_installation)) {
            enabled.splitpipe = true
            if (!pathExists(params.splitpipe_installation)) {
                errors << "'splitpipe_installation' = '${params.splitpipe_installation}' does not exist. Correct the path, or unset it to skip split-pipe.".toString()
            }
            if (!given(params.splitpipe_conda_env)) {
                errors << "'splitpipe_installation' is set, but 'splitpipe_conda_env' is not: split-pipe runs from that conda environment (see docs/INSTALLATION_EXTERNAL_PIPELINES.md).".toString()
            }
        }
        if ('dropseqtools' in owned) {
            enabled.dropseqtools = given(params.perform_dropseq_tools)
        }
        if ('rhapsody' in owned && given(params.rhapsody_installation)) {
            enabled.rhapsody = true
            if (!pathExists(params.rhapsody_installation)) {
                errors << "'rhapsody_installation' = '${params.rhapsody_installation}' does not exist. Correct the path, or unset it to skip the BD Rhapsody pipeline.".toString()
            }
        }

        // Each vendor pipeline runs under one kind of profile only: Cell Ranger has a container
        // but no conda environment, split-pipe a conda environment but no container, and the BD
        // Rhapsody pipeline starts its own Singularity containers, which it cannot do from inside one
        if (enabled.cellranger && !containerEngine) {
            warnings << (
                "Cell Ranger has no conda environment: with no container engine (e.g. -profile conda) it runs\n" +
                "the 'cellranger' on the PATH of the compute nodes. Use a container profile (docker, singularity, apptainer) to run it from its image."
            ).toString()
        }
        if (enabled.splitpipe && containerEngine) {
            warnings << (
                "split-pipe has no container: under ${containerEngine}, 'splitpipe_conda_env' is not activated and split-pipe\n" +
                "runs from the PATH of the compute nodes. Use -profile conda (or mamba) to run it from that environment."
            ).toString()
        }
        if (enabled.rhapsody && containerEngine) {
            warnings << (
                "The BD Rhapsody pipeline starts its own containers with 'cwltool --singularity', but under ${containerEngine}\n" +
                "cwltool runs inside a container that has no singularity. Use -profile conda, with singularity or apptainer on the PATH of the compute nodes."
            ).toString()
        }

        if (method == 'external_pipeline_only' && !enabled.any { _key, on -> on }) {
            def stop  = "'run_method' = 'external_pipeline_only' runs only the pre-processing and the vendor pipeline"
            def fixes = owned.collect { key -> ENABLE_HINTS[key] }
            errors << (fixes
                ? "${stop},\nbut no vendor pipeline is enabled for ${protocol_text}. ${fixes.join('; or ')}, or use 'run_method' = 'standard'."
                : "${stop},\nbut ${protocol_text} ${run_protocols.size() == 1 ? 'has' : 'have'} no vendor pipeline, so only the pre-processing would run. Use 'run_method' = 'standard'."
            ).toString()
        }

        return [errors: errors, warnings: warnings]
    }
}
