//
// Subworkflow with functionality specific to the BCA pre-processing pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification            } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet

    main:

    ch_versions = channel.empty()

    //
    // Stop after the help. nf-schema prints the validation.help config and cancels the
    // run, but from 2.5 on the workflow is still reached, which would go on to check and
    // summarise the parameters.
    //
    if (params.help || params.help_full) {
        exit 0
    }

    //
    // Fail fast on command-line values that Nextflow 26.04+ passes as text
    //
    checkCommandLineParamTypes()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba', 'micromamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        "${projectDir}/nextflow_schema.json"
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Fail fast on git submodules that were not checked out
    //
    // GeneExt, 10x_saturate and pavianCore are run from submodules/, so without them the
    // run would only fail once it reaches one of those steps.
    //
    def missing_submodules = [
        'submodules/10x_saturate/saturation_table.py',
        'submodules/GeneExt/geneext.py',
        'submodules/pavianCore/exec/pavianCoreTools.R'
    ].findAll { path -> !file("${projectDir}/${path}").exists() }
    if (missing_submodules) {
        error(
            "Git submodules are missing from ${projectDir}: ${missing_submodules.join(', ')}.\n" +
            "Fetch them with 'git -C ${projectDir} submodule update --init --recursive',\n" +
            "or clone the pipeline with 'git clone --recurse-submodules'."
        )
    }

    //
    // Fail fast on doublet options that would silently do nothing
    //
    // Doublet detection annotates the consensus calls, doublet filtering additionally removes
    // them from the matrix. Both are independent of 'perform_cellsweep': the calls reach the
    // published AnnData through MTX_TO_H5AD whether or not CellSweep ran.
    //
    if (params.perform_doublet_filtering && !params.perform_doublet_detection) {
        error(
            "'perform_doublet_filtering' is set, but 'perform_doublet_detection' is false.\n" +
            "There would be no doublet calls to filter on: either enable 'perform_doublet_detection',\n" +
            "or unset 'perform_doublet_filtering'."
        )
    }

    //
    // 'demuxafy_sif' is retired: the doublet callers run from their own conda environments
    // and containers, under every profile
    //
    if (params.demuxafy_sif) {
        log.warn(
            "'demuxafy_sif' is deprecated and has no effect: Scrublet and scDblFinder no longer run\n" +
            "from the Demuxafy image. Remove it from your configuration; an image an earlier run\n" +
            "downloaded to <outdir>/containers/demuxafy can be deleted."
        )
    }

    //
    // 'perform_featurecounts' is retired: CALC_READ_METRICS runs for every STARsolo BAM,
    // since PERCELL_METRICS takes its per-barcode counts from it
    //
    if (params.perform_featurecounts != null) {
        log.warn(
            "'perform_featurecounts' is deprecated and has no effect: the mtDNA, rRNA and antisense\n" +
            "read metrics now run for every STARsolo BAM. Remove it from your configuration."
        )
    }

    //
    // 'ref_gtf_alt' is retired: the Cell Ranger and split-pipe references use 'ref_gtf'
    //
    if (params.ref_gtf_alt != null) {
        log.warn(
            "'ref_gtf_alt' is deprecated and has no effect: the Cell Ranger and split-pipe\n" +
            "references are built from 'ref_gtf'. Remove it from your configuration."
        )
    }

    //
    // 'ambient_rna_remover' is retired: CellSweep is the only ambient RNA method left,
    // switched on and off with 'perform_cellsweep'
    //
    if (params.ambient_rna_remover != null) {
        log.warn(
            "'ambient_rna_remover' is deprecated and has no effect: CellSweep is switched on and off\n" +
            "with 'perform_cellsweep' (true by default). Replace it in your configuration."
        )
    }

    //
    // 'gene_annotation*' is retired: renamed to 'pfam_annotation*', so the PFAM domain file
    // is not mistaken for the GTF
    //
    ['gene_annotation', 'gene_annotation_format', 'gene_annotation_id_col', 'gene_annotation_pfam_col', 'gene_annotation_name_col']
        .findAll { name -> params[name] != null }
        .each { name ->
            log.warn(
                "'${name}' is deprecated and has no effect: it was renamed to '${name.replace('gene_annotation', 'pfam_annotation')}'.\n" +
                "Rename it in your configuration."
            )
        }

    //
    // Fail fast on metacell options that would fail late or silently do nothing
    //
    // The metacells are grouped at the very end of a run, and the selection is applied on
    // a rerun, so a misnamed column or a stale selection would otherwise only surface
    // hours in -- or, for the annotation, not at all: an unmatched column reads as "no
    // gene has a domain" and the report just hides its PFAM panel.
    //
    if (params.perform_metacells) {
        if (!(params.run_method in ["standard", "post_mapping"])) {
            error("'perform_metacells' needs the filtered matrices, which only run_method 'standard' or 'post_mapping' produce.")
        }
        if (!(params.mc2_target_metacell_size instanceof Number) || params.mc2_target_metacell_size < 2) {
            error("'mc2_target_metacell_size' = '${params.mc2_target_metacell_size}' must be a number of cells, at least 2.")
        }
        if (!(params.mc2_target_metacell_umis instanceof Number) || params.mc2_target_metacell_umis < 1) {
            error("'mc2_target_metacell_umis' = '${params.mc2_target_metacell_umis}' must be a number of UMIs, at least 1.")
        }
        if (!(params.metacell_gene_mode in ["drop", "flag"])) {
            error("Unknown 'metacell_gene_mode' = '${params.metacell_gene_mode}'. Use one of: drop, flag.")
        }
        def pfam_annotation = params.pfam_annotation
        if (pfam_annotation) {
            def pfam_format   = params.pfam_annotation_format
            def pfam_id_col   = params.pfam_annotation_id_col
            def pfam_pfam_col = params.pfam_annotation_pfam_col
            def pfam_name_col = params.pfam_annotation_name_col
            def formats = ["auto", "table", "emapper", "pfamscan", "headerless"]
            if (!(pfam_format in formats)) {
                error("Unknown 'pfam_annotation_format' = '${pfam_format}'. Use one of: ${formats.join(', ')}.")
            }
            def annotation = file(pfam_annotation)
            if (!annotation.exists()) {
                error("'pfam_annotation' = '${pfam_annotation}' does not exist.")
            }
            // The format is detected as build_gene_table.py's detect_format does it: from the
            // first line that is neither blank nor a '##' comment (eggNOG-mapper's preamble),
            // a pfam_scan.pl comment counting as such a line. 200 lines pass both preambles.
            def head     = annotation.withReader { reader -> (1..200).collect { _n -> reader.readLine() } }
            def isPfamscanComment = { line -> line.startsWith("#") && (line.contains("pfam_scan") || line.contains("<seq id>")) }
            def first    = head.find { line -> line != null && line.trim() && (!line.startsWith("##") || isPfamscanComment.call(line)) } ?: ""
            def pfamscan = isPfamscanComment.call(first)
            def columns  = first.split("\t", -1).collect { col -> col.trim().replaceFirst(/^#+/, "") }
            def format  = pfam_format
            if (format == "auto") {
                format = pfamscan ? "pfamscan"
                    : first.startsWith("#query") ? "emapper"
                    : pfam_id_col in columns ? "table"
                    : "headerless"
            }
            if (format in ["table", "emapper"]) {
                // eggNOG-mapper's own column names stand in for the defaults
                def wanted = [
                    [pfam_id_col,   format == "emapper" ? "query" : null],
                    [pfam_pfam_col, format == "emapper" ? "PFAMs" : null],
                ]
                if (pfam_name_col) wanted << [pfam_name_col, null]
                def absent = wanted.findAll { alts -> !alts.any { col -> col && col in columns } }.collect { alts -> alts[0] }
                if (absent) {
                    error(
                        "'pfam_annotation' (read as '${format}') has no column(s) ${absent.join(', ')} in its header (${columns.join(', ')}).\n" +
                        "Set 'pfam_annotation_id_col', 'pfam_annotation_pfam_col' (and 'pfam_annotation_name_col') to its identifier, domain (and name) columns."
                    )
                }
            }
            if (format == "headerless" && columns.drop(3).any { col -> col }) {
                error(
                    "'pfam_annotation' has ${columns.size()} columns but no header with column '${pfam_id_col}'.\n" +
                    "A file without header has 'id, domains' or 'id, name, domains'. For a file with header, set\n" +
                    "'pfam_annotation_id_col' and 'pfam_annotation_pfam_col' to its identifier and domain columns."
                )
            }
        }
        if (!params.perform_doublet_detection) {
            log.warn("'perform_metacells' is set without 'perform_doublet_detection': the filtering report will have no doublet percentages to filter on.")
        }
        if (!params.mt_contig?.toString()?.trim()) {
            log.warn("'mt_contig' is empty: no gene is flagged mitochondrial, so every mito percentage in the filtering report will be 0.")
        }
    }

    if (params.metacell_selection) {
        if (!params.perform_metacells) {
            error("'metacell_selection' is applied to the metacells, so it needs 'perform_metacells' (and -resume, to reuse them).")
        }
        def selection_file = file(params.metacell_selection)
        if (!selection_file.exists()) {
            error("'metacell_selection' = '${params.metacell_selection}' does not exist.")
        }
        def selection = null
        try {
            selection = new groovy.json.JsonSlurper().parse(selection_file)
        } catch (Exception e) {
            error("'metacell_selection' = '${params.metacell_selection}' is not valid JSON: ${e.message}")
        }
        if (!(selection instanceof Map) || selection.schema != "bca_metacell_selection" || selection.schema_version != 1) {
            error(
                "'metacell_selection' = '${params.metacell_selection}' is not a selection exported from\n" +
                "filtering_report.html (expected schema 'bca_metacell_selection', version 1)."
            )
        }
    }

    //
    // Fail fast on an unknown run method or cell-calling method
    //
    def valid_run_methods = ["standard", "geneext_only", "external_pipeline_only", "post_mapping"]
    if (!(params.run_method in valid_run_methods)) {
        error("Unknown 'run_method' = '${params.run_method}'. Use one of: ${valid_run_methods.join(', ')}.")
    }

    def valid_cellfilter_methods = ["star_solocellfilter", "second_derivative", "manual_cutoff", "published_barcodes"]
    if (!(params.cellfilter_method in valid_cellfilter_methods)) {
        error("Unknown 'cellfilter_method' = '${params.cellfilter_method}'. Use one of: ${valid_cellfilter_methods.join(', ')}.")
    }

    //
    // Fail fast on mapping-rate check settings, and clear verdicts left by an earlier
    // attempt of this session (-resume) so they cannot cancel a rerun with new settings
    //
    if (!(params.published_barcodes_min_match instanceof Number) || params.published_barcodes_min_match < 0 || params.published_barcodes_min_match > 1) {
        error("'published_barcodes_min_match' = '${params.published_barcodes_min_match}' must be a fraction between 0 and 1.")
    }
    if (!(params.mapping_rate_action in MappingRateCheck.VALID_ACTIONS)) {
        error("Unknown 'mapping_rate_action' = '${params.mapping_rate_action}'. Use one of: ${MappingRateCheck.VALID_ACTIONS.join(', ')}.")
    }
    if (!(params.min_mapping_rate instanceof Number) || params.min_mapping_rate < 0 || params.min_mapping_rate > 100) {
        error("'min_mapping_rate' = '${params.min_mapping_rate}' must be a percentage between 0 and 100 (0 disables the check).")
    }
    MappingRateCheck.reset(workflow)

    if (!(params.kraken_confidence instanceof Number) || params.kraken_confidence < 0 || params.kraken_confidence > 1) {
        error("'kraken_confidence' = '${params.kraken_confidence}' must be a number between 0 and 1 (0 is kraken2's default).")
    }

    // The barcode check runs before mapping and follows mapping_rate_action
    if (!(params.min_barcode_match instanceof Number) || params.min_barcode_match < 0 || params.min_barcode_match > 100) {
        error("'min_barcode_match' = '${params.min_barcode_match}' must be a percentage between 0 and 100 (0 disables the check).")
    }
    if (!(params.barcode_check_reads instanceof Number) || params.barcode_check_reads < 1) {
        error("'barcode_check_reads' = '${params.barcode_check_reads}' must be a number of reads, at least 1.")
    }

    if (!(params.geneext_downstream in AnalyticalRuns.VALID_GENEEXT_DOWNSTREAM)) {
        error("Unknown 'geneext_downstream' = '${params.geneext_downstream}'. Use one of: ${AnalyticalRuns.VALID_GENEEXT_DOWNSTREAM.join(', ')}.")
    }

    //
    // Fail fast on a GeneExt run that cannot produce a BAM
    //
    // GeneExt reads the alignments, so without a BAM there is nothing to extend from. Left
    // unchecked the run succeeds and writes no annotation at all: the BAM channel stays
    // empty, collect() on it emits nothing, and the merge and GeneExt never run.
    //
    if (params.run_method in ["standard", "geneext_only"] && !params.star_generateBAM) {
        def geneext_input = AnalyticalRuns.plan(params).geneext_input
        if (geneext_input == 'own_run' && !params.geneext_bam_only) {
            error(
                "GeneExt reads a STARsolo pass of its own here, which with both 'star_generateBAM'\n" +
                "and 'geneext_bam_only' unset writes no BAM, so no extended annotation would be\n" +
                "written. Leave 'geneext_bam_only' set, or enable 'star_generateBAM'."
            )
        }
        if (geneext_input == 'reuse_standard') {
            error(
                "With 'geneext_downstream' = 'both', GeneExt reads the BAMs of the standard '_starsolo'\n" +
                "run, which 'star_generateBAM' = false does not write, so no extended annotation would\n" +
                "be written. Enable 'star_generateBAM', or set 'geneext_downstream' = 'geneext_only'."
            )
        }
    }

    //
    // Fail fast on a samplesheet that is not given or not there
    //
    // Checked here as well as by the schema, since validation can be switched off. The
    // samplesheet path itself is read against the launch directory, like every parameter.
    //
    if (!params.input) {
        error("No samplesheet given: set 'input' to the path of the samplesheet (CSV).")
    }
    def samples_file = file(params.input)
    if (!samples_file.exists()) {
        error("'input' = '${params.input}' does not exist (relative paths are read from the launch directory, ${workflow.launchDir}).")
    }

    //
    // Fail fast on a 'post_mapping' run with nothing to pick up
    //
    // The mode reads a previous run's published mapping results back in rather than
    // mapping again, so those results have to be there before anything is scheduled.
    //
    if (params.run_method == "post_mapping") {
        def prev_dir = file(params.previous_outdir ?: params.outdir)
        if (!prev_dir.exists()) {
            error(
                "'run_method' = 'post_mapping' reads a previous run's mapping results from\n" +
                "${prev_dir}, which does not exist. Set 'previous_outdir' to that run's results directory."
            )
        }
        if (!file("${prev_dir}/mapping_STARsolo").exists() && !file("${prev_dir}/mapping_alevin").exists()) {
            error(
                "'run_method' = 'post_mapping' found neither 'mapping_STARsolo/' nor 'mapping_alevin/'\n" +
                "under ${prev_dir}, so there are no mapping results to pick up.\n" +
                "Set 'previous_outdir' to the results directory of the run to continue from."
            )
        }
    }

    def samplesheet_rows = samples_file.splitCsv(header: true, sep: ',')

    //
    // The protocol of every sample: its row's 'protocol' column, or for a samplesheet
    // without that column the 'protocol' parameter (lib/Protocols.groovy). A run of
    // several protocols cannot share 'bc_whitelist' or a read-layout setting.
    //
    def protocol_check = Protocols.check(params, samplesheet_rows, samplesheetHasProtocolColumn(samples_file))
    protocol_check.warnings.each { message -> log.warn(message) }
    if (protocol_check.errors) {
        error("The protocols of the run cannot be used:\n  " + protocol_check.errors.join("\n  "))
    }
    def protocol_of = protocol_check.bySample
    def run_protocols = protocol_check.protocols
    if (run_protocols.size() > 1) {
        log.info "Protocols of the run: ${run_protocols.collect { p -> "${p} (${protocol_of.values().count { sp -> sp == p }} sample(s))" }.join(', ')}"
    }

    //
    // Fail fast on vendor pipeline settings that would silently do nothing
    //
    // An 'external_pipeline_only' run with no vendor pipeline to run would only pre-process
    // and still report success, and a vendor installation that does not exist would be
    // skipped without a word. Settings of a vendor pipeline no protocol of the run has, or
    // given with 'post_mapping', are only warned about, as is a vendor pipeline enabled under
    // a profile it cannot run under (it may still be on the compute nodes' PATH).
    //
    def vendor_check = VendorPipelines.check(params, workflow.containerEngine, run_protocols)
    vendor_check.warnings.each { message -> log.warn(message) }
    if (vendor_check.errors) {
        error(vendor_check.errors.join("\n"))
    }

    //
    // Fail fast on STAR extra arguments that repeat an option the pipeline gives STAR itself
    //
    // STAR refuses an option given twice, but only once mapping starts, after the index is
    // built. Options of the read layout are fine: the extra arguments replace them.
    //
    def star_runs = AnalyticalRuns.plan(params)
    if (params.run_method != 'post_mapping' && (star_runs.star_standard || star_runs.star_geneext || star_runs.geneext_input)) {
        def star_problems = ([StarSettings.templateConflicts(params.star_extraargs, "'star_extraargs'")] +
            run_protocols.collect { protocol ->
                StarSettings.templateConflicts(Protocols.settings(params, protocol).star_extraargs,
                    "The 'star_extraargs' of protocol '${protocol}' in conf/seqtech_parameters.config".toString())
            }).findAll { message -> message }
        if (star_problems) {
            error(star_problems.join("\n"))
        }
    }

    //
    // Fail fast on manual cutoffs that are not actually given
    //
    // The cutoff is per sample and has no sensible default, so a missing one would
    // silently fall back to the second-derivative call it was meant to replace.
    //
    // An empty column is not a cutoff, so it is not worth warning about
    def has_cutoffs = samplesheet_rows.any { row -> row.manual_cutoff?.toString()?.trim() }

    if (params.cellfilter_method == "manual_cutoff") {
        def without_cutoff = samplesheet_rows
            .findAll { row -> !(row.manual_cutoff?.toString()?.trim()) }
            .collect { row -> row.sample }
            .unique()

        if (without_cutoff) {
            error(
                "'cellfilter_method' = 'manual_cutoff' needs a 'manual_cutoff' column in the samplesheet\n" +
                "giving the UMI threshold for every sample, but it is missing for: ${without_cutoff.join(', ')}."
            )
        }
    } else if (has_cutoffs) {
        log.warn(
            "The samplesheet gives a 'manual_cutoff' for one or more samples, but 'cellfilter_method' is " +
            "'${params.cellfilter_method}'. Those cutoffs will be ignored; set " +
            "'cellfilter_method' to 'manual_cutoff' to apply them."
        )
    }

    //
    // Published cell lists: the cells a publication kept, one file per sample
    //
    // Under cellfilter_method = 'published_barcodes' they are the cell call, so every sample
    // needs one; under any other method a list only annotates the sample's objects. The
    // files are resolved like the FASTQs, and kept out of meta for the same reason as the
    // sample groups below: adding a list to a finished run must not re-map every sample.
    // The workflows read them again through runPublishedBarcodeLists().
    //
    def published_lists = publishedBarcodeLists(samplesheet_rows, samples_file.parent)

    if (params.cellfilter_method == "published_barcodes") {
        def without_list = samplesheet_rows
            .collect { row -> row.sample?.toString()?.trim() }
            .findAll { sample -> sample && !published_lists.containsKey(sample) }
            .unique()
        if (without_list) {
            error(
                "'cellfilter_method' = 'published_barcodes' keeps the cells listed in the samplesheet's 'published_barcodes'\n" +
                "column, but no list is given for: ${without_list.join(', ')}. Give every sample a list, or use another\n" +
                "cellfilter_method to only annotate the samples that have one."
            )
        }
    }

    //
    // Sample groups: 'qc_report' pools samples in the dashboard, 'filtering_report' pools
    // their cell-called objects into one Metacell2 run and one filtering report entry
    //
    // Both are read here rather than carried in meta: every process hashes meta, so a
    // group added to a finished run would otherwise re-map every sample on -resume.
    //
    def groups_of_samples = sampleGroups(samplesheet_rows)

    //
    // Resolve the FASTQs of every row, and fail fast on the ones that are not there
    //
    // A relative path is read against the samplesheet's own folder, so a samplesheet can sit
    // next to its data and the run be launched from anywhere. Samplesheets written before
    // that were read against the launch directory, so a path only found there is still used,
    // with a warning. A FASTQ that is named but missing used to be dropped silently, leaving
    // the sample with fewer reads or none; 'post_mapping' reads only the sample names, so it
    // does not need the FASTQs to still be there.
    //
    def needs_fastqs   = params.run_method != "post_mapping"
    def sheet_dir      = samples_file.parent
    def problems       = []
    def from_launchdir = []

    def resolved_rows = samplesheet_rows.withIndex().collect { row, idx ->
        def line   = idx + 2    // line 1 is the header
        def sample = row.sample?.toString()?.trim()
        if (!sample) {
            problems << "line ${line}: no 'sample'"
        }
        // A row gives its reads either as FASTQs or as unaligned CRAM/BAM files ('cram')
        def is_cram = row.cram?.toString()?.trim() as boolean
        if (is_cram && (row.fastq_cDNA?.toString()?.trim() || row.fastq_BC_UMI?.toString()?.trim() || row.fastq_indices?.toString()?.trim())) {
            problems << "line ${line} (${sample}): give the reads either as 'cram' or as FASTQs, not both"
        }
        def fastqs = ['fastq_cDNA', 'fastq_BC_UMI', 'fastq_indices', 'cram'].collectEntries { col ->
            def value = row[col]?.toString()?.trim()
            if (!value) {
                if (needs_fastqs && !is_cram && col in ['fastq_cDNA', 'fastq_BC_UMI']) {
                    problems << "line ${line} (${sample}): no '${col}' (or 'cram')"
                }
                return [col, []]
            }
            def resolved = resolveSamplesheetPath(value, sheet_dir)
            if (!resolved.files && needs_fastqs) {
                problems << "line ${line} (${sample}): '${col}' = '${value}' not found (looked for ${resolved.tried.join(' and ')})"
            }
            if (resolved.from_launchdir) {
                from_launchdir << value
            }
            [col, resolved.files]
        }
        [sample, row, fastqs]
    }

    if (problems) {
        error(
            "The samplesheet ${samples_file} names FASTQs that cannot be used:\n  " +
            problems.join("\n  ") + "\n" +
            "Relative paths are read against the samplesheet's folder, ${sheet_dir}."
        )
    }
    if (from_launchdir) {
        log.warn(
            "${from_launchdir.size()} FASTQ path(s) in ${samples_file} were not found next to the samplesheet,\n" +
            "only relative to the launch directory (e.g. '${from_launchdir[0]}'). Relative paths are now read\n" +
            "against the samplesheet's folder, ${sheet_dir}; update the samplesheet, or use absolute paths."
        )
    }

    //
    // CRAM input: fail fast on combinations the pipeline cannot read
    //
    // Checked per protocol: in a run of several protocols only some samples may come as CRAMs
    def cram_rows  = samplesheet_rows.findAll { row -> row.cram?.toString()?.trim() }
    if (cram_rows) {
        def cram_protocols = cram_rows.collect { row -> protocol_of[row.sample?.toString()?.trim()] }.findAll { p -> p }.unique()
        cram_protocols.each { protocol ->
            def seqtech = Protocols.settings(params, protocol)
            if (params.cram_type == 'ultima' && Protocols.family(protocol) != 'scalebio') {
                error("'cram_type' = 'ultima' reads ScaleBio barcodes from the Ultima trimmer's tags, so it needs a ScaleBio protocol (got '${protocol}' for a sample read from CRAMs).")
            }
            if (params.cram_type == 'illumina' && !seqtech.cdna_read) {
                error("CRAM input needs to know which read holds the cDNA ('cdna_read' in conf/seqtech_parameters.config), which protocol '${protocol}' does not set.")
            }
            if (params.cram_type == 'ultima' && !(params.scalebio_ultima_umi ?: seqtech.scalebio_ultima_umi)) {
                error(
                    "Ultima CRAMs: protocol '${protocol}' has no default UMI location; set 'scalebio_ultima_umi' to where the Ultima trimmer left the UMI, either 'tag:XX'\n" +
                    "(a SAM tag) or 'seq:START:LENGTH' (its place in the read, 0-based; it is cut from the cDNA).\n" +
                    "Look at a read with: samtools view ${cram_rows[0].cram} | head -1"
                )
            }
            if (params.cram_type == 'ultima' && !(params.scalebio_ultima_tags ?: seqtech.scalebio_ultima_tags)) {
                error("Ultima CRAMs: protocol '${protocol}' has no default barcode tags; set 'scalebio_ultima_tags' (e.g. 'lig=b1,rt=b2,pcr=RG').")
            }
        }
        if (params.cram_type == 'ultima' && !params.star_soloStrand) {
            log.info(
                "Ultima CRAMs: 'star_soloStrand' is not set, so the ${cram_rows.size()} samplesheet row(s) read from CRAMs are counted on the\n" +
                "reverse strand (Ultima reads are antisense to the gene). Set 'star_soloStrand' to count another strand."
            )
        }
    }

    // One entry per sample: the rows of a sample (e.g. its lanes) are merged, with the
    // metadata of its first row
    def samples = resolved_rows
        .groupBy { entry -> entry[0] }
        .collect { sample, entries ->
            def row  = entries[0][1]
            def formats = entries.collect { entry -> entry[2].cram ? 'cram' : 'fastq' }.unique()
            if (formats.size() > 1) {
                error("Sample '${sample}' gives its reads as CRAMs in some rows and as FASTQs in others; use one or the other.")
            }
            def meta = [
                id             : sample,
                protocol       : protocol_of[sample],
                expected_cells : row.expected_cells ? row.expected_cells.toInteger() : null,
                manual_cutoff  : row.manual_cutoff ? row.manual_cutoff.toInteger() : null,
                p5             : row.p5 ? row.p5 : '',
                p7             : row.p7 ? row.p7 : '',
                rt             : row.rt ? row.rt : '',
                input_format   : formats[0],
            ]
            // CRAMs take the cDNA slot until they are converted (or demultiplexed, Ultima)
            def is_cram = formats[0] == 'cram'
            [
                meta,
                entries.collectMany { entry -> is_cram ? entry[2].cram : entry[2].fastq_cDNA },
                entries.collectMany { entry -> entry[2].fastq_BC_UMI },
                entries.collectMany { entry -> entry[2].fastq_indices },
                samples_file
            ]
        }

    def ch_samplesheet = channel.fromList(samples)

    emit:
    samplesheet   = ch_samplesheet
    sample_groups = channel.value(groups_of_samples)
    versions      = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "${projectDir}/nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Fail fast on command-line values that would be read with the wrong type
//
// Up to Nextflow 25.10, '--perform_kraken false' arrives as a boolean and '--min_mapping_rate 20'
// as a number. From 26.04 every command-line value is text, and text is true whatever it says,
// so the first would switch Kraken on and the second would fail the range check. A -params-file
// or a -c config file keeps the types on every version. 'true' as text still reads as true, and
// nf-schema (2.7.2 and later) validates command-line text as the type the schema gives, so a bare
// flag such as '--version' or '--perform_kraken' (text 'true' on 26.04) is fine. nf-schema only
// casts the copy it validates, not params, which is why 'false' and numbers are still stopped here.
//
def checkCommandLineParamTypes() {
    def given = (workflow.commandLine ?: '').tokenize(' ')
        .findAll { token -> token.startsWith('--') }
        .collect { token -> token.substring(2).tokenize('=')[0] }
        .unique()

    def param_types = schemaParamTypes()
    def mistyped = given.findAll { name ->
        def value = params.containsKey(name) ? params.get(name) : null
        def types = param_types[name]
        value instanceof CharSequence
            && !(types != null && 'string' in types)
            && value.toString().trim() ==~ /(?i)false|-?\d+(\.\d+)?/
    }

    if (mistyped) {
        def yaml = mistyped.collect { name -> "    ${name}: ${params.get(name).toString().trim().toLowerCase()}" }
        error(
            "Nextflow ${workflow.nextflow.version} passes command-line parameters as text, so " +
            "${mistyped.collect { name -> "'--${name} ${params.get(name)}'" }.join(', ')} would not be read as\n" +
            "a boolean or number ('false' as text counts as true). Set them in a params file instead,\n" +
            "e.g. params.yml:\n\n" +
            yaml.join('\n') + "\n\n" +
            "and run with '-params-file params.yml', or set them in the -c config file."
        )
    }
}

//
// The types nextflow_schema.json declares for each parameter, as a list (a parameter may allow
// several, e.g. ["boolean", "string"])
//
def schemaParamTypes() {
    def schema_file = file("${projectDir}/nextflow_schema.json")
    if (!schema_file.exists()) {
        return [:]
    }
    def schema = new groovy.json.JsonSlurper().parseText(schema_file.text)
    def groups = ((schema['$defs'] ?: schema['definitions'] ?: [:]) as Map).values().toList() + [schema]
    return groups.collectEntries { group ->
        ((group['properties'] ?: [:]) as Map).collectEntries { name, spec -> [name, [spec['type']].flatten()] }
    }
}

//
// Whether the samplesheet has a 'protocol' column, read from its header: splitCsv only
// shows the columns through the rows, and a column may be present but empty in a row
//
def samplesheetHasProtocolColumn(samples_file) {
    def header = samples_file.withReader { reader -> reader.readLine() } ?: ''
    return header.replace('﻿', '').split(',').collect { col -> col.trim().replaceAll(/^"|"$/, '') }.contains('protocol')
}

//
// The protocols of the run, sorted: those of the samplesheet's 'protocol' column, or the
// 'protocol' parameter. Read again here, rather than passed out of PIPELINE_INITIALISATION,
// since the workflows decide on them while they are being built, before any channel emits.
// PIPELINE_INITIALISATION has already stopped the run on a samplesheet that fails the checks.
//
def runProtocols() {
    def samples_file = file(params.input)
    def rows = samples_file.splitCsv(header: true, sep: ',')
    return Protocols.check(params, rows, samplesheetHasProtocolColumn(samples_file)).protocols
}

//
// The samplesheet's published cell lists, as [sample: file] (publishedBarcodeLists). Read
// again here, like runProtocols(), so the workflows that use them need no channel threaded
// through every mapping pass; PIPELINE_INITIALISATION has already stopped the run on a
// list that cannot be found.
//
def runPublishedBarcodeLists() {
    def samples_file = file(params.input)
    return publishedBarcodeLists(samples_file.splitCsv(header: true, sep: ','), samples_file.parent)
}

//
// The sample groups of the samplesheet, as [qc_report: [sample: group], filtering_report: [sample: group]]
//
// An empty column leaves a sample ungrouped. Every row of a sample must give the same
// group, a group may not be named like a sample (the outputs and the reports would
// collide), and it may not end in an analytical-run suffix, which the reports strip to
// find a run's sample. A group of one sample is allowed: it runs under the group's name.
//
def sampleGroups(List rows) {
    def run_suffixes = ['_starsolo', '_subsampled_starsolo', '_geneext_starsolo',
                        '_geneext_subsampled_starsolo', '_alevinfry', '_geneext_alevinfry']
    def sample_names = rows.collect { row -> row.sample?.toString()?.trim() }.findAll { s -> s }.toSet()
    def problems = []
    def groups   = [:]

    ['qc_report', 'filtering_report'].each { col ->
        def by_sample = [:]
        rows.each { row ->
            def sample = row.sample?.toString()?.trim()
            if (!sample) {
                return
            }
            def group = row[col]?.toString()?.trim() ?: ''
            if (by_sample.containsKey(sample) && by_sample[sample] != group) {
                problems << "sample '${sample}' gives '${col}' = '${by_sample[sample]}' in one row and '${group}' in another"
            }
            by_sample[sample] = group
        }
        def grouped = by_sample.findAll { _sample, group -> group }
        if (col == 'filtering_report') {
            // The pooled object names its cells '<sample>:<barcode>'
            grouped.keySet().findAll { sample -> sample.contains(':') }.each { sample ->
                problems << "sample '${sample}' is in a 'filtering_report' group, so its name cannot hold ':'"
            }
        }
        // toSet(), not unique(): unique() works in place, which a map's values view refuses
        grouped.values().toSet().each { group ->
            if (group in sample_names) {
                problems << "'${col}' group '${group}' has the name of a sample; give the group a name of its own"
            }
            def suffix = run_suffixes.find { sfx -> group.endsWith(sfx) }
            if (suffix) {
                problems << "'${col}' group '${group}' ends in '${suffix}', which names an analytical run; rename the group"
            }
        }
        grouped.groupBy { _sample, group -> group }.each { group, members ->
            if (members.size() == 1) {
                log.info "'${col}' group '${group}' holds only ${members.keySet().first()}; it runs under the group's name."
            }
        }
        groups[col] = grouped
    }

    if (problems) {
        error("The sample groups of the samplesheet cannot be used:\n  " + problems.join("\n  "))
    }
    if (groups.filtering_report && !params.perform_metacells) {
        log.warn(
            "The samplesheet sets 'filtering_report' groups, which pool samples into one Metacell2 run,\n" +
            "but 'perform_metacells' is false, so they are ignored."
        )
    }
    return groups
}

//
// The samplesheet's 'published_barcodes' lists, as [sample: file]
//
// A sample's rows (e.g. its lanes) must agree on the list. Paths are read like the FASTQs'
// (resolveSamplesheetPath); one that names no file, or several, fails the run here rather
// than when the list is first read, which can be hours in.
//
def publishedBarcodeLists(rows, sheet_dir) {
    def lists    = [:]
    def problems = []
    rows.withIndex().each { row, idx ->
        def sample = row.sample?.toString()?.trim()
        def value  = row.published_barcodes?.toString()?.trim()
        if (!sample || !value) {
            return
        }
        def resolved = resolveSamplesheetPath(value, sheet_dir)
        if (resolved.files.size() != 1) {
            problems << "line ${idx + 2} (${sample}): 'published_barcodes' = '${value}' " +
                (resolved.files ? "names ${resolved.files.size()} files, not one" : "not found (looked for ${resolved.tried.join(' and ')})")
            return
        }
        def list_file = resolved.files[0]
        if (lists.containsKey(sample) && lists[sample].toUriString() != list_file.toUriString()) {
            problems << "line ${idx + 2} (${sample}): another 'published_barcodes' than on an earlier row of this sample"
            return
        }
        lists[sample] = list_file
    }
    if (problems) {
        error("The samplesheet's published cell lists cannot be used:\n  " + problems.join("\n  "))
    }
    return lists
}

// Resolve one samplesheet path to the files it names
//
// An absolute path or a URI (s3://, https://, ...) is used as it is, and '~/' is expanded to
// the home directory, which file() does not do. A relative path is read against the
// samplesheet's folder first and then, for samplesheets written before that, against the
// launch directory. A glob (e.g. the index reads 'name_I*') gives every file it matches, and
// one matching nothing counts as missing.
//
def resolveSamplesheetPath(String value, sheet_dir) {
    def is_glob = value ==~ /.*[*?\[{].*/
    def lookup  = { String path -> is_glob ? (files(path) as List) : [file(path)].findAll { f -> f.exists() } }

    if (value.startsWith('~/')) {
        def in_home = System.getProperty('user.home') + value.substring(1)
        return [files: lookup.call(in_home), tried: [in_home], from_launchdir: false]
    }
    if (value ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/ || value.startsWith('/')) {
        return [files: lookup.call(value), tried: [value], from_launchdir: false]
    }

    def next_to_sheet = sheet_dir.resolve(value).toUriString()
    def found = lookup.call(next_to_sheet)
    if (found) {
        return [files: found, tried: [next_to_sheet], from_launchdir: false]
    }

    def in_launchdir = workflow.launchDir.resolve(value).toString()
    if (in_launchdir == next_to_sheet) {
        return [files: [], tried: [next_to_sheet], from_launchdir: false]
    }
    found = lookup.call(in_launchdir)
    return [files: found, tried: [next_to_sheet, in_launchdir], from_launchdir: found as boolean]
}


//
// Generate methods description for MultiQC
//
def toolCitationText() {

    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics , 34(17), i884-i890. doi: /10.1093/bioinformatics/bty560</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047-3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
