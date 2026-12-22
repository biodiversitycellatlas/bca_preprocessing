
// Retrieve one setting from custom parameters if set, otherwise from the protocol's block in conf/seqtech_parameters.config
def setting(Map seqtech, String key, Object fallback = null) {
    return params[key] != null ? params[key] : (seqtech[key] != null ? seqtech[key] : fallback)
}

process STARSOLO_ALIGN {
    publishDir path: { "${params.outdir}/mapping_STARsolo/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Memory and time track the size of the FASTQs being read, never below what the genome index needs.
    // A bam_only pass (GeneExt input: no solo features, tags or unmapped reads) has its own,
    // smaller memory entry. A GeneExt re-mapping takes its time from the earlier pass over the
    // same reads (prior_minutes, by base sample id) when that is known.
    // CPUs step up above a size in params.dynamic_cpus, and by default 8 while unset, and stay
    // the same on a retry. A retry doubles only what the failure called for: time after a
    // wall-time kill (140), memory after an out-of-memory kill (137) or STAR's "not enough
    // memory for BAM sorting" (exited as BcaResources.STAR_SORT_EXIT_CODE, see the script),
    // both otherwise, and both on the third attempt. Memory also covers what STAR still holds when it sorts
    // the BAM (held_per_gb in params.dynamic_memory, BcaResources.starMemory()).
    cpus   { BcaResources.tieredCpus(
        params.dynamic_cpus?.STARSOLO_ALIGN, [fastq_cDNA, fastq_BC_UMI], 1, 8) }
    time   { BcaResources.attemptTime(task,
        BcaResources.priorTime(params.dynamic_time?.STARSOLO_ALIGN, prior_minutes?.get(meta.base_id),
            BcaResources.scaledTime(params.dynamic_time?.STARSOLO_ALIGN, [fastq_cDNA, fastq_BC_UMI], 1, 7))) }
    memory { BcaResources.attemptMemory(task,
        BcaResources.starMemory(
            bam_only ? params.dynamic_memory?.STARSOLO_ALIGN_BAM_ONLY : params.dynamic_memory?.STARSOLO_ALIGN,
            [fastq_cDNA, fastq_BC_UMI], 32, genome_index_files)) }

    // A third attempt: a sample that maps several times slower per GB than the time model
    // assumes needs more than one doubling
    maxRetries 2

    // Exit 42 from bin/mapping_rate_guard.sh (mapping rate below params.min_mapping_rate)
    // aborts the pipeline or drops the sample; other exit codes follow conf/base.config.
    errorStrategy { MappingRateCheck.errorStrategy(task, params) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/htslib_samtools_seqspec_star_pruned:cef769c7e3b03dd0' :
        'community.wave.seqera.io/library/htslib_samtools_seqspec_star_pruned:583718e0c3d7bddd' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path(bc_whitelist, stageAs: 'whitelist_?/*')  // in barcode-segment order; empty without a whitelist
    val bam_only
    path genome_index_files
    path(seqspec_layout, stageAs: 'seqspec_layout/*')
    val mapping_flag_dir
    val prior_minutes   // [base_id: minutes] of an earlier STAR pass over the same reads; [:] for none

    output:
    tuple val(meta), path("*_Log.final.out"),                   emit: log_final_file
    tuple val(meta), path("*_Log.out"),                         emit: log_file
    tuple val(meta), path("*_Solo.out"),                        emit: star_solodir
    tuple val(meta), path("*_Solo.out/GeneFull_Ex50pAS/raw"),   emit: genefull50_raw_dir, optional: true
    tuple val(meta), path("*_Solo.out/GeneFull_Ex50pAS/filtered"),      emit: genefull50_filtered_dir, optional: true
    tuple val(meta), path("*_Solo.out/GeneFull_Ex50pAS/Summary.csv"),   emit: summary_csv, optional: true
    tuple val(meta), path("*_Solo.out/GeneFull_Ex50pAS/CellReads.stats"), emit: cellreads_stats, optional: true
    tuple val(meta), path("*_Solo.out/GeneFull_Ex50pAS/UMIperCellSorted.txt"), emit: umi_per_cell, optional: true
    tuple val(meta), path("*_Solo.out/Velocyto/raw"),           emit: velocyto_raw_dir, optional: true
    tuple val(meta), path("*_Aligned.sortedByCoord.out.bam"),   emit: bam_file, optional: true
    path "versions.yml",                                        emit: versions

    script:
    // Retrieve settings from custom parameters if set, otherwise from conf/seqtech_parameters.config.
    def seqtech = params.seqtech_parameters[meta.protocol]

    def star_soloTypestring    = setting(seqtech, 'star_soloTypestring')
    def star_soloCBmatchWLtype = setting(seqtech, 'star_soloCBmatchWLtype')
    def star_soloUMIfiltering  = setting(seqtech, 'star_soloUMIfiltering')
    def star_soloMultiMappers  = setting(seqtech, 'star_soloMultiMappers')
    def star_soloUMIdedup      = setting(seqtech, 'star_soloUMIdedup')
    def star_soloFeatures      = setting(seqtech, 'star_soloFeatures')
    def star_clipAdapterType   = setting(seqtech, 'star_clipAdapterType')
    def star_outFilterScoreMin = setting(seqtech, 'star_outFilterScoreMin')
    def star_outSAMunmapped    = setting(seqtech, 'star_outSAMunmapped')
    def star_outSAMattributes  = setting(seqtech, 'star_outSAMattributes')
    def star_solocellfilter    = setting(seqtech, 'star_solocellfilter')

    // Protocol 'seqspec': the barcode layout comes from the seqspec file, unless
    // star_soloTypestring is set. A split-barcode layout (CB_UMI_Complex) cannot use the
    // 1MM_multi* whitelist matching of CB_UMI_Simple, so it switches to the layout's
    // matching, unless star_soloCBmatchWLtype is set.
    def use_seqspec_layout     = meta.protocol == 'seqspec' && seqspec_layout && !star_soloTypestring
    def keep_cbmatch           = params.star_soloCBmatchWLtype != null || !"${star_soloCBmatchWLtype}".startsWith('1MM_multi')

    // The protocol's extra arguments, then the custom ones: a custom option replaces the
    // protocol's option of the same name, the others are kept (lib/StarSettings.groovy)
    def star_extraargs         = StarSettings.mergeArgs(seqtech.star_extraargs, params.star_extraargs)

    // Options of the extra arguments replace the read layout's own of the same name (e.g.
    // --soloBarcodeReadLength of a seqspec layout), as STAR refuses an option given twice.
    // The options the pipeline writes into the command line itself cannot be repeated there:
    // PIPELINE_INITIALISATION stops such a run (StarSettings.templateConflicts).
    def extra_options          = StarSettings.options(star_extraargs).join(' ')

    // star_soloStrand, or by default Reverse for a sample read from an Ultima CRAM and Forward otherwise
    def star_soloStrand        = StarSettings.strand(params.star_soloStrand, params.cram_type, meta.input_format)

    // Minimal STARsolo run with only one feature enabled for 'geneext_only' mode.
    def solo_features = bam_only ? ['Gene'] : star_soloFeatures.tokenize(' ').findAll { it }

    // Convert empty bc_whitelist to None
    def whitelists = (bc_whitelist instanceof List ? bc_whitelist : [bc_whitelist]).findAll { wl -> wl }
    def safe_bc_whitelist = whitelists ? whitelists.join(' ') : 'None'

    // params.perform_velocity adds the spliced/unspliced/ambiguous matrices used for RNA
    // velocity. STAR computes Velocyto from the Gene feature and exits without it, so Gene is
    // added back for a custom star_soloFeatures that left it out. STAR 2.7.11b segfaults in
    // Velocyto counting without a whitelist (MARS-seq has none), so such a sample gets none:
    // its Velocyto/raw output is optional and the velocity steps skip the sample.
    def velocity_skipped = params.perform_velocity && !bam_only && !whitelists
    if (velocity_skipped) {
        solo_features = solo_features.findAll { feature -> feature != 'Velocyto' }
    } else if (params.perform_velocity && !bam_only) {
        if (!solo_features.contains('Gene')) { solo_features = ['Gene'] + solo_features }
        if (!solo_features.contains('Velocyto')) { solo_features << 'Velocyto' }
    }
    def star_soloFeatures_effective = solo_features.join(' ')

    def star_solocellfilter_effective  = bam_only ? 'None' : star_solocellfilter
    def star_soloCellReadStats         = bam_only ? 'None' : 'Standard'

    // Disable unmapped reads for 'geneext_only' mode.
    def star_outSAMunmapped_effective  = bam_only ? 'None' : star_outSAMunmapped

    // Reads always arrive as gzipped FASTQs: CRAM input is converted (CRAM_TO_FASTQ) or
    // demultiplexed (SCALEBIO_DEMUX, Ultima) before mapping
    def read_files_command   = "pigz -dc -p ${task.cpus}"
    def input_files          = "${fastq_cDNA} ${fastq_BC_UMI}"

    // The barcode, UMI and gene tags are dropped when nothing will read them: either because
    // no BAM is written at all, or because the BAM exists only for GeneExt, which reads
    // coverage rather than tags. GX/GN/sM are in this list for the protocols that request them.
    def removableTags = ['CR', 'UR', 'CB', 'UB', 'GX', 'GN', 'sM']
    def star_outSAMattributes_effective = star_outSAMattributes
    if( params.star_generateBAM == false || bam_only ) {
        star_outSAMattributes_effective = star_outSAMattributes
            .split(/\s+/)
            .findAll { !(it in removableTags) }
            .join(' ')
    }

    // If star_generateBAM is false, do not output BAM (omit --outSAMtype), 'bam_only' forces it back on.
    def outSAMtype_option = (params.star_generateBAM || bam_only) ? '--outSAMtype BAM SortedByCoordinate' : '--outSAMtype None'

    // Calculated in BcaResources.bamSortRam(), which returns a note and the byte count:
    // the allocation less the index and what STAR still holds at sort time, estimated
    // from the FASTQs. params.star_limitBAMsortRAM overrides whenever it is set to something non-zero.
    def bamsort = BcaResources.bamSortRam(params.star_limitBAMsortRAM, task.memory, genome_index_files,
        bam_only ? params.dynamic_memory?.STARSOLO_ALIGN_BAM_ONLY : params.dynamic_memory?.STARSOLO_ALIGN,
        [fastq_cDNA, fastq_BC_UMI])

    // Mapping-rate check: STAR runs under bin/mapping_rate_guard.sh, which reads
    // Log.progress.out once mapping_rate_check_reads reads are processed, and Log.final.out
    // at the end. It shares a verdict with alevin-fry through the base sample id.
    def mapping_guard = MappingRateCheck.enabled(params.skip_mapping_rate_check, params.min_mapping_rate)
        ? "mapping_rate_guard.sh run --mapper star" +
          " --flag-dir ${mapping_flag_dir} --sample ${meta.base_id ?: meta.id} --label ${meta.id}" +
          " --min ${params.min_mapping_rate} --check-reads ${params.mapping_rate_check_reads ?: 0}" +
          " --poll ${params.mapping_rate_poll_secs ?: 60}" +
          " --progress ${meta.id}_Log.progress.out --report ${meta.id}_Log.final.out --"
        : ''
    def mapping_guard_note = mapping_guard
        ? "min ${params.min_mapping_rate}%, action ${params.mapping_rate_action}"
        : 'disabled'

    """
    echo -e "\\n\\n==============  MAPPING STARSOLO  ================"
    echo "Mapping sample ${meta.id} with STARsolo"
    echo "FASTQ cDNA: ${fastq_cDNA}"
    echo "FASTQ BC & UMI: ${fastq_BC_UMI}"
    echo "Genome index directory: ${genome_index_files}"
    echo "Barcode whitelist: ${safe_bc_whitelist}"
    echo "Expected cells: ${meta.expected_cells}"
    echo "limitBAMsortRAM: ${bamsort.note}"
    echo "star_soloTypestring: ${star_soloTypestring}"
    echo "star_soloStrand (effective): ${star_soloStrand}"
    echo "star_extraargs (effective): ${star_extraargs}"
    echo "star_generateBAM: ${params.star_generateBAM}"
    echo "bam_only (GeneExt): ${bam_only}"
    echo "star_solocellfilter (effective): ${star_solocellfilter_effective}"
    echo "star_soloFeatures (effective): ${star_soloFeatures_effective}"
    ${velocity_skipped ? 'echo "perform_velocity: no Velocyto for this sample, STAR crashes in Velocyto counting without a barcode whitelist"' : ''}
    echo "star_soloCellReadStats (effective): ${star_soloCellReadStats}"
    echo "star_outSAMunmapped (effective): ${star_outSAMunmapped_effective}"
    echo "star_outSAMattributes (effective): ${star_outSAMattributes_effective}"
    echo "outSAMtype_option: ${outSAMtype_option}"
    echo "Mapping-rate check: ${mapping_guard_note}"

    SOLO_TYPE_STRING="${star_soloTypestring}"
    SOLO_CB_MATCH="${star_soloCBmatchWLtype}"
    if [[ "${use_seqspec_layout}" == "true" ]]; then
        # Barcode layout derived from the seqspec file (SEQSPEC_LAYOUT, bin/seqspec_layout.py)
        source ${seqspec_layout}
        SOLO_TYPE_STRING="\${SEQSPEC_STAR_TYPE}"
        if [[ -n "\${SEQSPEC_STAR_CBMATCH}" && "${keep_cbmatch}" == "false" ]]; then
            echo "soloCBmatchWLtype: ${star_soloCBmatchWLtype} works only for CB_UMI_Simple; the seqspec layout uses \${SEQSPEC_STAR_CBMATCH}"
            SOLO_CB_MATCH="\${SEQSPEC_STAR_CBMATCH}"
        fi
    fi
    # The layout without the options star_extraargs sets again (bin/drop_star_options.sh)
    SOLO_TYPE_STRING="\$(drop_star_options.sh "\${SOLO_TYPE_STRING}" ${extra_options})"
    echo "SOLO_TYPE_STRING: \${SOLO_TYPE_STRING}"
    echo "soloCBmatchWLtype (effective): \${SOLO_CB_MATCH}"

    # STAR reads only plain-text whitelists: a gzipped one is decompressed first
    SOLO_WHITELIST=""
    n_wl=0
    for wl in ${safe_bc_whitelist}; do
        n_wl=\$(( n_wl + 1 ))
        if [[ "\$wl" != "None" ]] && pigz -t "\$wl" 2>/dev/null; then
            pigz -dc "\$wl" > "whitelist_plain_\${n_wl}.txt"
            echo "Whitelist \${wl} is gzipped: decompressed to whitelist_plain_\${n_wl}.txt"
            wl="whitelist_plain_\${n_wl}.txt"
        fi
        SOLO_WHITELIST="\${SOLO_WHITELIST} \${wl}"
    done

    # Adjust soloCellFilter arguments. "None" takes no parameters of its own.
    SOLO_CELL_FILTER_ARGS=""
    if [[ "${star_solocellfilter_effective}" == "None" ]]; then
        SOLO_CELL_FILTER_ARGS="None"
    elif [[ "${star_solocellfilter_effective}" == "EmptyDrops_CR" ]]; then
        SOLO_CELL_FILTER_ARGS="${star_solocellfilter_effective} ${meta.expected_cells} 0.99 10 45000 90000 500 0.01 20000 0.01 10000"
    else
        SOLO_CELL_FILTER_ARGS="${star_solocellfilter_effective} ${meta.expected_cells} 0.99 10"
    fi

    echo "SOLO_CELL_FILTER_ARGS: \${SOLO_CELL_FILTER_ARGS}"

    # Mapping step and generating count matrix using STAR
    star_rc=0
    ${mapping_guard} STAR \\
        --runThreadN ${task.cpus} \\
        \${SOLO_TYPE_STRING} \\
        --readFilesIn ${input_files} \\
        --genomeDir ${genome_index_files} \\
        --readFilesCommand ${read_files_command} \\
        --soloCBmatchWLtype \${SOLO_CB_MATCH} \\
        --soloUMIfiltering ${star_soloUMIfiltering} \\
        --soloMultiMappers ${star_soloMultiMappers} \\
        --soloUMIdedup ${star_soloUMIdedup} \\
        --soloFeatures ${star_soloFeatures_effective} \\
        --soloCBwhitelist \${SOLO_WHITELIST} \\
        --soloCellReadStats ${star_soloCellReadStats} \\
        --soloCellFilter \${SOLO_CELL_FILTER_ARGS} \\
        --clipAdapterType ${star_clipAdapterType} \\
        --outFilterScoreMin ${star_outFilterScoreMin} \\
        --outSAMunmapped ${star_outSAMunmapped_effective} \\
        --outSAMattributes ${star_outSAMattributes_effective} \\
        ${outSAMtype_option} \\
        --outFileNamePrefix ${meta.id}_ \\
        --genomeChrSetMitochondrial ${params.mt_contig} \\
        --limitBAMsortRAM ${bamsort.bytes} \\
        --soloStrand ${star_soloStrand} \\
        ${star_extraargs} \\
        || star_rc=\$?

    # STAR stops with "not enough memory for BAM sorting" when its largest sort bin is above
    # --limitBAMsortRAM, with exit 102, as for a bad parameter. It is exited with
    # ${BcaResources.STAR_SORT_EXIT_CODE} instead, which is retried with doubled memory and so
    # a larger budget (lib/BcaResources.groovy). Every other exit, the mapping-rate check's
    # included, passes through unchanged.
    if [[ \$star_rc -ne 0 ]]; then
        if grep -q "not enough memory for BAM sorting" ${meta.id}_Log.out 2>/dev/null; then
            needed=\$(grep -m1 -o "Max memory needed for sorting = [0-9]*" ${meta.id}_Log.out | grep -o "[0-9]*\$" || true)
            echo "STAR's largest sort bin (\${needed:-unknown} bytes) is above --limitBAMsortRAM ${bamsort.bytes}: exiting ${BcaResources.STAR_SORT_EXIT_CODE} to retry with more memory" >&2
            exit ${BcaResources.STAR_SORT_EXIT_CODE}
        fi
        exit \$star_rc
    fi

    # STAR insists on writing a raw matrix for the one feature it counted; nothing reads it
    # in this mode. Summary.csv and Barcodes.stats are kept as free QC on the alignment.
    if [[ "${bam_only}" == "true" ]]; then
        echo "bam_only: removing the unread Gene raw matrix, keeping Summary.csv and Barcodes.stats"
        rm -rf ${meta.id}_Solo.out/Gene/raw
    fi

    # The matrices and their barcode and feature lists, gzipped as Cell Ranger v3 writes them
    # (lib/StarsoloMatrix.groovy). The stats files (CellReads.stats, UMIperCellSorted.txt,
    # Summary.csv, ...) stay plain.
    find ${meta.id}_Solo.out -type f \\( -name '*.mtx' -o -name '*.tsv' \\) -print0 \\
        | xargs -0 -r pigz -p ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version)
    END_VERSIONS
    """

    stub:
    def seqtech_stub = params.seqtech_parameters[meta.protocol]
    def solo_features = bam_only ? ['Gene'] : setting(seqtech_stub, 'star_soloFeatures').tokenize(' ').findAll { it }
    def has_whitelist = (bc_whitelist instanceof List ? bc_whitelist : [bc_whitelist]).findAll { wl -> wl }
    if (params.perform_velocity && !bam_only) {
        if (!has_whitelist) {
            solo_features = solo_features.findAll { feature -> feature != 'Velocyto' }
        } else {
            if (!solo_features.contains('Gene')) { solo_features = ['Gene'] + solo_features }
            if (!solo_features.contains('Velocyto')) { solo_features << 'Velocyto' }
        }
    }
    def multi_type = setting(seqtech_stub, 'star_soloMultiMappers', 'Unique').tokenize(' ').find { type -> type != 'Unique' }
    def cell_filter = bam_only ? 'None' : setting(seqtech_stub, 'star_solocellfilter')
    def feature_dirs = solo_features.collect { feature ->
        def raw = "${meta.id}_Solo.out/${feature}/raw"
        def lines = []
        if (feature == 'Velocyto') {
            lines << "mkdir -p ${raw}"
            lines << "for f in spliced unspliced ambiguous; do printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > ${raw}/\$f.mtx.gz; done"
        } else if (!(bam_only && feature == 'Gene')) {
            lines << "mkdir -p ${raw}"
            lines << "printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > ${raw}/matrix.mtx.gz"
            if (multi_type) {
                lines << "printf '%%%%MatrixMarket matrix coordinate real general\\n0 0 0\\n' | gzip > ${raw}/UniqueAndMult-${multi_type}.mtx.gz"
            }
        } else {
            lines << "mkdir -p ${meta.id}_Solo.out/${feature}"
        }
        if (feature != 'Velocyto' && !(bam_only && feature == 'Gene')) {
            lines << "printf '' | gzip > ${raw}/barcodes.tsv.gz"
            lines << "printf '' | gzip > ${raw}/features.tsv.gz"
        } else if (feature == 'Velocyto') {
            lines << "printf '' | gzip > ${raw}/barcodes.tsv.gz"
            lines << "printf '' | gzip > ${raw}/features.tsv.gz"
        }
        if (cell_filter != 'None' && feature != 'Velocyto') {
            lines << "mkdir -p ${meta.id}_Solo.out/${feature}/filtered"
            lines << "printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > ${meta.id}_Solo.out/${feature}/filtered/matrix.mtx.gz"
            lines << "printf '' | gzip > ${meta.id}_Solo.out/${feature}/filtered/barcodes.tsv.gz"
            lines << "printf '' | gzip > ${meta.id}_Solo.out/${feature}/filtered/features.tsv.gz"
        }
        if (feature != 'Velocyto') {
            lines << "printf 'Number of Reads,1000\\n' > ${meta.id}_Solo.out/${feature}/Summary.csv"
            if (!bam_only) {
                lines << "printf 'CB\\tcbMatch\\tcbPerfect\\tcbMMunique\\tcbMMmultiple\\texonic\\tintronic\\tmito\\tgenomeU\\tgenomeM\\tfeatureU\\tfeatureM\\tnGenesUnique\\tnUMIunique\\tnUMImulti\\n' > ${meta.id}_Solo.out/${feature}/CellReads.stats"
                lines << "printf '1000\\n500\\n100\\n10\\n' > ${meta.id}_Solo.out/${feature}/UMIperCellSorted.txt"
            }
        }
        lines.join('\n    ')
    }.join('\n    ')
    def bam_line = (params.star_generateBAM || bam_only) ? "touch ${meta.id}_Aligned.sortedByCoord.out.bam" : ''
    """
    printf '                                 Started job on |\\tSep 30 10:00:00\\n' > ${meta.id}_Log.final.out
    printf '                                Finished on |\\tSep 30 10:05:00\\n' >> ${meta.id}_Log.final.out
    printf '                          Number of input reads |\\t1000\\n' >> ${meta.id}_Log.final.out
    printf '                        Uniquely mapped reads %% |\\t90.00%%\\n' >> ${meta.id}_Log.final.out
    echo stub > ${meta.id}_Log.out
    echo stub > ${meta.id}_Log.progress.out
    mkdir -p ${meta.id}_Solo.out
    ${feature_dirs}
    ${bam_line}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: stub
    END_VERSIONS
    """
}
