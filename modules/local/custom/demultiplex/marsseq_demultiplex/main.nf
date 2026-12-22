process MARSSEQ_BUILD_READS {
    publishDir path: { "${params.outdir}/demultiplex/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Time follows the FASTQs (params.dynamic_time), never below 45 min
    cpus   2
    memory { BcaResources.attemptMemory(task, '6 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.MARSSEQ_BUILD_READS, [fastq_cDNA, fastq_BC_UMI], 1, 0.75)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pigz:2680f78dbff53ba8' :
        'community.wave.seqera.io/library/python_pigz:f3a8af6cfacef622' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)

    output:
    tuple val(meta), path("${meta.id}_marsseq_cDNA.fastq.gz"), path("${meta.id}_marsseq_BC_UMI.fastq.gz"), path(fastq_indices), path(input_file), emit: reformatted_files
    tuple val(meta), path("${meta.id}_marsseq_reformat.log"), emit: stats
    tuple val(meta), path("${meta.id}_marsseq_barcodes.txt"), emit: barcodes   // every barcode seen: STARsolo's whitelist
    path "versions.yml", emit: versions

    script:
    def marsseq_read1_design = params.marsseq_read1_design ?: params.seqtech_parameters[meta.protocol].marsseq_read1_design
    def marsseq_read2_design = params.marsseq_read2_design ?: params.seqtech_parameters[meta.protocol].marsseq_read2_design

    if (!marsseq_read1_design || !marsseq_read2_design) {
        error "No MARS-seq read design defined for protocol '${meta.protocol}'. Set 'marsseq_read1_design' and 'marsseq_read2_design' in the configuration file."
    }
    """
    echo -e "\\n\\n==================  MARS-seq: Rebuilding reads  =================="
    echo "Processing sample: ${meta}"
    echo "Fastq files: ${fastq_cDNA}, ${fastq_BC_UMI}"
    echo "Read 1 design: ${marsseq_read1_design}"
    echo "Read 2 design: ${marsseq_read2_design}"

    # Strip the ignore bases from read 1 and prepend its batch barcode to the read 2 barcode & UMI.
    # Problems with the designs (many pairs too short, barcodes that look random) are WARNING lines in the log.
    marsseq_build_reads.py \\
        --sample_id ${meta.id} \\
        --fq1 ${fastq_cDNA} \\
        --fq2 ${fastq_BC_UMI} \\
        --read1-design ${marsseq_read1_design} \\
        --read2-design ${marsseq_read2_design} \\
        --min-cdna-length ${params.marsseq_min_cdna_length} \\
        --output . \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > ${meta.id}_marsseq_cDNA.fastq.gz
    printf '' | gzip > ${meta.id}_marsseq_BC_UMI.fastq.gz
    printf 'sample\\t${meta.id}\\n' > ${meta.id}_marsseq_reformat.log
    echo ACGTACGTACGT > ${meta.id}_marsseq_barcodes.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
