process PARSEBIO_CUSTOM_DEMUX {
    publishDir path: { "${params.outdir}/demultiplex/demux_custom/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Time follows the reads (params.dynamic_time), never below 4 h.
    cpus   1
    memory { BcaResources.attemptMemory(task, '2 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.PARSEBIO_CUSTOM_DEMUX, [fastq_cDNA, fastq_BC_UMI], 1, 4)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python:3.14.2--0bd36b5fd9edb930' :
        'community.wave.seqera.io/library/python:3.14.2--0562a0df3245213a' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path(whitelist, stageAs: 'splitwells_whitelist/*')

    output:
    tuple val(meta), path("*group*_R1*"), path("*group*_R2*"), path(fastq_indices), path(input_file), emit: splitted_files
    path "versions.yml", emit: versions

    script:
    """
    echo -e "\\n\\n==================  Parse Biosciences: Custom Demultiplexing  =================="
    echo "Processing sample: ${meta}"
    echo "Fastq files: ${fastq_cDNA}, ${fastq_BC_UMI}"
    echo "Group id: ${meta.id}, wells (rt): ${meta.rt}"

    # Run Parse Biosciences demultiplexing script
    parsebio_custom_demux.py \\
        --sample_id ${meta.id} \\
        --fq1 ${fastq_cDNA} \\
        --fq2 ${fastq_BC_UMI} \\
        --whitelist ${whitelist} \\
        --group ${meta.id} ${meta.rt} \\
        --output . \\
        --barcode_start 50 \\
        --barcode_end 58 \\
        --max_edit_dist 2

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > ${meta.id}_group_${meta.id}_R1.fastq.gz
    printf '' | gzip > ${meta.id}_group_${meta.id}_R2.fastq.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
