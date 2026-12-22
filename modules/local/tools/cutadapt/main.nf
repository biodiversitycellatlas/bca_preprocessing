process RM_VARBASES {
    tag "${meta.id}"
    label 'process_low'


    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/cutadapt:5.2--5505472a18e9cce0' :
        'community.wave.seqera.io/library/cutadapt:5.2--0bf1fa95d2357cb7' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)

    output:
    tuple val(meta), path("noVB_${meta.id}_R2_001.fastq.gz"), path("noVB_${meta.id}_R1_001.fastq.gz"), path(fastq_indices), path(input_file), emit: trimmed_files
    path "versions.yml", emit: versions

    script:
    """
    # Run cutadapt to remove the variable bases
    cutadapt \\
        -j ${task.cpus} \\
        -g "^A" -g "^GT" -g "^TCA" \\
        --quality-cutoff 0 \\
        -o noVB_${meta.id}_R1_001.fastq.gz -p noVB_${meta.id}_R2_001.fastq.gz \\
        ${fastq_BC_UMI} ${fastq_cDNA}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > noVB_${meta.id}_R1_001.fastq.gz
    printf '' | gzip > noVB_${meta.id}_R2_001.fastq.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: stub
    END_VERSIONS
    """
}
