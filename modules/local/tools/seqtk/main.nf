process SUBSAMPLE_FASTQS {
    tag "${meta.id}"

    // Time follows the FASTQs.
    cpus   2
    memory { BcaResources.attemptMemory(task, '12 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.SUBSAMPLE_FASTQS, [fastq_cDNA, fastq_BC_UMI], 1, 4)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/seqtk_pigz_gzip:d149a1002a332e56' :
        'community.wave.seqera.io/library/seqtk_pigz_gzip:2ccc46549294c318' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)

    output:
    tuple val(meta), path("${meta.id}_subsampled_cDNA.fastq.gz"), path("${meta.id}_subsampled_BC_UMI.fastq.gz"), path("${meta.id}_subsampled_indices/"), path(input_file), emit: subsampled_files
    path "versions.yml", emit: versions

    script:
    """
    echo "================== SUBSAMPLE FASTQs =================="
    echo "Sample ID: ${meta.id}"
    echo "Subsampling to ${params.subsample_nreads} reads"

    SEED=100
    NREADS=${params.subsample_nreads}
    COMPRESSOR="pigz -p ${task.cpus}"

    echo "[1/2] Subsampling paired reads..."
    seqtk sample -s\$SEED ${fastq_cDNA} \$NREADS | \$COMPRESSOR > ${meta.id}_subsampled_cDNA.fastq.gz
    seqtk sample -s\$SEED ${fastq_BC_UMI} \$NREADS | \$COMPRESSOR > ${meta.id}_subsampled_BC_UMI.fastq.gz

    mkdir -p ${meta.id}_subsampled_indices

    if [ -n "${fastq_indices}" ]; then
        echo "[2/2] Subsampling index reads..."
        for idx in ${fastq_indices}; do
            base=\$(basename \$idx .fastq.gz)
            seqtk sample -s\$SEED \$idx \$NREADS | \$COMPRESSOR > ${meta.id}_subsampled_indices/${meta.id}_subsampled_\${base}.fastq.gz
        done
    else
        echo "No index FASTQs provided. Skipping index subsampling."
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: \$(echo \$(seqtk 2>&1 | grep Version | sed 's/Version: //'))
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > ${meta.id}_subsampled_cDNA.fastq.gz
    printf '' | gzip > ${meta.id}_subsampled_BC_UMI.fastq.gz
    mkdir -p ${meta.id}_subsampled_indices
    for idx in ${fastq_indices}; do
        base=\$(basename \$idx .fastq.gz)
        printf '' | gzip > ${meta.id}_subsampled_indices/${meta.id}_subsampled_\${base}.fastq.gz
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seqtk: stub
    END_VERSIONS
    """
}
