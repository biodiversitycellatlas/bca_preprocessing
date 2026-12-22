process SAMTOOLS_MERGE {
    tag "merging_bams"

    // Time follows the BAMs being merged
    cpus   2
    memory { BcaResources.attemptMemory(task, '1 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.SAMTOOLS_MERGE, [bams], 1, 0.75)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/samtools:1.22.1--9a10f06c24cdf05f' :
        'community.wave.seqera.io/library/samtools:1.22.1--ab498d6f62305900' }"

    input:
    path(bams)

    output:
    path "merged_genome.bam" ,      emit: merged_bam
    path "merged_genome.bam.bai" ,  emit: merged_bai
    path "versions.yml",            emit: versions

    script:
    """
    input_count=\$(echo ${bams} | wc -w)

    if [ "\$input_count" -eq 1 ]; then
        echo "Only one BAM found. Skipping merge and symlinking..."
        ln -s ${bams} merged_genome.bam
        samtools index -@ ${task.cpus} merged_genome.bam
    else
        echo "Merging \$input_count BAM files..."
        # Indexed while it is written, which saves reading the merged BAM back.
        # The ##idx## suffix names the index, and .bai makes it a BAI rather than a CSI
        samtools merge -@ ${task.cpus} --write-index \\
            -o merged_genome.bam##idx##merged_genome.bam.bai \\
            ${bams}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | sed '1!d; s/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch merged_genome.bam merged_genome.bam.bai
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
