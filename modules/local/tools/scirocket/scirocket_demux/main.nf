process SCIROCKET_DEMUX {
    publishDir path: { "${params.outdir}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}, ${fastq_cDNA}, ${fastq_BC_UMI}"

    cpus   1
    memory { 4.GB * task.attempt }
    time   { 4.h  * task.attempt }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/fastp_pysam_sambamba_star_pruned:ac8b1ecd993405dd' :
        'community.wave.seqera.io/library/fastp_pysam_sambamba_star_pruned:d09cfefaa3d3bbe2' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path(barcodes, stageAs: 'barcodes/*')

    output:
    path("demux_reads/${meta.id}_R1.fastq.gz"),       emit: samples_R1
    path("demux_reads/${meta.id}_R2.fastq.gz"),       emit: samples_R2
    path("demux_reads/${meta.id}_R1_discarded*"),     emit: samples_discarded_R1
    path("demux_reads/${meta.id}_R2_discarded*"),     emit: samples_discarded_R2
    path("demux_reads/${meta.id}_whitelist_p5*"),           emit: bc_whitelists_p5
    path("demux_reads/${meta.id}_whitelist_p7*"),           emit: bc_whitelists_p7
    path("demux_reads/${meta.id}_whitelist_ligation*"),     emit: bc_whitelists_ligation
    path("demux_reads/${meta.id}_whitelist_rt*"),           emit: bc_whitelists_rt
    tuple val(meta), path("demux_reads/${meta.id}_R2.fastq.gz"), path("demux_reads/${meta.id}_R1.fastq.gz"), path(fastq_indices), path(input_file), emit: demux_samplesheet
    tuple val(meta), path("demux_reads/${meta.id}_whitelist_p7*"), path("demux_reads/${meta.id}_whitelist_p5*"), path("demux_reads/${meta.id}_whitelist_ligation*"), path("demux_reads/${meta.id}_whitelist_rt*"), emit: bc_whitelist
    path "versions.yml", emit: versions

    script:
    // Get basename of the FASTQ files
    def fastq_cDNA_name = fastq_cDNA.toString().replaceAll(/.fastq.gz$/, '')
    def fastq_BC_UMI_name = fastq_BC_UMI.toString().replaceAll(/.fastq.gz$/, '')

    """
    echo -e "\\n\\n==================  DEMULTIPLEXING FASTQ FILES  =================="
    echo "Sample ID: ${meta.id}"
    echo "FASTQ cDNA: ${fastq_cDNA}"
    echo "FASTQ BC & UMI: ${fastq_BC_UMI}"
    echo "Barcode whitelist: ${barcodes}"
    echo "Samples file: ${input_file}"

    mkdir -p demux_reads/

    scirocket_demux_rocket.py \\
         --experiment_name ${meta.id} \\
         --samples ${input_file} \\
         --barcodes ${barcodes} \\
         --r1 ${fastq_BC_UMI} --r2 ${fastq_cDNA} \\
         --out demux_reads/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p demux_reads
    printf '' | gzip > demux_reads/${meta.id}_R1.fastq.gz
    printf '' | gzip > demux_reads/${meta.id}_R2.fastq.gz
    printf '' | gzip > demux_reads/${meta.id}_R1_discarded.fastq.gz
    printf '' | gzip > demux_reads/${meta.id}_R2_discarded.fastq.gz
    for wl in p5 p7 ligation rt; do
        echo ACGTACGT > demux_reads/${meta.id}_whitelist_\${wl}.txt
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
