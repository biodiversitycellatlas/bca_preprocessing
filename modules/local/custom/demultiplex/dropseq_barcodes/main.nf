process DROPSEQ_BARCODES {
    publishDir path: { "${params.outdir}/demultiplex/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Reads only read 1, three times; time follows its size (params.dynamic_time), never below 45 min.
    // Memory holds a count per barcode seen and the UMIs of the judged barcodes (8 KB each).
    cpus   2
    memory { BcaResources.attemptMemory(task, '6 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.DROPSEQ_BARCODES, [fastq_BC_UMI], 1, 0.75)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pigz:2680f78dbff53ba8' :
        'community.wave.seqera.io/library/python_pigz:f3a8af6cfacef622' }"

    input:
    tuple val(meta), path(fastq_BC_UMI)     // read 1 only: read 2 (cDNA) is not changed, so it is never staged

    output:
    tuple val(meta), path("${meta.id}_dropseq_BC_UMI.fastq.gz"),  emit: bc_umi   // record for record with read 2
    tuple val(meta), path("${meta.id}_dropseq_barcodes.log"),   emit: stats
    tuple val(meta), path("${meta.id}_dropseq_synthesis.tsv"),  emit: synthesis
    tuple val(meta), path("${meta.id}_dropseq_barcodes.txt"),   emit: barcodes   // every barcode written: STARsolo's whitelist
    path "versions.yml", emit: versions

    script:
    // Each setting is the custom parameter when it is set, else the protocol's (conf/seqtech_parameters.config).
    // The params are read here, not in a helper function, so that -resume sees a change to them.
    def protocol_settings = params.seqtech_parameters[meta.protocol] ?: [:]
    def repair       = params.dropseq_repair_synthesis       != null ? params.dropseq_repair_synthesis       : protocol_settings.dropseq_repair_synthesis
    def min_quality  = params.dropseq_min_barcode_quality    != null ? params.dropseq_min_barcode_quality    : protocol_settings.dropseq_min_barcode_quality
    def min_umis     = params.dropseq_synthesis_min_umis     != null ? params.dropseq_synthesis_min_umis     : protocol_settings.dropseq_synthesis_min_umis
    def num_barcodes = params.dropseq_synthesis_num_barcodes != null ? params.dropseq_synthesis_num_barcodes : protocol_settings.dropseq_synthesis_num_barcodes
    def umi_bias     = params.dropseq_umi_bias               != null ? params.dropseq_umi_bias               : protocol_settings.dropseq_umi_bias
    """
    echo -e "\\n\\n==================  Drop-seq: barcode read  =================="
    echo "Processing sample: ${meta}"
    echo "Read 1 (barcode + UMI): ${fastq_BC_UMI}"
    echo "Synthesis error repair: ${repair ? 'on' : 'off'}"

    dropseq_barcodes.py \\
        --sample_id ${meta.id} \\
        --fq_bc ${fastq_BC_UMI} \\
        --expected_cells ${meta.expected_cells ?: 0} \\
        ${num_barcodes ? "--num-barcodes ${num_barcodes}" : ''} \\
        ${min_umis != null ? "--min-umis ${min_umis}" : ''} \\
        ${umi_bias != null ? "--umi-bias ${umi_bias}" : ''} \\
        ${min_quality != null ? "--min-quality ${min_quality}" : ''} \\
        ${repair ? '' : '--no-repair'} \\
        --output . \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf '' | gzip > ${meta.id}_dropseq_BC_UMI.fastq.gz
    printf 'sample\\t${meta.id}\\n' > ${meta.id}_dropseq_barcodes.log
    printf 'barcode\\tsynthesis\\n' > ${meta.id}_dropseq_synthesis.tsv
    echo ACGTACGTACGT > ${meta.id}_dropseq_barcodes.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
