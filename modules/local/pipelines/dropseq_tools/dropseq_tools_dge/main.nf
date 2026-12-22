// Drop-seq tools' count matrix, as the Drop-seq Alignment Cookbook makes it: reads per cell
// barcode (BamTagHistogram), the number of cells from the knee of the cumulative reads curve
// (bin/dropseq_tools_knee.py, or 'dropseq_tools_num_cells'), then DigitalExpression on that
// many barcodes with its own defaults. Only the strand follows the sample's STARsolo strand;
// 'dropseq_tools_dge_args' adds DigitalExpression arguments (e.g. "READ_MQ=0").
process DROPSEQ_TOOLS_DGE {
    publishDir path: { "${params.outdir}/DropSeqTools_pipeline/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    cpus   1
    memory { BcaResources.attemptMemory(task, '8 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.DROPSEQ_TOOLS_DGE, [bam], 1, 4)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:61bd8a3ac74cb1ff' :
        'community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:6ce25480148c4a64' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.dge.txt.gz"),           emit: dge
    tuple val(meta), path("${meta.id}.dge.summary.txt"),      emit: summary
    tuple val(meta), path("${meta.id}_knee.json"),            emit: knee
    tuple val(meta), path("${meta.id}_knee.log"),             emit: knee_log
    tuple val(meta), path("${meta.id}_cell_readcounts.txt.gz"), emit: readcounts
    path "versions.yml",                                      emit: versions

    script:
    // Read here, not in a helper, so that -resume sees a change to them
    def num_cells = params.dropseq_tools_num_cells
    def dge_args  = params.dropseq_tools_dge_args ?: ''
    def strand    = StarSettings.dropseqToolsStrand(StarSettings.strand(params.star_soloStrand, params.cram_type, meta.input_format))
    def java_gb   = Math.max(2, (task.memory ? task.memory.toGiga() : 8) - 1)
    """
    echo -e "\\n\\n==================  Drop-seq tools: count matrix  =================="
    echo "Sample: ${meta.id}"
    echo "STRAND_STRATEGY=${strand}"
    mkdir -p tmp
    export TMPDIR="\$PWD/tmp"

    # Reads per cell barcode, the cookbook's input to the knee plot
    BamTagHistogram -m ${java_gb}g I=${bam} O=${meta.id}_cell_readcounts.txt.gz TAG=XC TMP_DIR=tmp

    dropseq_tools_knee.py \\
        --histogram ${meta.id}_cell_readcounts.txt.gz \\
        --sample_id ${meta.id} \\
        --expected_cells ${meta.expected_cells ?: 0} \\
        ${num_cells ? "--num-cells ${num_cells}" : ''} \\
        > ${meta.id}_knee.log
    cat ${meta.id}_knee.log
    num_cells=\$(cat ${meta.id}_num_cells.txt)

    DigitalExpression -m ${java_gb}g \\
        I=${bam} \\
        O=${meta.id}.dge.txt.gz \\
        SUMMARY=${meta.id}.dge.summary.txt \\
        NUM_CORE_BARCODES=\$num_cells \\
        STRAND_STRATEGY=${strand} \\
        TMP_DIR=tmp \\
        ${dge_args}

    rm -rf tmp

    ROOT=\$(dirname "\$(readlink -f "\$(command -v DigitalExpression)")")
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: \$(basename "\$ROOT" | sed -E 's/^dropseq_tools-([^-]+).*/\\1/')
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf 'GENE\\n' | gzip > ${meta.id}.dge.txt.gz
    printf '## METRICS\\n' > ${meta.id}.dge.summary.txt
    echo '{}' > ${meta.id}_knee.json
    : > ${meta.id}_knee.log
    printf '' | gzip > ${meta.id}_cell_readcounts.txt.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: stub
        python: stub
    END_VERSIONS
    """
}
