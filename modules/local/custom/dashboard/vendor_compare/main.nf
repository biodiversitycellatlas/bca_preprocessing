// A vendor pipeline's count matrix against one STARsolo run of the same sample: the cells each
// called, and how well UMIs per cell and per gene agree (bin/vendor_compare.py). One task per
// vendor pipeline and STARsolo run, so the outputs are named by both.
process VENDOR_COMPARE {
    publishDir path: { "${params.outdir}/summary_results/vendor_vs_starsolo" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} ${pipeline}"

    // Reads both matrices line by line, and Drop-seq tools' dense text matrix
    cpus   1
    memory { BcaResources.attemptMemory(task, '2 GB') }
    time   { BcaResources.attemptTime(task, '1h') }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pigz:2680f78dbff53ba8' :
        'community.wave.seqera.io/library/python_pigz:f3a8af6cfacef622' }"

    input:
    // meta is the STARsolo run's. whitelist: the sample's whitelist, one file per segment in
    // segment order, and wells split-pipe's well CSV; both empty unless the pipeline names its
    // cells by well or index (VendorPipelines.translatesCells).
    tuple val(meta), val(pipeline), path(vendor_matrix, stageAs: 'vendor/*'), path(whitelist, stageAs: 'whitelist/?/*'), path(wells, stageAs: 'wells/*'), path(starsolo_matrix, stageAs: 'starsolo_matrix')

    output:
    tuple val(meta), path("*_vs_starsolo.json"), emit: json
    tuple val(meta), path("*_vs_starsolo.tsv"),  emit: tsv
    path "versions.yml",                         emit: versions

    script:
    def wl_files   = whitelist instanceof List ? whitelist : [whitelist]
    def well_files = wells instanceof List ? wells : [wells]
    def wl_arg     = wl_files ? "--whitelist ${wl_files.join(' ')}" : ''
    def wells_arg  = well_files ? "--wells ${well_files[0]}" : ''
    // Without the round-1 collapse, STARsolo counts a Parse cell's random-hexamer reads apart
    def collapse   = pipeline == 'splitpipe' && !params.parse_collapse_bc1 ? '--bc1_not_collapsed' : ''
    """
    vendor_compare.py \\
        --pipeline ${pipeline} \\
        --vendor ${vendor_matrix} \\
        --starsolo starsolo_matrix \\
        --run_id ${meta.id} \\
        --sample_id ${meta.base_id ?: meta.id} \\
        ${wl_arg} ${wells_arg} ${collapse}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    echo '{}' > ${meta.id}_${pipeline}_vs_starsolo.json
    printf 'cell\\n' > ${meta.id}_${pipeline}_vs_starsolo.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
