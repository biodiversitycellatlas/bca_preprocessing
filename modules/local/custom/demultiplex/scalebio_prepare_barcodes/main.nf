process SCALEBIO_PREPARE_BARCODES {
    publishDir path: { "${params.outdir}/demultiplex/scalebio/barcodes" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pigz:2680f78dbff53ba8' :
        'community.wave.seqera.io/library/python_pigz:f3a8af6cfacef622' }"

    input:
    // The user's barcode lists, one per segment in the layout's segment order
    path(barcode_lists, stageAs: 'lists/?/*')
    val(layout)

    output:
    path("barcodes.json"), emit: barcodes
    path("whitelist_*.txt"), emit: whitelists
    path "versions.yml", emit: versions

    script:
    def lists = (barcode_lists instanceof List ? barcode_lists : [barcode_lists]).join(' ')
    """
    echo -e "\\n\\n==================  ScaleBio: barcode lists  =================="
    scalebio_demux.py prepare \\
        --layout ${layout} \\
        --whitelists ${lists} \\
        --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    def segments = layout == 'quantum' ? ['bead1', 'bead2', 'bead3', 'rt', 'pcr'] : ['lig', 'rt', 'pcr']
    def whitelist_files = segments.withIndex().collect { name, n -> "echo ACGTACGT > whitelist_${n + 1}_${name}.txt" }.join('\n    ')
    """
    echo '{"layout": "${layout}", "segments": []}' > barcodes.json
    ${whitelist_files}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
