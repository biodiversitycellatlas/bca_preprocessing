process MTX_TO_H5AD {
    publishDir path: { "${params.outdir}/anndata/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${meta.mapping_method} | ${meta.datatype}"

    // Memory tracks the size of the matrix being read -- both of them, where CellSweep's
    // denoised counts are merged in. Coefficients live in params.dynamic_memory; without an
    // entry the request is 10 GB. Deliberately no resource label, since a withLabel setting
    // would take precedence over these.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.MTX_TO_H5AD, [mtx, barcodes, features, cellsweep_h5ad, published_barcodes], 1, 10)) }

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scanpy:1.12--45f1dccaf83880df' :
        'community.wave.seqera.io/library/scanpy:1.12--5ff2311f82c2a62b' }"
    conda "${moduleDir}/environment.yml"

    input:
    // published_barcodes: the sample's published cell list, staged apart so that one called
    // barcodes.tsv.gz cannot shadow the matrix's own; [] without one
    tuple val(meta), path(mtx), path(barcodes), path(features), path(doublet_results), path(cellsweep_h5ad), path(published_barcodes, stageAs: 'published/*')

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml",             emit: versions

    script:
    // Under perform_doublet_filtering the matrix arrives without the doublets, so every cell
    // would read 'singlet': the object records that they were removed, and how many
    def doublet_arg   = doublet_results
        ? "--doublet_results ${doublet_results} --doublet_method ${params.doublet_consensus_method}" +
          (params.perform_doublet_filtering ? " --doublets_removed" : "")
        : ""
    def cellsweep_arg = cellsweep_h5ad  ? "--cellsweep_h5ad ${cellsweep_h5ad}" : ""
    def published_arg = published_barcodes
        ? "--published_barcodes ${published_barcodes} --published_min_match ${params.published_barcodes_min_match}"
        : ""
    """
    echo -e "\\n\\n==================  MTX to h5ad =================="
    echo "Meta: ${meta}"
    echo "Matrix: ${mtx}"
    echo "Doublet results: ${doublet_results ?: 'none'}"
    echo "CellSweep results: ${cellsweep_h5ad ?: 'none'}"
    echo "Published cell list: ${published_barcodes ?: 'none'}"

    # scanpy's numba functions cache next to their source, which a container image keeps read-only
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache

    mtx_to_h5ad.py \\
        --mtx ${mtx} \\
        --barcodes ${barcodes} \\
        --features ${features} \\
        --sample_id ${meta.id} \\
        --output_h5ad ${meta.id}.h5ad \\
        --compression ${params.h5ad_compression ?: 'gzip'} \\
        --versions_yml versions.yml \\
        --process_name "${task.process}" \\
        ${doublet_arg} \\
        ${cellsweep_arg} \\
        ${published_arg}
    """

    stub:
    """
    touch ${meta.id}.h5ad
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
