process VELOCITY_H5AD {
    publishDir path: { "${params.outdir}/anndata/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${meta.mapping_method} | ${meta.datatype}"

    // Memory tracks the size of the matrices being read. Coefficients live in
    // params.dynamic_memory; without an entry the request is 10 GB.
    // Deliberately no resource label, since a withLabel setting would take precedence over
    // these cpus, time and memory.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.VELOCITY_H5AD, [matrix_dir], 1, 10)) }

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/scanpy:1.12--45f1dccaf83880df' :
        'community.wave.seqera.io/library/scanpy:1.12--5ff2311f82c2a62b' }"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(matrix_dir)

    output:
    tuple val(meta), path("*.h5ad"), emit: h5ad
    path "versions.yml",             emit: versions

    script:
    // The two mappers store the three blocks differently, so the script is told which layout to read
    def source_arg = meta.mapping_method == 'alevin-fry' ? '--alevin-dir' : '--starsolo-dir'
    """
    velocity_matrices_to_h5ad.py \\
        ${source_arg} ${matrix_dir} \\
        --sample-id ${meta.id} \\
        --out ${meta.id}_velocity.h5ad

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        anndata: \$(python3 -c "import anndata; print(anndata.__version__)")
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_velocity.h5ad
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        anndata: stub
    END_VERSIONS
    """
}
