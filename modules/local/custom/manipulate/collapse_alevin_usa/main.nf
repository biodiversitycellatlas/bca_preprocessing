process COLLAPSE_ALEVIN_USA {
    publishDir path: { "${params.outdir}/mapping_alevin/${meta.id}/gene_level_matrix/${meta.datatype}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${meta.datatype} | ${usa_counts}"

    // Memory tracks the USA matrix, which is loaded in full; the directory holds only that one.
    // Coefficients live in params.dynamic_memory; without an entry the request is 10 GB.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.COLLAPSE_ALEVIN_USA, [alevin_mtx_dir], 1, 10)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_numpy_scipy:c8191f2f84f43a69' :
        'community.wave.seqera.io/library/python_numpy_scipy:94af19427c9f8034' }"

    input:
    tuple val(meta), path(alevin_mtx_dir)
    val usa_counts

    output:
    tuple val(meta), path("gene_level/"), emit: matrix
    path "versions.yml",                  emit: versions

    script:
    """
    collapse_alevin_usa.py \\
        --dir ${alevin_mtx_dir} \\
        --outdir gene_level/ \\
        --counts ${usa_counts}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p gene_level
    printf '%%%%MatrixMarket matrix coordinate real general\\n0 0 0\\n' > gene_level/quants_mat.mtx
    : > gene_level/quants_mat_rows.txt
    : > gene_level/quants_mat_cols.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
