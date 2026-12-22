process MTX_TO_10X {
    tag "${meta.id} | ${meta.mapping_method}"

    // Memory tracks the size of the matrix being read. Coefficients live in
    // params.dynamic_memory; without an entry the request is 10 GB.
    // Deliberately no resource label, since a withLabel setting would take precedence over
    // these cpus, time and memory.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.MTX_TO_10X, [mtx, barcodes, features], 1, 10)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_numpy_pandas_scipy:9829b20b4522c6a0' :
        'community.wave.seqera.io/library/python_numpy_pandas_scipy:bb8d35a0908056f1' }"

    input:
    tuple val(meta), path(mtx), path(barcodes), path(features)

    output:
    tuple val(meta), path("${meta.id}_10x"), emit: tenx_dir

    script:
    """
    echo -e "\\n\\n==================  MTX to 10x export =================="
    echo "Meta: ${meta}"

    mtx_to_10x.py \\
        --mtx ${mtx} \\
        --barcodes ${barcodes} \\
        --features ${features} \\
        --outdir ${meta.id}_10x
    """

    stub:
    """
    mkdir -p ${meta.id}_10x
    printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > ${meta.id}_10x/matrix.mtx.gz
    printf '' | gzip > ${meta.id}_10x/barcodes.tsv.gz
    printf '' | gzip > ${meta.id}_10x/features.tsv.gz
    """
}
