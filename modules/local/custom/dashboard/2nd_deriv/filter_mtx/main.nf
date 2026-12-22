process FILTER_MATRICES {
    publishDir path: { mapper == 'alevin-fry'
                        ? "${params.outdir}/mapping_alevin/${meta.id}/${meta.id}_counts/alevin/filtered_secondderiv"
                        : "${params.outdir}/mapping_STARsolo/${meta.id}/${meta.id}_Solo.out/GeneFull_Ex50pAS/filtered_secondderiv" },
               mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${mapper}"

    // Memory tracks the raw matrix, which is loaded in full: for STARsolo only the analysed
    // matrix in raw/ is measured, not the others next to it; alevin-fry's directory holds
    // just its one. Coefficients live in params.dynamic_memory; without an entry the request is
    // 10 GB.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.FILTER_MATRICES,
        mapper == 'alevin-fry'
            ? [matrix_dir]
            : [BcaResources.filesIn(matrix_dir, StarsoloMatrix.candidates([matrix_name, StarsoloMatrix.BARCODES, StarsoloMatrix.FEATURES])), cellreads_stats],
        1, 10)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_numpy_pandas_scipy:eeb34b63825ecb6a' :
        'community.wave.seqera.io/library/python_numpy_pandas_scipy:b12b357472dfbd06' }"

    input:
    // mapper: 'starsolo' or 'alevin-fry'. matrix_dir: STARsolo's GeneFull_Ex50pAS/raw, or
    // alevin-fry's <sample>_counts/alevin. cellreads_stats: STARsolo's CellReads.stats, [] otherwise.
    // matrix_name: the analysed matrix in STARsolo's raw/ (StarsoloMatrix.rawFileName), '' for alevin-fry
    tuple val(meta), val(mapper), path(matrix_dir), path(cutoff_txt), path(cellreads_stats), val(matrix_name)

    output:
    tuple val(meta), path("filtered/"),                                 emit: filtered_matrix
    tuple val(meta), path("${meta.id}_secondderiv_statistics.json"),    emit: filter_stats
    path "versions.yml",                                                emit: versions

    script:
    // The two mappers lay their matrices out differently (genes x cells vs cells x genes, with
    // alevin-fry's USA blocks side by side), so each has its own filter script.
    // CellReads.stats is optional: without it the read-level statistics are skipped
    def cellreads_arg = cellreads_stats ? "--cellreads ${cellreads_stats}" : ""
    def usa_counts = params.alevin_usa_counts ?: 'SUA'
    def filter_cmd = mapper == 'alevin-fry'
        ? "secondderiv_alevin.py filter -d ${matrix_dir} -c \$CUTOFF -o filtered/ -s ${meta.id}_secondderiv_statistics.json --counts ${usa_counts}"
        : "secondderiv_filter_matrices.py filter --dir ${matrix_dir} --matrix ${matrix_name} --cutoff \$CUTOFF --outdir filtered/ --stats ${meta.id}_secondderiv_statistics.json ${cellreads_arg}"
    """
    # Read the integer cutoff from file
    CUTOFF=\$(cat ${cutoff_txt})

    echo "Applying UMI threshold of \$CUTOFF to ${meta.id}"

    ${filter_cmd}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        scipy: \$(python3 -c "import scipy; print(scipy.__version__)")
    END_VERSIONS
    """

    stub:
    """
    mkdir -p filtered
    printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > filtered/matrix.mtx.gz
    printf '' | gzip > filtered/barcodes.tsv.gz
    printf '' | gzip > filtered/features.tsv.gz
    echo '{}' > ${meta.id}_secondderiv_statistics.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        scipy: stub
    END_VERSIONS
    """
}
