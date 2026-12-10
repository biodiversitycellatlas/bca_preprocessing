process SUBSET_PUBLISHED_CELLS {
    publishDir path: { mapper == 'alevin-fry'
                        ? "${params.outdir}/mapping_alevin/${meta.id}/${meta.id}_counts/alevin/filtered_published"
                        : "${params.outdir}/mapping_STARsolo/${meta.id}/${meta.id}_Solo.out/GeneFull_Ex50pAS/filtered_published" },
               mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${mapper}"

    // Memory tracks the raw matrix, which is loaded in full, as in FILTER_MATRICES.
    // Coefficients live in params.dynamic_memory; without an entry the request is 10 GB.
    // Deliberately no resource label, since a withLabel setting would take precedence over these.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.SUBSET_PUBLISHED_CELLS,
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
    // alevin-fry's <sample>_counts/alevin (quantified with an unfiltered permit list).
    // published_list: the sample's 'published_barcodes', staged apart so a list called
    // barcodes.tsv.gz cannot shadow the matrix's own. cellreads_stats: STARsolo's
    // CellReads.stats, [] otherwise. matrix_name: the analysed matrix in STARsolo's raw/
    // (StarsoloMatrix.rawFileName), '' for alevin-fry
    tuple val(meta), val(mapper), path(matrix_dir), path(published_list, stageAs: 'published/*'), path(cellreads_stats), val(matrix_name)

    output:
    tuple val(meta), path("filtered/"),                             emit: filtered_matrix
    tuple val(meta), path("${meta.id}_published_statistics.json"),  emit: filter_stats
    tuple val(meta), path("${meta.id}_published_match.json"),       emit: match_report
    path "versions.yml",                                            emit: versions

    script:
    // The listed cells are named as the raw matrix spells them first (a '-1' suffix dropped,
    // '_'-joined against concatenated barcodes reconciled), then kept by the same filter
    // scripts as a UMI cutoff, so the statistics have one schema for the dashboard
    def stats_json    = "${meta.id}_published_statistics.json"
    def cellreads_arg = cellreads_stats ? "--cellreads ${cellreads_stats}" : ""
    def usa_counts    = params.alevin_usa_counts ?: 'SUA'
    def axis          = mapper == 'alevin-fry' ? "${matrix_dir}/quants_mat_rows.txt" : "\$(ls ${matrix_dir}/barcodes.tsv.gz ${matrix_dir}/barcodes.tsv 2>/dev/null | head -1)"
    def filter_cmd    = mapper == 'alevin-fry'
        ? "secondderiv_alevin.py filter -d ${matrix_dir} --cells cells.txt -o filtered/ -s ${stats_json} --counts ${usa_counts}"
        : "secondderiv_filter_matrices.py filter --dir ${matrix_dir} --matrix ${matrix_name} --cells cells.txt --outdir filtered/ --stats ${stats_json} ${cellreads_arg}"
    """
    echo "Keeping the cells of ${meta.id} listed in ${published_list}"

    published_barcodes.py cells \\
        --list ${published_list} \\
        --barcodes ${axis} \\
        --output cells.txt \\
        --report ${meta.id}_published_match.json \\
        --min_match ${params.published_barcodes_min_match} \\
        --sample ${meta.id}

    ${filter_cmd}

    published_barcodes.py stats --report ${meta.id}_published_match.json --stats ${stats_json}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        scipy: \$(python3 -c "import scipy; print(scipy.__version__)")
    END_VERSIONS
    """

    stub:
    """
    mkdir -p filtered
    echo '{}' > ${meta.id}_published_statistics.json
    echo '{}' > ${meta.id}_published_match.json
    touch versions.yml
    """
}
