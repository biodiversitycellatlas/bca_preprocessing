process MAPPING_STATS {
    publishDir path: { "${params.outdir}/summary_results" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    // plot_umidist_cellgenecount.R reads every STARsolo run's raw matrix in turn and keeps
    // only its counted barcodes, so memory tracks the largest one: the analysed matrix of
    // each raw/ is measured, not the others next to it nor the rest of the staged files.
    // Coefficients live in params.dynamic_memory; without an entry the request is 10 GB.
    cpus   1
    time   { BcaResources.attemptTime(task, '30m') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.MAPPING_STATS,
        [dests, files instanceof List ? files : [files]].transpose()
            .findAll { dest, _f -> dest.toString().endsWith('/raw') }
            .collect { _dest, f -> BcaResources.filesIn(f, StarsoloMatrix.candidates(
                star_raw_matrix.toString().tokenize() + [StarsoloMatrix.BARCODES, StarsoloMatrix.FEATURES])) }
            .max { run -> BcaResources.totalBytes(run) } ?: [],
        1, 10)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pandas_python_r-base_r-data.table_pruned:30aa8e8a69298cb8' :
        'community.wave.seqera.io/library/pandas_python_r-base_r-data.table_pruned:2950ac95c27dea4f' }"

    input:
    // Each staged file with the path it has under the outdir, in the same order
    tuple val(dests), path(files, stageAs: "staged_inputs/?/*")
    val star_raw_matrix   // the analysed matrices in STARsolo's raw/, space-separated, one per protocol (StarsoloMatrix.rawFileNames)

    output:
    path("mapping_stats.tsv"),  emit: stats
    path("R_images"),           emit: plots, optional: true
    path "versions.yml",        emit: versions

    script:
    // Named after the outdir, since plot_umidist_cellgenecount.R labels its plots with it
    def root      = file(params.outdir).name ?: 'results'
    def file_list = files instanceof List ? files : [files]

    // Rebuild the outdir layout the scripts walk, e.g. mapping_STARsolo/<id>/<id>_Log.final.out
    def links = [dests, file_list].transpose().collect { dest, f ->
        def parent = dest.contains('/') ? dest.substring(0, dest.lastIndexOf('/')) : '.'
        "mkdir -p '${root}/${parent}' && ln -s \"\$PWD/${f}\" '${root}/${dest}'"
    }.join('\n    ')

    """
    mkdir -p '${root}'
    ${links}

    # sci-rocket results are not produced by this pipeline, so a run placed in the outdir is used as is
    if [ -d "${file(params.outdir)}/sci-rocket" ]; then
        ln -s "${file(params.outdir)}/sci-rocket" '${root}/sci-rocket'
    fi

    # Produce summary (.tsv) of mapping statistics
    dashboard_mappingstats.py '${root}'

    # UMI distribution and Cell + Gene count plots, for every run that mapped with STARsolo
    if [ -d '${root}/mapping_STARsolo' ]; then
        plot_umidist_cellgenecount.R '${root}' '${star_raw_matrix}'
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        r-base: \$(Rscript --version 2>&1 | sed 's/^.*version //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\n' > mapping_stats.tsv
    mkdir -p R_images
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        r-base: stub
    END_VERSIONS
    """
}
