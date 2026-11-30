process METACELL2 {
    publishDir path: { "${params.outdir}/metacells/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id} | ${meta.mapping_method}"

    // A sample with too few cells is not an error: run_metacells.py writes a 'skipped'
    // summary and exits 0, so the task is cached like any other. Only real failures
    // land here, and those drop the sample from the report rather than end the run.
    // Transient exit codes are retried on the first attempt only: past maxRetries a
    // 'retry' stops the whole run instead of leaving this sample out.
    errorStrategy {
        if (task.exitStatus in ((130..145) + 104 + 175 + 255) && task.attempt == 1) {
            return 'retry'
        }
        log.warn "No metacells for ${meta.id} (${meta.mapping_method}): Metacell2 failed with exit status " +
            "${task.exitStatus} (see .command.log in the task work directory). The sample is left out of " +
            "the filtering report."
        return 'ignore'
    }
    maxRetries 1

    cpus 2
    time { BcaResources.attemptTime(task, '1h') }

    // Memory tracks the cell-called h5ad. Of the raw (or full) h5ad only obs, var and the
    // called rows of the denoised layer are read, before the metacells are computed, so it
    // raises the floor (resident_factor in the entry) rather than adding to the input.
    // --memory_gb lets Metacell2 run fewer piles at once to fit it (run_metacells.py); with
    // one pile at a time nothing forks, and a shortage fails fast with exit 137. With
    // several, the OOM killer can take a forked pile worker and the parent waits until the
    // wall time runs out (exit 140), so a wall-time retry doubles memory too (growOnTimeout).
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.METACELL2, [cells_h5ad], 1, 36, ambient_h5ad), true) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_h5py_metacells_anndata_pruned:101f1effbc94defd' :
        'community.wave.seqera.io/library/python_h5py_metacells_anndata_pruned:fe586013035ea72f' }"

    input:
    tuple val(meta), path(cells_h5ad), path(ambient_h5ad)
    path(gene_table)

    output:
    tuple val(meta), path("${meta.id}_mc2_cells.h5ad"),     emit: cells_h5ad,     optional: true
    tuple val(meta), path("${meta.id}_mc2_metacells.h5ad"), emit: metacells_h5ad, optional: true
    tuple val(meta), path("${meta.id}_mc_summary.json"),    emit: summary
    path "versions.yml",                                    emit: versions

    script:
    def ambient_arg  = ambient_h5ad ? "--ambient_h5ad ${ambient_h5ad}" : ""
    def max_umis_arg = params.mc2_max_cell_umis ? "--max_cell_umis ${params.mc2_max_cell_umis}" : ""
    def max_excl_arg = params.mc2_max_excluded_genes_fraction != null
        ? "--max_excluded_genes_fraction ${params.mc2_max_excluded_genes_fraction}" : ""
    def removed_arg  = params.perform_doublet_filtering ? "--doublets_removed" : ""
    def memory_arg   = task.memory ? "--memory_gb ${task.memory.toGiga()}" : ""
    """
    export METACELLS_PROCESSORS_COUNT=${task.cpus}
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache

    run_metacells.py \\
        --cells_h5ad ${cells_h5ad} \\
        ${ambient_arg} \\
        --gene_table ${gene_table} \\
        --sample_id ${meta.id} \\
        --mapping_method ${meta.mapping_method} \\
        --prefix ${meta.id} \\
        --target_metacell_size ${params.mc2_target_metacell_size} \\
        --random_seed ${params.mc2_random_seed} \\
        --min_cell_umis ${params.mc2_min_cell_umis} \\
        ${max_umis_arg} \\
        ${max_excl_arg} \\
        --excluded_gene_patterns '${params.mc2_excluded_gene_patterns ?: ''}' \\
        --lateral_gene_patterns '${params.mc2_lateral_gene_patterns ?: ''}' \\
        --min_cells ${params.mc2_min_cells} \\
        ${removed_arg} \\
        --cpus ${task.cpus} \\
        ${memory_arg} \\
        --compression ${params.h5ad_compression ?: 'gzip'} \\
        --versions_yml versions.yml \\
        --process_name "${task.process}"
    """

    stub:
    """
    touch ${meta.id}_mc2_cells.h5ad ${meta.id}_mc2_metacells.h5ad versions.yml
    echo '{"schema":"bca_metacell_summary","schema_version":1,"sample":{"id":"${meta.id}","status":"skipped","reason":"stub run"},"metacells":[],"genes":null}' > ${meta.id}_mc_summary.json
    """
}
