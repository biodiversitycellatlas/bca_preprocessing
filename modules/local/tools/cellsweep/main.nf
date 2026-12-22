process CELLSWEEP {
    // The denoised object is not published: MTX_TO_H5AD carries all of it into the
    // cell-called anndata/<id>/<id>.h5ad. Only the diagnostics are.
    publishDir path: { "${params.outdir}/cellsweep/${meta.id}" }, mode: 'copy',
               saveAs: { filename -> filename == 'versions.yml' || filename.endsWith('_cs_full.h5ad') ? null : filename }
    tag "${meta.id} | ${meta.mapping_method}"

    // Memory tracks the size of the raw matrix, which is loaded in full
    cpus   2
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.CELLSWEEP, [mtx, barcodes, features], 1, 0.75)) }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.CELLSWEEP, [mtx, barcodes, features], 1, 6)) }

    // A matrix with too few cells to cluster exits 3 from bin/run_cellsweep.py; the
    // sample is then dropped from this step and published without denoised counts.
    // Other failures keep the error_optional rule from conf/base.config: one retry for
    // the transient exit codes on the first attempt (past maxRetries a 'retry' stops the
    // run instead), otherwise skipped the same way.
    errorStrategy {
        if (task.exitStatus in ((130..145) + 104 + 175 + 255) && task.attempt == 1) {
            return 'retry'
        }
        def reason = task.exitStatus == 3
            ? "too few cells passed its filters"
            : "it failed with exit status ${task.exitStatus}"
        log.warn "No CellSweep output for ${meta.id} (${meta.mapping_method}): ${reason} " +
            "(see .command.log in the task work directory). The sample continues without denoised counts."
        return 'ignore'
    }
    maxRetries 1

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pip_anndata_scanpy_pruned:c51d8166168b70dd' :
        'community.wave.seqera.io/library/python_pip_anndata_scanpy_pruned:482ff25ccf8e0ce3' }"

    input:
    // called_barcodes: the pipeline's cell call (the cell-called matrix's barcodes), which
    // CellSweep takes as its cells; [] where the raw matrix is the cell call already
    // (alevin-fry's full matrix without re-calling), and its knee plot decides instead.
    // Staged in a folder of its own, as the raw matrix's barcodes file has the same name; the
    // name is kept, as its .gz (or none, in results published before gzipping) says how to read it.
    tuple val(meta), path(mtx), path(barcodes), path(features), path(doublet_results), path(called_barcodes, stageAs: 'called/*')
    path(ref_gtf)

    output:
    tuple val(meta), path("${meta.id}_cs_full.h5ad"),     emit: cs_full_h5ad
    path("*_ambient_hat_histogram.png"),                  emit: cs_ambient_hist_plot
    path("*_contamination_by_cluster.png"),               emit: cs_contamination_plot
    path("*_top_ambient_genes.csv"),                      emit: cs_top_genes
    path("*_umap_comparison.png"),                        emit: cs_umap_comparison_plot
    path "versions.yml",                                  emit: versions

    script:
    def doublet_arg = doublet_results ? "--doublet_results ${doublet_results} --doublet_method ${params.doublet_consensus_method}" : ""
    def called_arg  = called_barcodes ? "--called_barcodes ${called_barcodes}" : ""
    """
    echo -e "\\n\\n==================  CellSweep =================="
    echo "Meta: ${meta}"
    echo "Raw matrix: ${mtx}"
    echo "Mapping method: ${meta.mapping_method}"
    echo "Datatype: ${meta.datatype}"
    echo "Doublet results: ${doublet_results ?: 'none (already filtered, or detection off)'}"
    echo "Cell call: ${called_barcodes ?: 'none (the knee plot decides)'}"

    # scanpy's numba functions cache next to their source, which a container image keeps read-only
    export NUMBA_CACHE_DIR=\$PWD/.numba_cache

    run_cellsweep.py \\
        --mtx ${mtx} \\
        --barcodes ${barcodes} \\
        --features ${features} \\
        --sample_id ${meta.id} \\
        --cs_full_h5ad ${meta.id}_cs_full.h5ad \\
        --image_prefix ${meta.id}_ \\
        --expected_cells ${meta.expected_cells} \\
        --gtf ${ref_gtf} \\
        --mt_contig ${params.mt_contig ?: ''} \\
        --threads ${task.cpus} \\
        ${called_arg} \\
        ${doublet_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_cs_full.h5ad ${meta.id}_ambient_hat_histogram.png ${meta.id}_contamination_by_cluster.png
    touch ${meta.id}_top_ambient_genes.csv ${meta.id}_umap_comparison.png
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
