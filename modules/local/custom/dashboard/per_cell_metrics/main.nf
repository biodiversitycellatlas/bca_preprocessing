process PERCELL_METRICS {
    publishDir path: { "${params.outdir}/summary_results/per-cell_metrics" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Memory tracks the barcodes, not the counts: every table is indexed by STARsolo's raw
    // barcode list (the whole whitelist), the called cells get a row each in the metrics
    // table, and with Velocyto its three raw matrices are read too. Only those files are
    // measured, not the rest of Solo.out.
    cpus   1
    time   { BcaResources.attemptTime(task, '1h') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.PERCELL_METRICS,
        [barcode_reads,
         BcaResources.filesIn(star_solodir, StarsoloMatrix.candidates([
            'GeneFull_Ex50pAS/CellReads.stats', "GeneFull_Ex50pAS/raw/${StarsoloMatrix.BARCODES}",
            'Velocyto/raw/spliced.mtx.gz', 'Velocyto/raw/unspliced.mtx.gz', 'Velocyto/raw/ambiguous.mtx.gz'])),
         filtered_matrix_dir ? BcaResources.filesIn(filtered_matrix_dir, StarsoloMatrix.candidates([StarsoloMatrix.BARCODES])) : []],
        1, 4)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_numpy_pandas_scipy_pruned:cf1c1895e9c6e6ec' :
        'community.wave.seqera.io/library/python_numpy_pandas_scipy_pruned:fa325a520dd2005b' }"

    input:
    tuple val(meta),   path(barcode_reads)     // CALC_READ_METRICS' per-barcode reads; the BAM is not read
    tuple val(_meta2), path(star_solodir)
    tuple val(_meta3), path(star_log)
    tuple val(_meta4), path(secondderiv_cutoff)
    tuple val(_meta5), path(filtered_matrix_dir)

    output:
    path("*_metrics.json"), emit: percell_json
    path("*.png"),  emit: percell_imgs
    path "versions.yml",    emit: versions

    script:
    def cfg_name = "GeneFull_Ex50pAS"
    def cutoff_file = secondderiv_cutoff ?: ''
    def filtered_dir = filtered_matrix_dir ?: ''
    """
    # The called cells' barcodes.tsv.gz, or barcodes.tsv in results published before gzipping
    cell_barcodes=""
    if [ -n "${filtered_dir}" ]; then
        for name in barcodes.tsv.gz barcodes.tsv; do
            if [ -s "${filtered_dir}/\$name" ]; then cell_barcodes="${filtered_dir}/\$name"; break; fi
        done
    fi

    # The second-derivative cutoff is the one the matrices were filtered on, so it takes
    # precedence over STARsolo's nUMImin whenever that method produced a cutoff file.
    cell_thres=""
    if [ -n "${cutoff_file}" ] && [ -s "${cutoff_file}" ]; then
        cell_thres=\$(cat ${cutoff_file})
        echo "Using second-derivative UMI threshold: \$cell_thres"
    else
        # Extract the UMI threshold using awk
        cell_thres=\$(awk -v cfg="${cfg_name}" '
            /Starting Solo post-map for/ { if (\$0 ~ cfg) in_block=1; else in_block=0 }
            in_block && /cellFiltering/ {
                if (match(\$0, /nUMImin=([0-9]+)/, m)) print m[1]
            }
        ' ${star_log})
        echo "Using STARsolo nUMImin threshold: \$cell_thres"
    fi

    # Fallback to 0 if threshold wasn't found
    if [ -z "\$cell_thres" ]; then
        cell_thres=0
    fi

    # The barcode list is exact; the threshold is only a fallback, since it compares an UMI cutoff against per-barcode read counts
    cell_bc_arg=""
    if [ -n "\$cell_barcodes" ]; then
        cell_bc_arg="--cell-barcodes \$cell_barcodes"
    else
        echo "No filtered barcodes.tsv.gz staged; splitting cells on \$cell_thres reads"
    fi

    per-cell_images.py \\
        --solo-output ${star_solodir} \\
        --read-counts ${barcode_reads} \\
        --outdir . \\
        --min-reads \${cell_thres} \\
        \${cell_bc_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    echo '{}' > ${meta.id}_metrics.json
    touch ${meta.id}_UMIs_vs_genes.png
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
