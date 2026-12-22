process CALC_READ_METRICS {
    publishDir path: { "${params.outdir}/rRNA_mtDNA" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // Time follows the BAM size
    cpus   1
    memory { BcaResources.attemptMemory(task, '2 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.CALC_READ_METRICS, [bam_file], 1, 2)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pysam_samtools_bc_python_pruned:82a1e27e868113f0' :
        'community.wave.seqera.io/library/pysam_samtools_bc_python_pruned:d34a762142fc1075' }"

    input:
    tuple val(meta), path(bam_file), path(filtered_matrix_dir), path(cellreads_stats)
    path(ref_gtf)
    path(rrna_regions)

    output:
    path("${meta.id}_mt_rrna_metrics.txt"),                   emit: mt_rrna_metrics
    path("${meta.id}_antisense_metrics.txt"),                 emit: antisense_metrics, optional: true
    tuple val(meta), path("${meta.id}_barcode_reads.tsv.gz"), emit: barcode_reads
    path "versions.yml",                                      emit: versions

    script:
    // PREPARE_ADDFEATURE's rRNA regions: the loci of ref_gtf_addfeature, and every
    // contig of ref_fasta_addfeature over its full length
    def rrna_arg      = rrna_regions ? "--rrna-regions ${rrna_regions}" : ""

    // The filtered matrix's barcodes add the called-cell rows; runs without one
    // (bam_only, or no cell calling) report those rows as N/A
    // (barcodes.tsv.gz, or barcodes.tsv in results published before gzipping: resolved below)
    def filtered_dir  = filtered_matrix_dir ?: ''

    // Antisense comes from STARsolo's own read flags; without CellReads.stats it is skipped
    def cellreads_arg = cellreads_stats ? "--cellreads ${cellreads_stats}" : ""

    // The strand STARsolo counted for this sample (lib/StarSettings.groovy)
    def star_soloStrand = StarSettings.strand(params.star_soloStrand, params.cram_type, meta.input_format)
    """
    cell_barcodes=""
    if [ -n "${filtered_dir}" ]; then
        for name in barcodes.tsv.gz barcodes.tsv; do
            if [ -e "${filtered_dir}/\$name" ]; then cell_barcodes="${filtered_dir}/\$name"; break; fi
        done
    fi
    cells_arg=""
    if [ -n "\$cell_barcodes" ]; then cells_arg="--cell-barcodes \$cell_barcodes"; fi

    echo -e "\\n\\n==================  READ METRICS: rRNA, mtDNA & ANTISENSE =================="
    echo "Sample ID: ${meta.id}"
    echo "BAM file: ${bam_file}"
    echo "GTF: ${ref_gtf}"
    echo "Added rRNA regions: ${rrna_regions ?: 'none'}"
    echo "Called-cell barcodes: \${cell_barcodes:-none}"
    echo "CellReads.stats: ${cellreads_stats ?: 'none'}"
    echo "STARsolo strand: ${star_soloStrand}"

    calculate_read_metrics.py \\
        --bam ${bam_file} \\
        --gtf ${ref_gtf} \\
        --mt-contig "${params.mt_contig}" \\
        --strand ${star_soloStrand} \\
        ${rrna_arg} \\
        \${cells_arg} \\
        ${cellreads_arg} \\
        --out-mt-rrna ${meta.id}_mt_rrna_metrics.txt \\
        --out-antisense ${meta.id}_antisense_metrics.txt \\
        --out-barcode-reads ${meta.id}_barcode_reads.tsv.gz \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pysam: \$(python3 -c 'import pysam; print(pysam.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'metric\\tvalue\\n' > ${meta.id}_mt_rrna_metrics.txt
    printf 'metric\\tvalue\\n' > ${meta.id}_antisense_metrics.txt
    printf 'barcode\\treads\\n' | gzip > ${meta.id}_barcode_reads.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        pysam: stub
    END_VERSIONS
    """
}
