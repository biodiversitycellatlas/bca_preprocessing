process PARSEBIO_PIPELINE {
    publishDir path: { "${params.outdir}/ParseBio_pipeline/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"
    label 'process_high'

    conda "${params.splitpipe_conda_env}"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path parse_genome_dir

    output:
    path("*")
    tuple val(meta), path("all-sample/report/sample_all_stats.csv"), emit: sample_stats, optional: true
    tuple val(meta), path("agg_samp_ana_summary.csv"),               emit: agg_summary,  optional: true
    tuple val(meta), path("all-sample/DGE_filtered"),                emit: dge_filtered, optional: true   // cells x genes, compared with STARsolo's
    path "versions.yml", emit: versions

    script:
    def kitskip_arg   = task.ext.args ?: ''          // If ext.args is defined assign it to kitskip_arg
    """
    echo -e "\\n\\n=============  PARSE BIOSCIENCES PIPELINE  ================"
    echo "Mapping sample ${meta.id} with Parse Biosciences pipeline"
    echo "FASTQ cDNA: ${fastq_cDNA}"
    echo "FASTQ BC & UMI: ${fastq_BC_UMI}"
    echo "Genome index directory: ${parse_genome_dir}"
    echo "Conda environment: \$CONDA_DEFAULT_ENV"

    # Generate parameter file
    echo "post_min_map_frac 0.01" > config_${meta.protocol}_splitpipe.txt

    split-pipe -m all \\
        --chemistry v3 \\
        --fq1 ${fastq_cDNA} \\
        --fq2 ${fastq_BC_UMI} \\
        --nthreads ${task.cpus} \\
        --genome_dir ${parse_genome_dir} \\
        --output_dir . \\
        --parfile config_${meta.protocol}_splitpipe.txt \\
        --no_keep_going

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        split-pipe: \$(split-pipe --version 2>&1 | sed -n '1p')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p all-sample/report all-sample/DGE_filtered
    printf 'sample,reads\\n' > all-sample/report/sample_all_stats.csv
    printf 'sample,reads\\n' > agg_samp_ana_summary.csv
    printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' > all-sample/DGE_filtered/count_matrix.mtx
    printf 'bc_wells\\n' > all-sample/DGE_filtered/cell_metadata.csv
    printf 'gene_id,gene_name\\n' > all-sample/DGE_filtered/all_genes.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        split-pipe: stub
    END_VERSIONS
    """
}
