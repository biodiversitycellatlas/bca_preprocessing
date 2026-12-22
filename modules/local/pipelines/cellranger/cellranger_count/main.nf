process CR_PIPELINE {
    publishDir path: { "${params.outdir}/CellRanger_pipeline/" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"
    label 'process_medium'


    container "quay.io/nf-core/cellranger:9.0.1"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path(cr_reference_dir)

    output:
    tuple val(meta), path("${meta.id}_count/outs"), emit: outs
    path "versions.yml",           emit: versions

    script:
    // Exit if running this module with -profile conda / -profile mamba    TODO: add condition that singularity is not available
    // if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
    //     error "CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead."
    // }

    // Index FASTQs, whether named by MERGE_FASTQS (<id>_merged_I1) or OAK_DEMUX (<id>_S1_L001_I1_001)
    def idx_files = [fastq_indices].flatten().findAll { it }
    def fastq_I1  = idx_files.find { it.name ==~ /.*_I1(_001)?\.f(ast)?q(\.gz)?/ }
    def fastq_I2  = idx_files.find { it.name ==~ /.*_I2(_001)?\.f(ast)?q(\.gz)?/ }
    def cr_prefix = "fastqs/${meta.id}_S1_L001"

    """
    echo -e "\\n\\n=============== CellRanger pipeline  ==============="
    echo "Sample ID: ${meta}"
    echo "Reference directory: ${cr_reference_dir}"

    # Cell Ranger only finds FASTQs named <sample>_S<n>_L<lane>_<read>_001.fastq.gz,
    # so link the inputs under those names, whatever they were called before
    mkdir -p fastqs
    ln -s "\$(pwd)/${fastq_BC_UMI}" ${cr_prefix}_R1_001.fastq.gz
    ln -s "\$(pwd)/${fastq_cDNA}" ${cr_prefix}_R2_001.fastq.gz
    ${fastq_I1 ? "ln -s \"\$(pwd)/${fastq_I1}\" ${cr_prefix}_I1_001.fastq.gz" : ''}
    ${fastq_I2 ? "ln -s \"\$(pwd)/${fastq_I2}\" ${cr_prefix}_I2_001.fastq.gz" : ''}
    ls -l fastqs/

    cellranger count \\
        --id=${meta.id}_count \\
        --transcriptome=${cr_reference_dir} \\
        --fastqs=fastqs \\
        --sample=${meta.id} \\
        --chemistry=auto \\
        --create-bam true \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga()}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$(cellranger --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${meta.id}_count/outs/filtered_feature_bc_matrix ${meta.id}_count/outs/raw_feature_bc_matrix
    printf 'Estimated Number of Cells,Mean Reads per Cell\\n' > ${meta.id}_count/outs/metrics_summary.csv
    for d in filtered_feature_bc_matrix raw_feature_bc_matrix; do
        printf '%%%%MatrixMarket matrix coordinate integer general\\n0 0 0\\n' | gzip > ${meta.id}_count/outs/\$d/matrix.mtx.gz
        printf '' | gzip > ${meta.id}_count/outs/\$d/barcodes.tsv.gz
        printf '' | gzip > ${meta.id}_count/outs/\$d/features.tsv.gz
    done
    echo '<html><body>stub</body></html>' > ${meta.id}_count/outs/web_summary.html
    touch ${meta.id}_count/outs/possorted_genome_bam.bam
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: stub
    END_VERSIONS
    """
}
