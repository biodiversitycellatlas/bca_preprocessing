process CR_PIPELINE_MKREF {
    publishDir path: { "${params.outdir}/genome" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    label 'process_medium'


    container "quay.io/nf-core/cellranger:9.0.1"

    input:
    path fasta
    path gtf

    output:
    path "cellranger_ref", emit: reference
    path "versions.yml",   emit: versions

    script:
    // Exit if running this module with -profile conda / -profile mamba  TODO: add condition that singularity is not available
    // if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
    //     error "CELLRANGER_COUNT module does not support Conda. Please use Docker / Singularity / Podman instead."
    // }

    """
    echo -e "\\n\\n=============== CellRanger pipeline - create REF  ==============="

    GTF_FILE="${gtf}"

    cellranger mkref \\
        --genome cellranger_ref \\
        --fasta=${fasta} \\
        --genes=\$GTF_FILE \\
        --nthreads=${task.cpus} \\
        --memgb=${task.memory.toGiga()}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$(cellranger --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p cellranger_ref
    echo '{}' > cellranger_ref/reference.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: stub
    END_VERSIONS
    """
}
