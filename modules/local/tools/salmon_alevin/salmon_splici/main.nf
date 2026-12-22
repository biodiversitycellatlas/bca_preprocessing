process SALMON_SPLICI {
    publishDir path: { "${params.outdir}/genome" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    // Memory tracks the size of the reference the splici transcriptome is built from.
    // Coefficients live in params.dynamic_memory; without an entry the request is
    // process_high's 64 GB.
    cpus   1
    time   { BcaResources.attemptTime(task, '4h') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.SALMON_SPLICI, [ref_fasta, ref_gtf], 1, 64)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-biostrings_bioconductor-bsgenome_bioconductor-eisar_bioconductor-genomicfeatures_pruned:b68bd7a74397c700' :
        'community.wave.seqera.io/library/bioconductor-biostrings_bioconductor-bsgenome_bioconductor-eisar_bioconductor-genomicfeatures_pruned:ec4000fcab4cb278' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path(ref_gtf)
    path(ref_fasta)
    val(index_suffix)

    output:
    path("splici_index${index_suffix}/"), emit: splici_index_reference
    path "versions.yml",   emit: versions

    script:
    """
    echo -e "\\n\\n==================  SALMON SPLICI =================="
    echo "Reference fasta: ${ref_fasta}"
    echo "Reference ref_gtf: ${ref_gtf}"

    # Calculate read length using the first read from the first fastq file
    readlen=\$(zcat ${fastq_cDNA} | awk 'NR==2 {print length(\$0)}')
    echo "Read length: \${readlen}"

    # Create splici reference
    salmon_create_splici_ref.R \\
        --ref_fasta ${ref_fasta} \\
        --ref_gtf ${ref_gtf} \\
        --readlen \${readlen} \\
        --flanklen 5 \\
        --prefix "transcriptome_splici" \\
        --out_dir ./splici_index${index_suffix}

    # Define the reference fasta file created by the R script
    # ref_fasta=\$(ls ./splici_index_reference/*.fa)

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript --version 2>&1 | sed 's/^.*version //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p splici_index${index_suffix}
    printf '>stub\\nACGT\\n' > splici_index${index_suffix}/transcriptome_splici_fl4.fa
    printf 'stub\\tstub\\tS\\n' > splici_index${index_suffix}/transcriptome_splici_fl4_t2g_3col.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: stub
    END_VERSIONS
    """
}
