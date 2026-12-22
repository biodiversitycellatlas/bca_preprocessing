process GENE_EXT {
    publishDir path: { "${params.outdir}/gene_ext" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    // Time and memory follow the BAM size (MACS2's peak calling holds one strand's reads).
    // A retry doubles only what the failure called for: time after a wall-time kill (140),
    // memory after an out-of-memory kill (137), both otherwise.
    cpus   2
    memory { BcaResources.attemptMemory(task,
        BcaResources.scaledMemory(params.dynamic_memory?.GENE_EXT, [bam_file], 1, 6)) }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.GENE_EXT, [bam_file], 1, 2)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_bedtools_samtools_pysam_pruned:f0dc809bbf3297e3' :
        'community.wave.seqera.io/library/python_bedtools_samtools_pysam_pruned:924a6b1d51a277f5' }"

    // The script lives in a submodule. A container only sees the task directory and bin/,
    // unless the pipeline happens to share a parent directory with the work directory
    containerOptions { "${workflow.containerEngine in ['docker', 'podman'] ? '-v' : '-B'} ${projectDir}/submodules/GeneExt:${projectDir}/submodules/GeneExt" }

    input:
    path(bam_file)
    path(bam_index)
    path(ref_gtf, stageAs: 'ref_input/*')   // own folder, so it cannot clash with geneext.gtf

    output:
    path("geneext.gtf")                 , emit: gtf
    path("geneext.gtf.Report.html")     , emit: report , optional: true
    path("geneext.gtf.GeneExt.log")     , emit: log    , optional: true
    path "versions.yml"                 , emit: versions

    script:
    def subsamplebam = params.geneext_subsamplebam ? "--subsamplebam ${params.geneext_subsamplebam}" : ""
    """
    echo -e "\\n\\n==================  GENE EXTENSION =================="
    echo "BAM file: ${bam_file}"
    echo "BAM index: ${bam_index}"
    echo "Original GTF: ${ref_gtf}"

    # Remove temporary directory if it exists
    if [ -d "tmp" ]; then rm -r tmp; fi

    # GeneExt needs transcript (or mRNA) records. A GTF of exons only gets one per
    # transcript_id here; one that has them is read as it is.
    gtf=${ref_gtf}
    geneext_task.py add-transcripts ${ref_gtf} ref_with_transcripts.gtf
    if [ -s ref_with_transcripts.gtf ]; then gtf=ref_with_transcripts.gtf; fi

    # Run GeneExt. geneext_task.py outcome turns its exit into the task's: an out-of-memory
    # kill of MACS2 or samtools (GeneExt exits 1) into 137, so the task is retried with
    # more memory, and a stop on one of GeneExt's own complaints (it exits 0 without
    # writing geneext.gtf) into 1, with the complaint quoted.
    set -o pipefail
    rc=0
    python ${projectDir}/submodules/GeneExt/geneext.py \\
        -g \$gtf \\
        -b ${bam_file} \\
        -o geneext.gtf \\
        -t tmp_geneext \\
        -j ${task.cpus} \\
        -force ${subsamplebam} 2> geneext.err | tee geneext.out || rc=\$?
    cat geneext.err >&2
    geneext_task.py outcome --rc \$rc --stdout geneext.out --stderr geneext.err \\
        --gtf geneext.gtf --memory "${task.memory}" || exit \$?

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    cp ${ref_gtf} geneext.gtf
    echo '<html><body>stub GeneExt report</body></html>' > geneext.gtf.Report.html
    echo 'stub' > geneext.gtf.GeneExt.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
