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

    # Run GeneExt. It runs MACS2 and samtools as child processes and exits 1 when one
    # fails, also when the out-of-memory killer took it: that is turned back into 137
    # here, so the task is retried with more memory instead of stopping the run.
    rc=0
    python ${projectDir}/submodules/GeneExt/geneext.py \\
        -g ${ref_gtf} \\
        -b ${bam_file} \\
        -o geneext.gtf \\
        -t tmp_geneext \\
        -j ${task.cpus} \\
        -force ${subsamplebam} 2> geneext.err || rc=\$?
    cat geneext.err >&2
    if [ "\$rc" -ne 0 ]; then
        if grep -qE 'Signals[.]SIGKILL|unknown signal 9|non-zero exit status 137' geneext.err; then
            echo "[ERROR] a GeneExt step was killed (SIGKILL), most likely out of memory at ${task.memory}: exiting 137" >&2
            exit 137
        fi
        exit "\$rc"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """
}
