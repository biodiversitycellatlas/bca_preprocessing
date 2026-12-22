process MERGE_FASTQS {
    tag "${meta.id}"

    // Gzipped inputs are only appended (cat), so the cost lies in the plain FASTQs that
    // pigz compresses: those raise the thread count and the time
    // limit (params.dynamic_cpus / dynamic_time). An all-gzipped sample keeps 1 CPU and
    // 30 min. Threads stay the same on a retry; a wall-time kill doubles only the time.
    cpus   { BcaResources.tieredCpus(params.dynamic_cpus?.MERGE_FASTQS,
        BcaResources.plainInputs([fastq_cDNA_list, fastq_BC_UMI_list, fastq_indices]), 1, 1) }
    memory { BcaResources.attemptMemory(task, '1 GB') }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(params.dynamic_time?.MERGE_FASTQS,
        BcaResources.plainInputs([fastq_cDNA_list, fastq_BC_UMI_list, fastq_indices]), 1, 0.5)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pigz:364c6366e0195d5c' :
        'community.wave.seqera.io/library/pigz:fab2d0c8d265f40b' }"

    input:
    tuple val(meta), path(fastq_cDNA_list), path(fastq_BC_UMI_list), path(fastq_indices), path(input_file)

    output:
    tuple val(meta), path("${meta.id}_merged_cDNA.fastq.gz"), path("${meta.id}_merged_BC_UMI.fastq.gz"), path("${meta.id}_merged_I*.fastq.gz", arity: '0..2'), path(input_file), emit: merged_files
    path "versions.yml", emit: versions

    script:
    """
    echo "================== MERGE FASTQs =================="
    echo "Sample ID: ${meta.id}"

    CDNA=( ${fastq_cDNA_list} )
    BCUMI=( ${fastq_BC_UMI_list} )
    IND=( ${fastq_indices} )

    echo "Counts: cDNA=\${#CDNA[@]} BC_UMI=\${#BCUMI[@]} Index=\${#IND[@]}"

    # Inputs may be plain (.fastq/.fq) or gzipped (.fastq.gz/.fq.gz), and a sample may mix both.
    # Compression is detected from the gzip magic bytes rather than the file name, so mislabelled extensions are handled too.
    # Whatever comes in, the merged output is always gzipped, which is what every downstream module expects.
    is_gzipped() {
        [ "\$(od -An -N2 -tx1 "\$1" | tr -d ' \\n')" = "1f8b" ]
    }

    # A lone gzipped input is symlinked. Otherwise each gzipped input is appended as it is
    # (a run of gzip members is itself a valid gzip file) and each plain one is compressed on
    # its own, so gzipped input is never decompressed. The decompressed output is the inputs'
    # reads in order. pigz reads plain files from stdin: given a file name ending
    # in .gz it skips the file, with exit status 0.
    merge_fastqs() {
        local out=\$1
        shift
        if [ "\$#" -eq 1 ] && is_gzipped "\$1"; then
            ln -s "\$1" "\$out"
            return
        fi
        for f in "\$@"; do
            if is_gzipped "\$f"; then
                cat "\$f"
            else
                pigz -c -p ${task.cpus} < "\$f"
            fi
        done > "\$out"
    }

    merge_fastqs "${meta.id}_merged_cDNA.fastq.gz" "\${CDNA[@]}"
    merge_fastqs "${meta.id}_merged_BC_UMI.fastq.gz" "\${BCUMI[@]}"

    # Index FASTQs (commonly I1 and I2)
    mkdir -p ${meta.id}_merged_indices

    if [ \${#IND[@]} -eq 0 ]; then
        echo "[3/3] No index FASTQs detected — skipping."
    else
        echo "[3/3] Handling index FASTQs..."
        I1_LIST=(\$(echo ${fastq_indices} | tr ' ' '\\n' | grep -E 'I1|_R3|_index1' || true))
        I2_LIST=(\$(echo ${fastq_indices} | tr ' ' '\\n' | grep -E 'I2|_R4|_index2' || true))

        # I1
        if [ \${#I1_LIST[@]} -gt 0 ]; then
            merge_fastqs "${meta.id}_merged_I1.fastq.gz" "\${I1_LIST[@]}"
        fi

        # I2
        if [ \${#I2_LIST[@]} -gt 0 ]; then
            merge_fastqs "${meta.id}_merged_I2.fastq.gz" "\${I2_LIST[@]}"
        fi
    fi

    echo "Merging completed for ${meta.id}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigz: \$(pigz --version 2>&1 | sed 's/pigz //')
    END_VERSIONS
    """

    stub:
    """
    IND=( ${fastq_indices} )
    printf '' | gzip > ${meta.id}_merged_cDNA.fastq.gz
    printf '' | gzip > ${meta.id}_merged_BC_UMI.fastq.gz
    if [ \${#IND[@]} -gt 0 ]; then
        if echo ${fastq_indices} | tr ' ' '\\n' | grep -qE 'I1|_R3|_index1'; then printf '' | gzip > ${meta.id}_merged_I1.fastq.gz; fi
        if echo ${fastq_indices} | tr ' ' '\\n' | grep -qE 'I2|_R4|_index2'; then printf '' | gzip > ${meta.id}_merged_I2.fastq.gz; fi
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigz: stub
    END_VERSIONS
    """
}
