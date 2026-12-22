// Drop-seq tools' own alignment pipeline, Drop-seq_alignment.sh (Drop-seq tools 3.0.2), run as
// it comes on the sample's merged reads: cell barcode (XC, 1-12) and UMI (XM, 13-20) tagging,
// barcode quality filter, SMART adapter and poly-A trimming, STAR, merge, gene tagging, and
// with 'dropseq_tools_bead_repair' its bead substitution and synthesis error repair.
// Its output is final.bam; the counting is DROPSEQ_TOOLS_DGE.
process DROPSEQ_TOOLS_ALIGN {
    publishDir path: { "${params.outdir}/DropSeqTools_pipeline/${meta.id}" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    tag "${meta.id}"

    // STAR is the only step that uses several threads; it holds the genome index, the
    // Java steps 4 GB each (Drop-seq_alignment.sh sets that). Time follows the reads
    // (params.dynamic_time), most of it spent in the single-threaded Java steps.
    cpus   { BcaResources.tieredCpus(params.dynamic_cpus?.DROPSEQ_TOOLS_ALIGN, [fastq_cDNA, fastq_BC_UMI], 1, 4) }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.DROPSEQ_TOOLS_ALIGN, [fastq_cDNA, fastq_BC_UMI], 1, 8, star_index)) }
    time   { BcaResources.attemptTime(task, BcaResources.scaledTime(
        params.dynamic_time?.DROPSEQ_TOOLS_ALIGN, [fastq_cDNA, fastq_BC_UMI], 1, 8)) }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:61bd8a3ac74cb1ff' :
        'community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:6ce25480148c4a64' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path reference      // DROPSEQ_TOOLS_MKREF's dropseq_tools_ref
    path star_index     // STARSOLO_INDEX's GenomeDir

    output:
    tuple val(meta), path("final.bam"), path("final.bam.bai"), emit: bam
    tuple val(meta), path("star.Log.final.out"),                emit: star_log
    tuple val(meta), path("*.txt"),                             emit: reports   // tagging, trimming and bead repair reports
    path "versions.yml",                                        emit: versions

    script:
    // Read here, not in a helper, so that -resume sees a change to it
    def bead_repair = params.dropseq_tools_bead_repair != null ? params.dropseq_tools_bead_repair : true
    """
    echo -e "\\n\\n==================  Drop-seq tools: alignment  =================="
    echo "Sample: ${meta.id}"
    echo "Read 1 (barcode + UMI): ${fastq_BC_UMI}"
    echo "Read 2 (cDNA): ${fastq_cDNA}"
    echo "Bead repair: ${bead_repair ? 'on' : 'off'}"

    ROOT=\$(dirname "\$(readlink -f "\$(command -v DigitalExpression)")")
    ALL_JARS=\$(echo "\$ROOT"/lib/*.jar | tr ' ' ':')
    mkdir -p tmp
    export TMPDIR="\$PWD/tmp"

    # The unmapped, queryname-sorted BAM Drop-seq_alignment.sh starts from
    java -classpath "\$ALL_JARS" -Xmx4g -Djava.io.tmpdir="\$TMPDIR" picard.cmdline.PicardCommandLine FastqToSam \\
        F1=${fastq_BC_UMI} F2=${fastq_cDNA} O=tmp/unmapped.bam SM=${meta.id} SORT_ORDER=queryname TMP_DIR="\$TMPDIR"

    "\$ROOT"/Drop-seq_alignment.sh \\
        -g ${star_index} \\
        -r ${reference}/ref.fasta \\
        -o . \\
        -n ${task.cpus} \\
        ${bead_repair ? '-b' : ''} \\
        tmp/unmapped.bam

    # Without bead repair the script writes no index
    [ -e final.bam.bai ] || samtools index -o final.bam.bai final.bam
    rm -rf tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: \$(basename "\$ROOT" | sed -E 's/^dropseq_tools-([^-]+).*/\\1/')
        star: \$(STAR --version)
    END_VERSIONS
    """

    stub:
    """
    touch final.bam final.bam.bai
    printf '                                 Started job on |\\tSep 30 10:00:00\\n' > star.Log.final.out
    printf '                                Finished on |\\tSep 30 10:05:00\\n' >> star.Log.final.out
    printf '                          Number of input reads |\\t1000\\n' >> star.Log.final.out
    printf '                        Uniquely mapped reads %% |\\t90.00%%\\n' >> star.Log.final.out
    printf 'stub\\n' > unaligned_tagged_Cellular.bam_summary.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: stub
        star: stub
    END_VERSIONS
    """
}
