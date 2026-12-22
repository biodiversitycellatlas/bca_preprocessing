// The reference files Drop-seq tools reads next to its FASTA, made as its own
// create_Drop-seq_reference_metadata.sh makes them (Drop-seq tools 3.0.2). Its STAR index is
// built by the pipeline's own STARSOLO_INDEX instead, which uses several threads and the
// reads' own sjdbOverhang. The GTF is first given the names Drop-seq tools needs
// (bin/dropseq_tools_gtf.py).
process DROPSEQ_TOOLS_MKREF {
    publishDir path: { "${params.outdir}/genome" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }

    cpus   1
    memory { BcaResources.attemptMemory(task, '8 GB') }
    time   { BcaResources.attemptTime(task, '2h') }

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:61bd8a3ac74cb1ff' :
        'community.wave.seqera.io/library/dropseq_tools_star_samtools_htslib_python:6ce25480148c4a64' }"

    input:
    path ref_fasta
    path ref_gtf

    output:
    path "dropseq_tools_ref",  emit: reference   // ref.fasta, .fai, .dict, .gtf, .refFlat, .reduced.gtf, *.intervals, gene names
    path "versions.yml",       emit: versions

    script:
    // The Java heap: the task's memory, less 1 GB for the JVM itself
    def java_gb = Math.max(2, (task.memory ? task.memory.toGiga() : 8) - 1)
    """
    echo -e "\\n\\n==================  Drop-seq tools: reference  =================="
    echo "FASTA: ${ref_fasta}"
    echo "GTF: ${ref_gtf}"

    # The Drop-seq tools folder: the .sh pipelines and the jars are not on the PATH
    ROOT=\$(dirname "\$(readlink -f "\$(command -v DigitalExpression)")")
    ALL_JARS=\$(echo "\$ROOT"/lib/*.jar | tr ' ' ':')
    picard() {
        java -classpath "\$ALL_JARS" -Xmx${java_gb}g -Djava.io.tmpdir="\$PWD/tmp" picard.cmdline.PicardCommandLine "\$@"
    }
    mkdir -p tmp dropseq_tools_ref
    export TMPDIR="\$PWD/tmp"

    # Drop-seq_alignment.sh finds ref.refFlat and ref.genes.intervals next to ref.fasta
    case "${ref_fasta}" in
        *.gz) bgzip -dc "${ref_fasta}" > tmp/input.fasta ;;
        *)    ln -s "\$PWD/${ref_fasta}" tmp/input.fasta ;;
    esac
    picard NormalizeFasta INPUT=tmp/input.fasta OUTPUT=dropseq_tools_ref/ref.fasta
    picard CreateSequenceDictionary REFERENCE=dropseq_tools_ref/ref.fasta OUTPUT=dropseq_tools_ref/ref.dict SPECIES=reference
    samtools faidx dropseq_tools_ref/ref.fasta

    # Gene and transcript names where the GTF has none, made unique (see the script)
    dropseq_tools_gtf.py \\
        --gtf "${ref_gtf}" \\
        --out tmp/named.gtf \\
        --names dropseq_tools_ref/ref.gene_names.tsv \\
        --log dropseq_tools_ref/ref.gtf_preparation.log
    cat dropseq_tools_ref/ref.gtf_preparation.log

    FilterGtf -m ${java_gb}g GTF=tmp/named.gtf SEQUENCE_DICTIONARY=dropseq_tools_ref/ref.dict OUTPUT=dropseq_tools_ref/ref.gtf
    ConvertToRefFlat -m ${java_gb}g ANNOTATIONS_FILE=dropseq_tools_ref/ref.gtf SEQUENCE_DICTIONARY=dropseq_tools_ref/ref.dict \\
        OUTPUT=dropseq_tools_ref/ref.refFlat
    ReduceGtf -m ${java_gb}g GTF=dropseq_tools_ref/ref.gtf SEQUENCE_DICTIONARY=dropseq_tools_ref/ref.dict \\
        OUTPUT=dropseq_tools_ref/ref.reduced.gtf
    CreateIntervalsFiles -m ${java_gb}g SEQUENCE_DICTIONARY=dropseq_tools_ref/ref.dict REDUCED_GTF=dropseq_tools_ref/ref.reduced.gtf \\
        PREFIX=ref OUTPUT=dropseq_tools_ref

    rm -rf tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: \$(basename "\$ROOT" | sed -E 's/^dropseq_tools-([^-]+).*/\\1/')
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p dropseq_tools_ref
    cp -L ${ref_fasta} dropseq_tools_ref/ref.fasta
    cp -L ${ref_gtf} dropseq_tools_ref/ref.gtf
    touch dropseq_tools_ref/ref.fasta.fai dropseq_tools_ref/ref.dict dropseq_tools_ref/ref.refFlat dropseq_tools_ref/ref.reduced.gtf
    touch dropseq_tools_ref/ref.genes.intervals dropseq_tools_ref/ref.rRNA.intervals dropseq_tools_ref/ref.gene_names.tsv
    : > dropseq_tools_ref/ref.gtf_preparation.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dropseq_tools: stub
        samtools: stub
        python: stub
    END_VERSIONS
    """
}
