process BDRHAP_PIPELINE_YAML {
    tag "${meta.id}"
    label 'process_single2'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python:3.14.2--0bd36b5fd9edb930' :
        'community.wave.seqera.io/library/python:3.14.2--0562a0df3245213a' }"

    input:
    tuple val(meta), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file)
    path bd_ref_path

    output:
    tuple val(meta), path(bd_ref_path), path("rhapsody_input_${meta.id}.yml"), path(fastq_cDNA), path(fastq_BC_UMI), path(fastq_indices), path(input_file), emit: pipeline_input
    path "versions.yml",                    emit: versions

    script:
    """
    echo -e "\\n\\n===============  BD Rhapsody pipeline - create yaml  ==============="
    echo "Sample: ${meta.id}"
    echo "Fastq cDNA: ${fastq_cDNA}"
    echo "Fastq BC UMI: ${fastq_BC_UMI}"

    rhapsody_create_yaml.py \\
        --outprefix rhapsody_input_${meta.id} \\
        --fastq_cDNA ${fastq_cDNA} \\
        --fastq_BC_UMI ${fastq_BC_UMI} \\
        --star_ref ${bd_ref_path}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf 'Reads:\\n  - class: File\\n    location: ${fastq_cDNA}\\nReference_Archive:\\n  class: File\\n    location: ${bd_ref_path}\\n' > rhapsody_input_${meta.id}.yml
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
