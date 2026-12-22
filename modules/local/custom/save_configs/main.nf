// What it takes to replay the run (profile, Nextflow version, commit, command line), as JSON
// built here so quotes and '$' in the command line are escaped by the JSON writer.
def runContextJson() {
    def run_context = [
        profile           : workflow.profile,
        nextflow_version  : nextflow.version,
        nextflow_build    : nextflow.build,
        commit_id         : workflow.commitId,
        revision          : workflow.revision,
        manifest_version  : workflow.manifest.version,
        container_engine  : workflow.containerEngine,
        command_line      : workflow.commandLine,
        launch_dir        : workflow.launchDir,
        session_id        : workflow.sessionId,
        resume            : workflow.resume,
        start             : workflow.start
    ].collectEntries { k, v -> [(k): v == null ? null : v.toString()] }
    return groovy.json.JsonOutput.toJson(run_context)
}

process SAVE_RUN_CONFIG {
    publishDir path: { "${params.outdir}/pipeline_info" }, mode: 'copy', saveAs: { filename -> filename == 'versions.yml' ? null : filename }
    label 'process_single2'
    tag "${input_file}"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python:3.14.2--0bd36b5fd9edb930' :
        'community.wave.seqera.io/library/python:3.14.2--0562a0df3245213a' }"

    input:
    path(input_file)

    output:
    path("run_config_${params.trace_report_suffix}.txt"), emit: run_config
    path("run_context_${params.trace_report_suffix}.json"), emit: run_context
    path("samplesheet_${params.trace_report_suffix}.csv"), emit: samplesheet
    path "versions.yml", emit: versions

    script:
    def run_context_json = runContextJson()
    """
    # Copy the samplesheet
    cp ${input_file} "samplesheet_${params.trace_report_suffix}.csv"

    # Save the environment variables to a file
    cat <<'EOF' > run_config_${params.trace_report_suffix}.txt
    ${ params.keySet().sort()
        .collect { k -> "$k = ${params[k]}" }
        .join('\n') }
EOF

    # Save what is needed to replay the run (quoted heredoc: bash expands nothing)
    cat <<'EOF' > run_context_${params.trace_report_suffix}.json
${run_context_json}
EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: \$(bash --version | head -n1 | sed 's/^GNU bash, version //; s/ .*\$//')
END_VERSIONS
    """

    stub:
    def run_context_json = runContextJson()
    """
    cp ${input_file} "samplesheet_${params.trace_report_suffix}.csv"
    cat <<'EOF' > run_config_${params.trace_report_suffix}.txt
    ${ params.keySet().sort()
        .collect { k -> "$k = ${params[k]}" }
        .join('\n') }
EOF
    cat <<'EOF' > run_context_${params.trace_report_suffix}.json
${run_context_json}
EOF
    touch versions.yml
    """
}
