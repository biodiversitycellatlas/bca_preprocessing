process MERGE_GROUP_H5AD {
    // The pooled object is not published: the group's <id>_mc2_cells.h5ad holds the same
    // cells, with the metacell assignment. The member table is.
    publishDir path: { "${params.outdir}/metacells/${meta.id}" }, mode: 'copy',
               saveAs: { filename -> filename == 'versions.yml' || filename.endsWith('_group_cells.h5ad') ? null : filename }
    tag "${meta.id} | ${meta.mapping_method} | ${meta.members.size()} samples"

    // Memory tracks the members' cell-called objects, which are all held to concatenate
    // them; each carries its own CellSweep layer already.
    cpus   1
    time   { BcaResources.attemptTime(task, '2h') }
    memory { BcaResources.attemptMemory(task, BcaResources.scaledMemory(
        params.dynamic_memory?.MERGE_GROUP_H5AD, [cells_h5ad], 1, 16)) }

    // The image METACELL2 runs in: the merge imports run_metacells.py
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_h5py_metacells_anndata_pruned:101f1effbc94defd' :
        'community.wave.seqera.io/library/python_h5py_metacells_anndata_pruned:fe586013035ea72f' }"

    input:
    // members: one [analytical id, sample, cells file name] per member
    tuple val(meta), val(members), path(cells_h5ad)

    output:
    tuple val(meta), path("${meta.id}_group_cells.h5ad"), emit: h5ad
    tuple val(meta), path("${meta.id}_group_members.tsv"), emit: members
    path "versions.yml",                                  emit: versions

    script:
    def member_args = members.collect { m ->
        "--member '${m[0]}' '${m[1]}' '${m[2]}'"
    }.join(' \\\n        ')
    """
    merge_group_h5ad.py \\
        --group_id ${meta.id} \\
        ${member_args} \\
        --output ${meta.id}_group_cells.h5ad \\
        --members_tsv ${meta.id}_group_members.tsv \\
        --compression ${params.h5ad_compression ?: 'gzip'} \\
        --versions_yml versions.yml \\
        --process_name "${task.process}"
    """

    stub:
    """
    touch ${meta.id}_group_cells.h5ad versions.yml
    printf 'id\\tsample\\tn_cells\\n' > ${meta.id}_group_members.tsv
    """
}
