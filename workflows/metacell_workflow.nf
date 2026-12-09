//
// Workflow with functionality specific to 'main.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MC_GENE_TABLE             } from '../modules/local/tools/metacells/gene_table/main'
include { METACELL2                 } from '../modules/local/tools/metacells/run/main'
include { GENERATE_FILTERING_REPORT } from '../modules/local/custom/filtering_report/main'
include { APPLY_METACELL_FILTER     } from '../modules/local/tools/metacells/apply/main'
include { MERGE_GROUP_H5AD          } from '../modules/local/tools/metacells/merge_group/main'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW TO GROUP CELLS INTO METACELLS AND FILTER THEM
        Runs on the h5ad files the filtering workflow publishes: one cell-called object
        per sample and mapper, with the doublet calls and CellSweep's annotations in it.
        Each is grouped into Metacell2 metacells, and every group is summarised for
        filtering_report.html, where the user chooses the metacells and genes to keep.

        That choice cannot be made inside a run, so applying it is a second pass:
        re-running with -resume and --metacell_selection reuses every task above and
        runs only APPLY_METACELL_FILTER, which writes the filtered UMI matrices.

        Samples sharing a samplesheet 'filtering_report' group are pooled first, per
        analytical run, by MERGE_GROUP_H5AD: the group then takes their place in
        Metacell2, the report and the selection. Everything before (cell calling,
        CellSweep, doublet detection) stays per sample, as it belongs to one capture.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow metacell_workflow {
    take:
        ch_h5ad
        ref_gtf
        mt_rrna_metrics
        antisense_metrics
        cellreads_stats
        barcode_reads       // [meta, <id>_barcode_reads.tsv.gz]: each cell's mtDNA and rRNA reads
        filter_groups       // value: [sample: group] from the samplesheet's 'filtering_report'

    main:
        def ch_final_h5ad = channel.empty()

        // The filtering workflow publishes one object per sample and mapper: the cell-called
        // matrix, carrying the doublet calls and CellSweep's annotations where they ran
        def ch_mc_input = ch_h5ad.filter { meta, _h5ad ->
            !(params.mc2_skip_subsampled && meta.id.endsWith('_subsampled_starsolo'))
        }

        /*
         * filtering_report groups. A sample's group is looked up by its samplesheet name
         * (base_id), and samples are pooled per analytical run: '_starsolo' with
         * '_starsolo', never with '_geneext_starsolo' or alevin-fry. groupTuple is given no
         * size, so a member lost upstream (mapping-rate guard, a failed task) leaves a
         * smaller group instead of none; the members are sorted so the pooled input hashes
         * the same on every -resume.
         */
        def ch_routed = ch_mc_input
            .combine(filter_groups)
            .branch { meta, _cells, groups ->
                grouped: groups[meta.base_id ?: meta.id]
                single:  true
            }

        def ch_groups_in = ch_routed.grouped
            .map { meta, cells, groups ->
                def sample = meta.base_id ?: meta.id
                def group  = groups[sample]
                def suffix = meta.id.substring(sample.length())
                def listed = groups.count { _s, g -> g == group }
                [[group, suffix, meta.mapping_method, meta.datatype, listed], meta, cells]
            }
            .groupTuple(by: 0)
            .map { key, metas, cells ->
                def order   = (0..<metas.size()).toList().sort { i -> metas[i].id }
                def members = order.collect { i -> metas[i] }
                def gmeta = [
                    id             : "${key[0]}${key[1]}".toString(),
                    base_id        : key[0],
                    mapping_method : key[2],
                    datatype       : key[3],
                    expected_cells : members.every { m -> m.expected_cells != null } ? members.sum { m -> m.expected_cells } : null,
                    members        : members.collect { m -> m.id },
                ]
                if (members.size() < key[4]) {
                    log.warn "filtering_report group '${key[0]}' (${key[2]}) pools ${members.size()} of its ${key[4]} samples: " +
                        "the others reached no metacell input (see earlier warnings)."
                }
                def manifest = order.collect { i ->
                    [metas[i].id, metas[i].base_id ?: metas[i].id, cells[i].name]
                }
                [gmeta, manifest, order.collect { i -> cells[i] }]
            }

        MERGE_GROUP_H5AD(ch_groups_in)

        // The pooled object carries every member's CellSweep annotations
        ch_mc_input = ch_routed.single
            .map { meta, cells, _groups -> [meta, cells] }
            .mix(MERGE_GROUP_H5AD.out.h5ad)

        // Built once from the reference annotation and shared by every sample
        MC_GENE_TABLE(
            ref_gtf,
            params.pfam_annotation ? file(params.pfam_annotation, checkIfExists: true) : []
        )

        // The gene table's warnings (e.g. a domain annotation that only partly matches the
        // GTF) are otherwise only in its .command.log
        MC_GENE_TABLE.out.stats.subscribe { stats ->
            (new groovy.json.JsonSlurper().parse(stats).warnings ?: []).each { w -> log.warn("MC_GENE_TABLE: ${w}") }
        }

        METACELL2(ch_mc_input, MC_GENE_TABLE.out.gene_table)

        // Sorted, so the collected inputs hash the same on every -resume
        def thresholds = [
            max_mito_pct    : params.mcfilter_max_mito_pct,
            max_doublet_pct : params.mcfilter_max_doublet_pct,
            max_alpha_hat   : params.mcfilter_max_alpha_hat,
            min_gene_umis   : params.mcfilter_min_gene_umis,
            pfam_presets    : params.mcfilter_pfam_presets,
        ]

        // One list of [id, file] pairs, sorted by id, split into the ids and the files
        def ch_cellreads = cellreads_stats
            .map { meta, f -> [meta.id, f] }
            .toSortedList { a, b -> a[0] <=> b[0] }

        // The same for CALC_READ_METRICS' per-barcode reads: rRNA regions are counted from
        // reads only, so these are the report's only source of a cell's rRNA share
        def ch_barcode_reads = barcode_reads
            .map { meta, f -> [meta.id, f] }
            .toSortedList { a, b -> a[0] <=> b[0] }

        GENERATE_FILTERING_REPORT(
            METACELL2.out.summary.map { _meta, summary -> summary }.collect(sort: true).ifEmpty([]),
            mt_rrna_metrics.collect(sort: true).ifEmpty([]),
            antisense_metrics.collect(sort: true).ifEmpty([]),
            ch_cellreads.map { pairs -> pairs.collect { p -> p[0] } },
            ch_cellreads.map { pairs -> pairs.collect { p -> p[1] } },
            ch_barcode_reads.map { pairs -> pairs.collect { p -> p[0] } },
            ch_barcode_reads.map { pairs -> pairs.collect { p -> p[1] } },
            file("${projectDir}/bin/filtering_report.html", checkIfExists: true),
            file("${projectDir}/assets/bca_logo.svg", checkIfExists: true),
            METACELL2.out.summary
                .filter { meta, _summary -> meta.expected_cells != null }
                .map { meta, _summary -> "${meta.id}=${meta.expected_cells}".toString() }
                .collect(sort: true).ifEmpty([]),
            thresholds,
            // Everything METACELL2 was given, so a sample whose task failed (and was
            // ignored) is listed in the report as failed instead of missing from it
            ch_mc_input
                .map { meta, _cells ->
                    "${meta.id}=${meta.mapping_method}:${(meta.members ?: []).join(',')}".toString()
                }
                .collect(sort: true).ifEmpty([]),
            // How the domain annotation matched the GTF, so the report can say why it has no domains
            MC_GENE_TABLE.out.stats
        )

        def ch_versions = MC_GENE_TABLE.out.versions.mix(
            MERGE_GROUP_H5AD.out.versions,
            METACELL2.out.versions,
            GENERATE_FILTERING_REPORT.out.versions
        )

        /*
         * Second pass: apply the selection exported from the report. Only the samples it
         * covers are filtered; a sample left out of it is reported, not failed.
         */
        if (params.metacell_selection) {
            def selection_file = file(params.metacell_selection, checkIfExists: true)
            def selected_ids   = (new groovy.json.JsonSlurper().parse(selection_file).samples ?: [:]).keySet()

            def ch_to_apply = METACELL2.out.cells_h5ad.branch { meta, _h5ad ->
                selected: meta.id in selected_ids
                other:    true
            }

            ch_to_apply.other.view { meta, _h5ad ->
                "[WARNING] ${meta.id} is not in ${selection_file.name}, so no filtered matrix is written for it. " +
                "Export a selection covering it from filtering_report.html."
            }

            APPLY_METACELL_FILTER(ch_to_apply.selected, selection_file)
            ch_final_h5ad = APPLY_METACELL_FILTER.out.h5ad
            ch_versions   = ch_versions.mix(APPLY_METACELL_FILTER.out.versions)
        }

    emit:
        report          = GENERATE_FILTERING_REPORT.out.html
        summaries       = METACELL2.out.summary
        cells_h5ad      = METACELL2.out.cells_h5ad
        metacells_h5ad  = METACELL2.out.metacells_h5ad
        final_h5ad      = ch_final_h5ad
        versions        = ch_versions
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
