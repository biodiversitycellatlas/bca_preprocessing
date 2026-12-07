//
// Workflow with functionality specific to 'main.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { restage_mapping_workflow                                          } from '../subworkflows/local/post-processing/restage_mapping'
include { cellcalling_workflow as cellcalling_starsolo_workflow             } from '../subworkflows/local/post-processing/cellcalling'
include { cellcalling_workflow as cellcalling_alevin_workflow               } from '../subworkflows/local/post-processing/cellcalling'
include { bam_inspection_workflow                                           } from '../subworkflows/local/post-processing/bam_inspection'
include { bam_inspection_workflow as bam_inspection_geneext_workflow        } from '../subworkflows/local/post-processing/bam_inspection'

include { PREPARE_ADDFEATURE                                                } from '../modules/local/custom/manipulate/prepare_addfeature/main'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW TO RE-RUN EVERYTHING AFTER MAPPING
        Picks a previous run up at the point mapping ended: its published STARsolo and
        alevin-fry results are read back in, the cells are called again from the current
        samplesheet, and every step that depends on the cell set is redone on top --
        matrix filtering, the saturation curve, per-cell metrics, ambient-RNA removal,
        doublet detection and the report.

        Mapping itself, including the GeneExt re-mapping, is not repeated: when
        'perform_geneext' is set, the GeneExt-remapped analytical runs of the previous
        run are picked up, alongside the standard ones with geneext_downstream = 'both',
        and carried through the same steps.

        Emits the same channels as QC_mapping_workflow, so the filtering and reporting
        workflows are driven identically in both modes.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow post_mapping_workflow {
    take:
        ch_samplesheet

    main:
        // Initialize reporting channels
        def ch_sat_imgs      = channel.empty()
        def ch_sat_res_imgs  = channel.empty()
        def ch_sat_logs      = channel.empty()
        def ch_featurecounts = channel.empty()
        def ch_antisense     = channel.empty()
        def ch_barcode_reads = channel.empty()
        def ch_pavian_sankey = channel.empty()
        def ch_kraken_report = channel.empty()
        def ch_geneext_report = channel.empty()
        def ch_geneext_log    = channel.empty()
        def ch_versions       = channel.empty()

        def prev_dir = (params.previous_outdir ?: params.outdir).toString()

        // Read the previous run's mapping results back into channels
        restage_mapping_workflow(ch_samplesheet)

        // ref_gtf_addfeature only feeds the read-level rRNA metrics, as during mapping.
        // The regions also list the added records dropped as copies of reference sequence,
        // so a BAM mapped against a reference that still held them counts them as rRNA.
        def ref_gtf_ch      = channel.value(file(params.ref_gtf, checkIfExists: true))
        def ch_rrna_regions = channel.value([])
        if (params.ref_fasta_addfeature || params.ref_gtf_addfeature) {
            PREPARE_ADDFEATURE(
                file(params.ref_fasta, checkIfExists: true),
                params.ref_fasta_addfeature ? file(params.ref_fasta_addfeature, checkIfExists: true) : [],
                params.ref_gtf_addfeature ? file(params.ref_gtf_addfeature, checkIfExists: true) : []
            )
            ch_rrna_regions = PREPARE_ADDFEATURE.out.rrna_regions
            ch_versions = ch_versions.mix(PREPARE_ADDFEATURE.out.versions)
        }

        // The GeneExt-remapped runs were annotated against the extended GTF, so their
        // read-level statistics have to be recomputed against that same annotation
        def ref_gtf_geneext_ch = ref_gtf_ch
        if (params.perform_geneext) {
            def geneext_gtf = file(params.geneext_gtf ?: "${prev_dir}/gene_ext/geneext.gtf")
            if (!geneext_gtf.exists()) {
                error(
                    "'perform_geneext' is set, but no GeneExt annotation was found at ${geneext_gtf}.\n" +
                    "Point 'geneext_gtf' at the extended GTF of the run being picked up,\n" +
                    "or unset 'perform_geneext' to process the standard mapping runs only."
                )
            }
            ref_gtf_geneext_ch = channel.value(geneext_gtf)

            // Check if GeneExt produced a report and/or log, and if so, publish them to the dashboard
            def geneext_report = file("${geneext_gtf}.Report.html")
            def geneext_log    = file("${geneext_gtf}.GeneExt.log")
            if (geneext_report.exists()) {
                ch_geneext_report = channel.value(geneext_report)
            }
            if (geneext_log.exists()) {
                ch_geneext_log = channel.value(geneext_log)
            }
        }

        // Re-call cells. One invocation covers the standard and the GeneExt-remapped runs,
        // since the cutoff is derived per sample from that run's own UMI curve.
        cellcalling_starsolo_workflow(
            'starsolo',
            restage_mapping_workflow.out.starsolo_genefull50_raw,
            restage_mapping_workflow.out.star_umipercell,
            restage_mapping_workflow.out.star_cellreads,
            restage_mapping_workflow.out.starsolo_genefull50_filtered,
            restage_mapping_workflow.out.starsolo_velocyto_raw
        )

        cellcalling_alevin_workflow(
            'alevin-fry',
            restage_mapping_workflow.out.af_mtx,
            restage_mapping_workflow.out.af_mtx,
            channel.empty(),
            channel.empty(),
            channel.empty()
        )
        ch_versions = ch_versions.mix(
            cellcalling_starsolo_workflow.out.versions,
            cellcalling_alevin_workflow.out.versions
        )

        // Both mappers emit the same second-derivative artefacts, so the reporting channels carry them together
        def ch_secondderiv_knee = cellcalling_starsolo_workflow.out.secondderiv_knee
            .mix(cellcalling_alevin_workflow.out.secondderiv_knee)
        def ch_secondderiv_stats = cellcalling_starsolo_workflow.out.secondderiv_stats
            .mix(cellcalling_alevin_workflow.out.secondderiv_stats)
        def ch_secondderiv_cutoff = cellcalling_starsolo_workflow.out.secondderiv_cutoff
            .mix(cellcalling_alevin_workflow.out.secondderiv_cutoff)

        // The saturation curve is fitted per cell and the read metrics are annotation-specific,
        // so the two annotations are inspected separately, as during mapping
        if (params.star_generateBAM) {

            def ch_bam       = restage_mapping_workflow.out.starsolo_bam
            def ch_summary   = restage_mapping_workflow.out.star_summaries
            def ch_final_log = restage_mapping_workflow.out.star_final_log
            def ch_sd_stats  = cellcalling_starsolo_workflow.out.secondderiv_stats
            def ch_filtered  = cellcalling_starsolo_workflow.out.filtered_matrix
            def ch_cellreads = restage_mapping_workflow.out.star_cellreads

            bam_inspection_workflow(
                ch_bam.filter       { meta, _bam  -> !meta.geneext },
                ref_gtf_ch,
                ch_rrna_regions,
                ch_summary.filter   { meta, _csv  -> !meta.geneext },
                ch_final_log.filter { meta, _log  -> !meta.geneext },
                ch_sd_stats.filter  { meta, _json -> !meta.geneext },
                ch_filtered.filter  { meta, _mtx  -> !meta.geneext },
                ch_cellreads.filter { meta, _tsv  -> !meta.geneext }
            )

            ch_sat_imgs      = bam_inspection_workflow.out.saturation_imgs
            ch_sat_res_imgs  = bam_inspection_workflow.out.saturation_residual_imgs
            ch_sat_logs      = bam_inspection_workflow.out.saturation_logs
            ch_featurecounts = bam_inspection_workflow.out.featurecount_txt
            ch_antisense     = bam_inspection_workflow.out.antisense_txt
            ch_barcode_reads = bam_inspection_workflow.out.barcode_reads
            ch_pavian_sankey = bam_inspection_workflow.out.pavian_sankey
            ch_kraken_report = bam_inspection_workflow.out.kraken_report
            ch_versions      = ch_versions.mix(bam_inspection_workflow.out.versions)

            if (params.perform_geneext) {
                bam_inspection_geneext_workflow(
                    ch_bam.filter       { meta, _bam  -> meta.geneext },
                    ref_gtf_geneext_ch,
                    ch_rrna_regions,
                    ch_summary.filter   { meta, _csv  -> meta.geneext },
                    ch_final_log.filter { meta, _log  -> meta.geneext },
                    ch_sd_stats.filter  { meta, _json -> meta.geneext },
                    ch_filtered.filter  { meta, _mtx  -> meta.geneext },
                    ch_cellreads.filter { meta, _tsv  -> meta.geneext }
                )

                ch_sat_imgs      = ch_sat_imgs.mix(bam_inspection_geneext_workflow.out.saturation_imgs)
                ch_sat_res_imgs  = ch_sat_res_imgs.mix(bam_inspection_geneext_workflow.out.saturation_residual_imgs)
                ch_sat_logs      = ch_sat_logs.mix(bam_inspection_geneext_workflow.out.saturation_logs)
                ch_featurecounts = ch_featurecounts.mix(bam_inspection_geneext_workflow.out.featurecount_txt)
                ch_antisense     = ch_antisense.mix(bam_inspection_geneext_workflow.out.antisense_txt)
                ch_barcode_reads = ch_barcode_reads.mix(bam_inspection_geneext_workflow.out.barcode_reads)
                ch_pavian_sankey = ch_pavian_sankey.mix(bam_inspection_geneext_workflow.out.pavian_sankey)
                ch_kraken_report = ch_kraken_report.mix(bam_inspection_geneext_workflow.out.kraken_report)
                ch_versions      = ch_versions.mix(bam_inspection_geneext_workflow.out.versions)
            }
        }

        // The knee plot's curve: derived from a multi-gene matrix, STAR's own otherwise; per
        // sample, as the analysed matrix follows the sample's protocol (lib/StarsoloMatrix.groovy)
        def ch_star_umipercell = cellcalling_starsolo_workflow.out.umi_per_cell
            .filter { meta, _curve -> StarsoloMatrix.curveFromMatrix(params, meta.protocol) }
            .mix(restage_mapping_workflow.out.star_umipercell.filter { meta, _curve -> !StarsoloMatrix.curveFromMatrix(params, meta.protocol) })

    emit:
        fastqc_results               = channel.empty()
        barcode_check                = channel.empty()   // checked before mapping, which is not repeated
        mapped_samplesheet           = restage_mapping_workflow.out.mapped_metas
        ref_gtf                      = ref_gtf_ch
        starsolo_bam                 = restage_mapping_workflow.out.starsolo_bam
        star_solodir                 = restage_mapping_workflow.out.star_solodir
        starsolo_genefull50_raw      = restage_mapping_workflow.out.starsolo_genefull50_raw
        starsolo_genefull50_filtered = cellcalling_starsolo_workflow.out.filtered_matrix
        starsolo_velocyto_raw        = restage_mapping_workflow.out.starsolo_velocyto_raw
        starsolo_velocyto_filtered   = cellcalling_starsolo_workflow.out.velocyto_filtered
        secondderiv_knee             = ch_secondderiv_knee
        secondderiv_stats            = ch_secondderiv_stats
        secondderiv_cutoff           = ch_secondderiv_cutoff
        matrix_stats                 = cellcalling_starsolo_workflow.out.matrix_stats
        saturation_imgs              = ch_sat_imgs
        saturation_residual_imgs     = ch_sat_res_imgs
        saturation_logs              = ch_sat_logs
        star_umipercell              = ch_star_umipercell
        star_log                     = restage_mapping_workflow.out.star_log
        star_final_log               = restage_mapping_workflow.out.star_final_log
        star_summaries               = restage_mapping_workflow.out.star_summaries
        star_cellreads               = restage_mapping_workflow.out.star_cellreads
        af_meta_info                 = restage_mapping_workflow.out.af_meta_info
        af_quant_json                = restage_mapping_workflow.out.af_quant_json
        af_cell_meta                 = restage_mapping_workflow.out.af_cell_meta
        af_mtx                       = restage_mapping_workflow.out.af_mtx
        af_filtered_mtx              = cellcalling_alevin_workflow.out.filtered_matrix
        af_umipercell                = cellcalling_alevin_workflow.out.umi_per_cell
        featurecount_txt             = ch_featurecounts
        antisense_txt                = ch_antisense
        barcode_reads                = ch_barcode_reads
        pavian_sankey                = ch_pavian_sankey
        kraken_report                = ch_kraken_report
        geneext_report               = ch_geneext_report
        geneext_log                  = ch_geneext_log
        versions                     = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
