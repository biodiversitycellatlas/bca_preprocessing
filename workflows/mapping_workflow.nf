//
// Workflow with functionality specific to 'main.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { mapping_starsolo_workflow                                         } from '../subworkflows/local/mapping/mapping_starsolo'
include { mapping_starsolo_workflow as mapping_starsolo_geneext_workflow    } from '../subworkflows/local/mapping/mapping_starsolo'
include { mapping_starsolo_workflow as mapping_starsolo_geneext_input_workflow } from '../subworkflows/local/mapping/mapping_starsolo'
include { mapping_alevin_workflow                                           } from '../subworkflows/local/mapping/mapping_alevin'
include { mapping_alevin_workflow as mapping_alevin_geneext_workflow        } from '../subworkflows/local/mapping/mapping_alevin'
include { bam_inspection_workflow                                           } from '../subworkflows/local/post-processing/bam_inspection'
include { bam_inspection_workflow as bam_inspection_geneext_workflow        } from '../subworkflows/local/post-processing/bam_inspection'
include { bam_inspection_workflow as bam_inspection_geneext_input_workflow  } from '../subworkflows/local/post-processing/bam_inspection'
include { geneext_workflow                                                  } from '../subworkflows/local/mapping/geneext'

include { PREPARE_ADDFEATURE                                                } from '../modules/local/custom/manipulate/prepare_addfeature/main'
include { MERGE_REF_FASTA                                                   } from '../modules/local/custom/manipulate/merge_ref_fasta/main'
include { MERGE_REF_GTF as MERGE_REF_GTF_GENEEXT                            } from '../modules/local/custom/manipulate/merge_ref_gtf/main'
include { BARCODE_CHECK                                                     } from '../modules/local/custom/qc/barcode_check/main'
include { FASTQC                                                            } from '../modules/local/tools/fastqc/main'
include { SUBSAMPLE_FASTQS                                                  } from '../modules/local/tools/seqtk/main'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW TO RUN MAPPING
        Maps every analytical run lib/AnalyticalRuns.groovy plans for this combination of
        mapping_software, perform_geneext, geneext_downstream and run_method:

        - the standard runs, against the reference annotation;
        - the full-data STARsolo pass GeneExt reads, which is either the standard
          '_starsolo' run or, where that is not mapped, a pass of its own that only
          produces the BAM and is neither reported nor carried downstream;
        - the re-mappings against the GeneExt-extended annotation.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Name every row for the analytical run it belongs to, keeping the sample's own id in
// 'base_id'. Uses index access to avoid fixed-arity destructuring, since the rows carry
// different numbers of file elements.
def apply_suffix(ch, String suffix) {
    return ch.map { row ->
        def new_meta = row[0].clone()
        new_meta.base_id = row[0].id
        new_meta.id = row[0].id + suffix
        [new_meta] + row.drop(1)
    }
}

// The rows of 'ch' and the whitelist each is mapped against, as two channels in step.
// Every sample has its own entry in whitelist_by_sample: its protocol's whitelist, or
// (sciRNAseq3, where sci-rocket writes each sample's barcodes) its own. A row takes its
// sample's, found on the sample's id: 'base_id' once apply_suffix has renamed the row.
def pair_whitelist(ch, whitelist_by_sample) {
    return ch
        .map { row -> [row[0].base_id ?: row[0].id, row] }
        .combine(whitelist_by_sample, by: 0)
        .multiMap { _id, row, wl ->
            data: row
            wl:   wl
        }
}

workflow QC_mapping_workflow {
    take:
        data_output
        bc_whitelist_by_sample  // [sample id, [whitelist files in segment order]] for every sample
        seqspec_layout
        protocols               // the run's protocols, sorted (lib/Protocols.groovy)

    main:
        // Initialize channels
        def ch_samples = data_output
        def ch_barcode_check                = channel.empty()
        def ch_mapped_ss                    = channel.empty()
        def ch_starsolo_bam                 = channel.empty()
        def ch_star_solodir                 = channel.empty()
        def ch_starsolo_genefull50_raw      = channel.empty()
        def ch_starsolo_genefull50_filtered = channel.empty()
        def ch_starsolo_velocyto_raw        = channel.empty()
        def ch_starsolo_velocyto_filtered   = channel.empty()
        def ch_secondderiv_knee             = channel.empty()
        def ch_secondderiv_stats            = channel.empty()
        def ch_secondderiv_cutoff           = channel.empty()
        def ch_matrix_stats                 = channel.empty()
        def ch_sat_imgs                    = channel.empty()
        def ch_sat_res_imgs                 = channel.empty()
        def ch_sat_logs                     = channel.empty()
        def ch_star_umi                     = channel.empty()
        def ch_star_log                     = channel.empty()
        def ch_star_final_log               = channel.empty()
        def ch_star_summaries               = channel.empty()
        def ch_star_cellreads               = channel.empty()
        def ch_alevin_meta_info             = channel.empty()
        def ch_alevin_quant_json            = channel.empty()
        def ch_alevin_cell_meta             = channel.empty()
        def ch_alevin_mtx                   = channel.empty()
        def ch_alevin_filtered_mtx          = channel.empty()
        def ch_alevin_umipercell            = channel.empty()
        def ch_featurecounts                = channel.empty()
        def ch_antisense                    = channel.empty()
        def ch_barcode_reads                = channel.empty()
        def ch_pavian_sankey                = channel.empty()
        def ch_kraken_report                = channel.empty()
        def ch_geneext_report               = channel.empty()
        def ch_geneext_log                  = channel.empty()
        def ch_versions                     = channel.empty()

        // The analytical runs to map, see lib/AnalyticalRuns.groovy
        def runs = AnalyticalRuns.plan(params)

        // One STAR index serves every sample: its settings are those of the run's protocols,
        // which must agree unless star_genomeSAindexNbases / star_genomeSAsparseD are set
        def star_index_settings = Protocols.starIndexSettings(params, protocols)
        def maps_starsolo = runs.star_standard || runs.star_geneext || runs.geneext_input
        // A given star_index is used as it is, but the GeneExt re-mapping always builds one
        if (star_index_settings.error && maps_starsolo && (!params.star_index || runs.star_geneext)) {
            error(star_index_settings.error)
        }

        // GeneExt needs transcripts, built from the transcript_id of a GTF without them: one
        // without any transcript_id is refused now, rather than after the mapping
        if (runs.geneext_input) {
            def gtf_problem = GtfCheck.geneextProblem(file(params.ref_gtf, checkIfExists: true))
            if (gtf_problem) {
                error(gtf_problem)
            }
        }

        // ref_gtf_addfeature only feeds the read-level rRNA metrics, so both mappers count
        // genes of the base annotation. ref_fasta_addfeature is appended to the genome once
        // its copies of reference sequence are dropped: they would turn every read there
        // into a multimapper.
        def ref_gtf_ch      = channel.value(file(params.ref_gtf, checkIfExists: true))
        def ref_fasta_ch    = channel.value(file(params.ref_fasta, checkIfExists: true))
        def ch_rrna_regions = channel.value([])
        if (params.ref_fasta_addfeature || params.ref_gtf_addfeature) {
            PREPARE_ADDFEATURE(
                file(params.ref_fasta, checkIfExists: true),
                params.ref_fasta_addfeature ? file(params.ref_fasta_addfeature, checkIfExists: true) : [],
                params.ref_gtf_addfeature ? file(params.ref_gtf_addfeature, checkIfExists: true) : []
            )
            ch_rrna_regions = PREPARE_ADDFEATURE.out.rrna_regions
            ch_versions = ch_versions.mix(PREPARE_ADDFEATURE.out.versions)

            if (params.ref_fasta_addfeature) {
                MERGE_REF_FASTA(file(params.ref_fasta, checkIfExists: true), PREPARE_ADDFEATURE.out.fasta)
                ref_fasta_ch = MERGE_REF_FASTA.out.fasta
                ch_versions = ch_versions.mix(MERGE_REF_FASTA.out.versions)
            }
        }

        // The GeneExt reference, set once GeneExt has run, so both mappers re-map against
        // the same extended annotation
        def ref_gtf_geneext_ch   = null
        def ref_fasta_geneext_ch = null

        // Both mappers take each sample's whitelist as a list of files, one per barcode segment
        // in segment order, and stage nothing for protocols running without one.
        // bc_whitelist_by_sample holds it per sample: its protocol's, or its own (sciRNAseq3,
        // and MARS-seq, whose list of the barcodes in its reads only STARsolo takes: the
        // barcode check and alevin-fry run as without a whitelist).

        // Quality Control, also for a sample the barcode check stops: the report on its
        // barcode read helps to find out why
        FASTQC(data_output)
        ch_versions = ch_versions.mix(FASTQC.out.versions)

        // Barcode check. The mapping-rate check does not depend on the barcodes, so before
        // anything is mapped the barcodes of every sample are matched against the whitelist
        // and at the positions the mappers get. Only the samples that pass go on, as the
        // rows they came in as, so the mappers' task hashes are those of an unchecked run.
        if (BarcodeCheck.enabled(params.skip_barcode_check, params.min_barcode_match)) {
            def min_match = params.min_barcode_match

            // The --soloType options STARsolo gets for the sample's protocol
            def check_input = pair_whitelist(data_output, bc_whitelist_by_sample)
            BARCODE_CHECK(
                check_input.data.map { row -> [row[0], row[2], Protocols.setting(params, row[0].protocol, 'star_soloTypestring', '')] },
                check_input.wl.map { files -> Protocols.withoutGeneratedWhitelist(files) },
                seqspec_layout,
                min_match,
                params.barcode_check_reads
            )
            ch_barcode_check = BARCODE_CHECK.out.verdict
            ch_versions = ch_versions.mix(BARCODE_CHECK.out.versions)

            // Every sample's verdict in one table, sorted on the sample so it is the same
            // on every -resume
            def ch_verdict_table = BARCODE_CHECK.out.verdict
                .map { _meta, tsv -> tsv }
                .collectFile(
                    name: 'barcode_check.tsv',
                    storeDir: "${params.outdir}/pipeline_info",
                    keepHeader: true,
                    sort: { tsv -> tsv.name }
                )

            if (params.mapping_rate_action == 'skip_sample') {
                // Each sample goes on as soon as its own check passed
                ch_samples = data_output
                    .map { row -> [row[0].id, row] }
                    .join(BARCODE_CHECK.out.verdict.map { meta, tsv -> [meta.id, BarcodeCheck.read(tsv)] })
                    .filter { _id, _row, verdict ->
                        if (BarcodeCheck.failed(verdict)) {
                            BarcodeCheck.recordDropped(verdict)
                            log.warn(BarcodeCheck.failureMessage([verdict], min_match, false))
                            return false
                        }
                        return true
                    }
                    .map { _id, row, _verdict -> row }
            } else {
                // One failing sample stops the run, so nothing is mapped until every
                // sample is checked, and the error names all that failed
                def ch_all_passed = ch_verdict_table.map { table ->
                    def failed = BarcodeCheck.readAll(table).findAll { row -> BarcodeCheck.failed(row) }
                    if (failed) {
                        error(BarcodeCheck.failureMessage(failed, min_match, true) +
                            "\nDetails: ${params.outdir}/pipeline_info/barcode_check.tsv")
                    }
                    true
                }
                ch_samples = data_output.combine(ch_all_passed).map { row -> row[0..-2] }
            }
        }

        // 'alevin_subsampled_starsolo' maps STARsolo on a subsample. It is drawn once and shared
        // by the standard and the GeneExt subsampled runs, so both map the same reads.
        def ch_subsampled = channel.empty()
        if (runs.star_standard == '_subsampled_starsolo' || runs.star_geneext == '_geneext_subsampled_starsolo') {
            SUBSAMPLE_FASTQS(apply_suffix(ch_samples, "_subsampled_starsolo"))
            ch_subsampled = SUBSAMPLE_FASTQS.out.subsampled_files
            ch_versions = ch_versions.mix(SUBSAMPLE_FASTQS.out.versions)
        }

        // The full-data STARsolo pass GeneExt reads, where it is not the standard run itself.
        // Only its BAM is used, so geneext_bam_only strips it down to the alignment.
        def star_index_standard = null
        if (runs.geneext_input == 'own_run') {
            def geneext_input = pair_whitelist(apply_suffix(ch_samples, AnalyticalRuns.GENEEXT_INPUT_SUFFIX), bc_whitelist_by_sample)
            mapping_starsolo_geneext_input_workflow(geneext_input.data,
                                                    geneext_input.wl, seqspec_layout, ref_gtf_ch, ref_fasta_ch, 'false',
                                                    params.geneext_bam_only as boolean, null, null, star_index_settings)

            // Same reference, so a standard subsampled run does not build a second index
            star_index_standard = mapping_starsolo_geneext_input_workflow.out.star_index
            ch_versions = ch_versions.mix(mapping_starsolo_geneext_input_workflow.out.versions)

            // geneext_bam_only = false asks for this pass's own QC as well. It is published,
            // but not reported: the pass is not one of the analytical runs.
            if (!params.geneext_bam_only && params.star_generateBAM) {
                bam_inspection_geneext_input_workflow(mapping_starsolo_geneext_input_workflow.out.starsolo_bam, ref_gtf_ch,
                                                        ch_rrna_regions,
                                                        mapping_starsolo_geneext_input_workflow.out.star_summaries,
                                                        mapping_starsolo_geneext_input_workflow.out.star_final_log,
                                                        mapping_starsolo_geneext_input_workflow.out.secondderiv_stats,
                                                        mapping_starsolo_geneext_input_workflow.out.starsolo_genefull50_filtered,
                                                        mapping_starsolo_geneext_input_workflow.out.star_cellreads)
                ch_versions = ch_versions.mix(bam_inspection_geneext_input_workflow.out.versions)
            }
        }

        // Standard STARsolo run, on the full data or on the subsample
        if (runs.star_standard) {
            def ch_star_input = runs.star_standard == '_subsampled_starsolo'
                ? ch_subsampled
                : apply_suffix(ch_samples, runs.star_standard)
            ch_mapped_ss = ch_mapped_ss.mix(apply_suffix(ch_samples, runs.star_standard))

            def star_input = pair_whitelist(ch_star_input, bc_whitelist_by_sample)
            mapping_starsolo_workflow(star_input.data, star_input.wl, seqspec_layout, ref_gtf_ch, ref_fasta_ch, 'false', false, star_index_standard, null, star_index_settings)

            // Assign starsolo standard mapping outputs
            ch_starsolo_bam                 = ch_starsolo_bam.mix(mapping_starsolo_workflow.out.starsolo_bam)
            ch_star_solodir                 = ch_star_solodir.mix(mapping_starsolo_workflow.out.star_solodir)
            ch_starsolo_genefull50_raw      = ch_starsolo_genefull50_raw.mix(mapping_starsolo_workflow.out.starsolo_genefull50_raw)
            ch_starsolo_genefull50_filtered = ch_starsolo_genefull50_filtered.mix(mapping_starsolo_workflow.out.starsolo_genefull50_filtered)
            ch_starsolo_velocyto_raw        = ch_starsolo_velocyto_raw.mix(mapping_starsolo_workflow.out.starsolo_velocyto_raw)
            ch_starsolo_velocyto_filtered   = ch_starsolo_velocyto_filtered.mix(mapping_starsolo_workflow.out.starsolo_velocyto_filtered)
            ch_secondderiv_knee             = ch_secondderiv_knee.mix(mapping_starsolo_workflow.out.secondderiv_knee)
            ch_secondderiv_stats            = ch_secondderiv_stats.mix(mapping_starsolo_workflow.out.secondderiv_stats)
            ch_secondderiv_cutoff           = ch_secondderiv_cutoff.mix(mapping_starsolo_workflow.out.secondderiv_cutoff)
            ch_matrix_stats                 = ch_matrix_stats.mix(mapping_starsolo_workflow.out.matrix_stats)
            ch_star_umi                     = ch_star_umi.mix(mapping_starsolo_workflow.out.star_umipercell)
            ch_star_log                     = ch_star_log.mix(mapping_starsolo_workflow.out.star_log)
            ch_star_final_log               = ch_star_final_log.mix(mapping_starsolo_workflow.out.star_final_log)
            ch_star_summaries               = ch_star_summaries.mix(mapping_starsolo_workflow.out.star_summaries)
            ch_star_cellreads               = ch_star_cellreads.mix(mapping_starsolo_workflow.out.star_cellreads)
            ch_versions                     = ch_versions.mix(mapping_starsolo_workflow.out.versions)

            // Run BAM inspection workflow on STARsolo output
            if (params.star_generateBAM) {
                bam_inspection_workflow(mapping_starsolo_workflow.out.starsolo_bam, ref_gtf_ch,
                                            ch_rrna_regions,
                                            mapping_starsolo_workflow.out.star_summaries,
                                            mapping_starsolo_workflow.out.star_final_log,
                                            mapping_starsolo_workflow.out.secondderiv_stats,
                                            mapping_starsolo_workflow.out.starsolo_genefull50_filtered,
                                            mapping_starsolo_workflow.out.star_cellreads)

                ch_sat_imgs              =  bam_inspection_workflow.out.saturation_imgs
                ch_sat_res_imgs          =  bam_inspection_workflow.out.saturation_residual_imgs
                ch_sat_logs              =  bam_inspection_workflow.out.saturation_logs
                ch_featurecounts         =  bam_inspection_workflow.out.featurecount_txt
                ch_antisense             =  bam_inspection_workflow.out.antisense_txt
                ch_barcode_reads         =  bam_inspection_workflow.out.barcode_reads
                ch_pavian_sankey         =  bam_inspection_workflow.out.pavian_sankey
                ch_kraken_report         =  bam_inspection_workflow.out.kraken_report
                ch_versions              =  ch_versions.mix(bam_inspection_workflow.out.versions)
            }
        }

        // Extend the annotation with GeneExt, from the full-data STARsolo alignments
        if (runs.geneext_input) {

            def ch_geneext_input_bam = runs.geneext_input == 'reuse_standard'
                ? mapping_starsolo_workflow.out.starsolo_bam
                : mapping_starsolo_geneext_input_workflow.out.starsolo_bam

            // Collect ALL BAMs from all samples before running geneext
            geneext_workflow(ch_geneext_input_bam, file(params.ref_gtf, checkIfExists: true))

            // GeneExt's own run statistics, summarised in the dashboard
            ch_geneext_report = geneext_workflow.out.report
            ch_geneext_log    = geneext_workflow.out.geneext_log
            ch_versions       = ch_versions.mix(geneext_workflow.out.versions)

            if (runs.star_geneext || runs.alevin_geneext) {

                // Nothing is merged: this publishes the GeneExt annotation as ref_geneext.gtf
                MERGE_REF_GTF_GENEEXT(geneext_workflow.out.ref_gtf, channel.value([]), '_geneext')
                ref_gtf_geneext_ch = MERGE_REF_GTF_GENEEXT.out.gtf
                ch_versions = ch_versions.mix(MERGE_REF_GTF_GENEEXT.out.versions)

                // GeneExt only extends the annotation, so the genome is the standard one
                ref_fasta_geneext_ch = ref_fasta_ch
            }
        }

        // STARsolo re-mapped against the GeneExt annotation, on the same reads as the standard
        // STARsolo run of this mapping_software would use
        if (runs.star_geneext) {
            def ch_geneext = runs.star_geneext == '_geneext_subsampled_starsolo'
                ? ch_subsampled.map { row ->
                    def new_meta = row[0].clone()
                    new_meta.id = row[0].base_id + runs.star_geneext
                    [new_meta] + row.drop(1)
                }
                : apply_suffix(ch_samples, runs.star_geneext)
            ch_mapped_ss = ch_mapped_ss.mix(apply_suffix(ch_samples, runs.star_geneext))

            // The run time of the STARsolo pass GeneExt read, per sample: the same reads on the
            // same genome, so the re-mapping's time limit follows it. Sorted, so the value (an
            // input of STARSOLO_ALIGN) hashes the same whatever order the logs arrived in.
            // A subsampled re-mapping maps fewer reads than that pass did, so it keeps the
            // FASTQ size estimate (null).
            def ch_prior_minutes = null
            if (runs.star_geneext != '_geneext_subsampled_starsolo') {
                def ch_prior_log = runs.geneext_input == 'reuse_standard'
                    ? mapping_starsolo_workflow.out.star_final_log
                    : mapping_starsolo_geneext_input_workflow.out.star_final_log
                ch_prior_minutes = ch_prior_log
                    .map { meta, log_final -> [meta.base_id ?: meta.id, BcaResources.starElapsedMinutes(log_final)] }
                    .filter { row -> row[1] != null }
                    .toList()
                    .map { rows -> rows.sort { row -> row[0] }.collectEntries { row -> [(row[0]): row[1]] } }
            }

            def star_geneext_input = pair_whitelist(ch_geneext, bc_whitelist_by_sample)
            mapping_starsolo_geneext_workflow(star_geneext_input.data, star_geneext_input.wl, seqspec_layout, ref_gtf_geneext_ch, ref_fasta_geneext_ch, 'true', false, null, ch_prior_minutes, star_index_settings)

            // Mix the geneext starsolo outputs with standard run
            ch_starsolo_bam                 = ch_starsolo_bam.mix(mapping_starsolo_geneext_workflow.out.starsolo_bam)
            ch_star_solodir                 = ch_star_solodir.mix(mapping_starsolo_geneext_workflow.out.star_solodir)
            ch_starsolo_genefull50_raw      = ch_starsolo_genefull50_raw.mix(mapping_starsolo_geneext_workflow.out.starsolo_genefull50_raw)
            ch_starsolo_genefull50_filtered = ch_starsolo_genefull50_filtered.mix(mapping_starsolo_geneext_workflow.out.starsolo_genefull50_filtered)
            ch_starsolo_velocyto_raw        = ch_starsolo_velocyto_raw.mix(mapping_starsolo_geneext_workflow.out.starsolo_velocyto_raw)
            ch_starsolo_velocyto_filtered   = ch_starsolo_velocyto_filtered.mix(mapping_starsolo_geneext_workflow.out.starsolo_velocyto_filtered)
            ch_secondderiv_knee             = ch_secondderiv_knee.mix(mapping_starsolo_geneext_workflow.out.secondderiv_knee)
            ch_secondderiv_stats            = ch_secondderiv_stats.mix(mapping_starsolo_geneext_workflow.out.secondderiv_stats)
            ch_secondderiv_cutoff           = ch_secondderiv_cutoff.mix(mapping_starsolo_geneext_workflow.out.secondderiv_cutoff)
            ch_matrix_stats                 = ch_matrix_stats.mix(mapping_starsolo_geneext_workflow.out.matrix_stats)
            ch_star_umi                     = ch_star_umi.mix(mapping_starsolo_geneext_workflow.out.star_umipercell)
            ch_star_log                     = ch_star_log.mix(mapping_starsolo_geneext_workflow.out.star_log)
            ch_star_final_log               = ch_star_final_log.mix(mapping_starsolo_geneext_workflow.out.star_final_log)
            ch_star_summaries               = ch_star_summaries.mix(mapping_starsolo_geneext_workflow.out.star_summaries)
            ch_star_cellreads               = ch_star_cellreads.mix(mapping_starsolo_geneext_workflow.out.star_cellreads)
            ch_versions                     = ch_versions.mix(mapping_starsolo_geneext_workflow.out.versions)

            // Run BAM inspection workflow on geneext STARsolo output
            if (params.star_generateBAM) {
                bam_inspection_geneext_workflow(mapping_starsolo_geneext_workflow.out.starsolo_bam,
                                            ref_gtf_geneext_ch,
                                            ch_rrna_regions,
                                            mapping_starsolo_geneext_workflow.out.star_summaries,
                                            mapping_starsolo_geneext_workflow.out.star_final_log,
                                            mapping_starsolo_geneext_workflow.out.secondderiv_stats,
                                            mapping_starsolo_geneext_workflow.out.starsolo_genefull50_filtered,
                                            mapping_starsolo_geneext_workflow.out.star_cellreads)

                ch_sat_imgs                     = ch_sat_imgs.mix(bam_inspection_geneext_workflow.out.saturation_imgs)
                ch_sat_res_imgs                 = ch_sat_res_imgs.mix(bam_inspection_geneext_workflow.out.saturation_residual_imgs)
                ch_sat_logs                     = ch_sat_logs.mix(bam_inspection_geneext_workflow.out.saturation_logs)
                ch_featurecounts                = ch_featurecounts.mix(bam_inspection_geneext_workflow.out.featurecount_txt)
                ch_antisense                    = ch_antisense.mix(bam_inspection_geneext_workflow.out.antisense_txt)
                ch_barcode_reads                = ch_barcode_reads.mix(bam_inspection_geneext_workflow.out.barcode_reads)
                ch_pavian_sankey                = ch_pavian_sankey.mix(bam_inspection_geneext_workflow.out.pavian_sankey)
                ch_kraken_report                = ch_kraken_report.mix(bam_inspection_geneext_workflow.out.kraken_report)
                ch_versions                     = ch_versions.mix(bam_inspection_geneext_workflow.out.versions)
            }
        }

        // Standard alevin-fry run
        if (runs.alevin_standard) {
            def ch_alevin = apply_suffix(ch_samples, "_alevinfry")
            ch_mapped_ss = ch_mapped_ss.mix(ch_alevin)
            // Same reference as the standard STARsolo run, so the two mappers are compared like for like
            def alevin_input = pair_whitelist(ch_alevin, bc_whitelist_by_sample)
            mapping_alevin_workflow(alevin_input.data, alevin_input.wl.map { files -> Protocols.withoutGeneratedWhitelist(files) }, seqspec_layout, ref_gtf_ch, ref_fasta_ch, 'false', protocols)

            ch_alevin_meta_info    = ch_alevin_meta_info.mix(mapping_alevin_workflow.out.af_meta_info)
            ch_alevin_quant_json   = ch_alevin_quant_json.mix(mapping_alevin_workflow.out.af_quant_json)
            ch_alevin_cell_meta    = ch_alevin_cell_meta.mix(mapping_alevin_workflow.out.af_cell_meta)
            ch_alevin_mtx          = ch_alevin_mtx.mix(mapping_alevin_workflow.out.af_mtx)
            ch_alevin_filtered_mtx = ch_alevin_filtered_mtx.mix(mapping_alevin_workflow.out.af_filtered_mtx)
            ch_alevin_umipercell   = ch_alevin_umipercell.mix(mapping_alevin_workflow.out.af_umipercell)

            // Both mappers emit the same second-derivative artefacts, so the reporting channels carry them together
            ch_secondderiv_knee   = ch_secondderiv_knee.mix(mapping_alevin_workflow.out.secondderiv_knee)
            ch_secondderiv_stats  = ch_secondderiv_stats.mix(mapping_alevin_workflow.out.secondderiv_stats)
            ch_secondderiv_cutoff = ch_secondderiv_cutoff.mix(mapping_alevin_workflow.out.secondderiv_cutoff)

            ch_versions = ch_versions.mix(mapping_alevin_workflow.out.versions)
        }

        // alevin-fry re-mapped against the GeneExt annotation, the counterpart of the GeneExt STARsolo run
        if (runs.alevin_geneext) {
            def ch_alevin_geneext = apply_suffix(ch_samples, "_geneext_alevinfry")
            ch_mapped_ss = ch_mapped_ss.mix(ch_alevin_geneext)
            def alevin_geneext_input = pair_whitelist(ch_alevin_geneext, bc_whitelist_by_sample)
            mapping_alevin_geneext_workflow(alevin_geneext_input.data, alevin_geneext_input.wl.map { files -> Protocols.withoutGeneratedWhitelist(files) }, seqspec_layout, ref_gtf_geneext_ch, ref_fasta_geneext_ch, 'true', protocols)

            ch_alevin_meta_info    = ch_alevin_meta_info.mix(mapping_alevin_geneext_workflow.out.af_meta_info)
            ch_alevin_quant_json   = ch_alevin_quant_json.mix(mapping_alevin_geneext_workflow.out.af_quant_json)
            ch_alevin_cell_meta    = ch_alevin_cell_meta.mix(mapping_alevin_geneext_workflow.out.af_cell_meta)
            ch_alevin_mtx          = ch_alevin_mtx.mix(mapping_alevin_geneext_workflow.out.af_mtx)
            ch_alevin_filtered_mtx = ch_alevin_filtered_mtx.mix(mapping_alevin_geneext_workflow.out.af_filtered_mtx)
            ch_alevin_umipercell   = ch_alevin_umipercell.mix(mapping_alevin_geneext_workflow.out.af_umipercell)
            ch_secondderiv_knee    = ch_secondderiv_knee.mix(mapping_alevin_geneext_workflow.out.secondderiv_knee)
            ch_secondderiv_stats   = ch_secondderiv_stats.mix(mapping_alevin_geneext_workflow.out.secondderiv_stats)
            ch_secondderiv_cutoff  = ch_secondderiv_cutoff.mix(mapping_alevin_geneext_workflow.out.secondderiv_cutoff)
            ch_versions            = ch_versions.mix(mapping_alevin_geneext_workflow.out.versions)
        }

    emit:
        fastqc_results               = FASTQC.out.fastqc_results
        barcode_check                = ch_barcode_check
        mapped_samplesheet           = ch_mapped_ss
        ref_gtf                      = ref_gtf_ch
        starsolo_bam                 = ch_starsolo_bam
        star_solodir                 = ch_star_solodir
        starsolo_genefull50_raw      = ch_starsolo_genefull50_raw
        starsolo_genefull50_filtered = ch_starsolo_genefull50_filtered
        starsolo_velocyto_raw        = ch_starsolo_velocyto_raw
        starsolo_velocyto_filtered   = ch_starsolo_velocyto_filtered
        secondderiv_knee             = ch_secondderiv_knee
        secondderiv_stats            = ch_secondderiv_stats
        secondderiv_cutoff           = ch_secondderiv_cutoff
        matrix_stats                 = ch_matrix_stats
        saturation_imgs              = ch_sat_imgs
        saturation_residual_imgs     = ch_sat_res_imgs
        saturation_logs              = ch_sat_logs
        star_umipercell              = ch_star_umi
        star_log                     = ch_star_log
        star_final_log               = ch_star_final_log
        star_summaries               = ch_star_summaries
        star_cellreads               = ch_star_cellreads
        af_meta_info                 = ch_alevin_meta_info
        af_quant_json                = ch_alevin_quant_json
        af_cell_meta                 = ch_alevin_cell_meta
        af_mtx                       = ch_alevin_mtx
        af_filtered_mtx              = ch_alevin_filtered_mtx
        af_umipercell                = ch_alevin_umipercell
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
