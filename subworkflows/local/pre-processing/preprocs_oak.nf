//
// Subworkflow with functionality specific to the workflow 'preprocessing_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { OAK_DEMUX         } from '../../../modules/local/custom/demultiplex/oak_demultiplex/main'
include { CR_PIPELINE_MKREF } from '../../../modules/local/pipelines/cellranger/cellranger_mkref/main'
include { CR_PIPELINE       } from '../../../modules/local/pipelines/cellranger/cellranger_count/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN PRE-PROCESSING FOR OAK (v1) DATA
        Every samplesheet row is one OAK aliquot, demultiplexed from the shared
        Undetermined FASTQs on its i7 (optional) and i5 index. Each aliquot is then
        processed as a 10x 3' v3.1 sample.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow oak_workflow {
    take:
        ch_samplesheet

    main:
        // Define channels
        out_samplesheet = channel.empty()
        ch_versions = channel.empty()
        ch_vendor_stats = channel.empty()
        ch_vendor_matrix = channel.empty()

        if (params.perform_demultiplexing) {
            log.info "OAK: demultiplexing aliquots on their i7 (optional) and i5 index."
            OAK_DEMUX(ch_samplesheet)
            out_samplesheet = OAK_DEMUX.out.demux_files
            ch_versions = ch_versions.mix(OAK_DEMUX.out.versions)
        } else {
            log.info "Skipping demultiplexing as perform_demultiplexing is set to false"
            out_samplesheet = ch_samplesheet
        }

        // Only run Cell Ranger pipeline if perform_cellranger is set to true
        if (params.perform_cellranger) {
            CR_PIPELINE_MKREF(file(params.ref_fasta, checkIfExists: true), file(params.ref_gtf, checkIfExists: true))

            // The reference process has single-value inputs only, so it runs once and its output is reused by every sample
            CR_PIPELINE(out_samplesheet, CR_PIPELINE_MKREF.out.reference)
            ch_vendor_stats  = CR_PIPELINE.out.outs.map { meta, outs -> [meta, outs.resolve('metrics_summary.csv')] }
            ch_vendor_matrix = CR_PIPELINE.out.outs.map { meta, outs -> [meta, outs.resolve('filtered_feature_bc_matrix')] }
            ch_versions = ch_versions.mix(CR_PIPELINE_MKREF.out.versions, CR_PIPELINE.out.versions)
        }

    emit:
        data_output     = out_samplesheet
        vendor_stats    = ch_vendor_stats    // [meta, file] the mapping statistics read
        vendor_matrix   = ch_vendor_matrix   // [meta, matrix] the cells Cell Ranger called
        versions        = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
