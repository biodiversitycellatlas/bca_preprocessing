//
// Subworkflow with functionality specific to the workflow 'preprocessing_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MARSSEQ_BUILD_READS } from '../../../modules/local/custom/demultiplex/marsseq_demultiplex/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN PRE-PROCESSING FOR MARS-SEQ DATA (v1 & v2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow marsseq_workflow {
    take:
        ch_samplesheet

    main:
        // Define channels
        out_samplesheet = channel.empty()
        ch_barcodes = channel.empty()
        ch_versions = channel.empty()

        if (params.perform_demultiplexing) {
            log.info "MARS-seq: rebuilding reads, the batch barcode moves in front of the cell barcode and UMI."
            MARSSEQ_BUILD_READS(ch_samplesheet)
            // Show the rebuild's warnings (designs that drop many pairs, barcodes that look random) in the run log
            MARSSEQ_BUILD_READS.out.stats.subscribe { meta, stats ->
                stats.readLines().findAll { line -> line.startsWith('WARNING\t') }.each { line ->
                    log.warn("MARSSEQ_BUILD_READS ${meta.id}: ${line.substring(8)}")
                }
            }
            out_samplesheet = MARSSEQ_BUILD_READS.out.reformatted_files
            ch_barcodes = MARSSEQ_BUILD_READS.out.barcodes
            ch_versions = ch_versions.mix(MARSSEQ_BUILD_READS.out.versions)
        } else {
            log.info "Skipping demultiplexing as perform_demultiplexing is set to false"
            out_samplesheet = ch_samplesheet
        }

    emit:
        data_output = out_samplesheet
        barcodes    = ch_barcodes   // [meta, every barcode the rebuild saw]; empty without the rebuild
        versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
