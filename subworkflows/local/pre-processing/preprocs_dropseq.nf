//
// Subworkflow with functionality specific to the workflow 'preprocessing_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { DROPSEQ_BARCODES } from '../../../modules/local/custom/demultiplex/dropseq_barcodes/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN PRE-PROCESSING FOR DROP-SEQ DATA
        Read 1 (12 nt cell barcode + 8 nt UMI) is rewritten: trimmed to 20 nt, beads that
        missed a barcode synthesis cycle repaired, unusable barcodes masked. Read 2 (cDNA)
        is not changed, so it goes on as it came, record for record with the new read 1.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow dropseq_workflow {
    take:
        ch_samplesheet

    main:
        def out_samplesheet = channel.empty()
        def ch_barcodes     = channel.empty()
        def ch_versions     = channel.empty()

        if (params.perform_demultiplexing) {
            
            log.info "Drop-seq: preparing read 1 (barcode + UMI): trimming, synthesis error repair, quality masking."
            DROPSEQ_BARCODES(ch_samplesheet.map { meta, _cdna, bc_umi, _indices, _input_file -> [meta, bc_umi] })
            
            // Show the step's warnings (a read 1 that looks like cDNA, random barcodes, ...) in the run log
            DROPSEQ_BARCODES.out.stats.subscribe { meta, stats ->
                stats.readLines().findAll { line -> line.startsWith('WARNING\t') }.each { line ->
                    log.warn("DROPSEQ_BARCODES ${meta.id}: ${line.substring(8)}")
                }
            }
            
            // The new read 1 takes the place of the old one, next to the sample's own read 2
            out_samplesheet = ch_samplesheet
                .map { row -> [row[0].id, row] }
                .join(DROPSEQ_BARCODES.out.bc_umi.map { meta, bc_umi -> [meta.id, bc_umi] })
                .map { _id, row, bc_umi -> [row[0], row[1], bc_umi, row[3], row[4]] }
            ch_barcodes = DROPSEQ_BARCODES.out.barcodes
            ch_versions = ch_versions.mix(DROPSEQ_BARCODES.out.versions)
        
        } else {
            log.info "Drop-seq: skipping the barcode read preparation as perform_demultiplexing is set to false"
            out_samplesheet = ch_samplesheet
        }

    emit:
        data_output = out_samplesheet
        barcodes    = ch_barcodes   // [meta, every barcode written]; empty without the step
        versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
