//
// Subworkflow with functionality specific to the workflow 'preprocessing_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { DROPSEQ_BARCODES } from '../../../modules/local/custom/demultiplex/dropseq_barcodes/main'
include { STARSOLO_INDEX as DROPSEQ_TOOLS_STAR_INDEX } from '../../../modules/local/tools/star/starsolo_genome_generate/main'
include { DROPSEQ_TOOLS_MKREF } from '../../../modules/local/pipelines/dropseq_tools/dropseq_tools_mkref/main'
include { DROPSEQ_TOOLS_ALIGN } from '../../../modules/local/pipelines/dropseq_tools/dropseq_tools_align/main'
include { DROPSEQ_TOOLS_DGE   } from '../../../modules/local/pipelines/dropseq_tools/dropseq_tools_dge/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN PRE-PROCESSING FOR DROP-SEQ DATA
        Read 1 (12 nt cell barcode + 8 nt UMI) is rewritten: trimmed to 20 nt, beads that
        missed a barcode synthesis cycle repaired, unusable barcodes masked. Read 2 (cDNA)
        is not changed, so it goes on as it came, record for record with the new read 1.
        With 'perform_dropseq_tools', the vendor pipeline (Drop-seq tools) also runs on the
        sample's reads as they came.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow dropseq_workflow {
    take:
        ch_samplesheet

    main:
        def out_samplesheet = channel.empty()
        def ch_barcodes     = channel.empty()
        def ch_versions     = channel.empty()
        def ch_vendor_stats  = channel.empty()
        def ch_vendor_matrix = channel.empty()

        // Drop-seq tools on the reads as they came (it tags,
        // filters and repairs the barcodes itself). One reference and STAR index for all samples.
        if (params.perform_dropseq_tools) {
            log.info "Drop-seq tools: aligning and counting every Drop-seq sample with the official pipeline."
            def all_cdna_ch = ch_samplesheet
                .map { _meta, fastq_cDNA, _bc_umi, _indices, _input_file -> fastq_cDNA }
                .collect()
            DROPSEQ_TOOLS_STAR_INDEX(all_cdna_ch, file(params.ref_gtf), file(params.ref_fasta), '_dropseqtools',
                Protocols.starIndexSettings(params, Protocols.FAMILIES.dropseq).with { s -> [s.genomeSAindexNbases, s.genomeSAsparseD] })
            DROPSEQ_TOOLS_MKREF(file(params.ref_fasta), file(params.ref_gtf))
            DROPSEQ_TOOLS_ALIGN(ch_samplesheet, DROPSEQ_TOOLS_MKREF.out.reference, DROPSEQ_TOOLS_STAR_INDEX.out.index)
            DROPSEQ_TOOLS_DGE(DROPSEQ_TOOLS_ALIGN.out.bam)

            // The GTF preparation's warnings (genes Drop-seq tools will skip) in the run log
            DROPSEQ_TOOLS_MKREF.out.reference.subscribe { ref_dir ->
                ref_dir.resolve('ref.gtf_preparation.log').readLines().findAll { line -> line.startsWith('WARNING\t') }.each { line ->
                    log.warn("DROPSEQ_TOOLS_MKREF: ${line.substring(8)}")
                }
            }

            // The knee script's warning (a cell number far from expected_cells) in the run log
            DROPSEQ_TOOLS_DGE.out.knee_log.subscribe { meta, knee_log ->
                knee_log.readLines().findAll { line -> line.startsWith('WARNING\t') }.each { line ->
                    log.warn("DROPSEQ_TOOLS_DGE ${meta.id}: ${line.substring(8)}")
                }
            }

            // What the mapping statistics read, and the cells Drop-seq tools called
            ch_vendor_stats  = DROPSEQ_TOOLS_ALIGN.out.star_log.mix(DROPSEQ_TOOLS_DGE.out.summary)
            ch_vendor_matrix = DROPSEQ_TOOLS_DGE.out.dge
            ch_versions = ch_versions.mix(
                DROPSEQ_TOOLS_STAR_INDEX.out.versions,
                DROPSEQ_TOOLS_MKREF.out.versions,
                DROPSEQ_TOOLS_ALIGN.out.versions,
                DROPSEQ_TOOLS_DGE.out.versions
            )
        }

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
        vendor_stats  = ch_vendor_stats    // [meta, file] the mapping statistics read: STAR log and DGE summary
        vendor_matrix = ch_vendor_matrix   // [meta, matrix] the cells Drop-seq tools called (its DGE)
        versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
