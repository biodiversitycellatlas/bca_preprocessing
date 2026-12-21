//
// Subworkflow with functionality specific to the workflow 'preprocessing_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { RM_VARBASES } from '../../../modules/local/tools/cutadapt/main'
include { STARSOLO_INDEX as BDRHAP_STAR_INDEX } from '../../../modules/local/tools/star/starsolo_genome_generate/main'
include { BDRHAP_PIPELINE_MKREF } from '../../../modules/local/pipelines/rhapsody_pipeline/rhapsody_mkref/main'
include { BDRHAP_PIPELINE_YAML } from '../../../modules/local/pipelines/rhapsody_pipeline/rhapsody_create_yml/main'
include { BDRHAP_PIPELINE } from '../../../modules/local/pipelines/rhapsody_pipeline/rhapsody_full/main'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN PRE-PROCESSING FOR BD RHAPSODY DATA
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow bd_rhapsody_workflow {
    take:
        ch_samplesheet
    main:
        def ch_versions      = channel.empty()
        def ch_vendor_stats  = channel.empty()
        def ch_vendor_matrix = channel.empty()

        // Enhanced Beads reads start with 0-3 variable bases, the V1 beads have a fixed layout.
        // Decided per sample: a run may hold both bead versions.
        def ch_beads = ch_samplesheet.branch { row ->
            enhanced: row[0].protocol == 'bd_rhapsody_enhancedbeads'
            v1:       true
        }
        // Remove variable bases (0-3) from the fastq files using cutadapt
        RM_VARBASES(ch_beads.enhanced)
        ch_versions = ch_versions.mix(RM_VARBASES.out.versions)
        preprocs_samplesheet = RM_VARBASES.out.trimmed_files.mix(ch_beads.v1)

        // Only run BD Rhapsody pipeline if the path is defined; VendorPipelines.check stopped
        // the run at startup if it does not exist
        if (params.rhapsody_installation) {
            // One reference for all samples, its sjdbOverhang set from the longest cDNA read
            // Assigned without 'def': Nextflow 24.04 fails to compile it here otherwise
            all_cdna_ch = ch_samplesheet
                .map { meta, fastq_cDNA, fastq_BC_UMI, fastq_indices, input_file -> fastq_cDNA }
                .collect()
            // Both bead versions take the same index settings
            BDRHAP_STAR_INDEX(all_cdna_ch, file(params.ref_gtf), file(params.ref_fasta), '_bdrhapsody',
                              Protocols.starIndexSettings(params, Protocols.FAMILIES.bd_rhapsody).with { s -> [s.genomeSAindexNbases, s.genomeSAsparseD] })

            // Packs the index and GTF into the archive the BD Rhapsody pipeline reads
            BDRHAP_PIPELINE_MKREF(BDRHAP_STAR_INDEX.out.index, file(params.ref_gtf))

            // The BD Rhapsody pipeline handles the bead layout itself, so it gets the untrimmed reads
            // The reference process has single-value inputs only, so it runs once and its output is reused by every sample
            BDRHAP_PIPELINE_YAML(ch_samplesheet, BDRHAP_PIPELINE_MKREF.out.reference)

            // Reference, yaml and fastq files are emitted together, keeping them in sync per sample
            BDRHAP_PIPELINE(BDRHAP_PIPELINE_YAML.out.pipeline_input)

            // The metrics summary the mapping statistics are read from, and its cells
            ch_vendor_stats  = BDRHAP_PIPELINE.out.metrics
            ch_vendor_matrix = BDRHAP_PIPELINE.out.mex

            ch_versions = ch_versions.mix(
                BDRHAP_STAR_INDEX.out.versions,
                BDRHAP_PIPELINE_MKREF.out.versions,
                BDRHAP_PIPELINE_YAML.out.versions,
                BDRHAP_PIPELINE.out.versions
            )

        } else {
            log.info "BD Rhapsody pipeline not run: 'rhapsody_installation' is not set."
        }

    emit:
        data_output   = preprocs_samplesheet
        vendor_stats  = ch_vendor_stats    // [meta, file] the mapping statistics read
        vendor_matrix = ch_vendor_matrix   // [meta, matrix] the cells the BD Rhapsody pipeline called
        versions      = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
