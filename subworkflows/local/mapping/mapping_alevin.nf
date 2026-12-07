//
// Subworkflow with functionality specific to the workflow 'mapping_workflow.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SALMON_SPLICI                 } from '../../../modules/local/tools/salmon_alevin/salmon_splici/main'
include { SALMON_INDEX                  } from '../../../modules/local/tools/salmon_alevin/salmon_index/main'
include { ALEVIN_FRY                    } from '../../../modules/local/tools/salmon_alevin/alevin-fry/main'
include { ALEVIN_QC                     } from '../../../modules/local/tools/alevinQC/main'
include { cellcalling_workflow          } from '../post-processing/cellcalling'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO RUN ALEVIN-FRY MAPPING
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow mapping_alevin_workflow {
    take:
        data_output
        bc_whitelist
        seqspec_layout
        ref_gtf
        ref_fasta
        remap_geneext
        protocols           // the run's protocols (lib/Protocols.groovy): their k-mer lengths set the salmon indices

    main:
        // The GeneExt re-mapping builds its own splici and index, kept apart in genome/
        def index_suffix = remap_geneext == 'true' ? '_geneext' : ''

        // Build one Salmon splici and index for all samples, on the same reference STARsolo uses.
        // The splici takes its read length from one sample: the first by id, so every run and
        // -resume passes it the same one (whichever sample arrived first changed its hash, and
        // with it the index and every alevin-fry task after it)
        def ch_splici_sample = data_output
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .filter { rows -> rows }
            .map { rows -> rows[0] }
        SALMON_SPLICI(ch_splici_sample, ref_gtf, ref_fasta, index_suffix)

        // The index's k-mer length: salmon_index_k, else the protocol's, else 31. One index per
        // k-mer length the run's protocols need, named with '_k<k>' only when there are several,
        // so a run of one protocol keeps its index (and -resume). Passed as a value, so an
        // index is rebuilt only when its k changes.
        def salmon_ks = protocols.collect { protocol -> Protocols.salmonK(params, protocol) }.unique().sort()
        salmon_ks.each { salmon_k ->
            if (!(salmon_k instanceof Integer) || salmon_k < 15 || salmon_k > 31 || salmon_k % 2 == 0) {
                error("salmon_index_k must be an odd number from 15 to 31, as salmon index -k requires; got '${salmon_k}'.")
            }
        }
        def ch_salmon_k = channel.fromList(salmon_ks.collect { salmon_k -> [salmon_k, salmon_ks.size() > 1 ? "_k${salmon_k}".toString() : ''] })
        SALMON_INDEX(SALMON_SPLICI.out.splici_index_reference, index_suffix, ch_salmon_k)

        // Run Alevin-fry for each sample
        ALEVIN_FRY(
            data_output,
            bc_whitelist,
            seqspec_layout,
            SALMON_SPLICI.out.splici_index_reference,
            // Every index: each sample maps against the one of its protocol's k-mer length
            SALMON_INDEX.out.salmon_index.collect(),
            MappingRateCheck.flagDir(workflow).toString()
        )

        // Quality control report for Alevin-fry outputs
        ALEVIN_QC(ALEVIN_FRY.out.mapping_files)

        // Re-call cells on a UMI cutoff, if selected. The matrix is both what the cutoff filters
        // and what the UMI curve is derived from; alevin-fry has no CellReads.stats, no cell call
        // of its own to fall back on, and no Velocyto matrices.
        cellcalling_workflow(
            'alevin-fry',
            ALEVIN_FRY.out.af_mtx,
            ALEVIN_FRY.out.af_mtx,
            channel.empty(),
            channel.empty(),
            channel.empty()
        )

        def ch_versions = SALMON_SPLICI.out.versions.mix(
            SALMON_INDEX.out.versions,
            ALEVIN_FRY.out.versions,
            ALEVIN_QC.out.versions,
            cellcalling_workflow.out.versions
        )

    emit:
        mapping_files      = ALEVIN_FRY.out.mapping_files
        af_meta_info       = ALEVIN_FRY.out.af_meta_info
        af_quant_json      = ALEVIN_FRY.out.af_quant_json
        af_cell_meta       = ALEVIN_FRY.out.af_cell_meta
        af_mtx             = ALEVIN_FRY.out.af_mtx
        af_filtered_mtx    = cellcalling_workflow.out.filtered_matrix
        af_umipercell      = cellcalling_workflow.out.umi_per_cell
        secondderiv_knee   = cellcalling_workflow.out.secondderiv_knee
        secondderiv_stats  = cellcalling_workflow.out.secondderiv_stats
        secondderiv_cutoff = cellcalling_workflow.out.secondderiv_cutoff
        qc_reports         = ALEVIN_QC.out.alevinQC_report
        versions           = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
