//
// Subworkflow shared by 'mapping_workflow.nf' and 'post_mapping_workflow.nf', for both mappers
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SECONDDERIV_CELLCALLING        } from '../../../modules/local/custom/dashboard/2nd_deriv/cellcalling/main'
include { FILTER_MATRICES                } from '../../../modules/local/custom/dashboard/2nd_deriv/filter_mtx/main'
include { SUBSET_VELOCYTO_MATRICES       } from '../../../modules/local/custom/manipulate/subset_velocyto/main'
include { SUBSET_STARSOLO_CELLS          } from '../../../modules/local/custom/manipulate/subset_starsolo_cells/main'
include { SUBSET_PUBLISHED_CELLS         } from '../../../modules/local/custom/manipulate/subset_published_cells/main'
include { runPublishedBarcodeLists       } from '../utils_nfcore_bca_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO CALL CELLS ON A MAPPER'S MATRIX, FOR STARSOLO AND ALEVIN-FRY ALIKE
        "second_derivative" and "manual_cutoff" both re-call cells on a UMI threshold
        and filter the matrix on it; they differ only in where that threshold comes
        from. "published_barcodes" keeps the cells of each sample's published list (the
        samplesheet's 'published_barcodes') instead, on the same raw matrix. The other
        method, "star_solocellfilter", leaves the mapper's own cell call standing.

        The two mappers differ only in what they hand over:
          - STARsolo: its raw matrix, its own UMI-per-cell curve, CellReads.stats for the
            read-level statistics, its own filtered matrix, and the Velocyto matrices.
          - alevin-fry: its quantified matrix only. It has no UMI-per-cell curve of its own,
            so the module derives one from the matrix. alevin-fry keeps every whitelisted
            barcode (an unfiltered permit list), so the cutoff is found on the whole curve,
            as for STARsolo; without a usable whitelist it runs after alevin-fry's knee.
            Its velocity object is built from the USA matrix downstream, so there is no
            Velocyto subset, and no cell call of its own to fall back on here.

        Whichever call wins, the velocity matrices are then subset to its barcodes, so
        every matrix published for a sample describes the same cells.

        With a multi-gene STARsolo matrix (star_soloMultiMappers "EM" etc., see
        lib/StarsoloMatrix.groovy) the cutoff filters raw/UniqueAndMult-<type>.mtx.gz and the
        curve is derived from that matrix, like alevin-fry's, since STAR's own curve counts
        unique-gene UMIs only. STAR's own cell call keeps its cells (it was made on unique
        counts), but its filtered/ directory holds the unique matrix only, so the raw
        multi-gene matrix is subset to those cells here.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow cellcalling_workflow {
    take:
        mapper              // value: 'starsolo' or 'alevin-fry'
        matrix              // channel: [meta, GeneFull_Ex50pAS/raw | <sample>_counts/alevin], the matrix the cutoff filters
        umi_curve           // channel: [meta, UMIperCellSorted.txt | <sample>_counts/alevin], what the curve is read or derived from
        cellreads_stats     // channel: [meta, CellReads.stats], empty for alevin-fry
        mapper_filtered     // channel: [meta, GeneFull_Ex50pAS/filtered], the mapper's own cell call, empty for alevin-fry
        velocyto_raw        // channel: [meta, Velocyto/raw], empty for alevin-fry and without params.perform_velocity

    main:
        // Initialize reporting channels
        def ch_filtered_mtx       = channel.empty()
        def ch_umi_per_cell       = channel.empty()
        def ch_secondderiv_knee   = channel.empty()
        def ch_secondderiv_stats  = channel.empty()
        def ch_secondderiv_cutoff = channel.empty()
        def ch_matrix_stats       = channel.empty()
        def ch_versions           = channel.empty()

        // The matrix analysed in STARsolo's raw/ follows each sample's protocol (matrixName below)

        if (params.cellfilter_method in ["second_derivative", "manual_cutoff"]) {
            // The caller reads the raw count directory: the curve is derived from its matrix,
            // and the ambient test that chooses the boundary needs the counts themselves
            def ch_curve_input = matrix.map { meta, raw_dir -> [meta, mapper, raw_dir, matrixName(mapper, meta)] }
            SECONDDERIV_CELLCALLING(ch_curve_input)

            // Join on meta so every sample is filtered on its own cutoff. alevin-fry has no
            // CellReads.stats, so it is given an empty slot rather than joined on an empty channel.
            def ch_with_cutoff = matrix.join(SECONDDERIV_CELLCALLING.out.cutoff)
            def ch_filter_input = mapper == 'starsolo'
                ? ch_with_cutoff.join(cellreads_stats)
                : ch_with_cutoff.map { meta, mtx_dir, cutoff -> [meta, mtx_dir, cutoff, []] }

            FILTER_MATRICES(ch_filter_input.map { meta, mtx_dir, cutoff, cellreads -> [meta, mapper, mtx_dir, cutoff, cellreads, matrixName(mapper, meta)] })

            ch_filtered_mtx       = FILTER_MATRICES.out.filtered_matrix
            ch_secondderiv_stats  = FILTER_MATRICES.out.filter_stats
            ch_umi_per_cell       = SECONDDERIV_CELLCALLING.out.umi_per_cell
            ch_secondderiv_knee   = SECONDDERIV_CELLCALLING.out.json_data
            ch_secondderiv_cutoff = SECONDDERIV_CELLCALLING.out.cutoff
            ch_versions           = ch_versions.mix(SECONDDERIV_CELLCALLING.out.versions, FILTER_MATRICES.out.versions)

        } else if (params.cellfilter_method == "published_barcodes") {
            // The publication's cells, taken from the raw matrix the cutoff methods filter,
            // so a list naming cells the mapper's own call left out still finds them.
            // Statistics go out with the second-derivative ones: they share their schema
            // (secondderiv_filter_matrices.py / secondderiv_alevin.py filter --cells), and
            // their file name, <id>_published_statistics.json, tells the two apart.
            // PIPELINE_INITIALISATION made sure every sample has a list.
            def lists = runPublishedBarcodeLists()
            def ch_with_list = matrix.map { meta, raw_dir -> [meta, raw_dir, lists[meta.base_id ?: meta.id]] }
            def ch_published_input = mapper == 'starsolo'
                ? ch_with_list.join(cellreads_stats)
                : ch_with_list.map { meta, raw_dir, list_file -> [meta, raw_dir, list_file, []] }

            SUBSET_PUBLISHED_CELLS(ch_published_input.map { meta, raw_dir, list_file, cellreads ->
                [meta, mapper, raw_dir, list_file, cellreads, matrixName(mapper, meta)] })

            ch_filtered_mtx      = SUBSET_PUBLISHED_CELLS.out.filtered_matrix
            ch_secondderiv_stats = SUBSET_PUBLISHED_CELLS.out.filter_stats
            ch_versions          = ch_versions.mix(SUBSET_PUBLISHED_CELLS.out.versions)

        } else {
            // The mapper's own cell call: as it is for a unique-gene matrix (and alevin-fry),
            // applied to the multi-gene matrix for the samples analysed on one
            def ch_own_call = mapper_filtered.branch { meta, _filtered_dir ->
                multi:  matrixName(mapper, meta) && matrixName(mapper, meta) != StarsoloMatrix.UNIQUE_FILE
                unique: true
            }
            def ch_subset_input = matrix
                .join(ch_own_call.multi)
                .map { meta, raw_dir, filtered_dir -> [meta, raw_dir, StarsoloMatrix.resolve(filtered_dir, StarsoloMatrix.BARCODES), matrixName(mapper, meta)] }

            SUBSET_STARSOLO_CELLS(ch_subset_input)
            ch_filtered_mtx = SUBSET_STARSOLO_CELLS.out.filtered_matrix.mix(ch_own_call.unique)
            ch_matrix_stats = SUBSET_STARSOLO_CELLS.out.matrix_stats
            ch_versions     = ch_versions.mix(SUBSET_STARSOLO_CELLS.out.versions)
        }

        // The velocity matrices take their cell set from whichever GeneFull_Ex50pAS cell call is
        // in force, rather than a cutoff of their own, so every published matrix for a sample
        // describes the same cells. This runs under every cellfilter_method.
        def ch_velocyto_input = velocyto_raw
            .join(ch_filtered_mtx)
            .map { meta, raw_dir, filtered_dir -> [meta, raw_dir, StarsoloMatrix.resolve(filtered_dir, StarsoloMatrix.BARCODES)] }

        SUBSET_VELOCYTO_MATRICES(ch_velocyto_input)
        ch_versions = ch_versions.mix(SUBSET_VELOCYTO_MATRICES.out.versions)

    emit:
        filtered_matrix    = ch_filtered_mtx
        velocyto_filtered  = SUBSET_VELOCYTO_MATRICES.out.filtered_matrix
        umi_per_cell       = ch_umi_per_cell
        secondderiv_knee   = ch_secondderiv_knee
        secondderiv_stats  = ch_secondderiv_stats
        secondderiv_cutoff = ch_secondderiv_cutoff
        matrix_stats       = ch_matrix_stats
        versions           = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The matrix analysed in STARsolo's raw/ for the sample's protocol; '' for alevin-fry,
// whose directory holds one
def matrixName(String mapper, Map meta) {
    return mapper == 'starsolo' ? StarsoloMatrix.rawFileName(params, meta.protocol) : ''
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
