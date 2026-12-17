//
// Workflow with functionality specific to 'main.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MTX_TO_H5AD             } from '../modules/local/tools/scanpy/main'
include { runPublishedBarcodeLists } from '../subworkflows/local/utils_nfcore_bca_pipeline'
include { CELLSWEEP               } from '../modules/local/tools/cellsweep/main'
include { MTX_TO_10X              } from '../modules/local/tools/mtx_to_10x/main'
include { SCRUBLET                } from '../modules/local/tools/scrublet/main'
include { SCDBLFINDER             } from '../modules/local/tools/scdblfinder/main'
include { COMBINE_DOUBLET_RESULTS } from '../modules/local/tools/doublet_combine/main'
include { DOUBLET_FILTER as DOUBLET_FILTER_RAW         } from '../modules/local/tools/doublet_filter/main'
include { DOUBLET_FILTER as DOUBLET_FILTER_CELL_CALLED } from '../modules/local/tools/doublet_filter/main'
include { COLLAPSE_ALEVIN_USA     } from '../modules/local/custom/manipulate/collapse_alevin_usa/main'
include { COLLAPSE_ALEVIN_USA as COLLAPSE_ALEVIN_UNSPLICED } from '../modules/local/custom/manipulate/collapse_alevin_usa/main'
include { VELOCITY_H5AD as VELOCITY_H5AD_STARSOLO } from '../modules/local/tools/velocity_h5ad/main'
include { VELOCITY_H5AD as VELOCITY_H5AD_ALEVIN   } from '../modules/local/tools/velocity_h5ad/main'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
 * Attach an optional per-sample annotation to a channel of matrices, appending it as the
 * last element and an empty list where it is absent.
 */
def attach_annotation(ch_left, ch_annotation, Closure key_of) {
    return ch_left
        .map { row -> [key_of.call(row[0])] + (row as List) }
        .join(ch_annotation, remainder: true)
        .filter { row -> row[1] != null }
        .map { row -> row[1..-2] + [row[-1] ?: []] }
}

/*
 * A 10x matrix directory resolved into its (mtx, barcodes, features) triplet: gzipped as the
 * pipeline writes them, or plain in results published before that (lib/StarsoloMatrix.groovy).
 * `matrix` names the matrix file, matrix.mtx.gz by default.
 */
def triplet_in(dir, String matrix = StarsoloMatrix.UNIQUE_FILE) {
    return [ StarsoloMatrix.resolve(dir, matrix),
             StarsoloMatrix.resolve(dir, StarsoloMatrix.BARCODES),
             StarsoloMatrix.resolve(dir, StarsoloMatrix.FEATURES) ]
}

/* A matrix directory written by mtx_io.write_triplet, resolved back into a triplet. */
def resolve_triplet(ch_dirs) {
    return ch_dirs.map { meta, dir -> [ meta ] + triplet_in(dir) }
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW TO RUN FILTERING
        The matrices travel as an (mtx, barcodes, features) triplet all the way through:
        doublet detection, optional doublet filtering and ambient-RNA denoising each read
        and write that triplet, and MTX_TO_H5AD runs last, packing the cell-called matrix
        of each sample and mapper into one .h5ad that carries every annotation the stages
        before it produced: the doublet calls and CellSweep's denoised counts together.

        Each stage is optional and passes its input straight through when switched off, so
        with everything off this is the plain triplet -> h5ad conversion of the cell call.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow filtering_workflow {
    take:
        ch_starsolo_genefull50_raw
        ch_starsolo_genefull50_filtered
        af_mtx
        af_filtered_mtx
        ch_starsolo_velocyto_filtered
        ref_gtf

    main:
        // Initialize reporting channels
        def ch_velocity_h5ad            = channel.empty()
        def ch_cs_ambient_hist_plot     = channel.empty()
        def ch_cs_umap_comparison_plot  = channel.empty()
        def ch_cs_top_genes             = channel.empty()
        def ch_scrublet_histogram       = channel.empty()
        def ch_doublet_filter_summary   = channel.empty()
        def ch_doublet_filter_plot      = channel.empty()
        def ch_versions                 = channel.empty()

        // Resolve each mapper's output directory into an (mtx, barcodes, features) triplet. In
        // STARsolo's raw/ the analysed matrix follows star_soloMultiMappers (lib/StarsoloMatrix.groovy);
        // the filtered directories the pipeline writes always hold it as matrix.mtx.gz.
        // The raw matrix follows the sample's protocol.
        def ch_starsolo_raw = ch_starsolo_genefull50_raw.map { meta, dir ->
            [ meta + [mapping_method: 'starsolo', datatype: 'raw'] ] +
                triplet_in(dir, StarsoloMatrix.rawFileName(params, meta.protocol))
        }

        def ch_starsolo_filtered = ch_starsolo_genefull50_filtered.map { meta, dir ->
            [ meta + [mapping_method: 'starsolo', datatype: 'filtered'] ] + triplet_in(dir)
        }

        // Alevin-fry's matrices are summed to one column per gene
        def ch_alevin_dirs = af_mtx
            .map { meta, dir -> [ meta + [mapping_method: 'alevin-fry', datatype: 'full'], dir ] }
            .mix(
                af_filtered_mtx.map { meta, dir ->
                    [ meta + [mapping_method: 'alevin-fry', datatype: 'filtered'], dir ]
                }
            )

        COLLAPSE_ALEVIN_USA(ch_alevin_dirs, params.alevin_usa_counts ?: 'SUA')
        ch_versions = ch_versions.mix(COLLAPSE_ALEVIN_USA.out.versions)

        // Fix alevin-fry's output into the same triplet format as STARsolo
        def ch_alevin_fry = COLLAPSE_ALEVIN_USA.out.matrix.map { meta, dir ->
            [ meta,
              file("${dir}/quants_mat.mtx"), file("${dir}/quants_mat_rows.txt"), file("${dir}/quants_mat_cols.txt") ]
        }

        def ch_all_matrices = ch_starsolo_raw.mix(ch_starsolo_filtered, ch_alevin_fry)

        // Check the cell filtering method: unless this pipeline re-calls cells (on a cutoff, or
        // to a published list), alevin-fry's full matrix is already the mapper's own cell call
        // (its permit list is then its knee)
        def alevin_full_is_cell_called = !(params.cellfilter_method in ["second_derivative", "manual_cutoff", "published_barcodes"])

        /*
         * RNA velocity outputs. These are a terminal deliverable, deliberately kept out of
         * ch_all_matrices: everything after that funnel branches on meta.datatype, so mixing
         * them in would fan the h5ad, 10x-export, doublet and ambient-RNA steps out over the
         * extra datatypes -- and calling doublets or ambient RNA on unspliced counts is
         * meaningless.
         */
        if (params.perform_velocity) {

            // The unspliced block on its own, alevin-fry's counterpart of STARsolo's Velocyto
            // unspliced matrix. Retagged so it does not land in the same publishDir as the
            // gene-level matrix collapsed from the params.alevin_usa_counts blocks.
            def ch_alevin_unspliced_in = ch_alevin_dirs.map { meta, dir ->
                [ meta + [datatype: "${meta.datatype}_unspliced"], dir ]
            }

            COLLAPSE_ALEVIN_UNSPLICED(ch_alevin_unspliced_in, 'U')

            VELOCITY_H5AD_STARSOLO(ch_starsolo_velocyto_filtered.map { meta, dir ->
                [ meta + [mapping_method: 'starsolo', datatype: 'filtered'], dir ]
            })

            // The USA matrix carries all three blocks, so the velocity object is built from it
            // directly rather than from the collapsed output. Like STARsolo's, it is built for
            // the called cells only: the full matrix holds every whitelisted barcode.
            VELOCITY_H5AD_ALEVIN(ch_alevin_dirs.filter { meta, _dir ->
                meta.datatype == 'filtered' || (meta.datatype == 'full' && alevin_full_is_cell_called)
            })

            ch_velocity_h5ad = VELOCITY_H5AD_STARSOLO.out.h5ad.mix(VELOCITY_H5AD_ALEVIN.out.h5ad)

            ch_versions = ch_versions.mix(
                COLLAPSE_ALEVIN_UNSPLICED.out.versions,
                VELOCITY_H5AD_STARSOLO.out.versions,
                VELOCITY_H5AD_ALEVIN.out.versions
            )
        }

        /*
         * Three views of the same matrices, each holding at most one entry per
         * [id, mapping_method] so that the annotation joins below stay unambiguous.
         */
        def ch_ambient_matrices = ch_all_matrices.filter { meta, _mtx, _barcodes, _features ->
            meta.datatype in ['raw', 'full']
        }

        def ch_filtered_matrices = ch_all_matrices.filter { meta, _mtx, _barcodes, _features ->
            meta.datatype == 'filtered'
        }

        def ch_cell_called_matrices = ch_all_matrices.filter { meta, _mtx, _barcodes, _features ->
            meta.datatype == 'filtered' || (meta.datatype == 'full' && alevin_full_is_cell_called)
        }

        // Keyed on sample + mapping method, so calls made on the cell-called matrix can be carried over to that sample's raw matrix
        def sample_key = { meta -> meta.subMap(['id', 'mapping_method']) }

        /*
         * Doublet detection, on the cell-called matrices of both mappers.
         *
         * Independent of params.perform_cellsweep: the calls are an annotation in their own
         * right, and MTX_TO_H5AD carries them whether or not CellSweep ran.
         */
        def ch_calls_by_meta   = channel.empty()
        def ch_calls_by_sample = channel.empty()

        if (params.perform_doublet_detection) {

            MTX_TO_10X(ch_cell_called_matrices)

            SCRUBLET(MTX_TO_10X.out.tenx_dir)
            SCDBLFINDER(MTX_TO_10X.out.tenx_dir)

            // A caller that fails is ignored (see its errorStrategy) and emits nothing for
            // that matrix. Every matrix the callers were given is therefore keyed here and
            // joined with whatever each produced: [meta, true, scrublet | null, scdblfinder | null].
            // Both tools ran on the same matrix, so they share a meta and join on it directly;
            // the `true` keeps the row width fixed even when a caller emitted nothing at all.
            def ch_caller_results = MTX_TO_10X.out.tenx_dir
                .map { meta, _dir -> [meta, true] }
                .join(SCRUBLET.out.scrublet_results, remainder: true)
                .join(SCDBLFINDER.out.scdblfinder_results, remainder: true)

            // One caller is enough: the consensus then holds that caller's calls alone
            ch_caller_results
                .filter { _meta, _attempted, scrublet, scdblfinder -> (scrublet == null) != (scdblfinder == null) }
                .view { meta, _attempted, scrublet, _scdblfinder ->
                    def failed = scrublet == null ? 'Scrublet' : 'scDblFinder'
                    def used   = scrublet == null ? 'scDblFinder' : 'Scrublet'
                    "[WARNING] ${failed} could not run on ${meta.id} (${meta.mapping_method}); " +
                    "its doublets are flagged from the ${used} calls alone."
                }

            COMBINE_DOUBLET_RESULTS(
                ch_caller_results
                    .filter { _meta, _attempted, scrublet, scdblfinder -> scrublet != null || scdblfinder != null }
                    .map { meta, _attempted, scrublet, scdblfinder -> [meta, scrublet ?: [], scdblfinder ?: []] }
            )

            ch_calls_by_meta      = COMBINE_DOUBLET_RESULTS.out.combined_results
            ch_calls_by_sample    = ch_calls_by_meta.map { meta, calls -> [sample_key.call(meta), calls] }
            ch_scrublet_histogram = SCRUBLET.out.scrublet_histogram
            ch_versions           = ch_versions.mix(SCRUBLET.out.versions, SCDBLFINDER.out.versions)

            // Warn once for a sample left without calls: it continues through every stage
            // below unannotated and unfiltered, rather than ending the run.
            ch_cell_called_matrices
                .map { meta, _mtx, _barcodes, _features -> [sample_key.call(meta), meta] }
                .join(ch_calls_by_sample, remainder: true)
                .filter { row -> row[1] != null && row[2] == null }
                .view { _key, meta, _calls ->
                    "[WARNING] No doublet calls for ${meta.id} (${meta.mapping_method}): neither " +
                    "Scrublet nor scDblFinder could run on this matrix, which usually means too few " +
                    "cells were called. The sample continues without doublet annotation."
                }
        }

        /*
         * Optional doublet removal.
         */
        if (params.perform_doublet_filtering) {

            def ch_ambient_to_filter  = attach_annotation(ch_ambient_matrices, ch_calls_by_sample, sample_key)
            def ch_filtered_to_filter = attach_annotation(ch_filtered_matrices, ch_calls_by_meta, { meta -> meta })

            DOUBLET_FILTER_RAW(ch_ambient_to_filter.filter { row -> row[-1] })
            DOUBLET_FILTER_CELL_CALLED(ch_filtered_to_filter.filter { row -> row[-1] })

            ch_ambient_matrices = resolve_triplet(DOUBLET_FILTER_RAW.out.matrix)
                .mix(ch_ambient_to_filter.filter { row -> !row[-1] }.map { row -> row[0..-2] })

            ch_filtered_matrices = resolve_triplet(DOUBLET_FILTER_CELL_CALLED.out.matrix)
                .mix(ch_filtered_to_filter.filter { row -> !row[-1] }.map { row -> row[0..-2] })

            ch_doublet_filter_summary = DOUBLET_FILTER_RAW.out.summary
                .mix(DOUBLET_FILTER_CELL_CALLED.out.summary)
            ch_doublet_filter_plot    = DOUBLET_FILTER_RAW.out.filtering_summary_plot
                .mix(DOUBLET_FILTER_CELL_CALLED.out.filtering_summary_plot)
        }

        // The matrices as they now stand, with the consensus calls alongside them. With
        // detection switched off there is nothing to join against, so the empty slot is
        // filled in directly rather than by a join against an empty channel.
        def ch_ambient_with_calls = params.perform_doublet_detection
            ? attach_annotation(ch_ambient_matrices, ch_calls_by_sample, sample_key)
            : ch_ambient_matrices.map { row -> (row as List) + [[]] }

        def ch_filtered_with_calls = params.perform_doublet_detection
            ? attach_annotation(ch_filtered_matrices, ch_calls_by_meta, { meta -> meta })
            : ch_filtered_matrices.map { row -> (row as List) + [[]] }

        /*
         * Ambient RNA removal, on the unfiltered matrices.
         *
         * CellSweep gets exactly one of two things: the untouched matrix plus the calls, which
         * it annotates and projects onto its UMAP, or the matrix STAGE 2 already removed them
         * from and no calls at all. CellSweep's own guidance is to remove doublets first;
         * annotating them is the conservative default here, and removal stays opt-in.
         *
         * Its cells are the pipeline's cell call, as it stands after the optional doublet
         * filter, and every other barcode is an empty droplet: so every cell-called barcode
         * gets denoised counts. Where the unfiltered matrix is the cell call already
         * (alevin-fry's full matrix without re-calling) there is no 'filtered' entry, the
         * slot stays empty and CellSweep's own knee plot decides.
         *
         * The reference GTF locates the mitochondrial genes (those on params.mt_contig) for
         * the MT filter applied before clustering.
         */
        def ch_cellsweep_by_sample = channel.empty()

        if (params.perform_cellsweep) {

            def ch_called_barcodes = ch_filtered_matrices.map { meta, _mtx, barcodes, _features ->
                [sample_key.call(meta), barcodes]
            }

            def ch_cellsweep_input = params.perform_doublet_filtering
                ? ch_ambient_matrices.map { row -> (row as List) + [[]] }
                : ch_ambient_with_calls

            CELLSWEEP(
                attach_annotation(ch_cellsweep_input, ch_called_barcodes, sample_key),
                ref_gtf
            )

            ch_cellsweep_by_sample      = CELLSWEEP.out.cs_full_h5ad.map { meta, h5ad -> [sample_key.call(meta), h5ad] }
            ch_cs_ambient_hist_plot     = CELLSWEEP.out.cs_ambient_hist_plot
            ch_cs_umap_comparison_plot  = CELLSWEEP.out.cs_umap_comparison_plot
            ch_cs_top_genes             = CELLSWEEP.out.cs_top_genes
            ch_versions                 = ch_versions.mix(CELLSWEEP.out.versions)
        }

        /*
         * The published AnnData object: one per sample and mapper, of the cell-called matrix,
         * assembled last so that it carries the doublet calls and CellSweep's denoised counts
         * together. The unfiltered matrices are not converted: their counts are published by
         * the mapper, and nothing downstream reads them as h5ad.
         */
        def ch_h5ad_input = ch_filtered_with_calls
        if (alevin_full_is_cell_called) {
            ch_h5ad_input = ch_h5ad_input.mix(
                ch_ambient_with_calls.filter { row -> row[0].datatype == 'full' }
            )
        }

        def ch_h5ad_annotated = params.perform_cellsweep
            ? attach_annotation(ch_h5ad_input, ch_cellsweep_by_sample, sample_key)
            : ch_h5ad_input.map { row -> (row as List) + [[]] }

        // The sample's published cell list, under any cellfilter_method: it marks which of
        // the called cells the publication kept, and carries its annotations. Looked up by
        // the samplesheet name, which every run of a sample (mapper, GeneExt pass) shares.
        def published_lists = runPublishedBarcodeLists()
        def ch_h5ad = ch_h5ad_annotated.map { row ->
            (row as List) + [published_lists[row[0].base_id ?: row[0].id] ?: []]
        }

        MTX_TO_H5AD(ch_h5ad)
        ch_versions = ch_versions.mix(MTX_TO_H5AD.out.versions)

    emit:
        h5ad                        = MTX_TO_H5AD.out.h5ad
        velocity_h5ad               = ch_velocity_h5ad
        cs_ambient_hist_plot        = ch_cs_ambient_hist_plot
        cs_umap_comparison_plot     = ch_cs_umap_comparison_plot
        cs_top_genes                = ch_cs_top_genes
        scrublet_histogram          = ch_scrublet_histogram
        doublet_filter_summary      = ch_doublet_filter_summary
        doublet_filter_plot         = ch_doublet_filter_plot
        versions                    = ch_versions
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
