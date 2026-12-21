//
// Workflow with functionality specific to 'main.nf'
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { bd_rhapsody_workflow          } from '../subworkflows/local/pre-processing/preprocs_bd_rhapsody'
include { parse_workflow                } from '../subworkflows/local/pre-processing/preprocs_parse_biosciences'
include { tenx_genomics_workflow        } from '../subworkflows/local/pre-processing/preprocs_10x'
include { sciRNAseq3_nogather_workflow  } from '../subworkflows/local/pre-processing/preprocs_sciRNAseq3_nogather'
include { marsseq_workflow              } from '../subworkflows/local/pre-processing/preprocs_marsseq'
include { dropseq_workflow              } from '../subworkflows/local/pre-processing/preprocs_dropseq'
include { seqspec_workflow              } from '../subworkflows/local/pre-processing/preprocs_seqspec'
include { oak_workflow                  } from '../subworkflows/local/pre-processing/preprocs_oak'
include { scalebio_workflow             } from '../subworkflows/local/pre-processing/preprocs_scalebio'
include { splitseq_workflow             } from '../subworkflows/local/pre-processing/preprocs_splitseq'

include { MERGE_FASTQS                  } from '../modules/local/custom/manipulate/merge_files/main'
include { CRAM_TO_FASTQ                 } from '../modules/local/tools/samtools/cram_to_fastq/main'
include { DOWNLOAD_WHITELIST            } from '../modules/local/custom/manipulate/download_whitelist/main'
include { SEQSPEC_LAYOUT                } from '../modules/local/custom/manipulate/seqspec_layout/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW TO RUN PRE-PROCESSING
        Sequencing-specific pre-processing of the data:
        - Parse Bioscience: Demultiplexing using groups of wells and mapping using split-pipe
        - SPLiT-seq: Demultiplexing on the RT wells and merging each well's oligo-dT and random-hexamer barcodes
        - BD Rhapsody: Removing variable bases and mapping using BD rhapsody pipeline
        - 10x Genomics: Mapping using CellRanger
        - OAK: Demultiplexing the aliquots on their i7/i5 index, then mapping using CellRanger
        - Sci-RNA-seq3: Pre-processing based on the sci-rocket pipeline
        - MARS-seq: Rebuilding the reads so the batch barcode joins the cell barcode and UMI
        - Drop-seq: Trimming read 1, repairing bead synthesis errors and masking unusable barcodes
        - ScaleBio: Correcting the barcodes over all reads and splitting the samples by RT well

        Each sample goes through the pre-processing of its own protocol (meta.protocol), so
        a samplesheet may hold samples of several protocols (lib/Protocols.groovy).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow preprocessing_workflow {
    take:
        ch_samplesheet
        protocols       // the run's protocols, sorted (lib/Protocols.groovy): one, or several from the samplesheet

    main:
        def ch_versions = channel.empty()
        def multi       = protocols.size() > 1
        def families    = protocols.collect { protocol -> Protocols.family(protocol) }.unique()

        // CRAM input. Illumina-style CRAMs (both reads, index reads in the BC/QT tags) become
        // bcl-convert-named FASTQs here, so every step after reads FASTQs. Ultima CRAMs hold
        // ScaleBio barcodes in tags and go to the ScaleBio demultiplexing as they are.
        def ch_input = ch_samplesheet
        if (params.cram_type == 'illumina') {
            def ch_split = ch_samplesheet.branch { row ->
                cram:  row[0].input_format == 'cram'
                fastq: true
            }
            // Each CRAM is converted once, however many samples read it (a ScaleBio library
            // holds many samples), and its FASTQs go back to every one of them
            def reference = params.cram_reference ? file(params.cram_reference, checkIfExists: true) : []
            def ch_cram_files = ch_split.cram
                .flatMap { _meta, crams, _bc, _indices, _input_file -> crams }
                .unique { cram -> cram.toString() }
                .map { cram -> [[id: cram.name, path: cram.toString()], cram] }
            CRAM_TO_FASTQ(ch_cram_files, reference)
            ch_versions = ch_versions.mix(CRAM_TO_FASTQ.out.versions.first())

            // A sample's CRAMs back together in their samplesheet order, the cDNA read in the
            // slot the sample's protocol reads it from
            def ch_fastqs_by_cram = CRAM_TO_FASTQ.out.fastqs
                .map { cram_meta, r1, r2, indices -> [cram_meta.path, [r1, r2, [indices].flatten()]] }
            def ch_converted = ch_split.cram
                .flatMap { meta, crams, _bc, _indices, input_file ->
                    crams.withIndex().collect { cram, k -> [cram.toString(), meta, input_file, k, crams.size()] }
                }
                .combine(ch_fastqs_by_cram, by: 0)
                .map { _path, meta, input_file, k, n_parts, fastqs -> [groupKey(meta.id, n_parts), meta, input_file, k, fastqs] }
                .groupTuple()
                .map { _key, metas, input_files, order, fastqs ->
                    def parts = [order, fastqs].transpose().sort { part -> part[0] }.collect { part -> part[1] }
                    def r1s = parts.collect { p -> p[0] }
                    def r2s = parts.collect { p -> p[1] }
                    def indices = parts.collectMany { p -> p[2] }
                    def cdna_read = Protocols.settings(params, metas[0].protocol).cdna_read
                    cdna_read == 'R1' ? [metas[0], r1s, r2s, indices, input_files[0]] : [metas[0], r2s, r1s, indices, input_files[0]]
                }
            ch_input = ch_split.fastq.mix(ch_converted)
        }

        // Merge fastq files of duplicate sample IDs. ScaleBio samples share their library's
        // FASTQs, which SCALEBIO_DEMUX reads once per lane, so they are not merged per sample.
        def ch_merge = ch_input.branch { row ->
            scalebio: Protocols.family(row[0].protocol) == 'scalebio'
            other:    true
        }
        def ch_merged = ch_merge.scalebio
        if (families.any { fam -> fam != 'scalebio' }) {
            MERGE_FASTQS(ch_merge.other)
            ch_merged = MERGE_FASTQS.out.merged_files.mix(ch_merge.scalebio)
            ch_versions = ch_versions.mix(MERGE_FASTQS.out.versions)
        }

        // The barcode whitelist of every protocol, as [protocol, [files]]: a list of files, one
        // per barcode segment in segment order, and empty without one (e.g. MARS-seq, Drop-seq). Each
        // protocol reads its entry of 'bc_whitelist' as a map, or in a run of one protocol
        // 'bc_whitelist' as a string (lib/Protocols.groovy): one or more URLs or paths. URLs are
        // downloaded, paths are staged into the tasks, so a relative path is read against the
        // launch directory like any parameter.
        def whitelist_of = protocols.collectEntries { protocol -> [(protocol): Protocols.whitelist(params, protocol, multi)] }
        def wl_local = []
        def wl_urls  = []
        protocols.each { protocol ->
            def wl     = whitelist_of[protocol]
            def tokens = wl.tokens
            def urls   = tokens.findAll { token -> token ==~ /(?i)^(https?|ftp):\/\/.+/ }
            if (urls && urls.size() != tokens.size()) {
                error("${wl.param} mixes URLs and paths ('${tokens.join(' ')}'): give either URLs or paths, so the segments stay in order.")
            }
            if (urls) {
                wl_urls << [protocol, urls.join(' ')]
            } else {
                def missing = tokens.findAll { token -> !file(token).exists() }
                if (missing) {
                    error("${wl.param} names file(s) that do not exist: ${missing.join(', ')} (relative paths are read from the launch directory, ${workflow.launchDir}).")
                }
                wl_local << [protocol, tokens.collect { token -> file(token) }]
            }
        }
        def ch_wl_given = channel.fromList(wl_local)
        if (wl_urls) {
            DOWNLOAD_WHITELIST(channel.fromList(wl_urls))
            ch_versions = ch_versions.mix(DOWNLOAD_WHITELIST.out.versions.first())
            ch_wl_given = ch_wl_given.mix(DOWNLOAD_WHITELIST.out.whitelist.map { protocol, files -> [protocol, [files].flatten()] })
        }

        // The whitelists the mappers take, as [protocol, [files]]: the given ones, or the lists
        // a protocol's pre-processing rewrites them into (Parse, SPLiT-seq, ScaleBio, seqspec)
        def ch_mapper_wl = channel.empty()

        // Whitelists of their own per sample, as [sample id, [files]]: sciRNAseq3, where
        // sci-rocket writes each sample's barcodes, and MARS-seq and Drop-seq without a given
        // whitelist, where MARSSEQ_BUILD_READS / DROPSEQ_BARCODES list the barcodes they wrote
        def ch_wl_own_sample = channel.empty()
        def own_whitelist_protocols = protocols.findAll { protocol -> Protocols.family(protocol) == 'sciRNAseq3' }

        // Pre-processed reads, and the barcode/UMI layout read from the seqspec file (protocol
        // 'seqspec'), which both mappers and the barcode check take for the samples of that
        // protocol; empty for the other protocols. Every vendor pipeline's subworkflow emits
        // the files the mapping statistics read (vendor_stats) and the cells it called
        // (vendor_matrix), each tagged here with the pipeline's key in VendorPipelines.PIPELINES.
        def data_output_ch     = channel.empty()
        def ch_vendor_results  = channel.empty()   // [pipeline, meta, file]
        def ch_vendor_matrices = channel.empty()   // [pipeline, meta, matrix]
        def seqspec_layout_ch = channel.value([])

        // Each sample goes through the pre-processing of its protocol
        def ch_family = ch_merged.branch { row ->
            parse:       Protocols.family(row[0].protocol) == 'parse'
            splitseq:    Protocols.family(row[0].protocol) == 'splitseq'
            bd_rhapsody: Protocols.family(row[0].protocol) == 'bd_rhapsody'
            tenx:        Protocols.family(row[0].protocol) == '10x'
            oak:         Protocols.family(row[0].protocol) == 'oak'
            sciRNAseq3:  Protocols.family(row[0].protocol) == 'sciRNAseq3'
            marsseq:     Protocols.family(row[0].protocol) == 'marsseq'
            dropseq:     Protocols.family(row[0].protocol) == 'dropseq'
            seqspec:     Protocols.family(row[0].protocol) == 'seqspec'
        }
        // The given whitelists of the protocols whose pre-processing keeps them as they are
        def ch_wl_as_given = ch_wl_given.filter { protocol, _files -> Protocols.family(protocol) in ['bd_rhapsody', '10x', 'oak', 'marsseq', 'dropseq'] }
        ch_mapper_wl = ch_mapper_wl.mix(ch_wl_as_given)

        if ('parse' in families) {
            def protocol = Protocols.ofFamily(protocols, 'parse')[0]
            parse_workflow(ch_family.parse)
            data_output_ch = data_output_ch.mix(parse_workflow.out.data_output)
            // With the round-1 barcodes merged per well, the reads carry only T barcodes in
            // bc1: their list replaces the first whitelist file, bc2 and bc3 stay as given
            def given_wl = whitelistOf(ch_wl_given, protocol)
            def parse_wl = params.parse_collapse_bc1
                ? given_wl.map { files -> [files] }.combine(parse_workflow.out.bc1_whitelist)
                    .map { files, t_list -> [t_list] + files.drop(1) }.first()
                : given_wl
            ch_mapper_wl = ch_mapper_wl.mix(parse_wl.map { files -> [protocol, files] })
            ch_versions = ch_versions.mix(parse_workflow.out.versions)
            ch_vendor_results  = ch_vendor_results.mix(parse_workflow.out.vendor_stats.map { meta, f -> ['splitpipe', meta, f] })
            ch_vendor_matrices = ch_vendor_matrices.mix(parse_workflow.out.vendor_matrix.map { meta, m -> ['splitpipe', meta, m] })
        }

        if ('splitseq' in families) {
            def protocol = Protocols.ofFamily(protocols, 'splitseq')[0]
            if (!whitelist_of[protocol].tokens) {
                error("SPLiT-seq matches every barcode against its list: set ${whitelist_of[protocol].param} to the 96 SPLiT-seq barcodes, one list for all three rounds (see docs/PROTOCOLS_AND_WHITELISTS.md).")
            }
            splitseq_workflow(ch_family.splitseq, whitelistOf(ch_wl_given, protocol), protocol)
            data_output_ch = data_output_ch.mix(splitseq_workflow.out.data_output)
            ch_mapper_wl = ch_mapper_wl.mix(splitseq_workflow.out.bc_whitelist.map { files -> [protocol, files] })
            ch_versions = ch_versions.mix(splitseq_workflow.out.versions)
        }

        if ('bd_rhapsody' in families) {
            bd_rhapsody_workflow(ch_family.bd_rhapsody)
            data_output_ch = data_output_ch.mix(bd_rhapsody_workflow.out.data_output)
            ch_versions = ch_versions.mix(bd_rhapsody_workflow.out.versions)
            ch_vendor_results  = ch_vendor_results.mix(bd_rhapsody_workflow.out.vendor_stats.map { meta, f -> ['rhapsody', meta, f] })
            ch_vendor_matrices = ch_vendor_matrices.mix(bd_rhapsody_workflow.out.vendor_matrix.map { meta, m -> ['rhapsody', meta, m] })
        }

        if ('10x' in families) {
            tenx_genomics_workflow(ch_family.tenx)
            data_output_ch = data_output_ch.mix(tenx_genomics_workflow.out.data_output)
            ch_versions = ch_versions.mix(tenx_genomics_workflow.out.versions)
            ch_vendor_results  = ch_vendor_results.mix(tenx_genomics_workflow.out.vendor_stats.map { meta, f -> ['cellranger', meta, f] })
            ch_vendor_matrices = ch_vendor_matrices.mix(tenx_genomics_workflow.out.vendor_matrix.map { meta, m -> ['cellranger', meta, m] })
        }

        if ('oak' in families) {
            oak_workflow(ch_family.oak)
            data_output_ch = data_output_ch.mix(oak_workflow.out.data_output)
            ch_versions = ch_versions.mix(oak_workflow.out.versions)
            ch_vendor_results  = ch_vendor_results.mix(oak_workflow.out.vendor_stats.map { meta, f -> ['cellranger', meta, f] })
            ch_vendor_matrices = ch_vendor_matrices.mix(oak_workflow.out.vendor_matrix.map { meta, m -> ['cellranger', meta, m] })
        }

        if ('sciRNAseq3' in families) {
            def protocol = Protocols.ofFamily(protocols, 'sciRNAseq3')[0]
            if (!whitelist_of[protocol].tokens) {
                error("sci-rocket demultiplexes on the barcodes in ${whitelist_of[protocol].param}, which is not set.")
            }
            sciRNAseq3_nogather_workflow(ch_family.sciRNAseq3, whitelistOf(ch_wl_given, protocol), protocol)
            data_output_ch = data_output_ch.mix(sciRNAseq3_nogather_workflow.out.data_output)
            // Each sample is mapped against its own lists from sci-rocket
            ch_wl_own_sample = ch_wl_own_sample.mix(sciRNAseq3_nogather_workflow.out.bc_whitelist)
            ch_versions = ch_versions.mix(sciRNAseq3_nogather_workflow.out.versions)
        }

        if ('marsseq' in families) {
            // MARS-seq has no barcode whitelist. STARsolo takes the barcodes the read rebuild saw
            // instead, which it counts as it would without a list, but without a list STAR
            // crashes in Velocyto counting. A given whitelist is used as it is; without the
            // rebuild there is no list, and STARsolo runs with '--soloCBwhitelist None'.
            marsseq_workflow(ch_family.marsseq)
            data_output_ch = data_output_ch.mix(marsseq_workflow.out.data_output)
            if (params.perform_demultiplexing) {
                def generated = Protocols.ofFamily(protocols, 'marsseq').findAll { protocol -> !whitelist_of[protocol].tokens }
                own_whitelist_protocols.addAll(generated)
                ch_wl_own_sample = ch_wl_own_sample.mix(
                    marsseq_workflow.out.barcodes
                        .filter { meta, _list -> meta.protocol in generated }
                        .map { meta, list -> [meta.id, [list]] }
                )
            }
            ch_versions = ch_versions.mix(marsseq_workflow.out.versions)
        }

        if ('dropseq' in families) {
            // Drop-seq has no barcode whitelist either: its barcodes are random. As for MARS-seq,
            // STARsolo takes the list of every barcode DROPSEQ_BARCODES wrote, which it counts as
            // it would without a list, so Velocyto runs. A given whitelist is used as it is;
            // without the step there is no list, and STARsolo runs with '--soloCBwhitelist None'.
            dropseq_workflow(ch_family.dropseq)
            data_output_ch = data_output_ch.mix(dropseq_workflow.out.data_output)
            if (params.perform_demultiplexing) {
                def generated = Protocols.ofFamily(protocols, 'dropseq').findAll { protocol -> !whitelist_of[protocol].tokens }
                own_whitelist_protocols.addAll(generated)
                ch_wl_own_sample = ch_wl_own_sample.mix(
                    dropseq_workflow.out.barcodes
                        .filter { meta, _list -> meta.protocol in generated }
                        .map { meta, list -> [meta.id, [list]] }
                )
            }
            ch_versions = ch_versions.mix(dropseq_workflow.out.versions)
            ch_vendor_results  = ch_vendor_results.mix(dropseq_workflow.out.vendor_stats.map { meta, f -> ['dropseqtools', meta, f] })
            ch_vendor_matrices = ch_vendor_matrices.mix(dropseq_workflow.out.vendor_matrix.map { meta, m -> ['dropseqtools', meta, m] })
        }

        if ('scalebio' in families) {
            def protocol = Protocols.ofFamily(protocols, 'scalebio')[0]
            if (!whitelist_of[protocol].tokens) {
                error("ScaleBio corrects every barcode against its list: set ${whitelist_of[protocol].param} to the barcode lists, one per segment in segment order (see docs/PROTOCOLS_AND_WHITELISTS.md).")
            }
            // The unmerged reads: SCALEBIO_DEMUX reads each library once per lane
            scalebio_workflow(ch_merge.scalebio, whitelistOf(ch_wl_given, protocol), protocol)
            data_output_ch = data_output_ch.mix(scalebio_workflow.out.data_output)
            // The canonical barcodes SCALEBIO_DEMUX writes into the synthetic barcode read
            ch_mapper_wl = ch_mapper_wl.mix(scalebio_workflow.out.bc_whitelist.map { files -> [protocol, files] })
            ch_versions = ch_versions.mix(scalebio_workflow.out.versions)
        }

        if ('seqspec' in families) {
            def protocol = 'seqspec'
            def whitelist_tokens = whitelist_of[protocol].tokens
            def whitelist_param  = whitelist_of[protocol].param
            if (!params.seqspec_file || !file(params.seqspec_file).exists()) {
                error("protocol 'seqspec' reads the read layout from 'seqspec_file', which is ${params.seqspec_file ? "'${params.seqspec_file}' and does not exist" : 'not set'}.")
            }
            // The layout is read once, before any index is built, so a spec the mappers cannot
            // use stops the run here. The remote onlists are downloaded only when they are used.
            def seqspec_path = file(params.seqspec_file, checkIfExists: true)
            SEQSPEC_LAYOUT(seqspec_path, !whitelist_tokens)
            seqspec_layout_ch = SEQSPEC_LAYOUT.out.layout
            ch_versions = ch_versions.mix(SEQSPEC_LAYOUT.out.versions)

            seqspec_workflow(ch_family.seqspec)
            data_output_ch = data_output_ch.mix(seqspec_workflow.out.data_output)
            ch_versions = ch_versions.mix(seqspec_workflow.out.versions)

            def seqspec_wl
            if (whitelist_tokens) {
                log.info "protocol 'seqspec': barcode whitelist(s) from ${whitelist_param}; the seqspec file's onlists are not used"
                seqspec_wl = whitelistOf(ch_wl_given, protocol)
            } else {
                // The spec's onlists, one per barcode region in read order: remote ones as
                // SEQSPEC_LAYOUT downloaded them, local ones read relative to the spec's folder
                def spec_dir = seqspec_path.parent
                def ch_fetched = SEQSPEC_LAYOUT.out.onlist_files
                    .map { files -> [[files].flatten()] }
                    .ifEmpty([[]])
                seqspec_wl = SEQSPEC_LAYOUT.out.onlists
                    .combine(ch_fetched)
                    .map { tsv, fetched ->
                        def rows = tsv.readLines().findAll { line -> line.trim() }.collect { line -> line.split('\t', -1) as List }
                        def without = rows.findAll { row -> !row[3] }
                        if (without.size() == rows.size() && rows.size() == 1) {
                            log.warn "protocol 'seqspec': the barcode region has no onlist in the seqspec file and ${whitelist_param} is not set, so STARsolo runs without a whitelist, the barcode check is skipped and alevin-fry uses its knee."
                            return []
                        }
                        if (without) {
                            error("protocol 'seqspec': barcode region(s) ${without.collect { row -> row[1] }.join(', ')} have no onlist in '${params.seqspec_file}'. Set ${whitelist_param} to the whitelists, one per barcode region in read order.")
                        }
                        def lists = rows.collect { row ->
                            def onlist = row[2] == 'local'
                                ? spec_dir.resolve(row[3])
                                : fetched.find { f -> f.name == "onlist_${row[0]}.txt" }
                            if (!onlist || !onlist.exists()) {
                                error("protocol 'seqspec': the onlist of barcode region '${row[1]}' (${row[3]}) was not found${row[2] == 'local' ? " (local onlists are read relative to the seqspec file's folder, ${spec_dir})" : ''}.")
                            }
                            onlist
                        }
                        log.info "protocol 'seqspec': barcode whitelist(s) from the seqspec file's onlists: ${rows.collect { row -> row[3] }.join(', ')}"
                        lists
                    }
            }
            ch_mapper_wl = ch_mapper_wl.mix(seqspec_wl.map { files -> [protocol, files] })
        }

        // Every sample's whitelist, as [sample id, [files]]: its protocol's, or (sciRNAseq3,
        // MARS-seq and Drop-seq without a given one) its own. The mappers and the barcode check take each
        // sample's from here.
        def bc_whitelist_by_sample_ch = data_output_ch
            .filter { row -> !(row[0].protocol in own_whitelist_protocols) }
            .map { row -> [row[0].protocol, row[0].id] }
            .combine(ch_mapper_wl, by: 0)
            .map { _protocol, id, files -> [id, files] }
            .mix(ch_wl_own_sample)

        // Each vendor matrix with what translates its cell names into STARsolo's barcodes
        // (VendorPipelines.translatesCells): the sample's whitelist, one file per segment in
        // segment order, and split-pipe's well CSV ('bc_whitelist_parse_splitwells'). Both are
        // empty for a pipeline that names its cells by their barcode.
        def splitwells = params.bc_whitelist_parse_splitwells ? [file(params.bc_whitelist_parse_splitwells, checkIfExists: true)] : []
        def ch_matrix_by_names = ch_vendor_matrices.branch { row ->
            translated: VendorPipelines.translatesCells(row[0])
            as_barcodes: true
        }
        def ch_vendor_matrices_out = ch_matrix_by_names.as_barcodes
            .map { pipeline, meta, matrix -> [pipeline, meta, matrix, [], []] }
            .mix(
                ch_matrix_by_names.translated
                    .map { pipeline, meta, matrix -> [meta.id, pipeline, meta, matrix] }
                    .combine(bc_whitelist_by_sample_ch, by: 0)
                    .map { _id, pipeline, meta, matrix, wl -> [pipeline, meta, matrix, wl, pipeline == 'splitpipe' ? splitwells : []] }
            )

    emit:
        merged_samplesheet = ch_merged
        data_output     = data_output_ch
        bc_whitelist_by_sample = bc_whitelist_by_sample_ch
        seqspec_layout  = seqspec_layout_ch
        vendor_results  = ch_vendor_results        // [pipeline, meta, file] the mapping statistics read
        vendor_matrices = ch_vendor_matrices_out   // [pipeline, meta, matrix, [whitelist], [wells]] compared with STARsolo's
        versions        = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// One protocol's given whitelist, as a value channel of its list of files
def whitelistOf(ch_wl_given, String protocol) {
    return ch_wl_given
        .filter { row -> row[0] == protocol }
        .map { row -> row[1] }
        .first()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
