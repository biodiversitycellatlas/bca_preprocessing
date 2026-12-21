# Custom Configuration Variables


Within each custom configuration file the following variables can be defined:

## Table of Contents

1. [Base Variables](#base-variables) (and [How paths are resolved](#how-paths-are-resolved), [Added rRNA reference](#added-rrna-reference))
2. [STAR Variables](#star-variables) (and [STARsolo multi-gene reads](#starsolo-multi-gene-reads))
3. [Alevin-fry Variables](#alevin-fry-variables)
4. [Barcode check](#barcode-check)
5. [Mapping-rate check](#mapping-rate-check)
6. [FeatureCounts Variables](#featurecounts-variables)
7. [Cell calling](#cell-calling)
8. [Gene Extension Variables](#gene-extension-variables)
9. [Taxonomic-classification Variables](#taxonomic-classification-variables)
10. [Filtering Variables](#filtering-variables)
11. [Metacells and the filtering report](#metacells-and-the-filtering-report)
12. [External Pipeline Variables](#external-pipeline-variables)
13. [Execution Reports](#execution-reports)

---


## Base Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `input`                | __Required__      | Path to the samplesheet, see [Samplesheet](SAMPLESHEET.md). |
| `outdir`               | __Required__      | Path to the results/output directory; created if missing. |
| `bc_whitelist`         | __Required__      | Path or link to the barcode whitelist file(s), multiple ones separated by whitespace. If links are given, they are automatically downloaded (and unzipped if applicable) for any protocol. Not used by `"marsseq_v1"`/`"marsseq_v2"`, which run without a whitelist. `"dropseq"` has none either and runs without one unless it is given. In a configuration or params file it can also be a map from protocol to whitelist(s), e.g. `['10xv3': "a.txt", 'splitseq_v1': "bc1.txt bc2.txt bc3.txt"]`; a samplesheet with several protocols needs the map. See [Several protocols in one run](SAMPLESHEET.md#several-protocols-in-one-run). |
| `protocol`              | __Required__     | Required unless the samplesheet has a `protocol` column, which gives each sample its own (see [Several protocols in one run](SAMPLESHEET.md#several-protocols-in-one-run)). Specifies the sequencing technology used (must be one of the following: `"oak_v1"`, `"10xv2"`, `"10xv3"`, `"10xv4"`, `"parse_biosciences_WT_mini"` or `"parse_biosciences_WT"`, `"splitseq_v1"`, `"bd_rhapsody_v1"`, `"bd_rhapsody_enhancedbeads"`, `"sciRNAseq3"`, `"marsseq_v1"`, `"marsseq_v2"`, `"dropseq"`, `"scalebio_quantum_rna"`, `"scalebio_rna_v1_1"` or `"seqspec"`). |
| `ref_fasta`            | __Required__      | Path to the genome FASTA file used for mapping reads. |
| `ref_gtf`              | __Required__      | Path to the GTF/GFF file formatted for STARsolo. |
| `ref_fasta_addfeature` | Optional          | Extra sequences appended to `ref_fasta` for mapping, e.g. a consensus rDNA unit missing from the assembly. Every read on them counts as rRNA. Records that copy sequence already in `ref_fasta` are dropped. See [Added rRNA reference](#added-rrna-reference). |
| `ref_gtf_addfeature`   | Optional          | rRNA loci, e.g. Rfam hits, counted in the read-level rRNA metrics only. They are not added to the mapping annotation. See [Added rRNA reference](#added-rrna-reference). |
| `ref_gtf_alt`          | Optional          | **Deprecated, no effect.** The Cell Ranger and split-pipe references are built from `ref_gtf`, like the STARsolo one. Setting it logs a warning. |
| `run_method`             | Optional          | Method of running the pre-processing pipeline, demonstrated in the [pipeline diagram](../img/Preprocs_Pipeline.png), one of `"standard"`, `"geneext_only"`, `"external_pipeline_only"` or `"post_mapping"`. Default is set to `"standard"`. `"post_mapping"` picks a finished run up at the point mapping ended and redoes everything after it. |
| `previous_outdir`      | Optional          | Only used with `run_method = "post_mapping"`: the results directory the published mapping results are read back from. Defaults to `outdir`, i.e. re-running in place. |
| `mapping_software`     | Optional          | Software used to map reads (must be one of the following: `"starsolo"`, `"alevin"`, `"both"/"alevin_starsolo"` or `"alevin_subsampled_starsolo"`). Default set to `"starsolo"`. |
| `cellfilter_method`    | Optional          | How cells are called: `"star_solocellfilter"` (each mapper's own cell filter: STARsolo's `--soloCellFilter`, alevin-fry's knee), `"second_derivative"`, `"manual_cutoff"` or `"published_barcodes"`. Default set to `"second_derivative"`. The second and third apply to both mappers: they filter the count matrix on a UMI cutoff and recompute every cell-dependent statistic in the report on the retained cells, differing only in where that cutoff comes from. `"published_barcodes"` keeps the cells of a list per sample instead. See [Cell calling](#cell-calling). |
| `perform_demultiplexing` | Optional        | Boolean flag to enable or disable demultiplexing of the FASTQ files, where applicable. Default is `true`. sci-RNA-seq3 cannot run without it: `false` stops the run. |
| `perform_trimming`     | Optional          | Boolean flag to enable or disable trimming of adapters and low-quality bases with fastp, where applicable (sci-RNA-seq3 and seqspec). Unset, the protocol's default applies: on for sci-RNA-seq3, off for seqspec. |
| `oak_demux_max_mismatches` | Optional      | (OAK only) Mismatches allowed between an index read and the aliquot's i5/i7 barcode. Default is `1` (set in `conf/seqtech_parameters.config`). |
| `marsseq_read1_design` | Optional        | (MARS-seq only) Layout of read 1 for `MARSSEQ_BUILD_READS`, e.g. `"5I4BM"`. A last segment without a length takes the rest of the read. Default is the protocol's, `"5I4BM"` (set in `conf/seqtech_parameters.config`). See [MARS-seq](PROTOCOLS_AND_WHITELISTS.md#mars-seq). |
| `marsseq_read2_design` | Optional        | (MARS-seq only) Layout of read 2, e.g. `"7W8R"`; bases after the last segment are ignored. Default is the protocol's: `"6W4R"` (`marsseq_v1`), `"7W8R"` (`marsseq_v2`). |
| `marsseq_min_cdna_length` | Optional     | (MARS-seq only) Shortest mapping region kept when the read 1 design ends open-ended; shorter pairs are dropped. Default is `25`. |
| `dropseq_repair_synthesis` | Optional    | (Drop-seq only) Repair bead synthesis errors in `DROPSEQ_BARCODES`: barcodes whose UMIs end in a fixed T lose their last base and merge on the other 11, and barcodes with another fixed UMI base are dropped. `false` only trims and quality-masks read 1. Default is `true`. See [Drop-seq](PROTOCOLS_AND_WHITELISTS.md#drop-seq). |
| `dropseq_min_barcode_quality` | Optional | (Drop-seq only) Reads with a cell barcode or UMI base below this Phred quality, or an N, are not counted. Default is `10`. |
| `dropseq_synthesis_num_barcodes` | Optional | (Drop-seq only) How many barcodes, by reads, are judged for synthesis errors. Default is twice the sample's `expected_cells`. |
| `dropseq_synthesis_min_umis` | Optional  | (Drop-seq only) Barcodes with fewer distinct UMIs are not judged. Default is `20`. |
| `dropseq_umi_bias` | Optional          | (Drop-seq only) Share of a barcode's UMIs with one base at a position for that position to count as fixed. Default is `0.8`. |
| `bc_whitelist_parse_splitwells` | Required (Parse) | (Parse Biosciences only) split-pipe's round-1 CSV (`bci,sequence,uid,well,stype`), e.g. `bc_data_n26_R1_v3_4.csv`. It tells which well each round-1 barcode belongs to, for the built-in demultiplexing and for `parse_collapse_bc1`. Not needed when both are off. |
| `parse_collapse_bc1`   | Optional          | (Parse Biosciences only) Rewrite each read's round-1 barcode to its well's oligo-dT barcode before mapping, so the oligo-dT, random-hexamer and targeted reads of a cell are counted as one cell. Without it, every cell is split over two or more barcodes. Default is `true`. See [Parse Biosciences](PROTOCOLS_AND_WHITELISTS.md#parse-biosciences). |
| `splitseq_wells`       | Optional          | (SPLiT-seq only) A round-1 well CSV (`bci,sequence,uid,well,stype`) for the RT-well demultiplexing and `splitseq_collapse_bc1`. Unset, it is derived from the 96 barcodes of `bc_whitelist`: barcodes *i* (oligo-dT) and *i*+48 (random hexamer) share well *i*, `A1`-`D12`. See [SPLiT-seq](PROTOCOLS_AND_WHITELISTS.md#split-seq). |
| `splitseq_collapse_bc1` | Optional         | (SPLiT-seq only) Rewrite each read's round-1 barcode to its well's oligo-dT barcode before mapping, so the oligo-dT and random-hexamer reads of a cell are counted as one cell. Default is `true`. |
| `scalebio_max_mismatches` | Optional       | (ScaleBio only) Substitutions corrected per barcode (0-2). Default is `1` (set in `conf/seqtech_parameters.config`). See [ScaleBio](PROTOCOLS_AND_WHITELISTS.md#scalebio). |
| `scalebio_i5_revcomp`  | Optional          | (ScaleBio only) Whether I2 holds the PCR (i5) index reverse-complemented: `"auto"` (decided per lane from its first 200,000 reads), `"true"` or `"false"`. Default is `"auto"`. |
| `scalebio_write_unassigned` | Optional     | (ScaleBio only) Also write the reads with valid barcodes whose RT/PCR wells belong to no sample, to `demultiplex/scalebio/<library>/`. Default is `false`. |
| `scalebio_ultima_tags` | Optional          | (ScaleBio, Ultima CRAMs) The SAM tag of each barcode, as `segment=TAG[:START],...`; START is where the barcode begins in the value, after a constant linker. Unset uses the protocol's (QuantumScale: `pcr=RG,bead1=b1,bead2=b2:4,bead3=b3:4,rt=b4`). |
| `scalebio_ultima_umi`  | Optional          | (ScaleBio, Ultima CRAMs) Where the UMI is: `tag:XX` (a SAM tag) or `seq:START:LENGTH` (its place in the read, 0-based, cut from the cDNA). Unset uses the protocol's (QuantumScale: `tag:UM`). |
| `cram_type`            | Optional          | What the samplesheet's `cram` files hold: `"illumina"` (read pairs, index reads in the BC/QT tags; any protocol, converted to FASTQ) or `"ultima"` (ScaleBio barcodes in Ultima trimmer tags). Default is `"illumina"`. See [CRAM input](SAMPLESHEET.md#cram-input). |
| `cram_reference`       | Optional          | FASTA the `cram` files were compressed against. Unaligned CRAMs need none. |
| `cram_index_format`    | Optional          | How the index reads are read from a CRAM's BC tag (`samtools fastq --index-format`), e.g. `"i8i8"` for two indices joined without a separator. Default `"auto"` counts the indices by their separator. |
| `seqspec_file`         | Optional          | Path to the seqspec file, for `protocol = "seqspec"`. The barcode and UMI positions of STARsolo and alevin-fry are derived from it, and its barcode onlists are the whitelists when `bc_whitelist` is unset. See [seqspec](PROTOCOLS_AND_WHITELISTS.md#seqspec). |
| `subsample_nreads`     | Optional          | The size (number of reads) of the subset used to map to STARsolo, in case the parameter `mapping_software = alevin_subsampled_starsolo`. Default set to `100000000` reads. |
| `alevin_usa_counts`    | Optional          | Which of alevin-fry's USA blocks are summed into each gene's count before ambient-RNA removal and doublet detection: `"SUA"` (spliced + unspliced + ambiguous), `"SA"`, `"S"`, `"UA"` or `"U"`. Default set to `"SUA"`. See [USA counts](#usa-counts). |
| `salmon_index_k`       | Optional          | k-mer length of the salmon index alevin-fry maps against, odd, 15 to 31. Unset uses the protocol's value: 23 for ScaleBio, else 31. See [alevin-fry settings](#alevin-fry-variables). |
| `alevin_resolution`    | Optional          | alevin-fry's UMI resolution: `"cr-like"` discards UMIs that stay ambiguous between genes, as Cell Ranger and STARsolo with `star_soloMultiMappers = "Unique"` do; `"cr-like-em"` splits them between the genes by expectation-maximisation, giving fractional counts, the counterpart of STARsolo's default `"EM"`. Default set to `"cr-like-em"`. See [alevin-fry settings](#alevin-fry-variables). |
| `perform_velocity`     | Optional          | Boolean flag to additionally produce intronic counts for RNA velocity: STARsolo's `Velocyto` feature (spliced/unspliced/ambiguous) and alevin-fry's unspliced block, plus a velocity-ready `.h5ad` per mapper. Default is `true`. See [RNA velocity](#rna-velocity). |
| `validate_params`      | Optional          | Check every parameter and the samplesheet against `nextflow_schema.json` and `assets/schema_input.json` before anything runs: types, allowed values, and that given input files and directories exist. Default is `true`; set `false` to skip it. |


### How paths are resolved

- **Parameters** (`input`, `outdir`, `ref_fasta`, `ref_gtf`, `bc_whitelist`, `star_index`, ...): a relative path is read from the directory `nextflow run` is launched from. Use absolute paths, or build them in the config from `${projectDir}` (the pipeline's folder) or `${launchDir}`, so a config works from any launch directory.
- **FASTQs (and CRAMs) in the samplesheet**: a relative path is read from the samplesheet's own folder, so a samplesheet can sit next to its data. Samplesheets written for older versions, with paths relative to the launch directory, still work: such a path is used when it is not found next to the samplesheet, with a warning. Globs (e.g. `name_I*` in `fastq_indices`) are expanded.
- Absolute paths and cloud URIs (`s3://`, `gs://`, `az://`) are used as they are; in the samplesheet, `~/` is expanded to the home directory. Every input file is staged into the tasks, so it does not have to be visible at the same path on the compute nodes. The exceptions are the external installations (`rhapsody_installation`, `splitpipe_demultiplex_script`, `splitpipe_conda_env`) and the Kraken database, which are used where they are.
- A given path that does not exist stops the run before anything is scheduled. A FASTQ named in the samplesheet but missing does too, except with `run_method = "post_mapping"`, which reads only the sample names.


### Added rRNA reference

`ref_fasta_addfeature` and `ref_gtf_addfeature` add rRNA to the read-level rRNA metrics
(`rRNA_mtDNA/`). Neither changes the count matrices. `PREPARE_ADDFEATURE` checks them against
`ref_fasta` first, and writes `genome/rrna_regions.tsv` and `genome/addfeature_report.tsv`.

- **`ref_gtf_addfeature`**: rRNA loci, as GTF rows of any feature type (`gene` rows from Rfam
  are fine), on contigs of `ref_fasta` or `ref_fasta_addfeature`. Every read overlapping a locus
  counts as rRNA. The rows are not added to the mapping annotation, so neither mapper counts them as genes, leaving the rRNA biotypes out, and rRNA is measured as a read fraction instead. Rows on a contig of
  neither FASTA are ignored, with a warning.
- **`ref_fasta_addfeature`**: sequences appended to the genome for mapping. Every read on one
  of them counts as rRNA, over its whole length. A record that copies sequence already in the
  reference is dropped, because two copies of a locus turn every read on it into a
  multimapper. A record counts as a copy when it is identical to:
  - a `ref_fasta` contig;
  - an earlier added record;
  - the locus of the `ref_gtf_addfeature` row whose `gene_id` or `transcript_id` is the
    record's name, reverse-complemented on the minus strand.

  A record with the name of a `ref_fasta` contig but a different sequence stops the run.

**Rfam annotations of the assembly.** When the rRNA sequences were cut out of the same
assembly, as with Rfam annotations of the genome, set only `ref_gtf_addfeature`. Use
`ref_fasta_addfeature` for sequence the assembly lacks, such as a consensus rDNA unit of a
collapsed rDNA array.

**Copies that are not detected.** A copy is only detected when it matches a whole contig, an
earlier added record, or a locus named after it. A consensus unit that is also partly present
in the assembly under another name is not detected. Check new sequence against the assembly
(BLAST or minimap2) before adding it.

**Reading the metric.**
- An rRNA locus can overlap the exon of another gene. Reads there count as rRNA in the metrics
  and as that gene in the matrix, so the rRNA percentage is an upper bound.
- Rfam's bacterial and archaeal models also hit mitochondrial rRNA, nuclear copies of it, and
  contaminant contigs; all of them count as rRNA. `rrna_regions.tsv` lists every region counted.
- A locus on a `mt_contig` makes its reads both mtDNA and rRNA reads.



## STAR Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `star_index`           | Optional          | Path to the pre-generated STAR index. By default the STAR index is created within the pipeline.|
| `star_genomeSAindexNbases` | Optional         | Lenght of the SA pre-indexing string in STAR. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_genomeSAsparseD`    | Optional       | Suffix array sparsity in STAR.  See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_genomeChrBinNbits` | Optional     | log2 of the bin size STAR stores the genome in when it builds the index; every sequence takes a whole number of bins. Default `null`, which derives it as min(18, log2(max(genome length / number of sequences, read length))), as the STAR manual recommends. |
| `star_solocellfilter`  | Optional          | Cell filtering type and parameters used by STAR. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file.|
| `star_soloFeatures`    | Optional         | Genomic features for which the UMI counts per Cell Barcode are collected. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. `Velocyto` is appended automatically when `perform_velocity = true`, so it does not need to be listed here; see [RNA velocity](#rna-velocity). |
| `star_outFilterScoreMin` | Optional       | Alignment will be output only if its score is higher than or equal to this value normalized by read length. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_outSAMunmapped`     | Optional      | Output of unmapped reads in the SAM format. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_outSAMattributes` | Optional        | String of desired SAM attributes. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_generateBAM`      | Optional        | Boolean to determine if a BAM file should be generated. Will automatically adjust the star_outSAMattributes. Default is set to `true`. |
| `star_soloTypestring` | Optional          | String of defining soloType and barcode structure. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. With `protocol = "seqspec"`, derived from the seqspec file when unset. |
| `star_soloCBmatchWLtype` | Optional       | Type of matching the cell barcodes to the barcode whiteList. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. A split-barcode seqspec layout (`CB_UMI_Complex`) uses `1MM` when unset. |
| `star_soloUMIfiltering` | Optional        | Type of UMI filtering. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_soloMultiMappers` | Optional        | Counting method for reads mapping to multiple genes, and so which STARsolo matrix the pipeline analyses: `"Unique"` drops them (`raw/matrix.mtx.gz`); `"EM"`, `"Uniform"`, `"PropUnique"` or `"Rescue"` adds them to the unique counts (`raw/UniqueAndMult-<type>.mtx.gz`, fractional counts). With several types listed, the first one other than `Unique` is analysed. The protocols default to `"EM"`, except ScaleBio, which defaults to `"PropUnique"` as ScaleBio's own pipeline does (see [protocol-specific defaults](../conf/seqtech_parameters.config)). See [STARsolo multi-gene reads](#starsolo-multi-gene-reads). |
| `star_soloUMIdedup` | Optional         | Type of UMI deduplication algorithm. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_clipAdapterType` | Optional         | Type of adapter clipping. See [protocol-specific defaults](../conf/seqtech_parameters.config) set in the seqtech_paramaters.config file. |
| `star_soloStrand`      | Optional         | Strand of the reads relative to the gene: `"Forward"`, `"Reverse"` or `"Unstranded"`. alevin-fry and the antisense metrics follow it. Default `null`: `"Forward"`, or `"Reverse"` for samples read from Ultima CRAMs (`cram_type = "ultima"`), whose reads are antisense. |
| `star_extraargs`       | Optional         | Further STAR options, as one string, for example `"--outFilterMismatchNmax 5"`. They are added to the protocol's own (see [protocol-specific defaults](../conf/seqtech_parameters.config)). An option given here replaces the protocol's option of the same name, in its extra options or in its read layout (`star_soloTypestring`, or the layout of a seqspec file); the protocol's other options stay. To undo one of the protocol's options, give it here with STAR's default value. Options the pipeline sets through parameters of their own (e.g. `--outFilterScoreMin`, `--soloStrand`, `--soloCBmatchWLtype`) cannot be given here: the run stops at startup and names the parameter to use. |
| `star_limitBAMsortRAM` | Optional         | STAR's own ceiling on the BAM sort buffer, in bytes. Default `0`, which makes the pipeline derive it from `task.memory` minus the resident genome index. Set a number only to pin it, e.g. to the figure a STAR error asks for. Note this is *not* the scheduler allocation — see [Resource Tuning](RESOURCE_TUNING.md). |
| `star_limitGenomeGenerateRAM` | Optional  | STAR's own ceiling for index construction, in bytes. Default `null`, which derives it from `task.memory`. A pinned value neither grows with a larger resource tier nor shrinks with a smaller one. |


### STARsolo multi-gene reads

A multi-gene read aligns equally well to two or more genes. It either maps uniquely to a
spot where genes overlap, or maps to several loci that belong to different genes
(paralogues, duplicated genes, multi-copy arrays). Cell Ranger, and STARsolo with
`"Unique"`, discard them. With a multi-gene type, STARsolo adds them to the unique counts:
`"EM"` distributes each such UMI among its genes by maximum likelihood over the other UMIs
of the same cell (Kaminow et al. 2021). `"PropUnique"`, the ScaleBio default, distributes
it in proportion to the unique counts those genes have in the cell, and evenly when none
has any. Either way one UMI is distributed in full, so the UMIs per cell, and with them
the cells called, do not depend on the method; the counts per gene do. STAR always writes
the unique counts to `raw/matrix.mtx.gz`; `raw/UniqueAndMult-<type>.mtx.gz` holds the unique plus
the multi-gene counts, and is the matrix the pipeline analyses whenever
`star_soloMultiMappers` lists such a type. The file names below are those of `"EM"`; with
another type its name takes the place of `EM`:

- **Cell calling.** With `second_derivative` or `manual_cutoff`, the cutoff is read off a
  curve derived from that matrix, `filtered_secondderiv/<id>_EM_UMIperCellSorted.txt`
  (STAR's own `UMIperCellSorted.txt` counts unique-gene UMIs only; with `"Unique"` the curve
  is derived from `matrix.mtx.gz` as `<id>_Unique_UMIperCellSorted.txt`), and filters it; the
  filtered matrix is written as `filtered_secondderiv/filtered/matrix.mtx.gz`. With
  `star_solocellfilter`, STAR's own cells are kept (STAR calls them on unique counts), and
  the multi-gene matrix is subset to them in `GeneFull_Ex50pAS/filtered_UniqueAndMult-EM/`;
  STAR's own `filtered/` keeps the unique matrix. The dashboard's median UMIs, median genes
  and genes detected are those of the subset matrix
  (`GeneFull_Ex50pAS/<id>_UniqueAndMult-EM_statistics.json`); the cells, the cutoff and the
  read-level statistics stay STAR's.
- **Downstream.** CellSweep, doublet detection, the `.h5ad` files and Metacell2 receive the
  multi-gene counts. They are fractional: `X` is a float matrix, and Metacell2 rounds them
  for its grouping only. A gene counts as *detected* in a cell from one UMI on, so the
  small fractions EM spreads over a gene's paralogues are not counted as genes.
- **Unchanged.** `Summary.csv` (STAR's own statistics), the read-level statistics from
  `CellReads.stats` (sequencing saturation, fraction of reads in cells) and the Velocyto
  matrices count unique-gene reads only.


## Alevin-fry Variables

alevin-fry is set up to count the same molecules as the default STARsolo run, following
the alevin-fry documentation where it gives a recommendation. Settings marked *fixed* are
not configurable. Geometries use salmon's custom syntax, `"<read>[<ranges>]"`: 1-based
inclusive ranges, concatenated in the order listed. Read `1` is the CB/UMI FASTQ and read
`2` the cDNA FASTQ, whichever of R1/R2 carries the cDNA.

| Variable | Default | Description |
|----------|---------|-------------|
| `alevin_bc_geometry` | [protocol-specific](../conf/seqtech_parameters.config); `seqspec`: from the seqspec file | Position(s) of the cell barcode, e.g. `"1[1-16]"` or `"1[1-9,14-22,27-35]"`. |
| `alevin_umi_geometry` | [protocol-specific](../conf/seqtech_parameters.config); `seqspec`: from the seqspec file | Position of the UMI, e.g. `"1[17-28]"`. |
| `alevin_read_geometry` | `"2[1-end]"` (every built-in protocol); `seqspec`: from the seqspec file | Position of the biological sequence. |
| `alevin_resolution` | `"cr-like-em"` | `"cr-like"` is Cell Ranger's rule (STARsolo's `"Unique"`): a UMI ambiguous between genes is discarded. `"cr-like-em"` splits it by EM instead, the counterpart of STARsolo's default `"EM"`. |
| `salmon_index_k` | [protocol-specific](../conf/seqtech_parameters.config): 23 for ScaleBio, else 31 | k-mer length of the salmon index (`salmon index -k`), odd, 15 to 31. salmon cannot map a read shorter than k. |
| `alevin_usa_counts` | `"SUA"` | Which spliced/unspliced/ambiguous blocks are summed into each gene's count. See [USA counts](#usa-counts). |
| Orientation | *fixed*, follows `star_soloStrand` | `generate-permit-list -d`: `Forward` → `fw`, `Reverse` → `rc`, `Unstranded` → `both`. Both mappers count the same strand; `GeneFull_Ex50pAS` leaves antisense reads out too. |
| Permit list | *fixed*, follows `cellfilter_method` | `--unfiltered-pl`, `--min-reads 1` | Every whitelisted barcode with a read is kept, a raw matrix like STARsolo's `raw`, for the pipeline's own cell call, so the ambient-RNA step sees the same empty droplets (alevin-fry's default is 10 reads). sciRNAseq3 and ScaleBio QuantumScale, whose barcodes are corrected before mapping, take the barcodes that occur in the reads instead, without a cap. Falls back to alevin-fry's knee (`-k`) with no whitelist (MARS-seq), with `cellfilter_method = "star_solocellfilter"`, or when a multi-part whitelist expands to more than 10 million barcodes. The task log says which permit list was used and why. |
| Multi-segment barcodes (Parse, BD Rhapsody, sci-RNA-seq3) | *fixed*, from `bc_whitelist` | Every combination of the per-segment whitelist files, joined in segment order. alevin-fry corrects the joined barcode as a whole: one edit over the whole barcode, where STARsolo allows one mismatch per segment. |


### USA counts

alevin-fry runs in USA mode: `quants_mat.mtx` holds each gene three times, in three equal
blocks — spliced (S, bare gene ID), unspliced (`<gene>-U`) and ambiguous (`<gene>-A`). Left
as is, every gene would reach ambient-RNA removal and doublet detection as three correlated
features, distorting their highly-variable-gene selection and PCA. The pipeline therefore
splits the blocks by position (as pyroe and simpleaf do, so gene IDs ending in `-A` or `-U`
are safe; any other layout stops the run) and sums the ones chosen by `alevin_usa_counts`
into one column per gene. The result is published under
`mapping_alevin/<sample>/gene_level_matrix/`.

| Value   | Counts                          | STARsolo counterpart  | When to use |
|---------|---------------------------------|-----------------------|-------------|
| `"SUA"` (default) | spliced + unspliced + ambiguous | `GeneFull_Ex50pAS` | **The only setting comparable with STARsolo**, whose analysed matrix is fixed to `GeneFull_Ex50pAS` (exons *and* introns). Introns are counted for single-cell and single-nucleus data alike, as Cell Ranger now does by default |
| `"SA"`  | spliced + ambiguous             | `Gene`                | The conventional exonic count (as in `fishpond::loadFry`), when wanted for its own sake; it no longer lines up with STARsolo. It, not `"S"`, is the counterpart of `Gene`, because A holds reads that fit an exon and its neighbouring intron's flank equally well, mostly exonic |
| `"S"`   | spliced only                    | --                    | Strictly spliced counts, with the same caveat as `"SA"` |
| `"UA"`  | unspliced + ambiguous           | --                    | Rarely: it makes unspliced counts the matrix every downstream step and statistic runs on. For velocity, set `perform_velocity = true` instead, which publishes the unspliced block *alongside* the main matrix; see [RNA velocity](#rna-velocity) |
| `"U"`   | unspliced only                  | `Velocyto/` unspliced | As `"UA"` |

**Consistency with cell calling.** With `"second_derivative"`, the per-cell UMI totals the
cutoff is derived from and the alevin statistics the report shows against it (cells, median
UMIs and genes per cell, total genes detected) count the same blocks, so a cutoff of *n* UMIs
means *n* UMIs of the analysed kind. With `"star_solocellfilter"` the report shows
alevin-fry's own `quant.json` and `cell_meta.tsv` numbers instead, which will not match the
analysed matrix under a non-default `alevin_usa_counts`.



## Barcode check

The mapping rate does not depend on the barcodes. With the whitelist of another kit version, a wrong `protocol`, whitelist files in the wrong order or the cDNA and barcode reads swapped, the cDNA maps as well as ever and the run ends hours later with an almost empty matrix. Before anything is mapped, the pipeline therefore matches the barcodes of every sample against the whitelist, and cancels a sample whose barcodes do not match.

| Variable                   | Required/Optional | Description |
|----------------------------|-------------------|-------------|
| `skip_barcode_check`       | Optional          | Boolean flag to turn the check off, so that no sample is ever cancelled for its barcodes. Default is `false`. |
| `min_barcode_match`        | Optional          | Percentage of the checked reads whose barcode is on the whitelist, below which a sample is cancelled. `0` also disables the check. Default set to `10`, the share Cell Ranger expects for at least one chemistry. |
| `barcode_check_reads`      | Optional          | Number of reads checked per sample, from the start of the barcode FASTQ. Default set to `100000`. |
| `mapping_rate_action`      | Optional          | Shared with the [mapping-rate check](#mapping-rate-check): `"abort"` stops the whole pipeline, `"skip_sample"` drops only that sample. Default set to `"abort"`. |

**What is checked**

- `BARCODE_CHECK` reads the first `barcode_check_reads` reads of the barcode FASTQ the mappers get, so after any demultiplexing. It cuts each barcode segment at the positions of the protocol's STARsolo layout (`star_soloTypestring`, or the seqspec file) and matches it against its whitelist file.
- A read counts when every segment is on its list. Matching is exact, so the share is a few points below STARsolo's `Reads With Valid Barcodes`, which also counts barcodes corrected by one mismatch. Exact matching keeps a wrong and a right list far apart: a random 16-nt barcode matches a list of 6.8 million barcodes with one mismatch in about 8% of reads, but exactly in 0.2%.
- The length of the barcode read is compared with the layout. A read shorter than the layout fails. A read longer than barcode + UMI passes with a note for the single-segment layouts (for example 28 nt reads with the 26 nt layout of `10xv2`).
- Nothing is checked, and the sample goes on, for a protocol without a whitelist (MARS-seq, Drop-seq, or 10x without `bc_whitelist`), for a custom `star_soloTypestring` whose positions are not counted from the read start, when the number of whitelist files differs from the number of barcode segments, and for a sample with fewer than 1,000 reads.

**Shares measured on real reads.** The default threshold sits between the two groups:

| Reads | Whitelist | Reads on the whitelist |
|-------|-----------|------------------------|
| 10x v3 example (2,375 reads) | 10x v3 (`3M-february-2018`) | 87.1% |
| 10x v3 example | 10x v2 (`737K-august-2016`) | 0.4% |
| 10x v3 example | 10x v3, reverse-complemented | 0.0% |
| Fly 10x v3, first 100,000 of 30 million reads | 10x v3 | 96.9% (whole run: 97.1%) |
| Fly 10x v3 | 10x v2 | 1.7% |
| Fly 10x v3, cDNA read given as barcode read | 10x v3 | 0.1% |
| Parse v3 | round 1, 2 and 3 lists | 81.2% |
| Parse v3 | the three lists in reverse order | 0.0% |
| Parse v3, mapped as `10xv3` | 10x v3 | 0.2% |

**What you see.** The task of a failing sample prints a `BARCODE CHECK FAILED` block in its log, which says what the reads show: barcodes that match as reverse complement, the segment that fails, a whitelist whose barcodes have another length than the segment, or a barcode read that is too short. The task itself does not fail; the pipeline acts on its verdict:

- with `mapping_rate_action = "abort"`, nothing is mapped until every sample is checked, and the pipeline stops with an error that names every failing sample;
- with `"skip_sample"`, a failing sample is dropped with a warning, which is repeated at the end of the run, and the other samples are mapped as soon as their own check passes.

Every sample's verdict is in `pipeline_info/barcode_check.tsv`, and the dashboard shows the share next to STARsolo's own `Reads With Valid Barcodes`.

**Limits**

- ScaleBio and sci-RNA-seq3 write a barcode read with corrected barcodes when they demultiplex, so the share at mapping is close to 100% whatever the lists are. A wrong list shows in the pass share of their demultiplexing.
- A wrong UMI length with the right barcode positions is not visible in the whitelist.
- `run_method = "post_mapping"` and `"external_pipeline_only"` do not map and are not checked.


## Mapping-rate check

A sample whose reads mostly fail to map (contamination, wrong species or reference, or a wrong protocol/barcode geometry) would otherwise spend hours in the mapper and then run every downstream step on almost nothing. The pipeline therefore cancels any sample that maps below `min_mapping_rate`.

| Variable                   | Required/Optional | Description |
|----------------------------|-------------------|-------------|
| `skip_mapping_rate_check`  | Optional          | Boolean flag to turn the check off, so that no sample is ever cancelled for a low mapping rate. Default is `false`. |
| `min_mapping_rate`         | Optional          | Percentage below which a sample is cancelled: *uniquely* mapped reads for STARsolo, mapped reads (`percent_mapped`) for salmon/alevin-fry. `0` also disables the check. Default set to `10`. |
| `mapping_rate_action`      | Optional          | What a failed check does: `"abort"` stops the whole pipeline, `"skip_sample"` drops only that sample (for every mapper) and lets the other samples finish. Also applies to the [barcode check](#barcode-check). Default set to `"abort"`. |
| `mapping_rate_check_reads` | Optional          | STARsolo only: check the rate from `Log.progress.out` while STAR is still mapping, once this many reads are processed. `0` checks only when STAR finishes. Default set to `20000000`. |
| `mapping_rate_poll_secs`   | Optional          | How often a running mapper is checked, in seconds. STAR refreshes `Log.progress.out` once a minute. Default set to `60`. |

**When the rate is checked**

- **STARsolo** writes its running statistics to `Log.progress.out` once a minute. After `mapping_rate_check_reads` reads have been processed, the "Mapped unique" percentage is checked and STAR is stopped straight away if it is below the threshold. Samples with fewer reads than that are checked from `Log.final.out` when STAR finishes.
- **Alevin-fry** has no progress file that can be parsed. Its rate is read from salmon's `aux_info/meta_info.json` as soon as `salmon alevin --justAlign` finishes, *before* the alevin-fry permit-list, collate and quant steps.

**When both mappers run** (`both`, `alevin_starsolo` or `alevin_subsampled_starsolo`), the first mapper to reach a verdict decides for the sample. If it fails, the other mapper is stopped at its next poll (or never starts mapping). If it passes, the other mapper skips its own check. With `alevin_subsampled_starsolo`, this usually means the subsampled STARsolo run decides for the full-depth alevin-fry run. The GeneExt re-mapping (`_geneext_starsolo` and `_geneext_alevinfry`) reuses the verdict of the first pass.

**What you see.** The cancelled task exits with code `42` and prints a `MAPPING RATE CHECK FAILED` block in its log. At the end of the run, the pipeline prints a summary of every cancelled sample and writes all verdicts to `pipeline_info/mapping_rate_check.tsv`. Both messages recommend finding out what the unmapped reads are with Kraken2. The pipeline's own Kraken step reads unmapped reads from the STARsolo BAM, which a cancelled sample never produces, so rerun the sample with the check disabled:

```bash
--skip_mapping_rate_check true --perform_kraken true --star_generateBAM true
```

or run `kraken2` directly on a subsample of the cDNA FASTQ.

The mappers share their verdicts through files under `<workDir>/.mapping_rate_check/`, so the check needs a work directory that all tasks can see, as is the case on a shared-filesystem cluster. `run_method = "post_mapping"` does not map and is not checked.


## FeatureCounts Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_featurecounts`  | Optional        | **Deprecated, no effect.** The mtDNA, rRNA and antisense read percentages are now computed for every STARsolo run with a BAM (`star_generateBAM = true`), in the same pass that gives the per-cell metrics their read counts. Setting it logs a warning. |
| `mt_contig`            | Optional          | Name(s) of the mitochondrial contig(s) in the reference annotation, used to calculate mtDNA content. Multiple contigs can be given separated by whitespace, in which case reads on any of them count as mitochondrial. The genes on these contigs are also the mitochondrial genes of the metacell report and of CellSweep's MT filter before clustering. Default set to `"chrM M MT"`. |
| `grep_rrna`            | Optional          | String used to grep ribosomal RNA (rRNA) reads from annotations. Default set to `"rRNA"`|



## Cell calling

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `cellfilter_method`    | Optional          | How cells are separated from empty droplets: `"star_solocellfilter"`, `"second_derivative"`, `"manual_cutoff"` or `"published_barcodes"` (see the methods below). Default set to `"second_derivative"`. |
| `star_solocellfilter`  | Optional          | STARsolo's `--soloCellFilter`; only decides the cells with `cellfilter_method = "star_solocellfilter"`. See [STAR Variables](#star-variables). |
| `expected_cells` ([samplesheet](SAMPLESHEET.md#columns) column) | __Required__ | Read by STARsolo's cell filter (`"star_solocellfilter"`) and by `"second_derivative"`. With `"second_derivative"`, the boundary is chosen by a test against ambient RNA, not by this value: it only breaks ties between equally good boundaries, and the report warns when the boundary found is more than 3x away from it. When the test places no boundary, the bend is chosen from the curve alone, among those between 0.1x and 10x this value. A rough estimate therefore rarely changes the cells called. Ignored under `"manual_cutoff"`. |
| `manual_cutoff` ([samplesheet](SAMPLESHEET.md#columns) column) | __Required__ with `"manual_cutoff"` | The UMI threshold, one value per sample. Every sample needs one under `cellfilter_method = "manual_cutoff"`, or the run is rejected at start-up; under any other method the column is ignored with a warning. |
| `published_barcodes` ([samplesheet](SAMPLESHEET.md#published-cell-lists) column) | __Required__ with `"published_barcodes"` | A publication's cell list for the sample. Under `"published_barcodes"` these are the sample's cells, and every sample needs one, or the run is rejected at start-up. Under any other method the list is optional and annotates the cells called: `in_published_list` and the list's columns in the AnnData object, and a colouring and a cell rule in the filtering report. |
| `published_barcodes_min_match` | Optional | The share of a list's barcodes that must be found among the sample's barcodes, between 0 and 1. Below it the step stops and says why the barcodes do not match (usually a library prefix left on). Default is `0.5`. |

**Cell calling methods**

| `cellfilter_method`  | Where the cells come from |
|----------------------|---------------------------|
| `"star_solocellfilter"` | Each mapper's own cell call: STARsolo's `--soloCellFilter` and alevin-fry's knee-based permit list. |
| `"second_derivative"` (default) | One UMI cutoff per sample, at a bend of the barcode-rank curve. The bends are the minima of the second derivative of the log-log cumulative UMI curve, taken in closed form and tested for significance against the curve's own noise. Among them, the cell boundary is the bend whose barcodes above are unlike ambient RNA and whose barcodes below are like it (a Dirichlet-multinomial test against the barcodes with ≤ 100 UMIs, as in EmptyDrops). This tells a cell/empty boundary from a bend among cell types or a shoulder of debris, and works without a plateau of empty droplets (split-pool protocols). The cutoff keeps the lower half of the chosen drop, where cells with less RNA sit. Both mappers' raw matrices are read. The knee plot and the JSON in `filtered_secondderiv/` record how the bend was chosen. |
| `"manual_cutoff"`    | The sample's `manual_cutoff` column; the search is skipped. Use it when a curve has no knee the search finds, or when the cutoff was chosen by eye from a previous run's report. Everything else is as with `"second_derivative"`. |
| `"published_barcodes"` | The sample's `published_barcodes` list: the listed barcodes that have at least one UMI in the raw matrix, for both mappers. No cutoff is searched for. The listed cells without a UMI, and the share of the list found, are recorded in `filtered_published/`. alevin-fry keeps its whole whitelist for the list to pick from; a protocol without a whitelist falls back to alevin-fry's knee, which can drop listed cells. See [Published cell lists](SAMPLESHEET.md#published-cell-lists). |

## RNA velocity

`perform_velocity = true` adds an intron-aware third matrix to the exonic (`Gene`) and
exonic+intronic (`GeneFull_Ex50pAS`) matrices the pipeline already produces. It is on by
default. It costs STARsolo extra memory and disk on every run, so set
`perform_velocity = false` when the analysis does not need velocity.

On the STARsolo side it appends `Velocyto` to `--soloFeatures`, which classifies each UMI
as **spliced** (compatible only with the mature mRNA), **unspliced** (overlapping an intron
or an exon–intron boundary) or **ambiguous**, and writes one matrix per class over a single
shared barcode and feature axis. On the alevin-fry side the unspliced block of the USA
matrix is extracted with `--counts U`, alongside — not instead of — the main matrix. Both
mappers additionally get a velocity-ready `.h5ad` for their called cells, with
`adata.layers["spliced"]` and `adata.layers["unspliced"]`, which is what scVelo, velocyto
and CellRank read, plus `adata.layers["ambiguous"]`. Each mapper's layers follow that
mapper's own convention, recorded in `adata.uns["velocity_layers"]`:

| Layer | STARsolo | alevin-fry |
|-------|----------|------------|
| `spliced` | Velocyto spliced | S + A |
| `unspliced` | Velocyto unspliced | U |
| `ambiguous` | Velocyto ambiguous (not read by scVelo) | A, for reference: already inside `spliced` |
| `X` | spliced + unspliced + ambiguous | S + U + A |

alevin-fry's spliced layer includes A as alevin-fry's velocity tutorial and pyroe's
`velocity` output format do; the alevin-fry paper found that counting the ambiguous reads
as spliced changes the velocity graph only slightly. Velocyto's and alevin-fry's
ambiguous classes are defined differently, so compare `spliced` with `spliced` and
`unspliced` with `unspliced`, not the ambiguous layers.

The velocity matrices are subset to the cells called on `GeneFull_Ex50pAS`, not to a cutoff
of their own, so every matrix published for a sample describes the same cells. This holds
under every `cellfilter_method`, STARsolo's own included. STAR's own `Velocyto/filtered`
takes its cells from the `Gene` feature (exonic counts), whose call can differ from the
`GeneFull_Ex50pAS` one. It is published as STAR writes it, but the pipeline's subset is
derived from `Velocyto/raw` instead (`Velocyto/filtered_secondderiv/filtered`).

The velocity matrices are a terminal output: they are deliberately not fed to ambient-RNA
removal or doublet detection, since neither is meaningful on unspliced counts.

> [!NOTE]
> Do not try to derive intronic counts by subtracting `Gene` from `GeneFull_Ex50pAS`. The
> two are independent counting passes with different gene-assignment and UMI-collapsing
> rules, not a superset and a subset, so the difference is negative for some gene/cell pairs
> and mixes true intronic reads with reads that were merely unassignable under exon-only
> rules. (The per-cell *intronic fraction* the dashboard reports is computed that way, but
> summed over all genes in a cell, where it is a valid QC statistic.)

> [!IMPORTANT]
> These counts require a fresh STARsolo pass and cannot be recovered from an existing run.
> `run_method = "post_mapping"` re-stages them from a previous run that set
> `perform_velocity`, but cannot add them to one that did not.

Under `perform_geneext = true`, the GeneExt-remapped analytical run produces its own
velocity matrices. Expect the spliced/unspliced ratio to differ between the two runs:
GeneExt extends genes with *exonic* 3'UTR, so reads that were intronic or intergenic against
the original annotation become spliced against the extended one.

Resource note: `Velocyto` adds a third feature structure to STARsolo's solo post-map step.
`STARSOLO_ALIGN`'s dynamic memory scales on FASTQ size, which does not change when a feature
is added, so its anchor may under-provision. An out-of-memory kill is retried with twice the
memory; see [Resource tuning](RESOURCE_TUNING.md#starsolo_align).




## Gene Extension Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_geneext`      | Optional          | Boolean flag to enable or disable the gene extension step after mapping. GeneExt is built from full-data STARsolo alignments, then every mapper of `mapping_software` is re-mapped against the extended annotation (`_geneext_starsolo` or `_geneext_subsampled_starsolo`, and `_geneext_alevinfry`). Works with every `mapping_software`; see [Which runs GeneExt adds](#which-runs-geneext-adds). GeneExt needs `transcript` (or `mRNA`) records in `ref_gtf`: a GTF of exons only gets one per `transcript_id`, and a GTF in which no record carries a `transcript_id` is refused at startup. Default is `false`. |
| `geneext_downstream`   | Optional          | Only consulted with `perform_geneext`. `"geneext_only"` maps, reports and analyses downstream (doublets, CellSweep, AnnData, metacells) only the runs against the extended annotation; `"both"` also the standard-annotation runs, for a side-by-side comparison at roughly twice the cost. Default is `"geneext_only"`. |
| `geneext_gtf`          | Optional          | Only used with `run_method = "post_mapping"` **and** `perform_geneext`; ignored otherwise. The extended annotation of the run being picked up, used instead of running GeneExt again: the read metrics of the GeneExt runs are recomputed against it, and the GeneExt report and log next to it (`<geneext_gtf>.Report.html`, `<geneext_gtf>.GeneExt.log`) are added to the dashboard when present. Defaults to `<previous_outdir>/gene_ext/geneext.gtf`; the run stops if that file does not exist. |
| `geneext_subsample_nreads` | Optional      | Per-sample cap on the reads reaching GeneExt, applied to each sample's BAM *before* they are merged. Default is `50000000`; `0` disables it. See [Balancing the samples](#balancing-the-samples-that-reach-geneext). |
| `geneext_subsamplebam` | Optional          | GeneExt's own `--subsamplebam`. Applied to the **merged** BAM, so it caps GeneExt's total input but downsamples every sample by the same fraction and therefore does **not** balance them against each other. Unset by default. |
| `geneext_bam_only`     | Optional          | Strips a STARsolo pass that is mapped only for GeneExt down to the BAM GeneExt reads: with `run_method = "geneext_only"`, and with `perform_geneext` wherever the standard `_starsolo` run is not mapped (see below). Default is `true`. See [The `geneext_only` run method](#the-geneext_only-run-method). |

### Which runs GeneExt adds

GeneExt always reads STARsolo alignments of the **full** data, never of a subsample. Where
the standard `<sample>_starsolo` run is mapped anyway (`mapping_software = "starsolo"` or
`"both"`, with `geneext_downstream = "both"`) its BAMs are used. Otherwise a STARsolo pass is
mapped for GeneExt alone, also named `<sample>_starsolo`. It is stripped to the BAM (see
`geneext_bam_only`), and it is neither shown in the dashboard nor carried downstream.

Every mapper of `mapping_software` is then re-mapped against the extended annotation, and
`geneext_downstream` decides whether the standard-annotation runs are mapped as well:

| `mapping_software` | `geneext_downstream = "geneext_only"` (default) | Added with `"both"` |
|--------------------|-------------------------------------------------|---------------------|
| `starsolo` | `_geneext_starsolo` | `_starsolo` |
| `alevin` | `_geneext_alevinfry` | `_alevinfry` |
| `both` / `alevin_starsolo` | `_geneext_starsolo`, `_geneext_alevinfry` | `_starsolo`, `_alevinfry` |
| `alevin_subsampled_starsolo` | `_geneext_subsampled_starsolo`, `_geneext_alevinfry` | `_subsampled_starsolo`, `_alevinfry` |

Every run in the table is reported in the dashboard and MultiQC and goes through doublet
detection, ambient-RNA removal, the AnnData export and, with `perform_metacells`, the
metacells. With the default, the dashboard therefore has no standard-annotation run to
compare each `_geneext_` run against; GeneExt's own statistics are still in its
**Gene Extension** tab. Set `geneext_downstream = "both"` when that comparison is wanted.

`_geneext_subsampled_starsolo` maps the same subsample of `subsample_nreads` reads as
`_subsampled_starsolo`, so `mc2_skip_subsampled` skips its metacells too.

### Balancing the samples that reach GeneExt

GeneExt runs **once** on the merged alignments of every sample in the run, because pooling
gives enough 3′ coverage to support extensions a single sample would not. The side effect is
that a deeply sequenced sample dominates the MACS2 peaks that decide each gene's extension,
so one tissue can end up setting the annotation used for all of them.

`geneext_subsample_nreads` caps every sample at the same read count before the merge, which
is what actually equalises their contribution. Samples already under the cap are passed
through untouched, and the seed is fixed, so a re-run subsamples identically. A run with a
single sample is never subsampled, since there is nothing to balance it against and the cap
would only throw away reads.

Note that this applies to **both** `perform_geneext = true` and
`run_method = "geneext_only"`, since the pooling is the same in either case. Set
`geneext_subsample_nreads = 0` to merge the samples exactly as sequenced.

### The `geneext_only` run method

`run_method = "geneext_only"` exists to produce one artefact — `gene_ext/geneext.gtf` — to be
reused as `ref_gtf` on later runs. Whatever `mapping_software` says, only the full-data
STARsolo pass GeneExt reads (`<sample>_starsolo`) is mapped. Nothing after mapping runs in this mode, so with
`geneext_bam_only` left at its default the pipeline stops paying for the outputs those steps
would have consumed:

- STARsolo counts only the cheap `Gene` feature (STAR has no `--soloFeatures None`), and its
  raw matrix is discarded. `Summary.csv` and `Barcodes.stats` are kept as QC on the alignment.
- `--soloCellFilter None` and `--soloCellReadStats None`, so no cell calling — neither
  STARsolo's own nor the pipeline's second-derivative call.
- The BAM is written without the `CR`/`UR`/`CB`/`UB` (and `GX`/`GN`/`sM`) tags and without
  unmapped reads, since GeneExt reads 3′ coverage rather than tags. It is correspondingly
  smaller and faster to sort, merge and read.
- The BAM inspection stack — saturation curve, read metrics, Kraken — is skipped.

Set `geneext_bam_only = false` to map exactly as a `standard` run would and still stop after
GeneExt, which is the mode to use when the count matrices and QC of the pre-extension mapping
are wanted alongside the annotation. The BAM is generated either way: `geneext_only` with
`geneext_bam_only = false` **and** `star_generateBAM = false` is rejected up front, since it
would leave GeneExt with nothing to read.


## 10x_saturate Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_10x_saturate` | Optional          | Boolean flag to enable or disable the 10x_saturate step after mapping. Default is `true`. |
| `saturation_target`    | Optional          | The saturation target fraction used to predict the input reads needed. Default set to `0.7`. |



## Taxonomic-classification Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_kraken`       | Optional          | Boolean flag to enable or disable Kraken2 classification of unmapped reads. Default is `false`. |
| `kraken_db_path`       | Optional          | Path to the Kraken2 database used for taxonomic classification of unmapped reads, if empty, a default database will be installed. `KRAKEN` requests memory from the size of the database's `*.k2d` files, which kraken2 loads whole. |
| `kraken_confidence`    | Optional          | kraken2's `--confidence`: the share of a read's k-mers that must support its classification, between 0 and 1. A read below it is moved up the taxonomy until enough k-mers agree, or left unclassified. Default is `0.15`; `0` is kraken2's own default. |



## Filtering Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_doublet_detection` | Optional          | Boolean flag to enable or disable consensus doublet detection (Scrublet + scDblFinder, with the wrappers and consensus rules of [Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/), ported into `bin/`). Runs under every profile: the callers have their own conda environments and containers. Detection runs on the cell-called matrix, and the calls reach `.obs["doublet_status"]` of the published AnnData object (`<outdir>/anndata/<id>/<id>.h5ad`) — independently of `perform_cellsweep`, though CellSweep additionally projects them onto its UMAP comparison plot when it runs. When one caller cannot run on a matrix (usually too few cells), the other caller's calls are used alone and the log says so; the h5ad lists the tools that contributed in `.uns["doublet_callers"]`. A sample neither caller can handle continues without doublet annotation. Default is `true`. |
| `perform_doublet_filtering` | Optional          | Boolean flag to filter the detected (consensus) doublets out of the count matrices instead of only annotating them. The filtered matrix replaces the original for everything after it, so CellSweep denoises and `<outdir>/anndata/<id>/<id>.h5ad` holds a matrix the doublets are gone from; that object records it in `.uns["doublets_removed"]`, with the number removed. The doublet-free triplets themselves are not published. Requires `perform_doublet_detection`; setting it without aborts the run at launch. Default is `false`. |
| `doublet_consensus_method`  | Optional          | Rule that combines the Scrublet and scDblFinder calls, one of Demuxafy's `Combine_Results.R` methods. Default is `"AnySinglet"` (a cell is only called a doublet if *all* tools agree -- i.e. an intersection of doublet calls); `"AnyDoublet"` calls it a doublet if any tool does (the union). With two tools, `"MajoritySinglet"` equals `"AnyDoublet"` and `"AtLeastHalfSinglet"` equals `"AnySinglet"`. When only one tool could run, every rule gives that tool's own calls. See the [Demuxafy combining-results docs](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/CombineResults.html). |
| `doublet_rate_per_1000`     | Optional          | Expected doublet rate per 1,000 cells, for both callers: a matrix of *n* cells is expected to hold *n* / 1,000 × this rate of doublets (capped at 0.5). Default is `0.008`, the 10x Chromium loading rate Demuxafy uses. Split-pool protocols (Parse, sci-RNA-seq3, ScaleBio) have a collision rate set by the barcode combinations and cells per well rather than by loading, and may want another value. |
| `demuxafy_sif`              | Deprecated        | Has no effect: doublet detection no longer runs from the Demuxafy image. A run that sets it warns at startup. |
| `perform_cellsweep`    | Optional          | Boolean flag to remove ambient RNA with CellSweep, on the unfiltered matrices. CellSweep takes the pipeline's cell call as its cells and every other barcode as an empty droplet, so every called cell is denoised; the results go into `<outdir>/anndata/<id>/<id>.h5ad` (`layers["cellsweep"]`, `obs["alpha_hat"]`, `var["ambient_hat"]`), with `X` left as the raw counts. Only where the unfiltered matrix is already the cell call (alevin-fry under `"star_solocellfilter"`) does CellSweep draw its own line, from `expected_cells`. Default is `true`. |
| `ambient_rna_remover`  | Deprecated        | Has no effect: replaced by `perform_cellsweep`, as CellSweep is the only ambient RNA method left. A run that sets it warns at startup. |
| `h5ad_compression`     | Optional          | HDF5 compression for the objects in `<outdir>/anndata/`: `"gzip"` (default), `"lzf"` or `"none"`. Compression dominates `MTX_TO_H5AD`'s runtime on a large matrix; `"lzf"` writes several times faster for roughly 15% more disk, but is only readable through h5py — fine for scanpy, not for R-side readers. |


## Metacells and the filtering report

With `perform_metacells = true`, each sample's cell-called AnnData object is grouped into
[Metacell2](https://github.com/tanaylab/metacells) metacells, and `<outdir>/filtering_report.html`
lets you decide, metacell by metacell and gene by gene, what goes into downstream analysis. The
report exports that decision as a `metacell_selection.json`, which a second run applies.

Samples that share a `filtering_report` group in the samplesheet are pooled first, and grouped
and filtered as one. See [Combining samples](SAMPLESHEET.md#combining-samples). The pooling step's
memory follows `dynamic_memory.MERGE_GROUP_H5AD`.

| Variable | Required/Optional | Description |
|----------|-------------------|-------------|
| `perform_metacells` | Optional | Group the called cells into metacells and build `filtering_report.html`. Needs `run_method` `"standard"` or `"post_mapping"`. Default is `false`. |
| `mc2_target_metacell_size` | Optional | Metacell2's target number of cells per metacell. Default is `48`. |
| `mc2_target_metacell_umis` | Optional | Metacell2's target number of UMIs per metacell. Default is `30000`. |
| `mc2_random_seed` | Optional | Seed for every random step of Metacell2. It is fixed so that a rerun reproduces the assignment a selection was made on. Default is `42`. |
| `mc2_min_cell_umis` / `mc2_max_cell_umis` | Optional | Cells outside this UMI range are not grouped. They are reported as the `__excluded__` group. Defaults are `100` and `null` (no upper bound). |
| `mc2_max_excluded_genes_fraction` | Optional | Metacell2's cap on the fraction of a cell's UMIs in excluded genes. The mitochondrial genes are excluded genes, so this cap would drop the most mito-rich cells *before* grouping and hide them from the report. Default is `null` (off). |
| `mc2_excluded_gene_patterns` | Optional | Extra genes kept out of the grouping (space-separated regular expressions). The mitochondrial genes are always excluded. Default is `""`. |
| `mc2_lateral_gene_patterns` | Optional | Genes marked *lateral* (e.g. cell-cycle genes). They do not drive the grouping but are still used to detect outliers. Default is `""`. |
| `mc2_min_cells` | Optional | Fewest groupable cells a sample needs. A sample with fewer is shown in the report as skipped, with the reason. Default is `300`. |
| `mc2_skip_subsampled` | Optional | Skip the `_subsampled_starsolo` and `_geneext_subsampled_starsolo` runs. Default is `true`. |
| `pfam_annotation` | Optional | Protein domains (PFAM) per gene, transcript or protein id (not the GTF, which is `ref_gtf`). Accepts raw `pfam_scan.pl` output, eggNOG-mapper's `.emapper.annotations`, or a TSV with or without header; see [Domain annotation](#domain-annotation). Without it, the report's PFAM panel is hidden. |
| `pfam_annotation_format` | Optional | `"auto"`, `"pfamscan"`, `"emapper"`, `"table"` (TSV with header) or `"headerless"`. `"auto"` detects the format from the first lines. Default is `"auto"`. |
| `pfam_annotation_id_col` | Optional | Identifier column of a `pfam_annotation` with header. A leading `#` in the header is ignored. For eggNOG-mapper, `query` is used when the file has no such column. Default is `"gene_id"`. |
| `pfam_annotation_pfam_col` | Optional | Domain column of a `pfam_annotation` with header. For eggNOG-mapper, `PFAMs` is used when the file has no such column. Domains are separated by `,`, `;`, `\|`, `/` or spaces, and `-` means none. Default is `"pfam"`. |
| `pfam_annotation_name_col` | Optional | Gene name column of a `pfam_annotation` with header. For eggNOG-mapper, `Preferred_name` is used without it. Default is `null`. |
| `gene_annotation`, `gene_annotation_format`, `gene_annotation_id_col`, `gene_annotation_pfam_col`, `gene_annotation_name_col` | Deprecated | Have no effect: renamed to `pfam_annotation`, `pfam_annotation_format`, `pfam_annotation_id_col`, `pfam_annotation_pfam_col` and `pfam_annotation_name_col`, so the domain file is not mistaken for the GTF. A run that sets them warns at startup. |
| `mcfilter_max_mito_pct` | Optional | The report's starting threshold on mitochondrial UMIs per metacell (%). `null` starts it switched off. Default is `20`. |
| `mcfilter_max_doublet_pct` | Optional | Starting threshold on consensus doublets per metacell (%). Default is `50`. |
| `mcfilter_max_alpha_hat` | Optional | Starting threshold on the mean CellSweep ambient fraction per metacell. Default is `null`. |
| `mcfilter_min_gene_umis` | Optional | Starting minimum of total UMIs per gene. Default is `10`. |
| `mcfilter_pfam_presets` | Optional | Domain regular expressions offered as one-click presets in the report, separated by `;`. Default is `"^Ribosomal;^Histone"`. |
| `metacell_selection` | Optional | `metacell_selection.json` exported from the report. Rerun with `-resume` to write the filtered matrices. Needs `perform_metacells`. |
| `metacell_gene_mode` | Optional | `"drop"` removes the excluded genes from the final matrices. `"flag"` keeps every gene and records the decision in `var["pass_filter"]` and `var["exclusion_reasons"]`, which is convenient when samples are integrated later. Default is `"drop"`. |

### Domain annotation

`pfam_annotation` is read as one of four formats. Unless `pfam_annotation_format` names
one, the format is detected from the first line that is neither blank nor a `##` comment:

| Format | Recognised by | Identifier | Domains | Name |
|--------|---------------|------------|---------|------|
| `pfamscan` | a `# pfam_scan.pl` / `# <seq id>` comment | `<seq id>` | `<hmm name>`, one row per hit | none |
| `emapper` | a `#query` header after the `##` preamble | `query` | `PFAMs` | `Preferred_name` |
| `table` | a header holding `pfam_annotation_id_col` | `pfam_annotation_id_col` | `pfam_annotation_pfam_col` | `pfam_annotation_name_col` |
| `headerless` | anything else | column 1 | the last column | column 2, if any row has three columns |

The identifier may be a gene, transcript or protein id of the GTF. A trailing version
(`.1`) or TransDecoder suffix (`.p1`) is dropped when the id does not match as it is. A
gene keeps every domain of the rows that resolve to it. Its annotation name is the first
non-empty one, stored as `annot_name` beside the GTF's `gene_name`. The report shows
`annot_name` where there is one.

When pfam_scan and eggNOG-mapper results both exist for the same proteins, give the
pfam_scan ones: `<sp>_long.pep.annotations.csv` (id, name, domain architecture) or
`<sp>_long.pep.pfamscan_archs.csv`. Those domains were scanned on the proteins
themselves, with Pfam's gathering cut-offs, and every protein is listed. eggNOG-mapper's
`PFAMs` are carried over from the seed ortholog, and only proteins with an eggNOG hit
appear. Ortholog tables (`.hits`, `.orthologs`, `.seed_orthologs`, `diamond_bbh`),
SignalP/TMHMM output and name-only lists carry no domains, so they cannot be used here.

The annotation must be made for the same gene set as `ref_gtf`: two annotations of one
species (e.g. NCBI RefSeq transcripts `XM_029323402.2` and a lab's gene models
`Amillepora16769-RA`) number their genes independently, and no id of one is an id of
the other. When none of the annotation's rows resolve, `MC_GENE_TABLE` stops the run,
naming example ids of the annotation and of the GTF. When fewer than half resolve, the
run continues with a warning in the Nextflow log. `gene_table_stats.json` in
`<outdir>/metacells/gene_table/` records the detected format and how many rows resolved
to a gene, and the report's Genes tab says why a sample has no domains to filter on.


## External Pipeline Variables

| Variable               | Required/Optional | Description |
|------------------------|-------------------|-------------|
| `perform_cellranger`   | Optional          | Boolean flag to enable or disable the CellRanger pipeline. Default is `false`. |
| `rhapsody_installation` | Optional          | Path to the BD-Rhapsody pipeline installation folder. |
| `splitpipe_installation`| Optional        | Path to the split-pipe installation folder. |
| `splitpipe_conda_env`   | Required (if `splitpipe_installation` is provided)         | Path to the split-pipe conda environment created by following these [instructions](INSTALLATION_EXTERNAL_PIPELINES.md), required if running the split-pipe pipeline. |
| `perform_dropseq_tools` | Optional          | Boolean flag to run the McCarroll lab's Drop-seq tools (v3.0.2) on Drop-seq samples, next to STARsolo. Default is `false`. Its container and conda environment are part of the pipeline: nothing to install. |
| `dropseq_tools_num_cells` | Optional        | The number of cells Drop-seq tools counts in every sample (`DigitalExpression NUM_CORE_BARCODES`), instead of the knee found from the reads per barcode. Default is `null` (the knee). |
| `dropseq_tools_dge_args` | Optional         | More `DigitalExpression` options, for example `"LOCUS_FUNCTION_LIST=INTRONIC"` to count intronic reads as well. Default is `null` (Drop-seq tools' defaults). |
| `dropseq_tools_bead_repair` | Optional      | Run Drop-seq tools' bead synthesis and substitution error repair (`Drop-seq_alignment.sh -b`). Default is `true`. |

Each vendor pipeline runs only for its own protocols: Cell Ranger for 10x Genomics and OAK,
split-pipe for Parse Biosciences, the BD Rhapsody pipeline for BD Rhapsody, Drop-seq tools for
Drop-seq. These settings are
checked at startup:

- An installation path that is given but does not exist stops the run, as does
  `splitpipe_installation` without `splitpipe_conda_env`.
- `run_method = "external_pipeline_only"` stops the run when no vendor pipeline would run. That
  happens when none is enabled, or when the protocol has none (MARS-seq, sciRNAseq3, ScaleBio,
  SPLiT-seq, seqspec).
- A setting of another protocol's vendor pipeline (for example `perform_cellranger` with Parse)
  is ignored, with a warning.
- With `run_method = "post_mapping"` the vendor pipelines are not rerun, so any vendor setting
  given is ignored, with a warning.


## Execution Reports

Enabled for every run in [`nextflow.config`](../nextflow.config); there is nothing to
configure. Each run writes the following files, suffixed with the run's timestamp so
repeated runs accumulate rather than overwrite each other:

| File | Location | Contents |
|------|----------|----------|
| `execution_trace_<timestamp>.txt`    | `execution_reports/` in the launch directory | One row per task: requested and used cpus, memory and walltime, exit status, attempt, and bytes read |
| `execution_report_<timestamp>.html`  | `execution_reports/` in the launch directory | Nextflow's own single-run resource report |
| `execution_timeline_<timestamp>.html`| `execution_reports/` in the launch directory | Nextflow's own single-run timeline |
| `run_config_<timestamp>.txt`         | `<outdir>/pipeline_info/` | Every parameter the run used, written by `SAVE_RUN_CONFIG` |
| `samplesheet_<timestamp>.csv`        | `<outdir>/pipeline_info/` | Copy of the input samplesheet |
| `params_<timestamp>.json`            | `<outdir>/pipeline_info/` | The run's parameters, including the `trace_report_suffix` that names its trace |


**Keep these files.** They are the input to `bin/resource_efficiency.py`, which turns
them into per-process efficiency reports and retuned resource requests. The more runs
accumulate, the better it can predict resource use on larger or smaller datasets. See
[Resource Tuning](RESOURCE_TUNING.md).

To disable reporting for a particular run, add to your custom configuration file:

```groovy
trace.enabled    = false
report.enabled   = false
timeline.enabled = false
```
