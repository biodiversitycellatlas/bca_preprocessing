# Protocols & barcode whitelists

The `protocol` parameter, or the samplesheet's `protocol` column for a run of several protocols (see [Several protocols in one run](SAMPLESHEET.md#several-protocols-in-one-run)), selects the pre-processing steps and the read layout used for mapping. The layouts (`star_soloTypestring`, `alevin_*_geometry`) and the protocol-specific mapping settings live in [`conf/seqtech_parameters.config`](../conf/seqtech_parameters.config).

Which read goes in which samplesheet column, and the format of the `p5`, `p7` and `rt` columns, are described in [Samplesheet](SAMPLESHEET.md#columns-per-protocol).

### Table of Contents

1. [Overview](#overview)
2. [Barcode whitelists](#barcode-whitelists)
3. [10x Genomics](#10x-genomics)
4. [OAK](#oak)
5. [Parse Biosciences](#parse-biosciences)
6. [SPLiT-seq](#split-seq)
7. [BD Rhapsody](#bd-rhapsody)
8. [sci-RNA-seq3](#sci-rna-seq3)
9. [MARS-seq](#mars-seq)
10. [Drop-seq](#drop-seq)
11. [ScaleBio](#scalebio)
12. [seqspec](#seqspec)
13. [Known limitations](#known-limitations)

---

## Overview

| Platform            | `protocol`                                             | Pre-processing before mapping                   | [Samplesheet columns](SAMPLESHEET.md#columns-per-protocol) besides the FASTQs |
| ------------------- | ------------------------------------------------------ | ----------------------------------------------- | ------------------------------------ |
| 10x Genomics        | `10xv2`, `10xv3`, `10xv4`                              | none                                            | -                                    |
| OAK                 | `oak_v1`                                               | split aliquots on their i5/i7 index             | `fastq_indices`, `p5`, `p7` (optional) |
| Parse Biosciences   | `parse_biosciences_WT_mini`, `parse_biosciences_WT`    | split samples on their RT wells, collapse round-1 barcodes | `rt`                       |
| SPLiT-seq           | `splitseq_v1`                                          | split samples on their RT wells, collapse round-1 barcodes | `rt` (optional)            |
| BD Rhapsody         | `bd_rhapsody_v1`, `bd_rhapsody_enhancedbeads`          | remove variable bases (Enhanced Beads only)     | -                                    |
| sci-RNA-seq3        | `sciRNAseq3`                                           | demultiplex with sci-rocket, trim with fastp    | `p5`, `p7`, `rt`                     |
| MARS-seq            | `marsseq_v1`, `marsseq_v2`                             | rebuild the reads                               | -                                    |
| Drop-seq (also Seq-Well, Nadia) | `dropseq`                                  | trim read 1, repair bead synthesis errors       | -                                    |
| ScaleBio            | `scalebio_quantum_rna`, `scalebio_rna_v1_1`            | correct barcodes, split samples on RT (+PCR) wells, trim | `fastq_indices`, `rt`, `p5` (optional) |
| Other               | `seqspec`                                              | none; fastp with `perform_trimming = true`      | -                                    |

- Pre-processing steps that split or rebuild reads can be skipped with `perform_demultiplexing = false` (not for sci-RNA-seq3, which needs them, nor for ScaleBio, where it has no effect), and fastp trimming with `perform_trimming = false`. Results of each step are written to `demultiplex/` or `fastp/`.
- Protocols that pool several samples or sublibraries reuse the same barcodes for different cells. Give each its own `sample` name and combine them after mapping, see [Combining samples](SAMPLESHEET.md#combining-samples).
- Reads can also be given as unaligned CRAMs, see [CRAM input](SAMPLESHEET.md#cram-input).
- The commercial pipelines (Cell Ranger, split-pipe, BD Rhapsody) can run alongside for comparison, see [supported external pipelines](INSTALLATION_EXTERNAL_PIPELINES.md).


## Barcode whitelists

`bc_whitelist` takes one or more paths **or** URLs (not mixed), separated by whitespace. URLs are downloaded and unzipped automatically.

In a configuration or params file, `bc_whitelist` can also be a map from protocol to whitelist(s), each entry a string as above or a list, e.g. `bc_whitelist = ['10xv3': "3M-february-2018.txt.gz"]`. A run of [several protocols](SAMPLESHEET.md#several-protocols-in-one-run) needs the map. The table below gives what each protocol's whitelist (string or entry) holds.

- Each file is a plain list with one barcode per line, except for sci-RNA-seq3 and ScaleBio (see their sections).
- Protocols with a split cell barcode take one file per barcode segment, **in the order listed below**.

| `protocol`                    | `bc_whitelist`                                                                 |
| ----------------------------- | ------------------------------------------------------------------------------ |
| `10xv2` - `10xv4`, `oak_v1`   | the 10x whitelist matching the chemistry                                       |
| `parse_biosciences_WT_mini`   | `bc_data_n26_R1_v3_4` `bc_data_v1` `bc_data_R3_v4`                             |
| `parse_biosciences_WT`        | `bc_data_n107_R1_v3_4` `bc_data_v1` `bc_data_R3_v4`                            |
| `splitseq_v1`                 | the 96 SPLiT-seq barcodes, one list for all rounds, see [SPLiT-seq](#split-seq) |
| `bd_rhapsody_v1`              | `A96_cell_key1` `A96_cell_key2` `A96_cell_key3`                                |
| `bd_rhapsody_enhancedbeads`   | `A96_cell_key1` `A96_cell_key2` `A96_cell_key3` (V1 beads), or `B384_cell_key1` `B384_cell_key2` `B384_cell_key3` (V2/V3 beads) |
| `sciRNAseq3`                  | the sci-rocket barcode definition file, see [sci-RNA-seq3](#sci-rna-seq3)      |
| `marsseq_v1`, `marsseq_v2`    | none, leave empty                                                              |
| `dropseq`                     | none, leave empty: Drop-seq barcodes are random, see [Drop-seq](#drop-seq)     |
| `scalebio_quantum_rna`        | bead 1, bead 2, bead 3, RT, PCR lists, see [ScaleBio](#barcode-lists)          |
| `scalebio_rna_v1_1`           | ligation, RT, PCR (i5) lists, see [ScaleBio](#barcode-lists)                   |
| `seqspec`                     | `bc_whitelist`, or else the onlists of the seqspec file's barcode regions      |


## 10x Genomics

**Samplesheet.** Read 2 in `fastq_cDNA`, read 1 (cell barcode + UMI) in `fastq_BC_UMI`.

No pre-processing is needed. Set `perform_cellranger = true` to also run Cell Ranger.


## OAK

OAK splits an overloaded 10x 3' run into aliquots, each with its own i5 index (and optionally its own i7 index). Because the same cell barcode can occur in several aliquots, every aliquot is demultiplexed and processed as a separate sample.

**Samplesheet.** One row per aliquot, all pointing to the same FASTQs, with the aliquot's index sequences in `p5` (required) and `p7` (optional), see [OAK samplesheet](SAMPLESHEET.md#oak).

**Pre-processing.** `OAK_DEMUX` selects the reads of each aliquot on its i7 (if given) and i5 index, allowing `oak_demux_max_mismatches` mismatches (default `1`). The read counts after each step are written to `demultiplex/<sample>/<sample>_oak_demux.log`. Each aliquot is then mapped as a 10x 3' v3.1 sample.


## Parse Biosciences

The two protocols share the same chemistry and differ only in kit size, and therefore in the first-round (RT) whitelist, see [Barcode whitelists](#barcode-whitelists).

Parse pools several samples into one library, which are told apart by the RT wells they were loaded into. The pipeline therefore splits the FASTQs per sample before mapping.

**Samplesheet.** Read 1 in `fastq_cDNA`, read 2 (barcodes + UMI) in `fastq_BC_UMI`, and the sample's wells in `rt`. One row per sublibrary, see [Parse samplesheet](SAMPLESHEET.md#parse-biosciences).

**Demultiplexing.** By default, `PARSEBIO_CUSTOM_DEMUX` matches the RT barcode against the well whitelist given in `bc_whitelist_parse_splitwells` (a CSV with the columns `bci,sequence,uid,well,stype`, as shipped with split-pipe), at the smallest edit distance, at most 2. Set `splitpipe_demultiplex_script` to use split-pipe's own demultiplexing script instead.

**Round-1 barcodes.** Each round-1 well holds an oligo-dT (`T`) and a random-hexamer (`R`) RT primer, and in some kits targeted (`X`) primers, each with its own barcode (the `stype` column of the CSV). split-pipe names cells by well, so these reads form one cell. A mapper given every round-1 barcode would split each cell into a T and an R barcode (in a typical run, about 40% and 60% of its reads). With `parse_collapse_bc1 = true` (the default), `PARSEBIO_COLLAPSE_BC1` therefore rewrites the round-1 barcode in the barcode read to its well's T barcode before mapping:

- the barcode is matched against `bc_whitelist_parse_splitwells` like in the demultiplexing (smallest edit distance, at most 2; no match with an `N`), so it is also corrected;
- reads whose best matches lie in different wells, unmatched reads and reads too short to hold the barcode keep their barcode;
- the mappers get the T barcodes of the CSV as round-1 whitelist instead of the first `bc_whitelist` file; the round-2 and round-3 files are used as given;
- split-pipe, if enabled, still receives the original reads.

The rewrite runs after the demultiplexing, whichever is used, and also with `perform_demultiplexing = false`.


## SPLiT-seq

`splitseq_v1` is academic SPLiT-seq, as published by Rosenberg et al. (Science 2018) and its split-seq-pipeline: three barcoding rounds of the same 96 barcodes, and sublibraries told apart by their i7 index. Parse Biosciences' kits are a later version of this chemistry with shorter linkers, so they use the Parse protocols above.

| Read 2 (0-based) | UMI | round 3 | linker | round 2 | linker | round 1 (RT) |
| ---------------- | --- | ------- | ------ | ------- | ------ | ------------ |
| positions        | 0-10 | 10-18  | 30 nt  | 48-56   | 30 nt  | 86-94        |

**Read 2 must be at least 94 nt**, as in the published runs (66 + 94 nt, or 150 + 150 nt). The microSPLiT and Parse v1/v2 layout, with the round-1 barcode at 78-86, is not supported yet.

**Samplesheet.** Read 1 (cDNA) in `fastq_cDNA`, read 2 (barcodes + UMI) in `fastq_BC_UMI`. One row per sublibrary: the same barcodes in two sublibraries are two different cells, so never give two sublibraries the same `sample` name. To split a sublibrary into the samples loaded into different RT wells, add one row per sample with its wells in `rt` (e.g. `A1-A6`), see [SPLiT-seq samplesheet](SAMPLESHEET.md#split-seq). A row with an empty `rt` keeps all reads.

**Barcode whitelist.** One list of the 96 barcodes for all three rounds. The list of split-seq-pipeline can be given as its URL:

```
bc_whitelist = "https://raw.githubusercontent.com/Alex-Rosenberg/split-seq-pipeline/master/split_seq/barcodes/bc_8nt_v1.csv"
```

The list may be a plain list or a delimited table (as this `index,sequence` CSV); the field made only of A/C/G/T is the barcode. Three lists (round 1, round 2, round 3) can be given instead. `SPLITSEQ_WELLS` writes them as plain lists to `demultiplex/splitseq_whitelists/`.

**RT wells.** Each of the 48 RT wells holds an oligo-dT primer (barcodes 1-48) and a random-hexamer primer (barcodes 49-96): barcodes *i* and *i*+48 are one well. Unless `splitseq_wells` gives a well CSV of its own (columns `bci,sequence,uid,well,stype`, as for Parse), `SPLITSEQ_WELLS` derives it from the round-1 list: wells `A1`-`D12` in plate order, `stype` `T` and `R`. A different plate layout needs `splitseq_wells`.

**Demultiplexing.** For rows with `rt`, `SPLITSEQ_DEMUX` keeps the read pairs whose round-1 barcode lies in the sample's wells, oligo-dT and random-hexamer alike, matched as for Parse (smallest edit distance, at most 2). Its counts are written to `demultiplex/demux_splitseq/<sample>/<sample>_demux.log`.

**Round-1 barcodes.** A mapper given all 96 round-1 barcodes splits every cell into an oligo-dT and a random-hexamer barcode. With `splitseq_collapse_bc1 = true` (the default), `SPLITSEQ_COLLAPSE_BC1` rewrites the round-1 barcode to its well's oligo-dT barcode before mapping, as for Parse. The mappers then get the 48 oligo-dT barcodes as round-1 whitelist. The step stops the run when more than half of a sample's barcode reads are shorter than 94 nt, which points to a too-short read 2 or to swapped reads. Its counts are written to `demultiplex/bc1_collapse/<sample>/<sample>_bc1_collapse.log`.


## BD Rhapsody

**Samplesheet.** Read 2 in `fastq_cDNA`, read 1 (cell label + UMI) in `fastq_BC_UMI`.

**Pre-processing.** Enhanced Beads reads start with 0-3 variable bases before the cell label. For `bd_rhapsody_enhancedbeads`, `RM_VARBASES` removes these with cutadapt, so the barcode positions are fixed during mapping. `bd_rhapsody_v1` reads are used as they are.

The BD Rhapsody pipeline, if enabled, receives the untrimmed reads, as it handles the variable bases itself.


## sci-RNA-seq3

**Samplesheet.** Read 2 in `fastq_cDNA`, read 1 in `fastq_BC_UMI`, and the barcode **names** (not sequences) in `p5`, `p7` and `rt`, see [sci-RNA-seq3 samplesheet](SAMPLESHEET.md#sci-rna-seq3).

**Whitelist.** `bc_whitelist` points to the sci-rocket barcode definition file, not to a list of sequences. The per-segment whitelists used for mapping are generated during demultiplexing, one set per sample: the sample's own p5, p7 and RT barcodes and every ligation barcode. Each sample is mapped and checked against its own set.

**Pre-processing.** `SCIROCKET_DEMUX` keeps only reads whose p5, p7 and RT barcodes match a sample in the samplesheet, and writes a new 48 nt barcode read: p7, p5, ligation and RT barcode (10 nt each, 9 nt ligation barcodes are padded with a `G`), followed by the 8 nt UMI. The mapping layout in `conf/seqtech_parameters.config` refers to this new read. `FASTP` then trims adapters and low-quality bases.

**alevin-fry.** The 40 nt cell barcode is longer than salmon alevin takes (31 nt). `ALEVIN_FRY` therefore passes salmon a rewritten read 1 (through a pipe, nothing is written to disk). It holds a 16 nt code of the cell's place in the sample's four lists, written as one number in base 4 as for ScaleBio QuantumScale, followed by the UMI ([`bin/sci_cb_code.sh`](../bin/sci_cb_code.sh)). sci-rocket has already corrected every barcode, so alevin-fry's permit list is the codes that occur in the reads: its full matrix holds every barcode with a read, as STARsolo's raw matrix does.

After quantification the matrix's barcodes (`quants_mat_rows.txt`) are decoded to `p7_p5_lig_rt`, the form STARsolo writes, so both mappers name a cell the same way. `featureDump.txt`, the permit list files and the AlevinQC report keep the codes; `<id>_counts/cell_barcode_codes.tsv` pairs each code with its barcode.

> [!NOTE]
> Demultiplexing cannot be skipped: `perform_demultiplexing = false` stops the run, as without it there is neither the 48 nt barcode read nor a whitelist to map against.


## MARS-seq

**Samplesheet.** Read 1 in `fastq_cDNA`, read 2 in `fastq_BC_UMI`.

**Whitelist.** None needed: cells are called from the raw matrix by the pipeline's cell-calling step (`cellfilter_method`). STARsolo takes the list of every barcode the read rebuild saw (`<sample>_marsseq_barcodes.txt`, below) as its whitelist. With exact matching it counts the same reads as without a whitelist, but STAR's Velocyto counting crashes without one. The barcode check and alevin-fry (which then picks cells by its knee) run without a whitelist. A `bc_whitelist` given for a MARS-seq protocol is used as it is, by both mappers and the barcode check.

**Pre-processing.** Read 1 carries the batch barcode and the cDNA, read 2 the cell barcode and UMI. `MARSSEQ_BUILD_READS` rebuilds them before mapping:

- **cDNA read**: read 1 from base 10 to its end;
- **barcode read**: batch barcode + cell barcode + UMI. The batch barcode is part of the cell barcode, so cells from different batches in the same FASTQ stay distinct;
- **barcode list**: every batch + cell barcode written, none with an N (`<sample>_marsseq_barcodes.txt`): STARsolo's whitelist.

| `protocol`   | Read 1 design | Read 2 design | Cell barcode | UMI   |
| ------------ | ------------- | ------------- | ------------ | ----- |
| `marsseq_v1` | `5I4BM`       | `6W4R`        | 10 nt        | 4 nt  |
| `marsseq_v2` | `5I4BM`       | `7W8R`        | 11 nt        | 8 nt  |

`B` = batch barcode, `W` = cell barcode, `R` = UMI, `M` = mapping region, `I` = ignored. A last segment without a length (`M` above) takes the rest of the read, and bases after the last segment (the poly-T after the UMI) are ignored, so the defaults fit reads of any length: public uploads come with read 1 of 50–80 nt and read 2 of 15–32 nt. A pair is dropped when read 2 is shorter than its design or read 1 leaves fewer than `marsseq_min_cdna_length` (25) bases of cDNA. A fixed design such as `5I4B45M5I` still works and needs every base.

The rebuild's log (`demultiplex/<sample>/<sample>_marsseq_reformat.log`) gives the read lengths seen, the pairs dropped and the commonest batch barcodes. Its warnings, also in the run's log, flag a design that drops over 5% of the pairs, and batch or cell barcodes that look random (the 32 commonest batch barcodes, or 384 commonest cell barcodes, carry under 60% of the reads), as a wrong position or protocol gives.

**Several runs.** Give each sequencing run its own `sample`: the 4 nt batch barcodes are reused between sequencing batches, so merging runs merges the cells of different plates. A data set that mixes the layouts (e.g. one batch of 6 nt cell barcodes) can set `marsseq_v1` and `marsseq_v2` per sample in the samplesheet's `protocol` column.

**RNA velocity.** Works through the barcode list. With `perform_demultiplexing = false` there is no list (nor a rebuilt barcode read), and STARsolo leaves Velocyto out: `perform_velocity` warns at startup.


## Drop-seq

`dropseq` is Drop-seq as published by Macosko et al. (Cell 2015) and processed by the McCarroll lab's [Drop-seq tools](https://github.com/broadinstitute/Drop-seq). Seq-Well and Dolomite Bio's Nadia use the same ChemGenes beads and read layout, so they run as `dropseq` too. inDrop is a different chemistry and is not covered.

| Read 1 (1-based) | cell barcode | UMI   | poly-T |
| ---------------- | ------------ | ----- | ------ |
| positions        | 1-12         | 13-20 | 21-    |

**Samplesheet.** Read 2 (cDNA) in `fastq_cDNA`, read 1 (barcode + UMI) in `fastq_BC_UMI`. Read 1 is often sequenced longer than 20 nt (21-25 nt, or 32 nt with the extra bases masked to N in some public uploads); its bases after 20 are ignored.

**Whitelist.** None exists: every bead is made in 12 split-and-pool cycles, and carries one random barcode of 4^12. Leave `bc_whitelist` empty: cells are called from the raw matrix by the pipeline's cell-calling step (`cellfilter_method`). As for [MARS-seq](#mars-seq), STARsolo takes the list of every barcode `DROPSEQ_BARCODES` wrote (`<sample>_dropseq_barcodes.txt`) as its whitelist, with exact matching, so it counts the same reads as without a whitelist and RNA velocity works; the barcode check and alevin-fry (which then picks cells by its knee) run without a whitelist. Without a whitelist, STARsolo corrects no barcode. A `bc_whitelist` given for `dropseq` is used as it is, by both mappers and the barcode check. To reproduce a publication's cells, give its barcodes per sample in the samplesheet's `published_barcodes` column instead ([Published cell lists](SAMPLESHEET.md#published-cell-lists)).

**Pre-processing.** `DROPSEQ_BARCODES` (`bin/dropseq_barcodes.py`) reads only read 1 and writes it again, record for record, so read 2 goes on unchanged:

- **trimmed** to 20 nt, the barcode and the UMI;
- **masked**, with an N in the barcode, which STARsolo does not count, when the barcode or UMI holds an N or a base below `dropseq_min_barcode_quality` (10; Drop-seq tools' `FilterBam` drops these reads), or read 1 is shorter than 20 nt;
- **bead synthesis errors repaired.** A bead that missed one of its 12 synthesis cycles carries an 11 nt barcode: read 1 then shows the first UMI base at position 12 (a different base on every molecule) and the first base of the poly-T at position 20, so the bead appears as up to four barcodes that share their first 11 bases, each with UMIs that nearly all end in T. Without a repair each such cell is split in four, and the pieces are often too small to be called. Of the commonest barcodes (`dropseq_synthesis_num_barcodes`, by default twice the sample's `expected_cells`), each with at least `dropseq_synthesis_min_umis` (20) distinct UMIs is judged on the bases of its UMIs. A UMI position is *fixed* when one base makes up at least `dropseq_umi_bias` (0.8) of them:

  | Fixed positions | Class | Written as |
  | --- | --- | --- |
  | none | `ok` | read |
  | only position 8, as T | `missing_base` | the barcode's first 11 bases + a stand-in base; the UMI becomes the barcode's 12th base + its first 7 bases. The bead's barcodes merge into one cell, and its UMIs are its own again. |
  | any other | `other_fixed` | masked |

  This is the rule of the Drop-seq Alignment Cookbook (v1.2, 2016, as used by Macosko et al. and Fincher et al. 2018; its `DetectBeadSynthesisErrors`), implemented from its description: no code of Drop-seq tools is used. Drop-seq tools names a repaired barcode by its 11 bases + `N`. STAR holds no N in a barcode, so the pipeline's 12th base is a stand-in: of A, C, G and T, the one whose barcode has the fewest reads among the barcodes not repaired (reads that carried that barcode join the cell; the log counts them, usually none). A published list in Drop-seq tools' names still matches: a listed barcode ending in N is matched on its first 11 bases ([Published cell lists](SAMPLESHEET.md#published-cell-lists)). Drop-seq tools 2.0 and later also try to find each bead's intended barcode and repair substitution errors; those steps are not done here. Set `dropseq_repair_synthesis = false` to judge and report the barcodes without changing any.

The step writes to `demultiplex/<sample>/`:

- `<sample>_dropseq_BC_UMI.fastq.gz`: the new read 1;
- `<sample>_dropseq_barcodes.txt`: every barcode written, none with an N: STARsolo's whitelist;
- `<sample>_dropseq_synthesis.tsv`: every judged barcode, its reads and UMIs, its fixed positions (e.g. `8T`), its class, what it was written as, and its Drop-seq tools name;
- `<sample>_dropseq_barcodes.log`: the read 1 lengths seen, the reads masked per reason, the judged barcodes per class and the reads repaired. Its warnings, also in the run's log, flag a read 1 as long as a cDNA read (the reads swapped, or a run split wrongly), random-looking barcodes, more than 5 % of reads 1 too short or 30 % masked for quality, and more than 30 % of judged barcodes with a missing base or 10 % with another fixed base. Beads usually show 10-20 % with a missing base.

**STARsolo.** `CB_UMI_Simple` with the barcode at 1-12 and the UMI at 13-20, and `--soloBarcodeReadLength 0`, so a read 1 longer than 20 nt also maps with `perform_demultiplexing = false`. `--clipAdapterType CellRanger4` clips the template-switch oligo at the start of read 2, which shares its first 23 nt with Drop-seq's (`AAGCAGTGGTATCAACGCAGAGTGAATGGG`), and the poly-A at its end.

**RNA velocity.** Works through the barcode list, as for MARS-seq. With `perform_demultiplexing = false` there is no list (nor a prepared read 1), STARsolo runs with `--soloCBwhitelist None` and leaves Velocyto out, and `perform_velocity` warns at startup.


## ScaleBio

Supports the QuantumScale RNA kit (`scalebio_quantum_rna`) and the 3-level RNA v1.1 / Extended Throughput kits (`scalebio_rna_v1_1`).

**Samplesheet.** The cDNA read in `fastq_cDNA`, the other read in `fastq_BC_UMI`, the index reads in `fastq_indices`, the RT wells in `rt` and optionally the PCR wells in `p5`. The samples of a library share its FASTQs, see [ScaleBio samplesheet](SAMPLESHEET.md#scalebio).

#### Read layout

A cell is identified by barcodes spread over several reads. Each one is corrected to its list on its own:

| | `scalebio_quantum_rna` | `scalebio_rna_v1_1` |
| --- | --- | --- |
| cDNA | read 1 | read 2 |
| UMI | read 2, nt 1-8 | read 1, 8 nt after the splint |
| RT barcode (sample) | read 2, nt 9-16 | read 1, 10 nt after the UMI |
| other cell barcodes | index 1: bead barcodes at nt 1-8, 13-20, 25-32 | read 1, nt 1-9: ligation barcode; the splint `TCAGAGC` follows at nt 9 or 10 |
| PCR barcode | index 2 (i5), 8 nt; a well may hold a pool of sequences | index 2 (i5), 10 nt |
| cell barcode | bead 1 + bead 2 + bead 3 + RT + PCR | ligation + RT + PCR |

#### Barcode lists

`bc_whitelist` takes the lists of the kit, in this order:
- QuantumScale: bead 1, bead 2, bead 3, RT, PCR.
- v1.1: ligation, RT, PCR.

ScaleBio's own barcode lists can be given as they are:

| Kit | `bc_whitelist`, in this order |
| --- | --- |
| QuantumScale, Illumina | `quantum_bead_barcode1.txt quantum_bead_barcode2.txt quantum_bead_barcode3.txt quantum_rt.txt quantum_pcr_pool.txt` |
| QuantumScale, Ultima | the same, with `quantum_pcr_ultima.txt` as the PCR list |
| v1.1 / Extended Throughput | `3lvlRNA_lig.txt 3lvlRNA_rt.txt 3lvlRNA_pcr.txt` |

Give local copies, or the files' raw URLs, which are downloaded automatically.

Each list is a headerless text file with one barcode per line:
- an id, then its sequence, separated by tabs or spaces, for example `1A  ACGTACGT`;
- a pooled well lists all its sequences after the id;
- a list of bare sequences is also read, numbered by line.

From FASTQs every barcode of a list must have the length the reads hold. v1.1 reads the ligation barcode as the first 9 nt of read 1, so an 8-nt ligation barcode is listed with the splint's first base, `T`, as its ninth, as `3lvlRNA_lig.txt` does.

#### Demultiplexing

First, `SCALEBIO_PREPARE_BARCODES` checks the lists: no sequence may appear twice, and every barcode must fit its segment. Then `SCALEBIO_DEMUX` processes each lane (or Ultima CRAM) of each library. For every read it:
1. finds the splint (v1.1 only), which places the UMI and RT barcode. Up to 2 mismatches are accepted: after an 8-nt ligation barcode the splint often reads `TCTGAGA` or `TCAGAGA` rather than `TCAGAGC`;
2. corrects every barcode to its list. At most `scalebio_max_mismatches` substitutions are corrected (default 1). An `N` counts as a substitution, and a barcode equally close to two entries is dropped;
3. drops reads whose UMI contains an `N` or is a single repeated base;
4. trims the cDNA with [cutadapt](https://cutadapt.readthedocs.io). It cuts a poly-A run (`A{8}N{100}`) and a poly-G run (`G{12}N{100}`, QuantumScale, up to both removed) or poly-T run (`T{8}N{100}`, v1.1), with an error rate of 0.15 (one error in a run of 8) and a minimum overlap of 2, so that 2 such bases at the end of the read are cut too. Reads shorter than 16 nt are then dropped. Ultima reads are not trimmed again, see [Ultima CRAMs](#ultima-crams);
5. assigns the read to a sample by its RT and PCR wells.

The PCR index orientation on I2 is detected per lane from its first 200,000 reads (`scalebio_i5_revcomp = "auto"`), or set it with `"true"` or `"false"`.

Each sample's reads are written with a new barcode read, which the mapping layout in `conf/seqtech_parameters.config` refers to. It holds the cell barcode, then the UMI:
- **v1.1** (37 nt): the corrected barcodes in list order (ligation 9 nt, RT and PCR 10 nt each), with pooled PCR wells as their first sequence.
- **QuantumScale** (24 nt): its five barcodes together are 40 nt, longer than STARsolo's 31 nt maximum. They also make about 10<sup>9</sup> combinations, too many for its whitelists. So the cell barcode is the cell's combination of list entries, written as one number in 16 bases. It is lossless: `scalebio_demux.py decode --barcodes demultiplex/scalebio/barcodes/barcodes.json --cells barcodes.tsv.gz` gives the bead, RT and PCR ids of each cell barcode.

`SCALEBIO_GATHER` joins a sample's lanes. Demultiplexing cannot be skipped: `perform_demultiplexing` has no effect for ScaleBio.

> [!NOTE]
> The mappers get no whitelist for QuantumScale. The barcodes are already corrected, so STARsolo takes the 16 nt cell barcode as it is (`--soloCBwhitelist None`), and alevin-fry's permit list is the barcodes that occur in the reads, so its full matrix holds every barcode with a read, as STARsolo's raw matrix does. With `cellfilter_method = "star_solocellfilter"` alevin-fry uses its knee, as for every protocol.
>
> For v1.1, STARsolo reads the three barcodes against the per-segment lists and writes a cell as `lig_rt_pcr`. alevin-fry gets a 16 nt code of the cell's list entries instead of the 29 nt barcode, as for [sci-RNA-seq3](#sci-rna-seq3), because its permit-list step needs about 8 GB per sample for a 29 nt barcode. Its permit list is the codes that occur, and its matrix's barcodes are decoded to `lig_rt_pcr` at the end, so both mappers name a cell the same way; `<id>_counts/cell_barcode_codes.tsv` pairs each code with its barcode.

#### Metrics

Per lane, `demultiplex/scalebio/<library>/<chunk>.metrics.json` gives:
- reads per category: `Pass`, `LinkerError`, `BarcodeError`, `UmiFiltered`, `TooShort`, `Unassigned` (valid barcodes, but no sample);
- per barcode: `Exact`, `Corrected`, `Ambiguous`, `NoMatch`, `Error`;
- reads per sample and per RT well.

`demultiplex/scalebio/<sample>/<sample>.scalebio_demux.json` sums them for each sample. Set `scalebio_write_unassigned = true` to also keep the unassigned reads.

#### Ultima CRAMs

Illumina-style CRAMs are converted to FASTQ first, like for any protocol, see [CRAM input](SAMPLESHEET.md#cram-input). Ultima CRAMs (`cram_type = "ultima"`) are read as they are. Each file is one task, and a library's samples again share its files. The read is the cDNA. The Ultima trimmer has already trimmed it, so it is mapped as it is: no poly-A or poly-G trimming, and only empty reads are dropped. The barcodes come from SAM tags:
- `scalebio_ultima_tags` names the tag of each barcode, as `segment=TAG[:START],...`. START is where the barcode begins in the tag's value, for tags that hold a constant linker first. QuantumScale defaults to the tags the Ultima trimmer writes for it, `pcr=RG,bead1=b1,bead2=b2:4,bead3=b3:4,rt=b4`: `b2` and `b3` hold a constant 4 nt before the 8-nt bead barcode. There is no default for v1.1.
- A tag may hold:
  - a barcode sequence, corrected like any other;
  - a sequence longer than the barcode with no START given: the barcode is looked for at its end, then at its start;
  - a barcode id of the list, for example `QSR-1`, which is what `RG` holds;
  - an id or sequence within a longer value, for example a read group `run7-QSR-1`.
- `scalebio_ultima_umi` says where the UMI is. QuantumScale defaults to `tag:UM`, where the Ultima trimmer writes it. It takes either:
  - `tag:XX`, the SAM tag that holds the UMI; or
  - `seq:START:LENGTH`, its place in the read, 0-based. It is cut from the cDNA.

The CRAM header's `@CO` lines describe each tag. Check a read with `samtools view file.cram | head -1`.

#### Mapping

These settings match ScaleBio's own pipeline:
- STARsolo counts `GeneFull_Ex50pAS`;
- it distributes multi-gene reads with `star_soloMultiMappers = "PropUnique"`, so the analysed matrix is `raw/UniqueAndMult-PropUnique.mtx.gz` (see [STARsolo multi-gene reads](CONFIGURATION_PARAMETERS.md#starsolo-multi-gene-reads));
- a read may map to at most 6 loci, where STAR's default is 10 (`--outFilterMultimapNmax 6`, the protocol's `star_extraargs`). Reads at more loci are unmapped, as *mapped to too many loci*. For another limit, give the option with that value in your own `star_extraargs`;
- there is no minimum alignment score (`star_outFilterScoreMin = 0`; most other protocols use 30). A read still has to align over two thirds of its length, as STAR requires by default;
- samples read from Ultima CRAMs are counted on the reverse strand, because Ultima reads are antisense to the gene. Set `star_soloStrand` for another strand.

Two settings are those of the other protocols, and differ from ScaleBio's pipeline:

| Setting | This pipeline | ScaleBio's pipeline | To match it |
|---------|---------------|----------|--------------------|
| UMI filtering and deduplication | `MultiGeneUMI_CR`, `1MM_CR` (Cell Ranger's rules) | `-`, `1MM_All` (STAR's defaults) | `star_soloUMIfiltering = "-"` and `star_soloUMIdedup = "1MM_All"`, together |
| Cell calling | `cellfilter_method`, by default the second derivative | its own cellFinder; STAR's filter is off | not available |

On one QuantumScale library (*C. elegans*, Ultima, 29 million reads) the pipeline, then still with `"EM"`, 10 loci and a minimum score of 30, counted 0.2% more reads on a single gene and 0.8% fewer UMIs than ScaleBio's pipeline. Neither figure depends on the multi-gene method.

On ScaleBio's public v1.1 test data (4 samples) and barcode lists, compared with ScaleBio's pipeline:
- the pipeline assigned the same reads to each sample, and trimmed every read to the same length;
- STARsolo found every barcode and cell ScaleBio's pipeline did. It counted 1% fewer UMIs, and within 0.3% with that pipeline's UMI rules and 10 loci. Per-cell gene profiles correlate with Pearson 0.99.
- alevin-fry counted 5–7% fewer UMIs, with per-cell Pearson 0.96. The trimming leaves 14% of these reads under 31 nt, which a salmon index of 31-mers cannot place, so the ScaleBio protocols build the index from 23-mers (`salmon_index_k = 23`; with 31-mers alevin-fry counted 12–15% fewer). Reads under 23 nt, 8% here, are still left to STARsolo.


## seqspec

For protocols not listed above, set `protocol = "seqspec"` and point `seqspec_file` to a [seqspec](https://github.com/pachterlab/seqspec) file describing the reads. A worked example on the 10x test data is in [examples/seqspec](../examples/seqspec/conf).

**Samplesheet.** The read with the barcode and UMI regions in `fastq_BC_UMI`, the other read with a cDNA region in `fastq_cDNA`. `seqspec` does not take CRAMs.

#### What is read from the file

`SEQSPEC_LAYOUT` (`bin/seqspec_layout.py`) reads the spec's `rna` modality once per run, before any index is built, and writes the layout to `<outdir>/seqspec/seqspec_layout.env`:

- The **barcode read** is the read that covers the `barcode` region(s) and the `umi` region. The **cDNA read** is the other read that covers a `cdna` region.
- **STARsolo**:
  - one barcode region gives `--soloType CB_UMI_Simple` with its start and length, plus `--soloBarcodeReadLength 0`, because fastp may shorten barcode reads;
  - several barcode regions (a split barcode, e.g. between linkers) give `--soloType CB_UMI_Complex` with one `--soloCBposition` per region and `--soloUMIposition`. The whitelist matching then becomes `1MM`, because the protocol's `1MM_multi_Nbase_pseudocounts` works only for `CB_UMI_Simple`.
- **alevin-fry**: `alevin_bc_geometry` lists the barcode regions in the barcode read (e.g. `1[1-9,14-22,27-35]`), and `alevin_umi_geometry` gives the UMI. `alevin_read_geometry` starts where the cDNA starts in the cDNA read, which is usually `2[1-end]`.
- **Whitelists**: if `bc_whitelist` is unset, each barcode region's onlist is its whitelist, in read order. Remote onlists are downloaded and decompressed. Local ones are read relative to the seqspec file's folder, as seqspec does. If a barcode region has no onlist, set `bc_whitelist`. A single barcode without any onlist runs without a whitelist, which also skips the barcode check.

`star_soloTypestring`, `star_soloCBmatchWLtype` and the `alevin_*_geometry` parameters still win when you set them. An option of `star_extraargs` replaces the derived layout's option of the same name, e.g. `--soloBarcodeReadLength`.

#### Limits

The run stops with a message when:
- the barcodes and the UMI are not all in one read;
- there is no UMI, or more than one UMI region;
- no other read covers the cDNA;
- a region up to the end of the barcodes and UMI has a variable length (`min_len` ≠ `max_len`), which leaves no fixed positions.

`seqspec check` runs too, but its findings are only printed. Only the `rna` modality is read.

seqspec's own `seqspec index -t starsolo` is not used. It prints `--soloType` itself, which the pipeline also added, so STAR got the parameter twice and stopped (*duplicate parameter "soloType"*). It also writes the barcode's end position as its length, which is wrong when the barcode does not start the read, and it has no form for split barcodes.

#### Trimming

Off by default for `seqspec`: the reads are mapped as they are, and STARsolo's own `CellRanger4` clipping removes the TSO and poly-A. Set `perform_trimming = true` to trim with fastp first. fastp keeps the pairs in step, so it drops a whole pair when either read fails its quality filter, the barcode read included. On the demo it dropped 42 of 2,375 pairs and trimmed no adapter from either read. Without trimming, the demo's counts are identical to those of `protocol = "10xv3"` on the same reads. The STARsolo settings are those of 10x v3 (`CellRanger4` adapter clipping, `EmptyDrops_CR`); change them through the `star_*` parameters if your protocol differs.


## Known limitations

**Homopolymer UMIs.** A UMI made of one repeated base (`GGGGGGGG`) is a sequencing or synthesis artefact, not a molecule tag, and STARsolo is meant to drop it. With the split-barcode layouts (`--soloType CB_UMI_Complex`: Parse, SPLiT-seq, BD Rhapsody, sci-RNA-seq3, ScaleBio v1.1), STAR 2.7.11b drops only all-A UMIs ([alexdobin/STAR#2715](https://github.com/alexdobin/STAR/issues/2715), item 1g). All-C, all-G and all-T UMIs are counted, adding at most one UMI per cell and gene each.
- ScaleBio is not affected: `SCALEBIO_DEMUX` already drops these reads.
- In the Parse test data, 0.9 % of reads have an all-G UMI, but 99 % of those also lack a valid cell barcode; the counts change by less than 0.01 %. Runs with many poly-G reads, and BD Rhapsody, whose UMI ends the barcode read, may be affected more.
