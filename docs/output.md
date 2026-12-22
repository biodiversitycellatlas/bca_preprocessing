# Output

This page describes every directory and file the pipeline can produce, and how to interpret
them. Which directories appear depends on the options you enabled — see
[Configuration parameters](CONFIGURATION_PARAMETERS.md).

## Table of Contents

1. [Analytical runs and directory naming](#analytical-runs-and-directory-naming)
2. [Directory structure](#directory-structure)
3. [Run information](#run-information) — `pipeline_info/`
4. [Reference files](#reference-files) — `genome/`
5. [Read preparation](#read-preparation) — `demultiplex/`, `fastp/`
6. [Quality control](#quality-control) — `fastqc/`
7. [Mapping: STARsolo](#mapping-starsolo) — `mapping_STARsolo/`
8. [Mapping: alevin-fry](#mapping-alevin-fry) — `mapping_alevin/`
9. [Cell calling](#cell-calling) — `filtered_secondderiv/`, `filtered_published/`
10. [Intronic counts and RNA velocity](#intronic-counts-and-rna-velocity) — `Velocyto/`, `anndata/<id>/<id>_velocity.h5ad`
11. [AnnData conversion](#anndata-conversion) — `anndata/`
12. [Ambient RNA removal](#ambient-rna-removal) — `cellsweep/`
13. [Doublet detection](#doublet-detection) — `doublet_filtering/`
14. [Metacells and filtering](#metacells-and-filtering) — `metacells/`, `filtering_report.html`, `metacell_filtering/`
15. [Optional analyses](#optional-analyses) — `saturation/`, `rRNA_mtDNA/`, `gene_ext/`, `kraken/`
16. [Summary reports](#summary-reports) — `summary_results/`, `dashboard.html`
17. [External pipelines](#external-pipelines)
18. [Which matrix should I use?](#which-matrix-should-i-use)

---

## Analytical runs and directory naming

Before reading the tree below, one concept explains most of it.

A single sample can be quantified more than once in one pipeline run — with STARsolo, with
alevin-fry, and again against a GeneExt-extended annotation. Each of these is an **analytical
run** with its own identifier, formed by appending a suffix to the sample name:

| Suffix | Produced when | Example directory name |
| ------ | ------------- | ---------------------- |
| `_starsolo` | STARsolo mapping (`mapping_software = "starsolo"` or `"both"`) | `sampleA_starsolo` |
| `_alevinfry` | alevin-fry mapping (`mapping_software = "alevin"` or `"both"`) | `sampleA_alevinfry` |
| `_geneext_starsolo` | STARsolo against the extended annotation (`perform_geneext = true`) | `sampleA_geneext_starsolo` |
| `_geneext_alevinfry` | alevin-fry against the extended annotation (`perform_geneext = true`, with a `mapping_software` that runs alevin-fry) | `sampleA_geneext_alevinfry` |
| `_subsampled_starsolo` | STARsolo on subsampled reads (`mapping_software = "alevin_subsampled_starsolo"`) | `sampleA_subsampled_starsolo` |
| `_geneext_subsampled_starsolo` | STARsolo on the same subsampled reads, against the extended annotation (`alevin_subsampled_starsolo` with `perform_geneext = true`) | `sampleA_geneext_subsampled_starsolo` |

Per-sample subdirectories throughout the output are named by the **analytical run**, not by the
sample. So a run of `sampleA` with `mapping_software = "both"`, `perform_geneext = true` and
`geneext_downstream = "both"` produces `sampleA_starsolo`, `sampleA_geneext_starsolo`,
`sampleA_alevinfry` and `sampleA_geneext_alevinfry` side by side. Nothing overwrites anything,
and the dashboard shows all of them together. With the default `geneext_downstream =
"geneext_only"` only the two `_geneext_` runs are made; `mapping_STARsolo/sampleA_starsolo/`
then holds just the alignment GeneExt read (BAM and logs), and appears nowhere else. See
[Which runs GeneExt adds](CONFIGURATION_PARAMETERS.md#which-runs-geneext-adds).

A samplesheet `filtering_report` group is named the same way: `<group><suffix>`, for example
`larva_starsolo`. It appears from `metacells/` onwards, in place of its samples' runs. See
[Combining samples](SAMPLESHEET.md#combining-samples).

Both mappers are built on the same reference: `ref_fasta`, with `ref_fasta_addfeature` appended
when it is set, and `ref_gtf`, or the GeneExt annotation for the `_geneext_` runs.
`ref_gtf_addfeature` is used only by the rRNA metrics.

## Directory structure

```
output_directory/
├── dashboard.html                  # Portable HTML dashboard — start here
├── filtering_report.html           # (Optional) Interactive metacell filtering report
├── filtering_report.before_published.html  # (Optional) The report before bin/annotate_published_results.py rebuilt it
├── versions.yml                    # Software versions of every process that ran
│
├── pipeline_info/                  # Run configuration, samplesheet, parameters
├── genome/                         # Generated reference indices
│
├── demultiplex/                    # (Protocol-dependent) demultiplexed FASTQ files, MARS-seq's and Drop-seq's rebuilt reads
├── fastp/                          # (Protocol-dependent) trimmed FASTQ files
├── fastqc/                         # Quality control reports for raw FASTQ files
│
├── mapping_STARsolo/               # STARsolo alignments, matrices and statistics
├── mapping_alevin/                 # (Optional) alevin-fry matrices and AlevinQC
├── anndata/                        # The cell-called matrix as .h5ad, with doublet and ambient RNA calls — start here
│   └── <analytical_run>/           # <id>.h5ad, and (optional) <id>_velocity.h5ad for RNA velocity
│
├── cellsweep/                      # (Optional) CellSweep ambient RNA removal: plots and top genes
├── doublet_filtering/              # (Optional) Scrublet, scDblFinder and consensus calls
├── metacells/                      # (Optional) Metacell2 metacells and their QC summaries, per sample or group
├── metacell_filtering/             # (Optional) Filtered UMI matrices from the report's selection
│
├── saturation/                     # (Optional) Sequencing saturation analysis
├── rRNA_mtDNA/                     # rRNA, mtDNA and antisense reads (runs with a BAM)
├── gene_ext/                       # (Optional) GeneExt extended annotation, report and log
├── kraken/                         # (Optional) Taxonomic classification of unmapped reads
│
├── summary_results/                # MultiQC report, mapping_stats.tsv, per-cell metrics
│
├── CellRanger_pipeline/            # (Optional) External Cell Ranger outputs
├── ParseBio_pipeline/              # (Optional) External split-pipe outputs
├── BDrhapsody_pipeline/            # (Optional) External BD Rhapsody outputs
└── DropSeqTools_pipeline/          # (Optional) Drop-seq tools outputs
```

---

## Run information

<details markdown="1">
<summary><code>pipeline_info/</code></summary>

| File | Description |
| ---- | ----------- |
| `run_config_<timestamp>.txt` | The full resolved configuration of the run — every parameter as it was actually used. |
| `samplesheet_<timestamp>.csv` | A copy of the samplesheet used. |
| `params_<timestamp>.json` | The run's parameters. Its `trace_report_suffix` names the run's execution trace. |
| `pipeline_dag_<timestamp>.html` | The workflow DAG. |
| `barcode_check.tsv` | One row per sample with the verdict of the [barcode check](CONFIGURATION_PARAMETERS.md#barcode-check) before mapping: `pass`, `fail` or `skipped`, the reads checked, the percentage whose barcode is on the whitelist (also per barcode segment, and as reverse complement), the barcode read length against the layout, the threshold and a note. Only written when the check ran, and overwritten by each run. |
| `mapping_rate_check.tsv` | One row per sample with the verdict of the [mapping-rate check](CONFIGURATION_PARAMETERS.md#mapping-rate-check): mapper, stage (`mid-run` or `final`), reads processed, percentage mapped and threshold. Only written when the check ran, and overwritten by each run. |

Files are timestamp-suffixed rather than overwritten, so repeated runs into the same output
directory accumulate rather than replace.

### Execution reports

Nextflow's execution report, timeline and trace are not in the output directory: they are
written to `execution_reports/` in the directory the pipeline was launched from.

| File | Description |
| ---- | ----------- |
| `execution_report_<timestamp>.html` | Nextflow's execution report: resource usage per process. |
| `execution_timeline_<timestamp>.html` | Nextflow's timeline of task execution. |
| `execution_trace_<timestamp>.txt` | Per-task trace: CPU, memory, I/O, exit status, retries. |

> [!IMPORTANT]
> **Keep the `execution_trace_*.txt` files and `pipeline_info/`.** Together they are the
> input to `bin/resource_efficiency.py`, which reports what your cluster actually used per
> process and recommends adjusted resource requests. See [Resource tuning](RESOURCE_TUNING.md).

The run configuration and samplesheet are also embedded in `dashboard.html`, so a dashboard
found on its own remains self-describing.

The software versions are in `versions.yml` at the top of the output directory: one entry
per process that ran, listing the tools it used, plus a `Workflow` entry with the pipeline and
Nextflow versions. It is rewritten at the end of every run, so it describes the most recent one.

</details>

## Reference files

<details markdown="1">
<summary><code>genome/</code></summary>

Generated reference files, reusable across runs on the same species.

| Path | Produced by | Description |
| ---- | ----------- | ----------- |
| `star_index_<gtf_name>/` | `STARSOLO_INDEX` | STAR genome index, built once per run (`star_index_<gtf_name>_geneext/` for the GeneExt remap). |
| `splici_index/` | `SALMON_SPLICI` | Spliced + intronic (splici) reference (`*_splici*.fa`) and its three-column transcript-to-gene map (`*_t2g_3col.tsv`), used by alevin-fry (`splici_index_geneext/` for the GeneExt remap). |
| `salmon_index/` | `SALMON_INDEX` | Salmon index built on the splici reference (`salmon_index_geneext/` for the GeneExt remap). |
| `ref.fasta` | `MERGE_REF_FASTA` | `ref_fasta` with the records of `ref_fasta_addfeature` appended, when it is set, except those that copy reference sequence. |
| `rrna_regions.tsv` | `PREPARE_ADDFEATURE` | The added rRNA regions the rRNA metrics count, 0-based: the loci of `ref_gtf_addfeature` (`feature`), the records of `ref_fasta_addfeature` (`added_contig`), and the records dropped as copies (`duplicate_contig`). See [Added rRNA reference](CONFIGURATION_PARAMETERS.md#added-rrna-reference). |
| `addfeature_report.tsv` | `PREPARE_ADDFEATURE` | Each added record, kept or dropped as a copy and of what, and each `ref_gtf_addfeature` contig ignored because neither FASTA holds it. |
| `ref_geneext.gtf` | `MERGE_REF_GTF_GENEEXT` | The GeneExt annotation, used by the GeneExt remap (`perform_geneext = true`). |
| `cellranger_ref/` | `CR_PIPELINE_MKREF` | Cell Ranger reference, only when `perform_cellranger = true`. |
| `dropseq_tools_ref/` | `DROPSEQ_TOOLS_MKREF` | Drop-seq tools reference, only when `perform_dropseq_tools = true`: `ref.fasta` (+ `.fai`, `.dict`), `ref.gtf` with a gene and transcript name on every record, `ref.refFlat`, `ref.reduced.gtf` and the `ref.*.intervals` files. `ref.gene_names.tsv` lists each gene's name in Drop-seq tools' matrix and in `ref_gtf`, and `ref.gtf_preparation.log` counts the names filled in. |
| `star_index_<gtf_name>_dropseqtools/` | `DROPSEQ_TOOLS_STAR_INDEX` | The STAR index Drop-seq tools maps to, only when `perform_dropseq_tools = true`. |

> [!TIP]
> Building a STAR index is expensive. Point `star_index` at an existing index to skip
> `STARSOLO_INDEX` on subsequent runs.

</details>

## Read preparation

Which of these appear depends entirely on the protocol. See
[Protocol-specific steps & whitelists](PROTOCOLS_AND_WHITELISTS.md) for what each protocol
triggers.

<details markdown="1">
<summary><code>demultiplex/</code>, <code>fastp/</code></summary>

**`demultiplex/demux_custom/<sample>/`** — Parse Biosciences. Reads assigned to samples by
matching the first barcode against the split-well definition within an edit distance of 2.

**`demultiplex/demux_spipe/`** — Parse Biosciences, when demultiplexing with split-pipe instead
of the built-in demultiplexer.

**`demultiplex/bc1_collapse/<sample>/<sample>_bc1_collapse.log`** — Parse Biosciences, with
`parse_collapse_bc1`: the barcode reads whose round-1 barcode was rewritten to its well's
oligo-dT barcode (by primer type and edit distance), tied between wells, unmatched or too short.
The rewritten reads themselves are not published.

**`demultiplex/<sample>/`** — OAK, written by `OAK_DEMUX`: the reads of one aliquot, selected
on its i7 (optional) and i5 index, as `<sample>_S1_L001_{R1,R2,I1,I2}_001.fastq.gz`, plus
`<sample>_oak_demux.log` with the read counts of the input and after each index step.

**`demux_reads/`** — sci-RNA-seq3, written by `SCIROCKET_DEMUX`:

| File | Description |
| ---- | ----------- |
| `<sample>_R1.fastq.gz` | The synthetic 48 nt barcode read (p7, p5, ligation, RT barcodes + UMI). |
| `<sample>_R2.fastq.gz` | cDNA. |
| `<sample>_R1_discarded*`, `<sample>_R2_discarded*` | Reads that could not be assigned. |
| `<sample>_whitelist_p5*`, `_p7*`, `_ligation*`, `_rt*` | The sample's barcode whitelists: its own p5, p7 and RT barcodes from the samplesheet, and every ligation barcode. The mappers and the barcode check use these for that sample. |

**`demultiplex/scalebio/`** — ScaleBio:

| File | Description |
| ---- | ----------- |
| `barcodes/barcodes.json` | The barcode lists as read: every segment's ids, sequences and canonical sequence. |
| `barcodes/whitelist_<n>_<segment>.txt` | The canonical sequences of each segment, the mappers' whitelists. |
| `<library>/<chunk>.metrics.json` | Per lane of a library: reads per category (`Pass`, `LinkerError`, `BarcodeError`, `UmiFiltered`, `TooShort`, `Unassigned`), `Exact`/`Corrected`/`Ambiguous`/`NoMatch`/`Error` per barcode, reads per sample and per RT well, and the i5 orientation used. |
| `<library>/unassigned.<chunk>_*.fastq.gz` | With `scalebio_write_unassigned`: reads whose wells belong to no sample. |
| `<sample>/<sample>_scalebio_cDNA.fastq.gz` | The sample's trimmed cDNA reads. |
| `<sample>/<sample>_scalebio_BC_UMI.fastq.gz` | The synthetic barcode read: the cell barcode, then the UMI. v1.1 (37 nt): the corrected barcodes in list order. QuantumScale (24 nt): the cell's combination of list entries in 16 nt, decoded by `scalebio_demux.py decode`. |
| `<sample>/<sample>.scalebio_demux.json` | The sample's read count, and the metrics of its libraries summed over their lanes. |

**`demultiplex/<sample>/`** — MARS-seq. Both reads rebuilt so that the batch barcode is
prepended to the cell barcode. The resulting barcode read is 14 nt for v1 (CB 1–10, UMI 11–14)
and 19 nt for v2 (CB 1–11, UMI 12–19). `<sample>_marsseq_barcodes.txt` lists every cell barcode
in it (STARsolo's whitelist), and `<sample>_marsseq_reformat.log` the read lengths, the pairs
dropped, the commonest batch barcodes and any warnings.

**`demultiplex/<sample>/`** — Drop-seq. Read 1 rewritten to 20 nt (CB 1–12, UMI 13–20), with
bead synthesis errors repaired; read 2 is used as it is.

| File | Description |
| ---- | ----------- |
| `<sample>_dropseq_BC_UMI.fastq.gz` | The new read 1. A barcode with a missing base keeps its first 11 bases plus a stand-in base, and its UMI starts with the barcode's 12th base. Reads that are not counted (low quality, too short, another fixed UMI base) get an N in the barcode. |
| `<sample>_dropseq_barcodes.txt` | Every cell barcode in the new read 1, sorted, once each, none with an N: STARsolo's whitelist, so that Velocyto runs. It is not a real whitelist, and the barcode check and alevin-fry ignore it. |
| `<sample>_dropseq_synthesis.tsv` | Every judged barcode: reads, UMIs, fixed UMI positions, class (`ok`, `missing_base`, `other_fixed`), the barcode it was written as, and the Drop-seq tools name (`prefix` + `N`). |
| `<sample>_dropseq_barcodes.log` | Read 1 lengths, reads repaired and masked per reason, barcodes per class, and any warnings. |

**`fastp/`** — Trimmed FASTQ files (`trimmed_<original_name>`), plus fastp's own HTML and JSON
reports.

</details>

## Quality control

<details markdown="1">
<summary><code>fastqc/</code></summary>

Standard FastQC output for the raw FASTQ files: one `*_fastqc.html` and one `*_fastqc.zip` per
input file. The zips are also aggregated into the MultiQC report in `summary_results/`.

These are run on the **raw** input files, before any protocol-specific read manipulation.

</details>

## Mapping: STARsolo

<details markdown="1">
<summary><code>mapping_STARsolo/&lt;analytical_run&gt;/</code></summary>

| File | Description |
| ---- | ----------- |
| `<id>_Solo.out/` | STARsolo output tree — see below. |
| `<id>_Log.final.out` | Alignment summary: input reads, uniquely mapped %, multimapping %, unmapped % by reason. The source of most of the dashboard's Mapping tab. |
| `<id>_Log.out` | Verbose run log, including the resolved parameters STAR ran with. |
| `<id>_Aligned.sortedByCoord.out.bam` | Coordinate-sorted alignments, present when `star_generateBAM = true`. Includes unmapped reads (`--outSAMunmapped Within`), which is what makes the Kraken step possible. Under `run_method = "geneext_only"` with the default `geneext_bam_only` it is written for GeneExt alone: no `CR`/`UR`/`CB`/`UB` tags and no unmapped reads. |
| `<id>_Aligned.sortedByCoord.out.bam.bai` | BAM index. |

Inside `<id>_Solo.out/` there is one directory per requested feature. The first two are produced
by default (`--soloFeatures "Gene GeneFull_Ex50pAS"`):

| Feature | Counts |
| ------- | ------ |
| `Gene/` | Exonic reads only. |
| `GeneFull_Ex50pAS/` | Exonic **and** intronic reads. This is the feature the pipeline uses downstream, and the one comparable to alevin-fry's collapsed USA matrix. |
| `Velocyto/` | Spliced, unspliced and ambiguous counts — the intronic matrix, for RNA velocity. **Only present when `perform_velocity = true`.** See [Intronic counts and RNA velocity](#intronic-counts-and-rna-velocity). |

Every count matrix and its barcode and feature lists are gzipped (`matrix.mtx.gz`,
`barcodes.tsv.gz`, `features.tsv.gz`), as Cell Ranger v3 writes them, here and in every matrix
directory the pipeline writes itself. `scanpy.read_10x_mtx` and Seurat's `Read10X` read such a
directory as it is. The statistics files (`Summary.csv`, `CellReads.stats`,
`UMIperCellSorted.txt`, `Features.stats`, `Barcodes.stats`) stay plain text. alevin-fry's
matrices are not gzipped.

`Gene/` and `GeneFull_Ex50pAS/` each contain:

| Path | Description |
| ---- | ----------- |
| `raw/` | Unfiltered matrix over all barcodes: `matrix.mtx.gz` (unique-gene counts), `features.tsv.gz`, `barcodes.tsv.gz`, and with a multi-gene `star_soloMultiMappers` (default `"EM"`) `UniqueAndMult-EM.mtx.gz`: the unique plus the multi-gene counts, fractional. That one is the matrix analysed downstream. The file names here and below carry the type: ScaleBio defaults to `"PropUnique"`, so it writes `UniqueAndMult-PropUnique.mtx.gz`, `filtered_UniqueAndMult-PropUnique/` and `<id>_PropUnique_UMIperCellSorted.txt`. See [STARsolo multi-gene reads](CONFIGURATION_PARAMETERS.md#starsolo-multi-gene-reads). |
| `filtered/` | STARsolo's own cell-called matrix, unique-gene counts only: the cell set `Summary.csv` describes. Written under every `cellfilter_method`, but used downstream only with `"star_solocellfilter"`. Under `"second_derivative"` and `"manual_cutoff"` it is kept for comparison; the cells the pipeline called are in `filtered_secondderiv/filtered/` (`filtered_published/filtered/` under `"published_barcodes"`). |
| `filtered_UniqueAndMult-EM/` | `GeneFull_Ex50pAS/` only, with `star_solocellfilter` and a multi-gene `star_soloMultiMappers`: the analysed matrix subset to STARsolo's own cells, as `matrix.mtx.gz`. |
| `<id>_UniqueAndMult-EM_statistics.json` | Next to `filtered_UniqueAndMult-EM/`: number of cells, mean and median UMIs per cell, median genes per cell and total genes detected, computed on that matrix. The dashboard reports these three medians/totals instead of `Summary.csv`'s, which count unique-gene UMIs only. |
| `Summary.csv` | Per-sample summary: reads, saturation, cells, median UMIs and genes per cell. Always written from STARsolo's own filter and its unique-gene counts, even when a different cell-calling method or a multi-gene matrix is used. |
| `CellReads.stats` | Per-barcode read statistics. |
| `UMIperCellSorted.txt` | Unique-gene UMI count per barcode, sorted descending. This is STAR's barcode-rank curve, and the input to second-derivative cell calling when the analysed matrix is `matrix.mtx.gz`; with a multi-gene matrix the curve is derived from that matrix instead (`filtered_secondderiv/<id>_EM_UMIperCellSorted.txt`). |
| `Features.stats` | Feature-level assignment statistics. |

Only `GeneFull_Ex50pAS/` gets a `filtered_secondderiv/` directory — it is the feature the
pipeline calls cells on. See [Cell calling](#cell-calling).

</details>

## Mapping: alevin-fry

<details markdown="1">
<summary><code>mapping_alevin/&lt;analytical_run&gt;/</code></summary>

| Path | Description |
| ---- | ----------- |
| `<id>_run/` | `salmon alevin` mapping output. |
| `<id>_run/aux_info/meta_info.json` | Mapping-rate statistics. |
| `<id>_out_permit/` | alevin-fry permit list: every whitelisted barcode with a read (`--unfiltered-pl`), for sciRNAseq3 and QuantumScale every barcode in the reads, or alevin-fry's knee where that does not apply. See [alevin-fry settings](CONFIGURATION_PARAMETERS.md#alevin-fry-variables). |
| `<id>_counts/` | alevin-fry quantification output. |
| `<id>_counts/alevin/` | The count matrix in USA mode: `quants_mat.mtx` (cells × columns), `quants_mat_rows.txt` (barcodes) and `quants_mat_cols.txt` (the gene IDs, then the same IDs with `-U`, then with `-A`). |
| `<id>_counts/quant.json` | Quantification summary. |
| `<id>_counts/cell_meta.tsv` | Per-cell summary statistics. |
| `<id>_counts/cell_barcode_codes.tsv` | sci-RNA-seq3 and ScaleBio v1.1 only: each 16 nt code alevin-fry mapped, with its cell barcode (`p7_p5_lig_rt`, or `lig_rt_pcr` for v1.1). `quants_mat_rows.txt` holds the barcodes; `featureDump.txt`, `<id>_out_permit/` and the AlevinQC report keep the codes. See [sci-RNA-seq3](PROTOCOLS_AND_WHITELISTS.md#sci-rna-seq3) and [ScaleBio](PROTOCOLS_AND_WHITELISTS.md#scalebio). |
| `<id>_counts/alevin/filtered_secondderiv/` | The pipeline's cell-called matrix. See [Cell calling](#cell-calling). |
| `<id>_alevinFry_QC.html` | AlevinQC report. |
| `gene_level_matrix/<datatype>/gene_level/` | The USA matrix collapsed to one count per gene — see below. |

> [!IMPORTANT]
> alevin-fry runs in **USA mode**, so `quants_mat.mtx` carries *three* columns per gene:
> spliced (S), unspliced (U) and ambiguous (A). `COLLAPSE_ALEVIN_USA` sums the blocks selected
> by `alevin_usa_counts` into a single count per gene and writes the result to
> `gene_level_matrix/`. **Use the collapsed matrix**, not the raw USA matrix, unless you
> specifically want the splicing breakdown.
>
> | `alevin_usa_counts` | Sums | STARsolo equivalent |
> | ------------------- | ---- | ------------------- |
> | `SUA` (default) | S + U + A | `GeneFull_Ex50pAS` |
> | `SA` | S + A | `Gene` |
> | `S` | S only | *(none)* |
> | `UA` | U + A | *(none)* |
> | `U` | U only | `Velocyto/` unspliced |
>
> `SUA` is the only setting under which the two mappers' main matrices are directly comparable.
> You do not need to set `alevin_usa_counts = "U"` to get an intronic matrix: with
> `perform_velocity = true` the unspliced block is extracted into its own
> `gene_level_matrix/<datatype>_unspliced/` directory alongside the main matrix. See
> [Intronic counts and RNA velocity](#intronic-counts-and-rna-velocity).

</details>

## Cell calling

<details markdown="1">
<summary><code>filtered_secondderiv/</code> (inside each mapping directory)</summary>

Present when `cellfilter_method = "second_derivative"` (the default) or `"manual_cutoff"`.
The location differs per mapper:

- STARsolo: `mapping_STARsolo/<id>/<id>_Solo.out/GeneFull_Ex50pAS/filtered_secondderiv/`
- alevin-fry: `mapping_alevin/<id>/<id>_counts/alevin/filtered_secondderiv/`

| File | Description |
| ---- | ----------- |
| `filtered/` | The cell-called count matrix: `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`. **This is the matrix most analyses should start from.** For STARsolo it is taken from the analysed raw matrix, so with the default `star_soloMultiMappers` (`"EM"`, or `"PropUnique"` for ScaleBio) it holds the multi-gene (fractional) counts. |
| `<id>_EM_UMIperCellSorted.txt` | The barcode-rank curve derived from the analysed matrix, which the cutoff is read off and the dashboard plots (`<id>_PropUnique_UMIperCellSorted.txt` for ScaleBio, `<id>_Unique_UMIperCellSorted.txt` with `star_soloMultiMappers = "Unique"`). alevin-fry writes the same file as `<id>_alevin_UMIperCellSorted.txt`. |
| `<id>_cutoff.txt` | The UMI threshold that was applied. |
| `<id>_knee_data.json` | The barcode-rank curve and its second derivative, as plotted in the dashboard's Cell Calling tab, plus how the boundary was chosen: the candidate bends and their significance (`candidates`), the ambient test at each tested bend (`ambient_tests`: non-ambient shares above and below, contrast, z), the rule that decided (`selection_rule`, `selection_tier`) and the ambient model (`ambient_model`). |
| `<id>_secondderiv_statistics.json` | Statistics recomputed against this cutoff: number of cells, UMI cutoff, mean reads per cell, median UMIs and genes per cell, total genes detected, noise (% of UMIs in non-cell barcodes), sequencing saturation, and reads required to reach `saturation_target`. |

The cutoff is placed at a bend of the log-log cumulative UMI curve: the bend whose barcodes
above are unlike ambient RNA and whose barcodes below are like it, at the low-count end of its
drop. `expected_cells` only breaks ties between equally good boundaries, so the retained cell
count is **not** pulled towards it. For the details, see
[Cell calling](CONFIGURATION_PARAMETERS.md#cell-calling).

> [!NOTE]
> `Summary.csv` in the STARsolo output is always written from STARsolo's own filter, even when
> second-derivative calling is used. When the two disagree, `<id>_secondderiv_statistics.json`
> is the one that describes the matrix in `filtered/`. Likewise, with `star_solocellfilter` and a
> multi-gene matrix, `GeneFull_Ex50pAS/<id>_UniqueAndMult-EM_statistics.json` describes
> `filtered_UniqueAndMult-EM/`.

</details>

<details markdown="1">
<summary><code>filtered_published/</code> (inside each mapping directory)</summary>

Present when `cellfilter_method = "published_barcodes"`, in place of `filtered_secondderiv/`, at
the same place in each mapping directory. The cells are the sample's
[published list](SAMPLESHEET.md#published-cell-lists), so there is no curve or cutoff.

| File | Description |
| ---- | ----------- |
| `filtered/` | The count matrix of the listed cells that have at least one UMI, from the analysed raw matrix. As `filtered_secondderiv/filtered/`, this is the matrix to start from. |
| `<id>_published_match.json` | How the list matched the sample's barcodes: `n_listed`, `n_found`, `fraction_found`, whether the match needed `_` removed (`matched_on`), the `min_match` it was held to, how many barcodes had a `-1` removed, and up to 20 listed barcodes not found. |
| `<id>_published_statistics.json` | The statistics of `filtered_secondderiv/`'s file, recomputed on these cells, without a UMI cutoff. `cell_call` is `"published_barcodes"`. `n_listed` is the list's length, `n_listed_not_on_axis` counts the listed barcodes the sample does not have, and `n_listed_without_counts` those it has without a UMI; both are left out. |

The dashboard's Cell Calling tab gives the cells from the list, out of the number listed, and
the listed cells left out for having no UMI. `Velocyto/filtered_secondderiv/filtered/` holds the
listed cells too.

</details>

## Intronic counts and RNA velocity

<details markdown="1">
<summary><code>Velocyto/</code>, <code>gene_level_matrix/*_unspliced/</code>, <code>anndata/&lt;analytical_run&gt;/&lt;id&gt;_velocity.h5ad</code></summary>

Produced only when `perform_velocity = true`. Both mappers can split their counts by splicing
status, which is what RNA velocity needs — the unspliced matrix is the intronic count matrix.

**STARsolo** — `mapping_STARsolo/<id>/<id>_Solo.out/Velocyto/`

| Path | Description |
| ---- | ----------- |
| `raw/spliced.mtx.gz` | Counts from UMIs compatible only with the mature mRNA. |
| `raw/unspliced.mtx.gz` | Counts from UMIs overlapping an intron or an exon–intron boundary — **the intronic matrix**. |
| `raw/ambiguous.mtx.gz` | Counts from UMIs that do not discriminate between the two. |
| `raw/barcodes.tsv.gz`, `raw/features.tsv.gz` | The single barcode and feature axis all three matrices share. |
| `filtered/` | STARsolo's own: the same three matrices subset to STAR's cell call on the `Gene` feature (exonic counts, the cells of `Gene/filtered/`), not on `GeneFull_Ex50pAS`. Published as STAR writes it and not used downstream. |
| `filtered_secondderiv/filtered/` | The same three matrices subset to the called cells. Written under **every** `cellfilter_method`, not only the second-derivative ones. **Use this one.** |

The three matrices are mutually exclusive and additive, so no count is double-reported.

STARsolo derives the Velocyto counts from the `Gene` feature, so its own `Velocyto/filtered/`
holds the cells it called on exonic counts. Those can differ from the cells called on
`GeneFull_Ex50pAS`, which the rest of the pipeline uses (on the 10x example: 12 cells against
16). `filtered_secondderiv/filtered/` is therefore derived from `raw/`, subset to the
`GeneFull_Ex50pAS` cell call in force, whichever cell-calling method that is.

**alevin-fry** — `mapping_alevin/<id>/gene_level_matrix/<datatype>_unspliced/`

alevin-fry already quantifies against a splici reference in USA mode, so its unspliced block
is extracted with the same collapse step that produces the main matrix, run with `--counts U`.
This is the counterpart of STARsolo's `unspliced.mtx.gz`.

**Both mappers** — `anndata/<id>/<id>_velocity.h5ad`

A velocity-ready AnnData object of the called cells (`filtered`; alevin-fry's `full` under
`cellfilter_method = "star_solocellfilter"`, where that is its cell call), which is what
scVelo, velocyto and CellRank actually expect. Each mapper's layers follow its own
convention, recorded in `adata.uns["velocity_layers"]`:

| Field | STARsolo | alevin-fry |
| ----- | -------- | ---------- |
| `adata.layers["spliced"]` | Velocyto spliced | S + A, as alevin-fry's velocity tutorial and pyroe define it |
| `adata.layers["unspliced"]` | Velocyto unspliced (the intronic matrix) | U |
| `adata.layers["ambiguous"]` | Velocyto ambiguous | A, for reference: already inside `spliced` |
| `adata.X` | The sum of the three layers | S + U + A |

Compare the two mappers' `spliced` and `unspliced` layers; their ambiguous classes are
defined differently.

> [!IMPORTANT]
> The velocity matrices take their cell set from the `GeneFull_Ex50pAS` cell call rather than a
> cutoff of their own, so `Velocyto/filtered_secondderiv/filtered/barcodes.tsv.gz` is identical to
> `GeneFull_Ex50pAS/filtered_secondderiv/filtered/barcodes.tsv.gz`. All published matrices for a
> sample therefore describe the same cells.

> [!NOTE]
> `adata.X` is **not** expected to equal the `GeneFull_Ex50pAS` matrix. The two features assign
> reads to genes by different rules, so the totals are close but not identical. For the same
> reason, subtracting `Gene` from `GeneFull_Ex50pAS` is *not* a substitute for this output: the
> two are separate counting passes, not a superset and a subset, so the difference is negative
> for some gene/cell pairs and is not an intron-only count.

> [!WARNING]
> These counts cannot be recovered from an existing run — they require a fresh STARsolo pass.
> `run_method = "post_mapping"` will re-stage them from a previous run that set
> `perform_velocity`, but cannot add them to one that did not.

</details>

## AnnData conversion

<details markdown="1">
<summary><code>anndata/&lt;analytical_run&gt;/&lt;id&gt;.h5ad</code></summary>

One `.h5ad` per analytical run: the **cell-called** matrix (the same cells as
`filtered_secondderiv/filtered/`), with the doublet and ambient RNA calls made for it. This
is the starting point for downstream analysis in scanpy, whether or not you use the
filtering report.

It is the **last** step of the filtering workflow, not the first: ambient RNA removal (which
uses the unfiltered matrix, since it models the empty droplets that cell calling removes) and
doublet detection (which uses the cell-called matrix) both work on the `mtx`/`barcodes`/`features`
triplet straight out of the mapper, and their results are merged in here. So the object
carries not only the counts but everything that was called on them:

| Field | Written when |
|-------|--------------|
| `X` | always — the raw counts, with the consensus doublets already removed under `perform_doublet_filtering` |
| `obs["sample_id"]` | always |
| `var["gene_name"]`, `var["feature_type"]` | always — the gene symbol and feature type from STARsolo's `features.tsv`; `var_names` are the gene IDs. alevin-fry's feature file has IDs only, so there `gene_name` is blank and `feature_type` absent |
| `obs["doublet_status"]` | `perform_doublet_detection` — `singlet` / `doublet` |
| `obs["scrublet_call"]`, `obs["scdblfinder_call"]`, `obs["scrublet_score"]`, `obs["scdblfinder_score"]`, `uns["doublet_method"]`, `uns["doublet_callers"]` | as above — each tool's own call and score, the `doublet_consensus_method` that combined them into `doublet_status`, and the tools whose calls it holds. When one caller could not run, its columns are absent and `uns["doublet_callers"]` lists the other alone |
| `uns["doublets_removed"]`, `uns["n_doublets_removed"]` | `perform_doublet_filtering` — the doublets were taken out of `X` before it was packed, so every cell left reads `singlet`; this records that, and how many went |
| `layers["cellsweep"]` | `perform_cellsweep` — CellSweep's denoised counts, aligned to `X`. Every cell has its own row |
| `obs["alpha_hat"]`, `obs["is_empty"]` | as above — per-cell ambient fraction, and CellSweep's empty-droplet call, which is `False` for every cell (CellSweep takes the pipeline's cell call as its cells; see [Ambient RNA removal](#ambient-rna-removal)) |
| `obs["contamination_fraction"]`, `uns["cellsweep_beta"]` | as above — the share of each cell's counts CellSweep treats as noise, (1 − β)·`alpha_hat` + β, and β itself: a global background fraction (about 1 %) drawn from every barcode's counts |
| `obs["celltype"]` | as above — the Leiden clusters CellSweep starts from. A called cell the clustering left out (fewer than 10 genes, or 25 % mitochondrial reads or more) reads `unclustered`; CellSweep fits those cells as one more cell type |
| `obs["cellsweep_celltype"]` | as above — the cell type CellSweep fitted each cell to, and denoised it against. CellSweep may move a cell away from its input cluster, so it can differ from `celltype` |
| `var["ambient_hat"]` | as above — per-gene ambient profile |
| `obs["in_published_list"]` | a `published_barcodes` list in the samplesheet — whether the cell is in the publication's list. Every cell is `True` under `cellfilter_method = "published_barcodes"` |
| `obs["published_<column>"]`, `uns["published_<column>_colors"]` | as above, for a list with more columns — each column of the list, e.g. `published_cell_type`, as a categorical in the order of the list (empty for cells not in it), and its colours as hex in the order of the categories, as scanpy reads them. The colours are there only when the list gives one per category |
| `uns["published_barcodes"]` | as above — the list's file name, its barcodes (`n_listed`), how many are in the object (`n_in_object`) and how many are not (`n_listed_not_in_object`, e.g. listed cells the cell call left out), and `matched_on` (`"exact"`, or `"separator-insensitive"` when the barcodes matched only with `_` removed) |

Keep `X` as the counts you test on (differential expression, pseudobulk), and use
`layers["cellsweep"]` where ambient RNA blurs the picture: clustering, UMAP and marker genes.
Look at where the `doublet_status == "doublet"` cells fall before removing them.

The unfiltered matrices are not converted: their counts are in `mapping_STARsolo/…/raw/` and
`mapping_alevin/`, for tools that need every barcode (SoupX, CellBender, DecontX).

The velocity object `anndata/<id>/<id>_velocity.h5ad` is a separate, terminal output — it is
deliberately not fed to ambient RNA removal or doublet detection, since neither is meaningful
on unspliced counts. See [Intronic counts and RNA velocity](#intronic-counts-and-rna-velocity).

> [!NOTE]
> One exception: alevin-fry with a `cellfilter_method` that does not re-call cells
> (`"star_solocellfilter"`). Its full matrix is then already the cell call, with no empty
> droplets around it, so CellSweep draws its own line on it (a knee plot on
> `expected_cells`). Cells it calls empty read `is_empty = True` and `celltype` and
> `cellsweep_celltype` `"empty"`, with `alpha_hat` and `contamination_fraction` `NaN` and an
> all-zero `layers["cellsweep"]` row — drop them before using the layer.

</details>

## Ambient RNA removal

Controlled by `perform_cellsweep` (`true` by default).
It operates on the **unfiltered** matrix. Its cells are the pipeline's cell call (the barcodes
of `filtered_secondderiv/filtered/`, after doublet removal when that is on); every other
barcode is an empty droplet, from which the ambient profile is estimated. So every called cell
is denoised. The denoised counts and annotations are published in `anndata/<id>/<id>.h5ad`
(see [AnnData conversion](#anndata-conversion)); this directory holds the diagnostics.

<details markdown="1">
<summary><code>cellsweep/&lt;analytical_run&gt;/</code></summary>

| File | Description |
| ---- | ----------- |
| `<id>_ambient_hat_histogram.png` | Distribution of estimated ambient contribution per cell. |
| `<id>_contamination_by_cluster.png` | Per-cell ambient fraction (`alpha_hat`) per Leiden cluster. |
| `<id>_top_ambient_genes.csv` | Genes contributing most to the ambient profile — worth inspecting, since a dominant ambient gene often points at a specific problem. |
| `<id>_umap_comparison.png` | UMAP before vs. after decontamination. |

The dashboard's Cell Filtering tab reproduces the histogram, the top ambient genes and the UMAP
comparison; the per-cluster plot is only here.

</details>

## Doublet detection

<details markdown="1">
<summary><code>doublet_filtering/&lt;analytical_run&gt;/</code></summary>

Present when `perform_doublet_detection = true` (the default). Runs on the **cell-called**
matrix.

| Path | Description |
| ---- | ----------- |
| `scrublet/<id>_scrublet_results.tsv` | Per-barcode Scrublet doublet scores and calls. |
| `scrublet/<id>_doublet_score_histogram.png` | Doublet score distribution, with the threshold the calls use (the automatic one, or the fallback). A clearly bimodal distribution means the automatic threshold is trustworthy. |
| `scdblfinder/<id>_scDblFinder_results.tsv` | Per-barcode scDblFinder scores and calls. |
| `scdblfinder/<id>_scDblFinder_summary.tsv` | Summary counts. |
| `combined/<id>_combined_doublets_w_combined_assignments.tsv` | The consensus call per barcode, combining both methods under `doublet_consensus_method`. When one caller could not run, it holds the other caller's columns and calls alone. |
| `combined/<id>_combined_doublets_summary.tsv` | Consensus summary counts. |
| `<datatype>/<id>_<datatype>_doublet_filter_summary.txt` | What was removed — only when `perform_doublet_filtering = true`. |
| `<datatype>/<id>_<datatype>_doublet_filtering_summary.png` | Visual summary of the filtering. |

> [!NOTE]
> By default doublets are **annotated, not removed** — set `perform_doublet_filtering = true`
> to remove them. Without it, `obs["doublet_status"]` in `anndata/<id>/<id>.h5ad` flags them,
> and the calls in `combined/` are yours to apply. With it, the doublet-free matrix is the `X`
> of that object (and what ambient RNA removal denoises); it is not published separately.
>
> Detection is independent of `perform_cellsweep`: the calls reach `anndata/` whether or not
> CellSweep runs.
>
> Doublet detection can legitimately fail on sparse libraries: scDblFinder's k-nearest-neighbour
> step needs more cells than a poor library retains, and Scrublet needs a bimodal score
> distribution. Both steps are configured to skip rather than abort. When one of them fails,
> the other's calls are used alone (`[WARNING] <tool> could not run on ...` in the run log);
> when both fail, the sample is left unannotated (`[WARNING] No doublet calls for ...`). See
> `perform_doublet_detection` under [Filtering Variables](CONFIGURATION_PARAMETERS.md#filtering-variables).

</details>

## Metacells and filtering

Present when `perform_metacells = true`. Each analytical run's cell-called AnnData object is
grouped into Metacell2 metacells, and `filtering_report.html` turns your choices into a
selection. See
[Metacells and the filtering report](CONFIGURATION_PARAMETERS.md#metacells-and-the-filtering-report).

<details markdown="1">
<summary><code>metacells/</code></summary>

| Path | Description |
| ---- | ----------- |
| `gene_table/gene_table.tsv` | One row per GTF gene: `gene_id`, `gene_name`, `chrom`, `biotype`, `is_mito` (on `mt_contig`), `is_rrna` (biotype matches `grep_rrna`) `pfam` (domains from `pfam_annotation`) and `annot_name` (the name `pfam_annotation` gives, if any). |
| `gene_table/gene_table_stats.json` | How many genes are mitochondrial or rRNA, and the annotation's detected format, and how many of its rows resolved to a gene. |
| `<id>/<id>_mc2_cells.h5ad` | Every called cell: `anndata/<id>/<id>.h5ad` with the metacell step's additions. `X` holds the raw counts, `obs["metacell"]` its group, plus per-cell `total_umis`, `pct_mito`, `pct_rrna`, the doublet call, CellSweep's `alpha_hat` and `layers["cellsweep"]` when available. `var["is_mito"]`, `var["is_rrna"]`, `var["pfam"]` and `var["annot_name"]` come from the gene table; `var["gene_name"]` keeps the matrix's own symbol and takes the gene table's only where the matrix has none (all of alevin-fry's). A gene the two name differently is logged. `uns["mc_fingerprint"]` identifies the assignment. `obsm["X_mc_umap"]` places every cell on the metacells' UMAP (when there is one): at half its own metacell's position and half the mean of the 5 metacells most like it among the 30 nearest its own (Pearson r of log2(CP10k + 1) over the 1,000 genes that vary most across metacells, weighted by r²); a cell of a pseudo-group at the mean of the 5 metacells most like it. |
| `<id>/<id>_mc2_metacells.h5ad` | One row per group, with summed raw UMIs over every gene and the group's QC in `obs`: cells, UMIs, mito %, doublet %, mean `alpha_hat`, UMAP coordinates, top markers, and `max_lfc` and `n_genes_lfc1`: the highest log2 fold change of any gene over the median metacell, and the number of genes above log2 FC 1 (non-mitochondrial genes with at least 5 UMIs in the metacell; empty for the pseudo-groups). |
| `<id>/<id>_mc_summary.json` | The report's input for this sample: per metacell (with the two fold-change numbers above), per cell (barcode, group, UMIs, genes, mito and rRNA UMIs, doublet call, `alpha_hat`) and per gene (totals, cells, specificity τ), plus the metacell profiles of every marker, the 500 most expressed genes and the 1,000 that vary most across metacells (among those with at least one UMI per metacell on average), which the report correlates. About 3–5 MB per 100,000 cells. For a sample with too few cells it holds `status: skipped` and the reason, and the two h5ad files are absent. A sample whose Metacell2 run failed (the run log warns about it) has no folder; `filtering_report.html` still lists it as having no metacells, with that reason. |

Besides the metacells (named as Metacell2 names them, e.g. `M12.34`), `obs["metacell"]` uses two
pseudo-groups: `__outliers__` for cells Metacell2 left out of every metacell, and `__excluded__`
for cells it never grouped (outside `mc2_min_cell_umis`/`mc2_max_cell_umis`).

A `filtering_report` group (see [Combining samples](SAMPLESHEET.md#combining-samples)) has its
directory `<group><suffix>/`, with the three files above and one more:

| Path | Description |
| ---- | ----------- |
| `<id>/<id>_group_members.tsv` | The samples pooled, with their analytical run and their cells. |

The group's `_mc2_cells.h5ad` holds the samples' cell-called objects, pooled. Cells are named
`<sample>:<barcode>`; `obs["sample"]` gives each cell's sample and `obs["sample_id"]` its
analytical run. Each sample keeps its own CellSweep values. `var["ambient_hat"]` is the
samples' mean weighted by their cells, and `var["ambient_hat:<sample>"]` keeps each sample's
own; `uns["cellsweep_beta"]` and `uns["cellsweep_beta:<sample>"]` likewise. `uns["group_members"]` lists the samples. With published cell lists, `obs["in_published_list"]` is empty for a sample without one, the `published_<column>` categories are joined across the samples, and `uns["published_barcodes:<sample>"]` keeps each sample's counts. Its `_mc_summary.json` adds the samples
(`sample.members`), each cell's sample (`cells.member`) and each metacell's cells per sample
(`member_counts`).

</details>

<details markdown="1">
<summary><code>filtering_report.html</code></summary>

A single HTML file covering every analytical run, selected with a dropdown. Plotly loads from
its CDN, so the first view needs an internet connection.

When published cell lists were added to a finished run with `bin/annotate_published_results.py`
(see [Adding a list to a finished run](SAMPLESHEET.md#adding-a-list-to-a-finished-run)), this
report is rebuilt with them, and the previous one is kept as `filtering_report.before_published.html`.

| Tab | Contents |
| --- | -------- |
| Cell-level filtering | Per-cell histograms with draggable thresholds: UMIs per cell (a minimum and a maximum, with Metacell2's UMI range marked; Metacell2's minimum removes no cell, the cells below it go to `__excluded__`. With STARsolo's `CellReads.stats`, every raw barcode is drawn behind the called cells as a grey area, from a decade below the fewest UMIs of a called cell, on a log y axis that a *Log y* box switches off, so where cell calling cut shows; in a pooled group, the members' barcodes summed, each member cell-called on its own cutoff), mitochondrial and rRNA reads (% of each cell's mapped reads, as in the QC dashboard; % of UMIs without per-cell read counts) and CellSweep's ambient RNA fraction α. Doublets: one bar per group of callers (Scrublet only, scDblFinder only, both); click a bar to exclude that group, or tick the box to exclude the consensus calls. Sequencing depth against UMIs per cell, shaded by saturation band (0–50, 50–80, 80–90, > 90 %) with rays at 0, 50, 80 and 90 %, and a minimum sequencing saturation drawn as a ray to drag. Below, one scatterplot of any two per-cell metrics (UMIs, genes, mitochondrial and rRNA %, α, reads, saturation, both doublet scores), with quick views of the usual pairs (genes, mitochondrial, rRNA and ambient RNA against UMIs; UMIs against reads; the two doublet scores), coloured by filter status, member sample (the default for a pooled group), doublet calls or a third metric, with kept and excluded cells along each axis (a group hidden from the legend leaves these histograms too); counts are on log axes, the others clipped at the 99.5th percentile. When no gene and no read lies on `mt_contig`, the mitochondrial card says so, naming the contigs it looked for. With a published cell list (only for a sample that has one), a *Provided cell whitelist* card counts the cells *Included in the cell whitelist*, *Not found in the cell whitelist* and, in a pooled group, of a member with no list (*Sample not present in cell whitelist*), one thin bar each. A click on a bar excludes that group or keeps it again (its label then bold and marked ✕), as on the doublet card; the box *Keep only cells in the provided whitelist* excludes the last two groups. Excluded cells read `not_published` in the selection, whose `cell_rules` give `only_published` and, once a bar is clicked, `exclude_published_groups` (of `listed`, `unlisted`, `no_list`); the scatterplot can be coloured by the list and by each of its columns (*Whitelist: cell type*), in the list's own colours when it gives them. On the legend's line, at the right end of the scatterplot (left of its side histogram), the number of cells inside its window, updated as it is zoomed or panned. |
| Metacell-level filtering | A scatterplot of two QC metrics per metacell: median UMIs per cell, rRNA %, doublets per caller (*Doublets: Scrublet*, *Doublets: scDblFinder*, *Doublets: both callers*; the consensus, which the pipeline's `max_doublet_pct` sets, is *both callers* under `AnySinglet` and an extra *Doublets: either caller (consensus)* under `AnyDoublet`; with one caller only, that caller's), cells in the provided whitelist %, cells filtered at the cell level %, max log2 fold change, genes above log2 FC 1, ambient RNA % (mean CellSweep α), mito % and cells. Each is over the cells the cell level keeps, except the two fold changes and the cells filtered (all cells); the hover gives each metacell's cells filtered at the cell level, its whitelist share and its doublets per caller, and the table their columns. The selection records the new thresholds as `metacell_rules.max_doublet_scrublet_pct`, `max_doublet_scdblfinder_pct`, `max_doublet_both_pct`, `min_whitelist_pct` and `max_cells_filtered_pct`. Every metric has a threshold (a maximum for the percentages, a minimum for the others), switched on and set in the plot's bar for the axis that shows it and drawn there as a dashed line to drag; thresholds still on for metrics not plotted are listed, each a button that plots it. Click or lasso a metacell to blacklist it. A metric the sample lacks is left out, with the reason. Its *Colour by* menu colours the metacells by filter status, by member sample (a pooled group: the sample most of its cells come from), by each column of a published cell list (the category most of a metacell's cells have, with its share in the hover), or by any of its metrics; an excluded metacell keeps its reason's marker, drawn open. Beside it, Metacell2's UMAP (click or lasso to blacklist), with every cell drawn faintly behind the metacells at its `obsm["X_mc_umap"]` place, grey where the cell level keeps it and orange where it filters it (a lasso leaves them alone; for a summary written before, the cells are scattered around their own metacell instead, and the panel says so), with the same *Colour by* menu and the gene a marker was last clicked for. Under each plot, its legend (a click hides a group or shows it again) and, at the right, its *Colour by* menu; the legend wraps before it reaches the menu. A colouring by value has a colour bar on the plot's right instead. Below, a heatmap of the marker genes, where a click anywhere in a metacell's column (its strips or its squares) blacklists it or takes it off again, and a shift-click after it does the same to every metacell in between (the frame shows that range while shift is held); under the status strip, once the cell level filters a cell of a metacell shown, a strip of the share of each metacell's cells it filters (white none, dark orange all; its key beside the heatmap's), and a see-through frame beside the column under the pointer from the top strip to the bottom one. It opens on the fold-change view (10 genes per category, FC ≥ 1.5, clip FC ≤ 16), and can be coloured by log2 enrichment over the median metacell (the metacells clustered, each metacell's markers down a diagonal) or by fold change over the median metacell (white below a threshold, FC ≥ 1.5 to 4, darkest from a clip, FC ≤ 4 to 16), switched under the panel's description, at the right, with the fold-change menus ("Fold change settings:") on the same line; the colour key is in the heatmap's bottom right corner. With a published cell list, the fold-change view shows the 2, 3, 5 or 10 genes most enriched in each category most of a metacell's cells have (a column of the list picked where it has several), over the metacells in the enrichment view's clustered order with each gene on the row of the metacell it peaks in, of the genes the summary holds profiles for; the categories' colours frame the heatmap in strips above and below it, and a click on either strip blacklists the metacell or takes it off again, as on the status strip. Without a list the fold-change view shows the markers as the enrichment view does. Up to 150 rows are named; a click on a gene's name colours the UMAP by it. A sortable metacell table with each metacell's status (Metacell2's two pseudo-groups, `__outliers__` and `__excluded__`, are on the blacklist by default; untick one to keep its cells); clicking a marker there colours the UMAP by it. Its blacklist box is ticked for every metacell left out: a metacell a threshold excludes can be unticked to keep it anyway (its reasons shown struck through; ticked again, the threshold excludes it; `metacell_rules.keep_anyway` in the selection), except one the cell level left without cells. |
| Gene-level filtering | Gene names longer than 20 characters are cut short in the heatmap and the gene table (the whole name is in the hover). Ranked total UMIs per gene and their histogram, with a draggable minimum and/or maximum. Beside them, CellSweep's ambient share per gene, with a maximum. Every PFAM domain by its share of UMIs, with its number of genes: the finder above the columns narrows the chart to the domains its text or regular expression matches, shown in a head on top of the chart whose *Blacklist N matching domains* button blacklists them (and, once all are, *Remove N matching domains from blacklist* takes them off; the search stays), and a click selects a domain and lists its genes beside it, under a head with the domain's genes and a button that blacklists it or removes it from the blacklist (its label says which the domain is). Domains, top genes and the selected gene sit in three numbered columns, under a strip that shows the domain the genes are narrowed to (cleared there) and the gene open, with a finder that opens any gene by name or ID, or selects a domain by its name or by an expression only one domain matches (a list suggests both). Co-expression across metacells is Pearson r of log(1 + CP10k), over the kept metacells (all of them when fewer than 5 are kept). Beside the domains, the 50 genes with most UMIs in those metacells (of the selected domain, or of every domain the finder's text or expression matches): as bars, their mean share of a metacell's UMIs (each metacell counting the same) with their UMIs in those metacells written beside, and under the bars what the genes shown add up to: their UMIs as a share of all UMIs in those metacells (pooled, so larger metacells weigh more; the share excluding them would take out), of the genes with a metacell profile only; with a domain selected, the domain card's own figure under it, which differs as the card counts every gene of the domain over all called cells, before any filtering, next to a clustered heatmap of their correlations, each bar beside its row; a click on a bar or a square selects the gene of its row. Beside that, with no gene selected (as the tab opens), every gene by its total UMIs, ranked, across the whole card, the heatmap's genes ringed in their status colour: a box or lasso there narrows the heatmap to the genes inside it and the domains to theirs (their shares then of those genes' UMIs), until *Reset selection* (or the strip's cross). With a gene selected, the total UMIs take the card's top half (the gene marked) and its correlation curve the bottom half (every profiled gene ranked by r with it, where a module shows as a plateau before the drop), with a band of r, dragged on the curve or typed in, whose kept genes can be blacklisted at once (e.g. a mitochondrial, ribosomal or stress module), and taken off the blacklist again at once; the gene's cross in the strip closes the curve. The bar charts scroll under a fixed axis. A sortable table of all genes with their status, τ and three most co-expressed genes (worked out in background workers, one per core up to 6, so the tab opens at once and the column reads "computing…" until they are done) (or why a gene has none: most are too sparse to correlate, with fewer UMIs than one per metacell; the heatmap shows such genes in a grey band), searched with text or a regular expression (e.g. `^mt-`), whose kept matches can be blacklisted at once; a gene an excluded domain carries can be unticked to keep it alone (`gene_rules.pfam_keep` in the selection), and a gene the total-UMI or ambient threshold excludes, ticked through it, can be unticked to keep it anyway (`gene_rules.keep_anyway`). |

Every plot and table shows what the current settings exclude, and the summary at the top lists the settings in force and the running totals; there is no separate list of excluded items.
| Export selection | *Apply settings to all samples* and *Reset all samples to defaults*, then three steps: a table of every sample with the status of its three levels (*Applied* or *Pending*) and what it keeps, the download of `metacell_selection.json`, and the rerun that applies it. Below them, *Load selection* continues from an earlier export. |

The levels act in the pipeline's order. The cell level removes single cells. The metacell level
judges each metacell on the cells left (Metacell2 is not rerun; its numbers are summed again).
A cell is kept when it passes the cell level and its metacell is kept. Gene totals are over all
called cells. Per-cell reads and saturation come from STARsolo's `CellReads.stats`, and per-cell
mitochondrial and rRNA reads from `rRNA_mtDNA/<id>_barcode_reads.tsv.gz`. rRNA regions
(`ref_gtf_addfeature`, `ref_fasta_addfeature`) are counted from reads only, never as genes, so a
cell's rRNA share needs those read counts. An alevin-fry run borrows the STARsolo run's of the
same sample when at least 90 % of its barcodes match.

Each sample has its own settings at each level. A level is *pending* until you open its tab
with the sample selected, which applies it, or copy another sample's settings with *Apply
settings to all samples* (which leaves each sample's blacklists alone). Only samples with every
level applied go into the selection.

A `filtering_report` group is one entry of the selector, labelled with its number of samples.
Its statistics list the samples and their cells. Its mtDNA, rRNA and antisense read percentages
are the samples' own, weighted by their cells. Each cell's reads come from its own sample's
`CellReads.stats`. The metacell table gains a *Main sample %* column: the share of each
metacell's cells from the sample it holds most of. The hover text of a metacell gives the full
split.

The report remembers your choices in the browser between visits. *Reset all samples to
defaults* clears them.

</details>

<details markdown="1">
<summary><code>metacell_filtering/&lt;analytical_run&gt;/&lt;id&gt;_final/</code></summary>

Written by the `-resume --metacell_selection metacell_selection.json` rerun.

| Path | Description |
| ---- | ----------- |
| `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz` | The kept cells × kept genes, raw UMIs, in the 10x orientation. |
| `<id>_final.h5ad` | The same cells, with `obs["metacell"]`, the per-cell QC and annotations, and `layers["cellsweep"]` when present. Under `metacell_gene_mode = "flag"` every gene is kept, with `var["pass_filter"]` and `var["exclusion_reasons"]`. |
| `<id>_final_metacells.h5ad` | The kept metacells × genes, summed raw UMIs. |
| `<id>_filter_summary.json` | What was kept and from what (cells, metacells, genes, UMIs), the cells the cell level excluded, and the cell, metacell and gene rules the selection recorded. For a group, also the cells kept per sample (`members_cells_kept`). |
| `members/<sample>/` | Only for a `filtering_report` group: each sample's kept cells on their own, as `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz` and `<sample>_final.h5ad`. The barcodes are the sample's own again, without the `<sample>:` prefix. |

</details>

## Optional analyses

<details markdown="1">
<summary><code>saturation/&lt;analytical_run&gt;/</code></summary>

Produced when saturation analysis is enabled. Reads are progressively downsampled and the
library re-quantified at each depth.

| File | Description |
| ---- | ----------- |
| `saturation_output.tsv` | The saturation table: reads sampled against genes and UMIs detected. |
| `<id>_saturation.png` | Saturation curve, with `saturation_target` marked. |
| `<id>_saturation_residuals.png` | Residuals of the curve fit. |
| `<id>_saturation.log` | Fit log, including the estimated reads needed to reach the target. |

Both images appear in the dashboard's Saturation tab.

</details>

<details markdown="1">
<summary><code>rRNA_mtDNA/</code></summary>

Produced for every STARsolo run when `star_generateBAM = true`, by one pass over its BAM
(`CALC_READ_METRICS`).

| File | Description |
| ---- | ----------- |
| `<id>_mt_rrna_metrics.txt` | mtDNA and rRNA read counts and percentages, for the whole library and for the called cells, plus the split of mtDNA reads by strand. A CSV file whose metric names are quoted, because they contain commas. |
| `<id>_antisense_metrics.txt` | Uniquely mapped reads sense and antisense to genes, from STARsolo's `CellReads.stats`, and the antisense percentage of the two together, also split into exonic and intronic. For the whole library and for the called cells. Not produced when `star_soloStrand = "Unstranded"`, or without `CellReads.stats`. |
| `<id>_barcode_reads.tsv.gz` | Mapped, mtDNA and rRNA reads (primary alignment) of every barcode, from the same pass. A gzipped TSV with the columns `CB`, `MappedReads`, `MTReads` and `rRNAReads`. The per-cell metrics are computed from it. |

**Reads and alignments.** STAR writes one BAM record per alignment, so a read mapped to six
loci has six records. Every metric named "reads" counts each read once, at its primary
alignment. Only the rows named "alignments (all alignments)" count every record. Those rows are
diagnostics: they show where multimapper alignments land, such as rRNA repeats and nuclear
copies of mtDNA (NUMTs).

**mtDNA reads** are reads whose primary alignment is on a contig listed in `mt_contig`, i.e.
on the mitochondrial genome. The name describes where the read maps, not the molecule it came
from. In RNA-seq nearly all of these reads come from mitochondrially encoded transcripts. This
is the read-level counterpart of `percent.mt` / `pct_counts_mt`.

**rRNA reads** are reads with an aligned block overlapping, by at least 1 bp, either:
- a feature of `ref_gtf` whose biotype contains "rRNA" (rRNA, Mt_rRNA, rRNA_pseudogene, …);
- a locus of `ref_gtf_addfeature`;
- a contig of `ref_fasta_addfeature`, over its whole length (`genome/rrna_regions.tsv`).

Mt_rRNA (MT-RNR1/2)
is polyadenylated and is often most of the rRNA signal in poly(A)-captured libraries. A read on
it is both an mtDNA and an rRNA read, so the two percentages overlap and must not be summed.

The metrics, each as a count and a percentage:

| Denominator | Meaning |
| ----------- | ------- |
| `of mapped reads, primary alignment` | The headline value. Nuclear rRNA comes from multi-copy arrays and multimaps, so this is the fraction of reads that are rRNA. |
| `of uniquely mapped reads` | Uniquely mapped reads only (NH = 1). A lower bound for rRNA. For mtDNA, the gap to the mapped-reads value shows how much of the signal is ambiguous with NUMTs. |
| `of multimapped reads, primary alignment` | Multimappers only, each at its primary alignment. |
| `of multimapped read alignments, all alignments` | Every alignment of every multimapper (diagnostic). |
| `…, called cells` | The mapped and uniquely mapped values again, restricted to the barcodes of the filtered matrix. This is the cell set from cell calling, before doublet removal and CellSweep. `N/A` when no filtered matrix exists. |

Rows without a scope cover the whole BAM: empty droplets, ambient RNA and barcodes outside the
whitelist included. The two scopes can differ a lot. In single-nucleus data mitochondrial
transcripts concentrate in the ambient fraction, so a library value well above the called-cell
value points to ambient contamination.

**mtDNA reads by origin.** The mtDNA reads are split into those sense to a mitochondrial gene,
antisense to one, and outside every mitochondrial gene, as percentages of the mtDNA reads. The
genes are the exon rows of the main annotation on `mt_contig`. Transcripts land sense to the
genes. Fragments of mtDNA itself land on both strands about equally and also cover
untranscribed stretches. The mitochondrial genome is transcribed from both strands almost end
to end (L-strand transcripts, 7S RNA from the control region), so this is not a measurement of
DNA contamination but an upper bound on it. The useful comparison is the antisense share here
against the genome-wide antisense share in `<id>_antisense_metrics.txt` (the exonic one is the
closer match, since the mitochondrial split counts exons only): a markedly higher
value on the mitochondrial genome suggests DNA-derived reads. In poly(dT)-primed protocols DNA
is captured only through internal priming, so values near the genome-wide background are
expected. When `star_soloStrand = "Unstranded"`, only the share outside the genes is reported.

**Reads vs UMIs.** These are read percentages. They include PCR duplicates, so they differ from
UMI-based fractions such as the metacell report's mitochondrial UMI percentage, or a
`percent.mt` threshold set downstream.

High rRNA is usually a library preparation issue. High mtDNA in called cells usually indicates
stressed or damaged cells. In single-nucleus data it indicates cytoplasmic or ambient
contamination instead, since nuclei hold no mitochondria. Both are surfaced in the dashboard's
Mapping tab and in the per-cell metrics.

**Antisense reads.** STARsolo counts the strand set by `star_soloStrand`, and flags every
uniquely mapped read as exonic, intronic, exonicAS or intronicAS against the `GeneFull_Ex50pAS`
gene model (`CellReads.stats`, written with `soloCellReadStats Standard`, with or without
`perform_velocity`). The antisense percentage is `(exonicAS + intronicAS)` over all four, so it
uses the same alignments, gene model and strand as the count matrix and needs no pass over the
BAM. The library value sums every barcode, `CBnotInPasslist` included; the called-cell value
sums the filtered matrix's barcodes. `GeneFull_Ex50pAS` leaves fully exonic antisense reads out
of the matrix; intronic antisense reads can still be counted in it. A high antisense share
points to a wrong `star_soloStrand`, to internal priming on the opposite strand, or to
DNA-derived reads. The library value appears in the Quality Metrics card of the dashboard's
Mapping tab, and the metacell report shows the called-cell value.

</details>

<details markdown="1">
<summary><code>gene_ext/</code></summary>

Produced when `perform_geneext = true` or `run_method = "geneext_only"`.

| File | Description |
| ---- | ----------- |
| `geneext.gtf` | The extended gene annotation. |
| `geneext.gtf.Report.html` | GeneExt's own standalone report, including the per-gene extension table. |
| `geneext.gtf.GeneExt.log` | GeneExt's run log. |

GeneExt is run **once** on the merged alignments of all samples in the run, not per sample —
pooling gives enough 3′ coverage to support extensions that a single sample would not.

Because they are pooled, every sample is first capped at `geneext_subsample_nreads` reads
(50M by default), so a deeply sequenced sample cannot dominate the MACS2 peaks that decide
each gene's extension. Samples already under the cap are merged untouched, and a run with a
single sample is not subsampled at all. This is not the
same as `geneext_subsamplebam`, which is GeneExt's own cap on the *merged* BAM and downsamples
every sample by the same fraction, leaving the imbalance in place.

The headline statistics from `geneext.gtf.Report.html` — how many genes were extended and by
how much, how the MACS2 peaks were filtered, and which `--maxdist` was used — are summarised
in the dashboard's **Gene Extension** tab. The per-gene extension table is not duplicated
there; open `geneext.gtf.Report.html` for it.

GeneExt always reads STARsolo alignments of the full data. With `mapping_software = "alevin"`
or `"alevin_subsampled_starsolo"`, or with `geneext_downstream = "geneext_only"`, that is a
STARsolo pass mapped for GeneExt alone, stripped to the BAM.

With `perform_geneext = true`, the pipeline then rebuilds the index and re-maps against
`geneext.gtf` with every mapper of `mapping_software`: `_geneext_starsolo` (or
`_geneext_subsampled_starsolo`, on the subsample) and `_geneext_alevinfry` analytical runs.
By default (`geneext_downstream = "geneext_only"`) these are the only runs reported and
analysed downstream. With `geneext_downstream = "both"` the standard runs are kept as well,
and comparing `<sample>_starsolo` against `<sample>_geneext_starsolo` in the dashboard shows
exactly what the extension changed.

With `run_method = "geneext_only"` only that STARsolo pass is mapped and the pipeline stops here, which is the mode to use when you
want to generate a reference improvement once and reuse it across many runs — pass it back as
`ref_gtf` on subsequent runs. In that mode `mapping_STARsolo/` carries the logs and the BAM
but no count matrices, no cell calls and no saturation curves: the steps that produce them
feed only the reporting that this mode never reaches. Set `geneext_bam_only = false` to map
as a `standard` run would and still stop after GeneExt — see
[The `geneext_only` run method](CONFIGURATION_PARAMETERS.md#the-geneext_only-run-method).

</details>

<details markdown="1">
<summary><code>kraken/</code></summary>

Produced when `perform_kraken = true`. Requires `star_generateBAM = true`, since the unmapped
reads are extracted from the BAM.

| File | Description |
| ---- | ----------- |
| `<analytical_run>.k2report` | Kraken 2 report: reads assigned per taxon, with the standard rank hierarchy. |
| `<analytical_run>*.sankey.html` | Pavian Sankey diagram of the classification. |

The Sankey data are embedded into the dashboard's Taxonomic Classification tab, so you do not
need to open these files separately.

</details>

## Summary reports

<details markdown="1">
<summary><code>dashboard.html</code></summary>

**The place to start.** A single self-contained HTML file — no server, no installation, no
network access needed beyond loading the plotting library. Open it in any browser, or send it
to a collaborator.

Seven tabs, plus one that appears only when the run produced an extended annotation:

| Tab | Content |
| --- | ------- |
| **Mapping** | Read counts, Q30 rates, barcodes on the whitelist (the [barcode check](CONFIGURATION_PARAMETERS.md#barcode-check)'s exact matches on the first reads, and STARsolo's `Reads With Valid Barcodes` for the whole run), uniquely/multi/unmapped percentages, intronic read percentage, rRNA and mtDNA read percentages (library and called cells, and mtDNA reads by strand; see `rRNA_mtDNA/`), cells, saturation, median UMIs and genes. Includes a cross-sample overview table. |
| **Cell Calling** | Barcode-rank knee curves and second-derivative curves per sample, with the chosen cutoff marked, alongside `expected_cells` and the cutoffs each method would have chosen. |
| **Saturation** | Saturation and residual curves. |
| **Per-Cell Visualizations** | Per-cell scatter over intronic %, mtDNA %, rRNA %, mapped reads and cell/non-cell status. |
| **Taxonomic Classification** | The Kraken 2 Sankey diagram. |
| **Cell Filtering** | CellSweep ambient-contribution histogram, top ambient genes and UMAP comparison. |
| **Gene Extension** | Only with `perform_geneext = true`. How many genes GeneExt extended and by how much, the 3′-extension length distribution, the MACS2 peak-filtering flow and coverage threshold, the `--maxdist` that was applied and any annotation fixes GeneExt made. |
| **Configurations** | The run configuration merged with each sample's samplesheet row. |

When the samplesheet has `qc_report` groups (see
[Combining samples](SAMPLESHEET.md#combining-samples)), a **Sample groups** box appears below the
summary. It has a table of each group's samples with a pooled row, every sample's barcode-rank
curve on one plot, and the mapped reads per called cell of every sample side by side. The summary
table gains a *Group* column and the pooled rows, and the sample selector lists the samples under
their group. Values that can only be approximated in the pooled row are marked ≈.

All analytical runs of a sample appear together, so STARsolo, alevin-fry and GeneExt results
are compared side by side. The Gene Extension tab is the exception: GeneExt runs once per
pipeline run on the merged alignments of every sample, so that tab describes the extended
annotation as a whole and does not follow the sample selector.

> [!NOTE]
> The dashboard embeds curves as data rather than images, so its size scales with barcode
> count. Curves are therefore thinned under fixed budgets (3,000 points for knee and
> second-derivative curves, 50,000 non-cell barcodes), uniformly in log10(rank) so the
> rendering is visually indistinguishable from the complete curve on log axes. **Every reported
> number — cell counts, medians, thresholds, saturation — is computed upstream on complete data
> and is unaffected.**

The dashboard can also be regenerated from a finished results directory without re-running the
pipeline:

```bash
bin/generate_dashboard.py --result-dir /path/to/output_directory --output dashboard.html
```

</details>

<details markdown="1">
<summary><code>summary_results/</code></summary>

| Path | Description |
| ---- | ----------- |
| `mapping_stats.tsv` | One row per analytical run with the headline mapping and quantification statistics. The read-region columns (exonic, intronic, intergenic, antisense, mtDNA) are percentages of mapped reads. For STARsolo they are summed over the called cells from `CellReads.stats`, over unique and multimapping reads alike (`genomeU + genomeM`), as STARsolo flags the regions of both; for sci-rocket they come from its per-sample totals. |
| `multiqc_report.html` | MultiQC report aggregating FastQC, STAR (`Log.final.out`), Kraken2 and Salmon (alevin-fry mapping) outputs. |
| `multiqc_data/` | The underlying MultiQC data tables. |
| `R_images/UMI_dist_*.png` | UMI distribution plots (runs that mapped with STARsolo). |
| `R_images/cells_genes_*.png` | Cell and gene count plots (runs that mapped with STARsolo). |
| `per-cell_metrics/<id>_metrics.csv` | Per-cell metrics table, one row per barcode. The columns are described below. |
| `per-cell_metrics/<id>_metrics.json` | The same metrics as embedded in the dashboard. |
| `per-cell_metrics/*.png` | Per-cell metric plots. |
| `vendor_vs_starsolo/<run>_<pipeline>_vs_starsolo.json` | A vendor pipeline's cells against one STARsolo run of the same sample (`VENDOR_COMPARE`, see [External pipelines](#external-pipelines)). |
| `vendor_vs_starsolo/<run>_<pipeline>_vs_starsolo.tsv` | The same, per cell. |

The per-cell read columns come from `rRNA_mtDNA/<id>_barcode_reads.tsv.gz`, so they use the same
definitions as `rRNA_mtDNA/`, and the called cells add up to its called-cell rows. Percentages
run from 0 to 100.

| Column | Meaning |
| ------ | ------- |
| `MappedReads` | Reads with this barcode, each counted once at its primary alignment. |
| `MTPercent` | mtDNA reads, as a % of `MappedReads`. |
| `rRNAPercent` | rRNA reads, as a % of `MappedReads`. |
| `IntronicPercent` | Reads STARsolo flags intronic, as a % of the barcode's mapped reads (`CellReads.stats`, `intronic / (genomeU + genomeM)`). STARsolo flags a read intronic from all its alignments, multimapping reads included, so the denominator counts those too. This is the same classification as the dashboard's library-level intronic percentage. |
| `UnsplicedPercent` | Only with `perform_velocity`. Unspliced UMIs as a % of all Velocyto UMIs (spliced + unspliced + ambiguous). Velocyto classifies each UMI once against the transcript models of the `Gene` feature, so this is a UMI-level cross-check of `IntronicPercent`, not expected to equal it. |
| `IsCell` | 1 for a barcode of the filtered matrix. |

</details>

## External pipelines

Produced only when the corresponding vendor pipeline is enabled. These run alongside the BCA
pipeline on the same input, as a validation reference. Their counts are not used by any later
step. Every vendor pipeline is reported the same way:

- its mapping figures are added to `summary_results/mapping_stats.tsv`, one row per sample and
  vendor pipeline;
- in `standard` runs, `VENDOR_COMPARE` lines up the cells it called with those of each STARsolo
  run of the same sample (with GeneExt and `geneext_downstream = "both"`, the standard and the
  GeneExt run), and the dashboard shows the result under *Mapping*, as a table *Vendor Pipelines
  against STARsolo*.

<details markdown="1">
<summary><code>summary_results/vendor_vs_starsolo/</code></summary>

Named by the STARsolo run and the vendor pipeline (`cellranger`, `splitpipe`, `rhapsody`,
`dropseqtools`), e.g. `S1_starsolo_cellranger_vs_starsolo.json`.

| File | Description |
| ---- | ----------- |
| `<run>_<pipeline>_vs_starsolo.json` | The vendor pipeline's cells against the STARsolo run's filtered matrix: the cells called by both or by one (`cells`), how they were lined up (`barcode_match`), the correlation of UMIs per shared cell and their median ratio (`umis_per_cell`), and the correlation of UMIs per gene summed over the shared cells (`umis_per_gene`). When fewer than half the cells of the smaller cell call line up, `barcode_match.diagnosis` says why that probably is. |
| `<run>_<pipeline>_vs_starsolo.tsv` | One row per cell called by either: the vendor's name for it, its barcode in each matrix, its UMIs in each, and who called it (`both`, `vendor`, `starsolo`). |

The pipelines count reads differently (STARsolo's `GeneFull_Ex50pAS` counts introns and
distributes multi-mappers, Drop-seq tools counts unique exonic and UTR reads, and so on), so the
correlations say more than the UMI ratio. Cells are lined up by barcode, so each vendor's cell
names are first written as STARsolo writes the barcode:

| Pipeline | Its cells | As STARsolo's barcode |
| -------- | --------- | --------------------- |
| Cell Ranger | `AAACCCAAGTAAACAC-1` (`outs/filtered_feature_bc_matrix`) | without the `-1`; only `Gene Expression` features are counted |
| split-pipe | wells (`all-sample/DGE_filtered/cell_metadata.csv`) | the round-1 well's oligo-dT barcode (`bc_whitelist_parse_splitwells`), then the round-2 and round-3 barcodes at their well index in the sample's whitelist, joined with `_` |
| BD Rhapsody | `Cell_Index` (`*_RSEC_MolsPerCell_MEX.zip`) | `Cell_Index - 1 = (i1 × n2 + i2) × n3 + i3` with the lengths of the three cell label whitelists (96 or 384): the labels at `i1`, `i2`, `i3`, joined with `_` |
| Drop-seq tools | barcode (`<sample>.dge.txt.gz`) | as it is; a repaired barcode is matched on its first 11 bases (`N` in Drop-seq tools, a stand-in base in STARsolo) |

Genes are matched by `gene_id` for Cell Ranger and split-pipe, by name for BD Rhapsody, and by
the names Drop-seq tools gives them (`ref.gene_names.tsv`) for Drop-seq tools.

</details>

| Directory | Pipeline | Notes |
| --------- | -------- | ----- |
| `CellRanger_pipeline/` | 10x Genomics Cell Ranger | Containerised; no manual installation needed. Standard `outs/` tree per sample (`<sample>_count/outs/`). Read: `metrics_summary.csv` and `filtered_feature_bc_matrix/`. |
| `ParseBio_pipeline/<sample>/` | Parse Biosciences split-pipe | Requires a local installation. Read: `all-sample/report/sample_all_stats.csv`, `agg_samp_ana_summary.csv` and `all-sample/DGE_filtered/`. |
| `BDrhapsody_pipeline/<sample>/` | BD Rhapsody Sequence Analysis Pipeline | Requires a local installation. Read: `*_Metrics_Summary.csv` and `*_RSEC_MolsPerCell_MEX.zip`. |
| `DropSeqTools_pipeline/<sample>/` | McCarroll lab Drop-seq tools | Containerised; no manual installation needed. See below. |

<details markdown="1">
<summary><code>DropSeqTools_pipeline/&lt;sample&gt;/</code></summary>

Drop-seq tools maps the merged raw reads, not the reads `DROPSEQ_BARCODES` prepared for STARsolo.

| File | Produced by | Description |
| ---- | ----------- | ----------- |
| `final.bam`, `final.bam.bai` | `DROPSEQ_TOOLS_ALIGN` | `Drop-seq_alignment.sh`'s BAM: reads tagged with cell barcode (`XC`), UMI (`XM`) and gene, beads repaired unless `dropseq_tools_bead_repair = false`. |
| `star.Log.final.out` | `DROPSEQ_TOOLS_ALIGN` | STAR's mapping summary. Its input reads are those that passed Drop-seq tools' barcode quality filter. |
| `*_summary.txt`, `*_report.txt`, `synthesis_error_stats.txt` | `DROPSEQ_TOOLS_ALIGN` | Drop-seq tools' reports: barcode and UMI quality filtering, adapter and polyA trimming, and the bead synthesis and substitution error repair. |
| `<sample>_cell_readcounts.txt.gz` | `DROPSEQ_TOOLS_DGE` | Reads per cell barcode (`BamTagHistogram TAG=XC`). |
| `<sample>_knee.json`, `<sample>_knee.log` | `DROPSEQ_TOOLS_DGE` | How many cells were counted and why: the knee of the reads per barcode (or `dropseq_tools_num_cells`), the cumulative reads curve to plot it, and any warning. |
| `<sample>.dge.txt.gz` | `DROPSEQ_TOOLS_DGE` | `DigitalExpression`'s count matrix: genes in rows (by the names in `ref.gene_names.tsv`), cells in columns. A repaired barcode ends in `N`. |
| `<sample>.dge.summary.txt` | `DROPSEQ_TOOLS_DGE` | Per cell: genic reads, UMIs (`NUM_TRANSCRIPTS`) and genes. |

Its cells are compared with STARsolo's in `summary_results/vendor_vs_starsolo/`, as every
vendor pipeline's are.

</details>

See [Installing external pipelines](INSTALLATION_EXTERNAL_PIPELINES.md).

## Which matrix should I use?

The pipeline deliberately produces several matrices. For a standard analysis:

1. **Start from** `anndata/<sample>_starsolo/<sample>_starsolo.h5ad` (or `_alevinfry` for
   alevin-fry): the cell-called, exonic+intronic matrix, with everything called on it (see
   [AnnData conversion](#anndata-conversion)). The same counts as a plain triplet are in
   `mapping_STARsolo/<sample>_starsolo/<sample>_starsolo_Solo.out/GeneFull_Ex50pAS/filtered_secondderiv/filtered/`
   (alevin-fry: `mapping_alevin/<sample>_alevinfry/<sample>_alevinfry_counts/alevin/filtered_secondderiv/filtered/`).
2. **Ambient RNA**: with `perform_cellsweep` (the default), every cell has its denoised counts
   in `layers["cellsweep"]` and its ambient fraction in `obs["alpha_hat"]`. `X` keeps the raw
   counts. Use the layer for clustering, UMAP and markers, `X` for differential expression,
   and cut on `alpha_hat` if your analysis calls for it.
3. **Doublets**: the consensus call is in `obs["doublet_status"]`, each caller's in its own
   column. The per-barcode tables behind them are in `doublet_filtering/<sample>_starsolo/combined/`.
   Check where the doublets fall after a first clustering, then remove them before the final
   one. With `perform_doublet_filtering = true` they are already gone from `X`
   (`uns["doublets_removed"]`).
4. **Cell QC is yours**: cell calling removes empty droplets, not low-quality cells. Cut on
   UMIs, genes and mitochondrial % (for example with MAD-based thresholds per sample), or use
   the filtering report (point 7).
5. **If you ran GeneExt**, take the `_geneext_starsolo` analytical run (or `_geneext_alevinfry`
   for alevin-fry) instead. By default these are the only runs; with
   `geneext_downstream = "both"` the dashboard's Mapping tab shows them next to the standard
   runs, so you can check that the extension improved gene detection.
6. **For RNA velocity**, start from `anndata/<sample>_starsolo/<sample>_starsolo_velocity.h5ad`
   instead — it carries the same cells with the splicing breakdown as layers. Requires
   `perform_velocity = true`.
7. **If you filtered metacells** with `filtering_report.html`, use
   `metacell_filtering/<sample>_starsolo/<sample>_starsolo_final/<sample>_starsolo_final.h5ad`.
   It holds the cells and genes the selection kept, with each cell's metacell, its doublet call
   and CellSweep's layer attached. The `matrix.mtx.gz` beside it holds the same cells with raw
   counts only: doublets stay in unless you excluded them in the report, and ambient RNA is
   not corrected.

Use the exonic-only `Gene/` matrix rather than `GeneFull_Ex50pAS/` only if you specifically want
to exclude intronic reads. For single-nucleus data, `GeneFull_Ex50pAS` is usually the
right choice.

The three matrices in short:

| Want | Use |
| ---- | --- |
| Exonic counts only | `Gene/` |
| Exonic + intronic counts (the default for most analyses) | `GeneFull_Ex50pAS/` |
| Intronic counts on their own, or spliced/unspliced for velocity | `Velocyto/`, or the velocity `.h5ad` |

Do **not** try to obtain intronic counts by subtracting `Gene/` from `GeneFull_Ex50pAS/`. They
are two independent counting passes, not a superset and a subset, so the difference goes
negative for some gene/cell pairs and mixes true intronic reads with reads that were merely
unassignable under exon-only rules. Set `perform_velocity = true` instead.

> [!TIP]
> Every matrix a sample produces describes the same set of cells, because cell calling is done
> once on `GeneFull_Ex50pAS` and the other matrices are subset to that result. You can move
> between them without re-intersecting barcodes.
