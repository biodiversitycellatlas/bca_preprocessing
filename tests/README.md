# Test suite

Checks that validate the pipeline's environments and container images without
needing sequencing data. Each check is skipped rather than failed when the tool it needs is missing, so the suite is safe to run anywhere.

Run everything with:

```bash
bash tests/run_tests.sh
```

List all tests that are available with:

```bash
bash tests/run_tests.sh --list
```

## Layout

```
tests/
├── run_tests.sh                # entry point; discovers and runs the checks
├── environment.yml             # every tool the checks use, as CI installs it
├── checks/                     # one file per check, discovered automatically
│   ├── alevin_usa.sh
│   ├── annotated_h5ad.sh
│   ├── barcode_check.sh
│   ├── conda_envs.sh
│   ├── containers.sh
│   ├── cram_input.sh
│   ├── dashboard_geneext.sh
│   ├── doublet_detection.sh
│   ├── dropseq_barcodes.sh
│   ├── dropseq_tools.sh
│   ├── geneext_task.sh
│   ├── dynamic_resources.sh
│   ├── marsseq_reads.sh
│   ├── merge_fastqs.sh
│   ├── metacell_filtering.sh
│   ├── mt_rrna_metrics.sh
│   ├── multi_protocol.sh
│   ├── nextflow_versions.sh
│   ├── parse_collapse.sh
│   ├── parse_demux.sh
│   ├── published_barcodes.sh
│   ├── resource_efficiency.sh
│   ├── sample_groups.sh
│   ├── scalebio_demux.sh
│   ├── sci_cb_code.sh
│   ├── seqspec_layout.sh
│   ├── star_settings.sh
│   ├── starsolo_em_matrix.sh
│   ├── vendor_compare.sh
│   ├── vendor_pipelines.sh
│   └── velocity_matrix.sh
├── fixtures/
│   └── execution_trace_formats.txt  # hand-written trace covering awkward formats
└── lib/
    ├── common.sh                  # logging, result recording, summary
    ├── check_image_env.py         # compares an image's packages with an environment.yml
    ├── extract_containers.awk     # pulls image refs out of module definitions
    ├── make_doublet_fixture.py    # synthetic 10x matrices with known heterotypic doublets
    ├── make_annotation_fixture.py # generates both mappers' triplets plus doublet
    │                              # and CellSweep annotations to merge
    ├── make_geneext_fixture.py    # generates a synthetic GeneExt report and log
    ├── marsseq_reads_cases.py     # MARS-seq read pairs of known content, and the rebuild's cases
    ├── dropseq_reads_cases.py     # Drop-seq read 1 of known beads (synthesis errors included), and the cases
    ├── dropseq_tools_cases.py     # inputs of known answer for the scripts around Drop-seq tools, and the cases
    ├── geneext_task_cases.py      # GTFs and GeneExt outputs for the GENE_EXT task's steps, and the cases
    ├── vendor_compare_cases.py    # each vendor pipeline's matrix next to STARsolo's, and the cases
    ├── make_group_fixture.py      # two samples of one filtering_report group, the
    │                              # second with every value shifted
    ├── make_metacell_fixture.py   # generates a sample with a planted metacell assignment
    ├── make_published_fixture.py  # published cell lists in every format, and the matrices
    │                              # they are matched against
    ├── make_seqspec_split_fixture.sh # split-barcode variant of the seqspec demo (e2e)
    ├── report_harness.js          # runs filtering_report.html's script to export a selection
    ├── make_trace_fixture.py      # generates synthetic runs with a known exponent
    └── make_velocyto_fixture.py   # generates synthetic Velocyto and USA matrices
```

Logs land in `tests/.logs/<timestamp>/`, one file per test case. Those, along
with `tests/.cache/` and `tests/.envs/`, are gitignored.

## Running

```bash
bash tests/run_tests.sh                              # every check
bash tests/run_tests.sh conda_envs                   # a single check
bash tests/run_tests.sh conda_envs containers        # several

# Everything after `--` is passed through to the check
bash tests/run_tests.sh conda_envs -- --solve-only
bash tests/run_tests.sh containers -- --depth manifest

# Each check also runs standalone and documents its own options
bash tests/checks/containers.sh --help
```

The runner exits non-zero if any case failed, and prints the failures with a
pointer to the relevant log.

```bash
# Every check except some
bash tests/run_tests.sh --exclude conda_envs,containers

# Also fail on any skipped case, except the ones allowed (a glob on CHECK/CASE)
bash tests/run_tests.sh --strict --allow-skip 'metacell_filtering/mc2_smoke'
```

A check skips a case when a tool it needs is missing, so on a machine without it a run
passes without having tested that case. `--strict` turns those skips into failures.

## Continuous integration

[`.github/workflows/tests.yml`](../.github/workflows/tests.yml) runs the suite on PRs
to and pushes to `dev` and `main`, with `--strict`, on Nextflow 25.10.4 and on the
latest release. It runs every check except `conda_envs` and `containers` (run weekly by
[`envs.yml`](../.github/workflows/envs.yml)), `nextflow_versions` (the version matrix
covers it) and `doublet_detection` (it needs R with scDblFinder). Its tools come from
[`environment.yml`](environment.yml), which you can use locally as well:

```bash
micromamba create -n bca-tests -f tests/environment.yml
micromamba run -n bca-tests bash tests/run_tests.sh --strict \
    --exclude conda_envs,containers,nextflow_versions,doublet_detection
```

When a new check needs a tool, add it to `environment.yml`, or CI fails on the skip.

## `conda_envs`

Creates every `modules/**/environment.yml` with the solver behind each
conda-based profile in `nextflow.config` (`conda`, `mamba`, `micromamba`), so
unsolvable pins and packages dropped from a channel surface here instead of
halfway through a run.

A full build of all 39 environments is slow and disk-hungry. Useful variants:

```bash
# Fast: resolve dependencies without installing anything
bash tests/run_tests.sh conda_envs -- --solve-only

# Only the solver you actually use, only some modules
bash tests/run_tests.sh conda_envs -- --profiles mamba --only samtools

# Build several at once
bash tests/run_tests.sh conda_envs -- --jobs 4
```

Environments are created under `tests/.envs/` and removed once verified, unless
`--keep` is given. `--solve-only` needs a solver new enough to support
`--dry-run`; if yours is older, the log will show an unrecognised-argument
error.

Note the recipes are built directly from each `environment.yml`, so the channel
list comes from the file itself rather than from `conda.channels` in
`nextflow.config`.

## `containers`

Extracts the image references declared by the modules and checks that each one
resolves for the container profiles in `nextflow.config` (`docker`,
`singularity`, `apptainer`, `wave`).

A module runs from its `environment.yml` under the conda profiles and from its
container under the others, so the check also holds the two together:

- `coverage` fails for every module that has an `environment.yml` but no
  container. It needs no engine, so it runs everywhere.
- At the default depth for singularity/apptainer (`env`), each pulled image is
  compared with the `environment.yml` of every module that declares it, by
  [`lib/check_image_env.py`](lib/check_image_env.py). Every conda and pip
  dependency must be installed and satisfy its version constraint. This is what
  fails when an `environment.yml` changes and its image is not rebuilt.

```bash
# Registry lookups only, no layers downloaded
bash tests/run_tests.sh containers -- --depth manifest

# Download the singularity images without comparing them to the environments
bash tests/run_tests.sh containers -- --profiles singularity --depth pull
```

After changing an `environment.yml`, rebuild both its images from that file and
put the new references in the module (the `oras://` one for singularity/apptainer,
the other for docker), e.g. with the
[Wave CLI](https://github.com/seqeralabs/wave-cli):

```bash
wave --conda-file modules/local/tools/seqtk/environment.yml --freeze --singularity --await
wave --conda-file modules/local/tools/seqtk/environment.yml --freeze --await
```

To check the docker images against the environments as well (this pulls them):

```bash
bash tests/run_tests.sh containers -- --profiles docker --depth env
```

Notes:

- `--depth manifest` cannot check `oras://` references, since singularity has no
  way to inspect a remote image without fetching it. Use `--depth pull` for
  those. For ordinary registry images, a manifest check borrows `docker` when it
  is available.
- The `wave` profile builds images on demand through Seqera, so it needs the
  `wave` CLI and `TOWER_ACCESS_TOKEN`; without them it is skipped.

Pulled images are cached in `tests/.cache/containers/` and reused on later runs
unless `--force` is passed.

## `nextflow_versions`

Takes the pipeline through a dry run with every Nextflow version installed on
the machine, which is how you find out whether a release still works before
upgrading, and whether older ones still work after a change.

Versions come from `$NXF_HOME/framework/`, where Nextflow caches every version
it has been asked to run, plus whatever `nextflow -version` reports. To test
against another one, install it and it is picked up from then on:

```bash
NXF_VER=24.10.5 nextflow -version      # downloads and caches that version
bash tests/run_tests.sh nextflow_versions --list-versions
```

Each version goes through a ladder of increasingly demanding steps, selected
with `--depth`:

| depth             | what it runs            | what it catches                                                                |
| ----------------- | ----------------------- | ------------------------------------------------------------------------------ |
| `launch`          | `nextflow -version`     | the version is usable at all                                                   |
| `config`          | `nextflow config`       | config syntax, profiles, included configs                                      |
| `parse` (default) | `nextflow run --help`   | plugin compatibility (`nf-schema`), entry script compilation, parameter schema |
| `preview`         | `nextflow run -preview` | the whole include graph and every channel                                      |

```bash
# Quick: does each version still read the config?
bash tests/run_tests.sh nextflow_versions -- --depth config

# Full dry run of two versions, downloading them if needed
bash tests/run_tests.sh nextflow_versions -- \
    --versions 24.10.5,25.04.6 --install \
    --depth preview --config tests/test_parsebio.config
```

Notes:

- Only `preview` resolves the whole workflow, and it is the only depth that
  needs data: it runs the same dry-run as [`submit_nextflow.sh`](../submit_nextflow.sh)
  and so needs a config with paths you have access to. Without `--config` it
  uses the first `tests/*.config` it finds, and skips if there is none.
- Versions below the minimum in `manifest.nextflowVersion` are skipped, since
  Nextflow refuses to run the pipeline at all with those. Pass
  `--ignore-manifest` to try them anyway, which is how you check whether the
  declared minimum is still honest.
- `--profile` takes the same string as a real run, so use `--profile crg,conda`
  if that is what you launch with. The default is `conda`.
- Each version runs in its own directory under `tests/.logs/`, so `.nextflow.log`
  and `work/` never land in the repository. They are removed afterwards unless
  `--keep` is given.

## `resource_efficiency`

Validates [`bin/resource_efficiency.py`](../bin/resource_efficiency.py), which turns
execution traces into scheduled-resource recommendations. A parsing error there does
not raise an exception — it produces a plausible-looking number that is wrong, and the
next run gets sized from it. So the check asserts on the numbers rather than on the
exit status.

There is no real trace to check against on a development machine, so it builds two
kinds of input:

- `tests/fixtures/execution_trace_formats.txt`, written by hand, covering the awkward
  things Nextflow emits: `1.2 GB` and `512 MB`, `2h 3m 4s` and `250ms` and `1d 2h`,
  `540.5%` (over 100, because `%cpu` is summed across cores), `-` for unmeasured
  fields, a `CACHED` row of nothing but dashes, a task killed with exit 137 followed
  by its successful retry, an aliased process name, an unlabelled process and a
  process no module declares.
- `tests/lib/make_trace_fixture.py`, which generates whole runs whose memory follows a
  **known** power law, so the recovered scaling exponent can be compared against the
  one that was asked for. Deterministic under `--seed`. With `--traces-dir` it writes
  the traces into a separate folder, as the pipeline does with the launch directory's
  `execution_reports/`. The `launchdir_traces` cases put two outdirs' traces and a stray
  one in one such folder, and check that each outdir gets only its own runs.

```bash
bash tests/run_tests.sh resource_efficiency

# Use a specific interpreter, and embed a different exponent
bash tests/run_tests.sh resource_efficiency -- \
    --python "$(command -v python3)" --exponent 1.0 --tolerance 0.2

# Keep the generated fixtures to look at them
bash tests/run_tests.sh resource_efficiency -- --keep
```

Notes:

- Needs only a `python3`; the tool's analysis path is standard library only and the
  check runs it with `--no-plots`. It skips cleanly if no interpreter is found.
- `default_fields` covers a trace written with Nextflow's _default_ `trace.fields`,
  which records no `cpus`/`memory`/`time`. Without a denominator every efficiency is
  blank and both overview charts come out empty, so the tool substitutes the declared
  `conf/base.config` values; this case asserts it does, and that it still tells the
  reader the values were inferred. It also covers pairing the run config by nearest
  timestamp, which is what a `-resume` leaves behind.
- `label_coverage` asserts that every process under `modules/` maps to a known tier
  and that the four aliased inclusions resolve. This is the case that fails when a new
  module is added with a label the mapper cannot see.
- `base_config` asserts that each tier in `conf/base.config` parses to a real
  cpus/memory/time triple — it catches the parser silently returning `None` after a
  formatting change to that file.
- `coverage_guard` asserts that a tier only partly exercised by the runs is never
  _lowered_, since the members that did not run would be under-provisioned.
- `dynamic_memory` and `dynamic_time` assert that no module sizing its memory, time
  or cpus from its input carries a resource label, and that the generated config
  never writes those directives for it: either would override the scaled request.
  `dynamic_time` also checks that `--dynamic` writes a complete `dynamic_time` map.
- `emitted_config` runs `nextflow config` over the generated file and skips, rather
  than fails, when Nextflow is not installed.

## `doublet_detection`

Runs the doublet callers ported from Demuxafy
([`bin/demuxafy_scrublet.py`](../bin/demuxafy_scrublet.py) through
[`bin/run_scrublet_doublet.py`](../bin/run_scrublet_doublet.py),
[`bin/demuxafy_scdblfinder.R`](../bin/demuxafy_scdblfinder.R)) and their consensus
([`bin/demuxafy_combine_results.R`](../bin/demuxafy_combine_results.R)) on a synthetic
660-cell matrix with 60 known heterotypic doublets
([`lib/make_doublet_fixture.py`](lib/make_doublet_fixture.py)). It asserts what the
pipeline relies on:

- each caller writes the columns the consensus and the h5ad read, and calls mostly true
  doublets;
- the expected rate follows `--doublet_rate_per_1000` and is capped at 0.5;
- Scrublet without a threshold exits 3 and the wrapper's bootstrap re-run takes over,
  while any other Scrublet failure fails the wrapper. A shim makes skimage's
  `threshold_minimum` raise, since which real matrices give no threshold is hard to
  pin down;
- scDblFinder is seeded (a rerun gives the same table), and its training does not fail.
  That failure, from an xgboost 3 API change, only shows as a warning;
- the four consensus rules with both tools (AnySinglet = intersection, AnyDoublet = union),
  with either tool alone (every rule gives that tool's calls; the fallback when one caller
  could not run), and the errors for no input or an unknown rule;
- `filter_doublets.py` and `doublet_calls.annotate_callers` work on a one-tool table.

It needs the two module environments; it skips without them.

```bash
bash tests/run_tests.sh doublet_detection -- \
    --python <scrublet env>/bin/python --rscript <scDblFinder env>/bin/Rscript \
    --h5ad-python <env with anndata>/bin/python
```

Takes about 2.5 minutes, most of it scDblFinder's two runs.

## `dynamic_resources`

Unit-tests [`lib/BcaResources.groovy`](../lib/BcaResources.groovy), which turns the
size of a process's input into its memory, time and cpus requests, and an allocation into STAR's
`--limitBAMsortRAM`. That code decides what tasks ask the scheduler for, and a
mistake in it does not throw — it produces a plausible number that is too small, and
the task is killed part-way through a long run.

The cases pin the properties that have to hold regardless of the coefficients: a
process with no entry in `params.dynamic_memory` gets _exactly_ its label value, a
malformed or absent entry falls back rather than throwing (Nextflow's config returns
an empty `ConfigObject` for a missing key, not `null`, which is easy to get wrong), a
large resident reference raises the floor so a small input can never be handed less
memory than the reference alone needs, and `task.attempt` still escalates. It also
asserts that every entry actually shipped in `nextflow.config` is complete, since an
entry missing `ref_gb` or `mem_gb` silently does nothing.

Two cases work on a `TaskPath`, which is what an input really is once it reaches a
process: a path named after the staged file, whose file system provider is not the
one that owns it, so every `java.nio.file.Files` call on it throws. Measured
carelessly through one of those, _every_ input reads as 0 bytes and every request
falls back to its label without a word in the log — so the cases construct one and
assert the size comes back the same as for the path it stands for.

The `time_*` cases hold `scaledTime()` to the same properties, plus two of its own:
without `floor_h` the label is the floor, so an entry can lengthen a limit but never
shorten it, and every value it returns parses as a Nextflow `Duration`. `cpus_off` and
`cpus_tiered` cover `tieredCpus()`, which must give the base count while its threshold
is unset, including when the entry comes from a config block without `above_gb`.

The `bamsort_*` cases cover the STAR sort budget: the allocation less the resident
genome index and STAR's own working memory, a pinned `params.star_limitBAMsortRAM`
used verbatim, and the two degenerate cases — no allocation to derive from, and an
index too large for the allocation to hold.

The cases measure ~2.3 GB of input files written under
`tests/.logs/<timestamp>/dynamic_resources/`. They are deleted when the check ends,
pass or fail; `Spec.groovy`, `results.tsv` and `stderr.log` stay. Pass `--keep-fixtures`
to keep them.

```bash
bash tests/run_tests.sh dynamic_resources
bash tests/run_tests.sh dynamic_resources -- --java /path/to/java --jar /path/to/nextflow-one.jar
bash tests/run_tests.sh dynamic_resources -- --keep-fixtures
```

Groovy comes from the Nextflow fat jar that Nextflow caches under
`$NXF_HOME/framework/`, so no extra toolchain is needed — but the check skips
cleanly when neither a JDK nor a cached jar is present.

## `dashboard_geneext`

Checks the gene-extension tab of `dashboard.html`, which
[`bin/generate_dashboard.py`](../bin/generate_dashboard.py) fills by re-reading the
JSON payload GeneExt embeds in its own HTML report, falling back to GeneExt's
plain-text log when that report is absent. Neither failure mode is loud: a payload
that cannot be located yields an empty object, which just hides the tab, and a
fallback that matches nothing yields a tab full of blanks.

GeneExt itself needs a genome, an annotation and an aligned BAM, so
[`lib/make_geneext_fixture.py`](lib/make_geneext_fixture.py) reconstructs the two
files the dashboard reads with distinctive, known numbers — including the one-gene
discrepancy GeneExt has between its report and its log, which is what tells the two
code paths apart in the assertions.

The cases also pin the two reductions the dashboard makes deliberately: GeneExt's
per-gene extension table and its orphan-peak BED are _not_ carried over, since they
dominate the report's size and are one click away in the report itself.

```bash
bash tests/run_tests.sh dashboard_geneext
bash tests/run_tests.sh dashboard_geneext -- --keep    # keep the generated dashboards
```

## `metacell_filtering`

Checks the metacell filtering loop end to end:

- [`bin/run_metacells.py`](../bin/run_metacells.py) summarises each metacell.
- [`bin/filtering_report.html`](../bin/filtering_report.html) turns the user's choices into a
  selection.
- [`bin/apply_metacell_filter.py`](../bin/apply_metacell_filter.py) writes the matrices that
  selection asks for.

Every link can fail silently:

- A mitochondrial percentage computed after the mitochondrial genes were excluded from the
  grouping reads 0 everywhere.
- A CellSweep annotation carried by position lands on the wrong cells.
- A selection applied to a regrouped sample keeps a plausible set of the wrong cells.

[`lib/make_metacell_fixture.py`](lib/make_metacell_fixture.py) therefore plants the assignment,
so Metacell2 is not needed for most cases. It also plants every number the report shows:

- the cell-called object comes with and without CellSweep's results (its denoised layer,
  `alpha_hat` and `ambient_hat`), as the pipeline writes it;
- the domain annotation is keyed by versioned transcript and protein ids, and written in
  every format the gene table detects (header-less, eggNOG-mapper, pfam_scan.pl);
- one gene is named `</script><script>alert(1)` and another like the report's placeholder.

Where a JavaScript runtime is found, [`lib/report_harness.js`](lib/report_harness.js) runs the
report's own script in a stubbed DOM. It applies a set of choices and exports the selection,
which the apply cases then check. So what is tested is what the page really downloads,
including a download → load round trip. Without a runtime, those cases are skipped and an
equivalent selection is built in Python.

`mc2_smoke` runs the real Metacell2 grouping twice with the same seed and expects the same
fingerprint. It is skipped where `metacells` cannot be imported. metacells publishes no
Windows wheels, so on Windows run it from WSL or a Linux node.

```bash
bash tests/run_tests.sh metacell_filtering
bash tests/run_tests.sh metacell_filtering -- --python /path/to/env/bin/python --node node --keep
```

## `mt_rrna_metrics`

Checks the read-level mtDNA and rRNA metrics of
[`bin/calculate_read_metrics.py`](../bin/calculate_read_metrics.py) (CALC_READ_METRICS) and
[`bin/per-cell_images.py`](../bin/per-cell_images.py) (PERCELL_METRICS).

A BAM holds one record per alignment. A count of records therefore weights every
multimapper by its `NH`, and the percentages stay plausible while measuring the wrong thing.
The check writes a small SAM by hand, so that every expected number can be counted on paper.
It contains:

- a nuclear multimapper with a secondary alignment on chrM;
- an mtDNA multimapper on mitochondrial rRNA;
- reads sense, antisense and outside the mitochondrial genes;
- an rRNA read on an added rRNA contig;
- an rRNA read on an added rRNA locus, and reads on the same contig outside it, which must
  not count;
- reads from a called and an uncalled barcode.

The cases assert exact values for:

- the library-level rows;
- the added rRNA regions (`rrna_regions.tsv`): which count, and that only regions expected
  in the BAM are warned about when absent;
- the split of mtDNA reads by strand;
- the called-cell rows;
- the antisense rows, from a hand-written `CellReads.stats`, and their absence for an
  unstranded run;
- the per-barcode reads (`barcode_reads.tsv.gz`), and that the called barcodes add up to the
  called-cell rows;
- the per-cell table: mapped reads, mtDNA %, rRNA %, intronic % from `CellReads.stats`,
  and unspliced % from Velocyto. `per-cell_images.py` reads the per-barcode reads of the
  stranded run, as `PERCELL_METRICS` reads `CALC_READ_METRICS`', so the case also checks
  that the two scripts fit together.

The check needs samtools, to build the fixture BAM, and a Python with pysam, which has no
Windows build, so on Windows run it from WSL. The per-cell case also needs pandas, scipy and
matplotlib; it no longer needs pysam itself. Each case is skipped when its tools are missing.

```bash
bash tests/run_tests.sh mt_rrna_metrics
bash tests/run_tests.sh mt_rrna_metrics -- --python /path/to/env/bin/python --keep
```

## `addfeature_prepare`

Checks [`bin/prepare_addfeature.py`](../bin/prepare_addfeature.py) (PREPARE_ADDFEATURE),
which drops the records of `ref_fasta_addfeature` that copy reference sequence and writes the
rRNA regions `CALC_READ_METRICS` counts.

Rfam-derived references annotate loci of the genome itself, with `gene` rows only, and carry
the same loci, cut out of the same assembly, as the added FASTA. The check writes a small
genome and such a reference, with one record of every kind:

- an exact copy, named by its GTF row;
- an exact reverse-complement copy;
- a copy with one base changed;
- a new sequence, and a second record identical to it;
- a record named like a base contig and identical to it;
- an identical copy of a base contig under another name.

Part of the genome is soft-masked, so the comparison must ignore case. The cases assert:

- the records kept in the FASTA;
- every decision in `addfeature_report.tsv`;
- every row of `rrna_regions.tsv`;
- the warnings for the changed copy and for a GTF row on a contig of neither FASTA;
- the output with only `ref_gtf_addfeature` given;
- that a record named like a base contig but differing from it stops the run.

The check needs only a Python, with the standard library.

```bash
bash tests/run_tests.sh addfeature_prepare
```

## `merge_fastqs`

Runs [`MERGE_FASTQS`](../modules/local/custom/manipulate/merge_files/main.nf) through a minimal
Nextflow project on small FASTQs whose read names show where each read came from. The module
joins a sample's files per read. Gzipped inputs are appended byte for byte, since a run of gzip
members is a valid gzip file, and only plain inputs are compressed. The cases assert:

- three gzipped inputs give exactly their bytes, concatenated, so nothing was recompressed;
- gzipped and plain inputs mixed give every read in input order, with the gzipped parts unchanged;
- plain inputs give one gzipped output;
- a lone gzipped input is symlinked;
- compression follows the content, not the extension, in both directions;
- I1 and I2 over two lanes each go to their own output, and samples without index reads get none;
- Python's `gzip` reads every read of a multi-member output.

The mislabelled case guards against a silent failure: `pigz` skips a file whose name ends in
`.gz`, with exit status 0, so the module passes plain input on stdin.

Needs `nextflow` and `pigz`, and is skipped without them; `multi_member_read` also needs a Python.

```bash
bash tests/run_tests.sh merge_fastqs
bash tests/run_tests.sh merge_fastqs -- --keep    # keep the FASTQs and the work directory
```

## `marsseq_reads`

Runs [`bin/marsseq_build_reads.py`](../bin/marsseq_build_reads.py) on read pairs generated by
[`lib/marsseq_reads_cases.py`](lib/marsseq_reads_cases.py), whose pool barcode, well barcode, UMI,
cDNA and lengths are known. The cases assert:

- the default designs `5I4BM` / `7W8R` keep reads of every length (read 1 of 50–80 nt, read 2 of
  15–32 nt): the cDNA is read 1 from base 10, the barcode read pool (4) + well (7) + UMI (8);
- the barcode list (STARsolo's whitelist) is every pool + well barcode written, sorted, once
  each, and none with an N;
- an open-ended cDNA shorter than `--min-cdna-length` (25) drops the pair;
- a fixed design (`5I4B45M5I`) still needs all its bases and cuts the cDNA to 45 nt;
- over 5% of pairs too short gives a `WARNING` naming the read lengths seen;
- a random pool position, or random well barcodes, give a `WARNING` once there are 10,000 pairs,
  and fewer pairs give none;
- an open-ended barcode or UMI segment, a segment without a length before the last, and read
  names that differ between the reads stop the script.

Needs a Python, and is skipped without one.

```bash
bash tests/run_tests.sh marsseq_reads
```

## `dropseq_barcodes`

Runs [`bin/dropseq_barcodes.py`](../bin/dropseq_barcodes.py) on Drop-seq read 1 files generated by
[`lib/dropseq_reads_cases.py`](lib/dropseq_reads_cases.py) from beads of known barcode, UMIs and
synthesis error. The cases assert:

- read 1 of 32 nt (20 bases and an N tail) is written at 20 nt, read names unchanged, and the
  barcode and UMI of a normal bead unchanged;
- a bead with a missing base, seen as several barcodes, merges into one: the barcode's first
  11 bases plus the stand-in base, and the UMI shifted by one base; the synthesis table lists it;
- a bead with another fixed UMI base, a barcode or UMI base below `--min-quality`, and a read
  shorter than 20 nt get an N in the barcode;
- the barcode list is every barcode written, sorted, once each, none with an N, and the log's
  counts match; a clean 20 nt sample gives no warning;
- `--no-repair` writes the barcodes unchanged, still reports the classes and still masks;
- `--num-barcodes` defaults to twice `--expected_cells`, and the script stops with neither;
- a cDNA-length read 1 and random-looking barcodes give a `WARNING`.

Needs a Python, and is skipped without one.

```bash
bash tests/run_tests.sh dropseq_barcodes
```

## `dropseq_tools`

Runs the scripts the Drop-seq tools vendor pipeline (`perform_dropseq_tools`) adds, on inputs
generated by [`lib/dropseq_tools_cases.py`](lib/dropseq_tools_cases.py) whose answers are known:

- [`bin/dropseq_tools_knee.py`](../bin/dropseq_tools_knee.py): 1,000 cells above 60,000 empty
  beads give a knee within 15 % of 1,000, and 500,000 more one-read barcodes do not move it;
  `--num-cells` replaces the knee; a knee far from `--expected_cells`, and a histogram with too
  few barcodes of 10 reads, give a `WARNING`; an empty histogram stops the script;
- [`bin/dropseq_tools_gtf.py`](../bin/dropseq_tools_gtf.py): missing `gene_name` and
  `transcript_name` become the IDs, names already given are kept, a name shared by two genes
  becomes `<name>__<gene_id>`, a comma becomes `_`, everything else is written unchanged, the
  names table and log agree, and a gene on several contigs (which Drop-seq tools skips) gives a
  `WARNING`;
- [`bin/vendor_compare.py`](../bin/vendor_compare.py) (`--pipeline dropseqtools`): cells called by both, by
  one only, and a repaired barcode matched across its `N` and `X` names; the per-cell and
  per-gene correlations and the median UMI ratio of a STARsolo matrix with twice the counts;
  gzipped and plain matrices give the same answer;
- [`bin/dashboard_mappingstats.py`](../bin/dashboard_mappingstats.py): the `DropSeqTools_pipeline`
  row from STAR's log and the DGE summary (skipped without pandas).

Needs a Python, and is skipped without one.

```bash
bash tests/run_tests.sh dropseq_tools
```

## `geneext_task`

Checks the steps of the `GENE_EXT` task around GeneExt, on inputs generated by
[`lib/geneext_task_cases.py`](lib/geneext_task_cases.py). GeneExt stops on a GTF without
`transcript` or `mRNA` records (such as _S. mediterranea_'s `dd_Smed_v6.gtf`, exons only) with
exit status 0 and no output; the task used to pass that on as "Missing output file(s)".

- [`bin/geneext_task.py`](../bin/geneext_task.py) `add-transcripts`: a GTF of exons only gets one
  `transcript` record per `transcript_id`, from its lowest start to its highest end, before its
  first record, with its gene and transcript IDs and names; every input line is kept in order;
  a `transcript_id` on two contigs gets a record on each, with a `WARNING`; a gzipped GTF gives
  the same; a GTF with `transcript` or `mRNA` records is left as it is; a GTF without any
  `transcript_id` stops the script, saying what to do;
- `outcome`: GeneExt's exit 0 without `geneext.gtf` (or with an empty one) becomes exit 1, with
  the complaint of the S. mediterranea run quoted on one line, rich's wrapping undone; an
  out-of-memory kill stays 137; another failure keeps its exit status;
- the task's script, taken from [`modules/local/tools/geneext/main.nf`](../modules/local/tools/geneext/main.nf)
  and run with `bash -ue` as Nextflow does, with a stand-in for GeneExt: on a GTF of exons only
  GeneExt gets transcripts and the task succeeds; a complaint stops it with exit 1 and the
  complaint quoted; an out-of-memory kill gives 137; the script holds no error message that
  could be read as the cause when Nextflow echoes it;
- [`lib/GtfCheck.groovy`](../lib/GtfCheck.groovy), the startup check: GTFs with transcript
  records, mRNA records or a `transcript_id` pass, plain or gzipped; one without any
  `transcript_id` is refused (needs nextflow, skipped without it).

Needs a Python, and is skipped without one.

```bash
bash tests/run_tests.sh geneext_task
```

## `sample_groups`

Checks the samplesheet's `qc_report` and `filtering_report` groups:

- [`bin/merge_group_h5ad.py`](../bin/merge_group_h5ad.py) pools a `filtering_report` group's
  cell-called objects.
- [`bin/run_metacells.py`](../bin/run_metacells.py) and
  [`bin/generate_filtering_report.py`](../bin/generate_filtering_report.py) summarise and report
  the pool.
- [`bin/apply_metacell_filter.py`](../bin/apply_metacell_filter.py) splits the filtered group
  back per sample.
- [`bin/generate_dashboard.py`](../bin/generate_dashboard.py) builds a `qc_report` group's pooled
  row.

Each link can go wrong without raising:

- a cell gets the other sample's CellSweep values;
- a read count is taken from the wrong `CellReads.stats`;
- a barcode keeps its `<sample>:` prefix;
- a rate is averaged instead of recomputed from the sums.

[`lib/make_group_fixture.py`](lib/make_group_fixture.py) builds two samples on
`make_metacell_fixture.py`'s. Every value of the second (barcodes, `alpha_hat`, `ambient_hat`,
read metrics, reads per cell) is shifted, so the cases can tell which sample a pooled number came
from. A third sample, counted against a renamed gene, must be refused. Metacell2 is not needed.

```bash
bash tests/run_tests.sh sample_groups
bash tests/run_tests.sh sample_groups -- --python /path/to/env/bin/python --keep
```

## `published_barcodes`

Checks the samplesheet's `published_barcodes` lists, from file to filtering report:

- [`bin/published_barcodes.py`](../bin/published_barcodes.py) reads a list, matches it to a
  sample's barcodes, and writes the cells to keep.
- `secondderiv_filter_matrices.py` and `secondderiv_alevin.py` keep those cells
  (`--cells`).
- [`bin/mtx_to_h5ad.py`](../bin/mtx_to_h5ad.py) annotates the object.
- [`bin/merge_group_h5ad.py`](../bin/merge_group_h5ad.py) pools the annotations of a group.
- [`bin/filtering_report.html`](../bin/filtering_report.html) colours by them and exports the
  `not_published` cells.
- [`bin/apply_metacell_filter.py`](../bin/apply_metacell_filter.py) removes them.
- [`bin/published_lists_from_table.py`](../bin/published_lists_from_table.py) splits a table of
  several libraries into one list per sample.
- [`bin/annotate_published_results.py`](../bin/annotate_published_results.py) adds lists to a
  finished run's results.

Each link can go wrong without raising:

- a `-1` suffix or a library prefix left on matches no cell;
- an annotation is carried by position and lands on the wrong cell;
- a GEO table, whose header is one field short, is read as a plain list;
- the report colours a group under the wrong category.

[`lib/make_published_fixture.py`](lib/make_published_fixture.py) writes one list in every
accepted form, plus lists that must be refused:

- forms read: plain, gzipped, with a header, a GEO/R table with R colour names, comma-separated;
- refused: a duplicate, a prefix left on, a ragged row, an empty file;
- palettes that must be dropped with a warning: an unknown colour, a category given two colours.

It also writes both mappers' raw matrices, a multi-gene matrix and `CellReads.stats`. The fixture
writes the expected cells as functions of the planted indices, and the cases compare by barcode.

The report cases run the page's own script through
[`lib/report_harness.js`](lib/report_harness.js), and are skipped without node. The
Nextflow cases run `-preview` on `examples/10x` with a generated samplesheet, in both modes and
for every version in `--nxf-versions`. They check which cell call the DAG holds, and that a
sample without a list (in filter mode) and a missing list file both stop the run with the
sample's name.

The `table` cases split an R-form table of three libraries. One library is named by its FASTQ
folder, one by its file name in a folder shared with another sample, and one by no sample.
They check that:

- each sample gets exactly its cells, annotations and colours, and `H2_1` does not take `H2_10`;
- the unmatched library and the sample without cells are named;
- `--map` and `--samplesheet_out` work;
- `--sample` gives a table of one library, its cells without a prefix, to the sample named.

The `finished` cases build a finished run's results without lists (`anndata/`, a single and a
pooled `metacells/` run, a `metacell_filtering/` object, read metrics, a report), and a
reference made the same way with the lists. `annotate_published_results.py` must make the
results equal the reference:

- every h5ad's published columns and `uns`, by cell;
- the summaries, whole, fingerprints included;
- the report, which keeps the run's thresholds, version and expected cells.

They also check that:

- counts, layers and the velocity object stay untouched;
- `--dry_run` and a list that matches nothing write nothing;
- a second pass changes nothing;
- a sample whose list is taken out loses its annotation.

```bash
bash tests/run_tests.sh published_barcodes -- --python /path/to/env/bin/python
bash tests/run_tests.sh published_barcodes -- --python /path/to/env/bin/python \
    --nxf-versions 25.10.9,26.10.3 --keep
bash tests/run_tests.sh published_barcodes -- --no-nextflow
```

## `scalebio_demux`

Runs [`bin/scalebio_demux.py`](../bin/scalebio_demux.py) on synthetic ScaleBio-layout reads from
[`tests/lib/make_scalebio_fixture.py`](lib/make_scalebio_fixture.py). The barcodes are random,
kept at least 4 substitutions apart, and no ScaleBio barcode list is used. The fixture cycles
through cases (corrected, too far, N in a barcode, bad UMI, poly-A/G/T tails, too short,
unassigned RT/PCR wells, pooled PCR wells, missing or mismatched splint) and writes every read's
expected outcome to `truth.tsv`. The cases assert:

- for QuantumScale and v1.1, with the i5 index forward and reverse-complemented (detected and
  given), the exact read categories, and every written read's sample, synthetic barcode read and
  trimmed cDNA length;
- the match rules: exact, corrected, ambiguous (equally close to two barcodes), `N`, too far;
- the well notation: plate ranges run column by column, ids may hold dashes, and malformed or
  backwards specifications are rejected;
- `prepare` rejects duplicate sequences, too-long barcodes, non-sequences and a wrong number of
  lists, and pads short ligation barcodes;
- the STARsolo positions and alevin-fry geometry in `conf/seqtech_parameters.config` read the
  synthetic barcode read where the script writes it;
- read files of different lengths fail the run, and `gather` sums the metrics of a sample's chunks;
- QuantumScale's 16-nt cell barcodes round-trip through `decode`, and decode to their sample's wells.

Needs a Python 3 (standard library only).

```bash
bash tests/run_tests.sh scalebio_demux
bash tests/run_tests.sh scalebio_demux -- --keep    # keep the fixtures and outputs
```

## `cram_input`

Checks both kinds of CRAM input on the ScaleBio fixture reads (random barcodes):

- [`CRAM_TO_FASTQ`](../modules/local/tools/samtools/cram_to_fastq/main.nf), run through a minimal
  Nextflow project with `lib/` beside it:
  - a dual-index CRAM made by `samtools import` comes back as the same R1, R2, I1 and I2 reads,
    named like bcl-convert output;
  - a single-index CRAM gives its index read as I1;
  - a CRAM of single-end reads fails instead of losing them.
- Ultima CRAMs: the same reads written as single-end records with the barcodes in tags (`RG`,
  `b1`-`b4`) and the UMI in a tag or at the start of the read. `scalebio_demux.py demux --cram`
  must give the categories and written reads of the FASTQ truth.
- Tag values: barcode ids, ids inside read-group names, and corrected sequences.

Needs samtools and a Python. The `CRAM_TO_FASTQ` cases need `nextflow`, and are skipped without it.

```bash
bash tests/run_tests.sh cram_input
```

## `velocity_matrix`

Checks the intronic / RNA-velocity outputs produced under `perform_velocity = true`:
[`bin/subset_matrices_to_cells.py`](../bin/subset_matrices_to_cells.py),
[`bin/velocity_matrices_to_h5ad.py`](../bin/velocity_matrices_to_h5ad.py) and the
`--counts U` path through
[`bin/collapse_alevin_usa.py`](../bin/collapse_alevin_usa.py).

Every failure mode here is silent. Subsetting the velocity matrices on a UMI cutoff of
their own rather than the `GeneFull_Ex50pAS` cell call gives a perfectly plausible matrix
describing the wrong cells. Transposing one layer and not the others, or mapping
alevin-fry's spliced block onto the unspliced layer, gives an object of exactly the right
shape carrying the wrong numbers. None of it raises.

[`lib/make_velocyto_fixture.py`](lib/make_velocyto_fixture.py) therefore writes counts
that identify their own layer, gene and cell on sight — `spliced` in the hundreds,
`unspliced` in the tens, `ambiguous` in the units — so a swapped layer cannot pass. It
emits both mappers' layouts: STARsolo's genes × cells matrices and alevin-fry's cells ×
columns USA matrix in alevin-fry's real column layout (bare gene IDs, then `-U`, then
`-A`). One gene ID ends in `-A`, which a split by suffix would mistake for another gene's
ambiguous column. The alevin-fry h5ad is checked against alevin-fry's velocity convention
(`spliced` = S + A, `unspliced` = U).

The `h5ad_layers` cases are skipped where `anndata` is not importable; the rest need only
numpy, pandas and scipy.

```bash
bash tests/run_tests.sh velocity_matrix
bash tests/run_tests.sh velocity_matrix -- --keep    # keep the generated matrices
```

## `alevin_usa`

Checks every script that reads alevin-fry's USA matrix through
[`bin/alevin_usa.py`](../bin/alevin_usa.py): the collapse
([`collapse_alevin_usa.py`](../bin/collapse_alevin_usa.py)) for every `alevin_usa_counts`
value, the cell-calling helper
([`secondderiv_alevin.py`](../bin/secondderiv_alevin.py)) `umis` and `filter`, and the gene
count in both dashboards. It reuses the velocity fixture, so every expected count is the
sum of known S, U and A values.

The failures it guards against were silent: a collapse that did not recognise the layout
copied the matrix through with three columns per gene, and cell calling then counted every
column, so `alevin_usa_counts` had no effect and genes were counted up to three times in
the statistics. A matrix that is not in the USA layout (plain gene columns, or `-S`/`-U`/`-A`
names) must now fail without writing output. Needs only numpy, pandas and scipy.

```bash
bash tests/run_tests.sh alevin_usa
```

## `starsolo_em_matrix`

Checks that STARsolo's multi-gene matrix (`raw/UniqueAndMult-EM.mtx`, or
`UniqueAndMult-PropUnique.mtx` for ScaleBio; analysed whenever `star_soloMultiMappers` lists
a multi-gene type, as every protocol does by default) is what cell calling reads end to end.
Covered:

- the `umis` curve and the `filter` of
  [`secondderiv_filter_matrices.py`](../bin/secondderiv_filter_matrices.py), with a cell that
  clears the cutoff only with its EM counts;
- genes counted as detected from one UMI;
- a clear failure when the matrix is missing;
- [`secondderiv_cellcalling.py`](../bin/secondderiv_cellcalling.py) called without `--matrix`:
  it reads the multi-gene matrix of whichever type is there, and refuses to choose between two;
- the subset to STARsolo's own cells that `SUBSET_STARSOLO_CELLS` makes, and the `stats` of
  that matrix;
- [`dashboard_mappingstats.py`](../bin/dashboard_mappingstats.py) taking the median UMIs,
  median genes and genes detected from those statistics rather than `Summary.csv`, and the
  cells and saturation from STAR;
- the file and curve rules of [`lib/StarsoloMatrix.groovy`](../lib/StarsoloMatrix.groovy).

Needs numpy, pandas and scipy; the name case also needs `nextflow` and is skipped without it.

```bash
bash tests/run_tests.sh starsolo_em_matrix
```

## `star_settings`

Checks the two STAR settings that [`lib/StarSettings.groovy`](../lib/StarSettings.groovy)
resolves from more than one source. Covered:

- the strand: `star_soloStrand` when set; unset, `Reverse` only for a sample read from an
  Ultima CRAM;
- `star_extraargs`: the custom options are added to the protocol's, and an option given in
  both replaces the protocol's with all its values, since STAR refuses an option given twice;
- `star_extraargs` that starts with a value is refused;
- `star_extraargs` that repeats an option the pipeline sets itself (`--outFilterScoreMin`,
  `--soloStrand`, ...) is refused at startup, naming the parameter to use, and no protocol's own
  extra arguments in `conf/seqtech_parameters.config` repeat one;
- [`bin/drop_star_options.sh`](../bin/drop_star_options.sh) removes from the read layout the
  options `star_extraargs` sets again, e.g. a seqspec layout's `--soloBarcodeReadLength`, with
  all their values, and leaves the layout as it is otherwise;
- the ScaleBio protocols in `conf/seqtech_parameters.config` carry their mapping settings:
  `PropUnique`, at most 6 loci, no minimum alignment score, a 23-mer salmon index.

Needs `nextflow`, and is skipped without it, except the `drop` case.

```bash
bash tests/run_tests.sh star_settings
```

## `vendor_pipelines`

Checks [`lib/VendorPipelines.groovy`](../lib/VendorPipelines.groovy), whose errors and warnings
`PIPELINE_INITIALISATION` reports at startup. A vendor pipeline only runs when it is enabled,
so each of these cases used to pass silently. Covered:

- `external_pipeline_only` stops when nothing would run: 10x/OAK without `perform_cellranger`,
  Parse without `splitpipe_installation`, BD without `rhapsody_installation`, and the protocols
  without a vendor pipeline (MARS-seq, sciRNAseq3, ScaleBio, SPLiT-seq, seqspec), and Drop-seq
  without `perform_dropseq_tools`;
- a split-pipe or BD Rhapsody path that does not exist stops any run of its protocol, and is
  reported once, not also as "nothing to run";
- `splitpipe_installation` without `splitpipe_conda_env` stops the run;
- a setting of another protocol's vendor pipeline gives a warning naming the protocols it is for,
  and its path is not checked;
- with `post_mapping`, vendor settings give one warning, even a path that does not exist;
- Drop-seq tools runs under any engine, as it has both a container and a conda environment;
- the defaults, complete setups, blank strings and an unknown protocol give nothing;
- `statsPath` places each vendor pipeline's files where `bin/dashboard_mappingstats.py` reads
  them, and `translatesCells` names split-pipe and BD Rhapsody as the pipelines whose cells
  need the whitelist to become barcodes.

Needs `nextflow`, and is skipped without it.

```bash
bash tests/run_tests.sh vendor_pipelines
```

## `vendor_compare`

Runs [`bin/vendor_compare.py`](../bin/vendor_compare.py), which `VENDOR_COMPARE` runs for every
vendor pipeline and STARsolo run of a sample, on matrices generated by
[`lib/vendor_compare_cases.py`](lib/vendor_compare_cases.py). Each vendor names its cells its own
way, and the STARsolo matrix is written with the barcodes those names must become:

- Cell Ranger: `-1` is left off the barcodes, and an `Antibody Capture` feature is not counted
  (its UMIs would move the median ratio off 0.5);
- split-pipe: cells named by wells become `<T barcode of the round-1 well>_<bc2>_<bc3>`, from the
  well CSV and the sample's whitelist (a plain list and a table); `count_matrix.mtx` is read as
  cells x genes; without `parse_collapse_bc1` the JSON says only the oligo-dT part lines up;
- BD Rhapsody: `Cell_Index` becomes `<CLS1>_<CLS2>_<CLS3>` with 96 and with 384 cell labels per
  list, from a zipped MEX, both ends of the index included and one past the end left unmatched;
  the lists in the wrong order line up few cells, and the JSON and a `WARNING` say why;
- two STARsolo runs of one sample give two outputs, named by the run;
- [`bin/generate_dashboard.py`](../bin/generate_dashboard.py) lists each STARsolo run with the
  comparisons made with it;
- the BD Rhapsody row of [`bin/dashboard_mappingstats.py`](../bin/dashboard_mappingstats.py),
  from a `*_Metrics_Summary.csv` with RSEC and DBEC sections (skipped without pandas).

Drop-seq tools' cases are in the `dropseq_tools` check. Needs a Python, and is skipped without one.

```bash
bash tests/run_tests.sh vendor_compare
```

## `multi_protocol`

Checks [`lib/Protocols.groovy`](../lib/Protocols.groovy), which gives every sample its protocol
(the samplesheet's `protocol` column, or the `protocol` parameter), and the protocol lists
[`lib/StarsoloMatrix.groovy`](../lib/StarsoloMatrix.groovy) and
[`lib/VendorPipelines.groovy`](../lib/VendorPipelines.groovy) take. The protocol settings are
read from [`conf/seqtech_parameters.config`](../conf/seqtech_parameters.config). Covered:

- without the column, `protocol` is every sample's, and a missing or unknown one stops the run;
- with it, every row needs a known protocol, the same in every row of a sample, and a
  `protocol` parameter is ignored with a warning;
- a run of several protocols stops on a string `bc_whitelist`, on a read-layout setting
  (`star_soloTypestring`, `alevin_*_geometry`, ...) and on two Parse or two ScaleBio protocols,
  while the variants of 10x, BD Rhapsody and MARS-seq mix;
- each protocol's whitelist: its entry of a `bc_whitelist` map (a string or a list), or a string
  `bc_whitelist` in a run of one; an unknown key or a value of another type stops the run, and
  the entry of a protocol not in the run gives a warning;
- `perform_velocity` warns that MARS-seq and Drop-seq samples get no Velocyto when they have
  neither the pre-processing's barcode list nor a given whitelist (STAR crashes in it without one),
  and `withoutGeneratedWhitelist` drops both generated lists;
- one STAR index, whose settings must agree (sciRNAseq3 against the others) unless given, and a
  salmon k-mer length per protocol;
- the analysed STARsolo matrices of several protocols, multi-gene ones before `matrix.mtx`;
- the vendor pipeline checks over several protocols.

Needs `nextflow`, and is skipped without it.

```bash
bash tests/run_tests.sh multi_protocol
```

## `barcode_check`

Checks [`bin/barcode_check.sh`](../bin/barcode_check.sh), which `BARCODE_CHECK` runs on every
sample before mapping. The barcode reads and whitelists are generated by the check, so it
needs no data and no mapper. Covered:

- one barcode segment and three: every barcode on its whitelist passes, another whitelist
  fails with the `BARCODE CHECK FAILED` block, and the script still exits 0, since the
  verdict is in the TSV;
- the threshold: a 15% share passes at 10% and fails at 20%;
- the hints: a reverse-complemented whitelist, the one wrong list of three (named through
  the share per segment), and a whitelist whose barcodes have another length;
- nothing to check gives `skipped`: no whitelist, positions counted from an adapter, one
  whitelist for three segments, too few reads;
- the read length: a barcode read shorter than the layout fails, a longer one passes with
  a note;
- input handling: plain and gzipped files, only the first `--reads` records are matched,
  and an unreadable file is a usage error.

Needs only `bash`, `awk` and `gzip`; it passes with both gawk and mawk.

```bash
bash tests/run_tests.sh barcode_check
```

## `seqspec_layout`

Checks [`bin/seqspec_layout.py`](../bin/seqspec_layout.py), which `SEQSPEC_LAYOUT` runs once
for `protocol = "seqspec"` to derive both mappers' barcode layouts. Each case writes a small
seqspec file and compares the output with values worked out by hand:

- the demo spec ([examples/seqspec](../examples/seqspec/conf)): `CB_UMI_Simple` 1/16/17/12,
  `1[1-16]` / `1[17-28]` / `2[1-end]`, and its remote onlist;
- a barcode after a 4-nt spacer and a cDNA read starting with a 4-nt linker:
  `--soloCBstart 5 --soloCBlen 16` and `2[5-end]`. The case detail shows seqspec's own
  `index -t starsolo` output, whose `--soloCBlen 20` is the barcode's end;
- three barcodes between linkers: `CB_UMI_Complex` positions, `1MM` matching,
  `1[1-9,14-22,27-35]`, and local and remote onlists in read order, nothing downloaded;
- the env file sources in bash with its brackets, commas and spaces intact;
- refused: a variable-length region before the barcode, barcode and UMI in different reads,
  no UMI.

Needs a Python with the seqspec package, e.g. the `STARSOLO_ALIGN` conda env; it is skipped
without one.

```bash
bash tests/run_tests.sh seqspec_layout -- --python <env>/bin/python
```

`tests/lib/make_seqspec_split_fixture.sh` builds the split-barcode variant of the demo for an
end-to-end run: read 1 of the 10x example with a linker inside the barcode, the two halves of
the 10x v3 whitelist as local onlists, a matching spec, samplesheet and `-c` config.

## Adding a check

Drop an executable `*.sh` file into `tests/checks/`. The runner picks it up by
filename, so no registration is needed. Follow the shape of the existing ones:

```bash
#!/usr/bin/env bash
# description: One line shown by --list

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../lib" && pwd)/common.sh"

record PASS "some case"
record FAIL "another case" "why it failed"
record SKIP "third case" "why it was skipped"

finish_check
```

`record` writes results to a shared file, which is what lets the runner
summarise across checks and lets a check run its cases in parallel. Report a
missing prerequisite as `SKIP` when it was auto-detected, and as `FAIL` only
when the user explicitly asked for it.
