# Test data

This folder contains small, subsampled datasets with a matching parameter config and samplesheet. Use them to check that the pipeline and your compute setup work before you run it on your own data.

```
examples/
├── 10x/
│   ├── conf/        # parameter config + samplesheet
│   └── test_data/   # subsampled FASTQs + reference
├── mars-seq/
│   ├── conf/        # parameter config + samplesheet
│   └── test_data/   # subsampled FASTQs + reference
├── seqspec/
│   └── conf/        # seqspec file, parameter config + samplesheet (reads from 10x/test_data)
└── multi_protocol/
    └── conf/        # parameter config + samplesheet with two protocols (reads from 10x/test_data)
```

## Running a test

The commands below are run from the repository root, but any launch directory works. The configs point at their files through `${projectDir}`, and the samplesheets list their FASTQs relative to the samplesheet's own folder. Only the `-c` path has to lead to the config, e.g. `-c /path/to/bca_preprocessing/examples/10x/conf/spis_10x_parameters.config`.

Add the `test` profile to your usual profiles. It caps every process at 2 CPUs, 4 GB of memory and 1 hour ([conf/test.config](../conf/test.config)), and it turns off retries, so a failure on the toy data shows up straight away.

**10x genomics data:**

```bash
nextflow run main.nf \
    -profile crg,conda,test \
    -c examples/10x/conf/spis_10x_parameters.config \
    -ansi-log false
```

Output is written to `examples/10x/output/`.

**Any protocol, described by a seqspec file:**

The same 10x reads, run with `protocol = "seqspec"`. The barcode and UMI positions of both mappers and the barcode whitelist come from [spis_10xv3.seqspec.yaml](seqspec/conf/spis_10xv3.seqspec.yaml); `bc_whitelist` is not set. Use it as a template for a protocol the pipeline has no built-in settings for (see [seqspec](../docs/PROTOCOLS_AND_WHITELISTS.md#seqspec)).

```bash
nextflow run main.nf \
    -profile crg,conda,test \
    -c examples/seqspec/conf/spis_seqspec_parameters.config \
    -ansi-log false
```

Output is written to `examples/seqspec/output/`; the derived layout is in `seqspec/seqspec_layout.env` there.

**Several protocols in one run:**

The same 10x reads twice, as two samples of different protocols: `spis_10x` as `10xv3` with its whitelist from `bc_whitelist['10xv3']`, `spis_seqspec` as `seqspec` with the layout and onlist of the seqspec example. The protocols come from the samplesheet's `protocol` column (see [Several protocols in one run](../docs/SAMPLESHEET.md#several-protocols-in-one-run)). Both samples should give about the same cells.

```bash
nextflow run main.nf \
    -profile crg,conda,test \
    -c examples/multi_protocol/conf/spis_multi_protocol_parameters.config \
    -ansi-log false
```

Output is written to `examples/multi_protocol/output/`.

Replace `crg` with the profile for your own institution, and `conda` with another software profile if you need one (for example `singularity`).

### Or: on a SLURM cluster via `submit_nextflow.sh`

[submit_nextflow.sh](../submit_nextflow.sh) already contains the test command. Comment out the default `nextflow run ...` line, and uncomment the test line under _Test the pipeline_:

```bash
nextflow run -profile crg,conda,test -c examples/10x/conf/spis_10x_parameters.config -ansi-log false "$@" & pid=$!
```

Then submit it:

```bash
sbatch submit_nextflow.sh main.nf
```

## Data sources

Both test datasets were **subsampled** from the public releases below. They are only meant for testing the pipeline and are not suitable for biological analysis.

### 10x Genomics (_Stylophora pistillata_)

|             |                                                                                                         |
| ----------- | ------------------------------------------------------------------------------------------------------- |
| Publication | <https://www.nature.com/articles/s41586-025-09623-6>                                                    |
| SRA         | [SRR32332771](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=SRR32332771&display=metadata) |

### MARS-seq (_Nematostella vectensis_)

|             |                                                                                                       |
| ----------- | ----------------------------------------------------------------------------------------------------- |
| Publication | <https://www.cell.com/cell/fulltext/S0092-8674(18)30596-8>                                            |
| SRA         | [SRR6502902](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=SRR6502902&display=download) |
