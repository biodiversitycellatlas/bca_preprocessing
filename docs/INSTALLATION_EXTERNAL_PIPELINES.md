# Installing external software (optional)

For some protocols, see table below, users can run external pipelines simultaneaously with the BCA pre-processing pipeline. Depending on the sequencing technique, you only have to provide the path to the installation as within the [`conf/custom_parameters.config`](../conf/custom_parameters.config) file or a boolean flag to enable/disable the execution.

This option is limited to the following sequencing technologies:
| Sequencing technology | External pipeline | Requires manual installation |
|-----------------------|-------------------|-------------------|
| 10x Genomics | [Cell Ranger](https://github.com/10XGenomics/cellranger) | :x: |
| OAK | [Cell Ranger](https://github.com/10XGenomics/cellranger) | :x: |
| sci-RNA-seq3 | [sci-rocket](https://github.com/odomlab2/sci-rocket/tree/main) | :heavy_check_mark: |
| Parse Biosciences | [split-pipe](https://support.parsebiosciences.com/hc/en-us/articles/27066395947412-How-Do-I-Analyze-my-Parse-Biosciences-Data) | :heavy_check_mark: |
| BD-Rhapsody | [BD Rhapsody™ Sequence Analysis Pipeline](https://www.bdbiosciences.com/en-us/products/software/rhapsody-sequence-analysis-pipeline) | :heavy_check_mark: |
| Drop-seq | [Drop-seq tools](https://github.com/broadinstitute/Drop-seq) | :x: |

Every vendor pipeline is reported the same way: a row per sample in `summary_results/mapping_stats.tsv`
and, in `standard` runs, its cells compared with each STARsolo run of the same sample, in
`summary_results/vendor_vs_starsolo/` and the dashboard (see [External pipelines](output.md#external-pipelines)).

### Profiles

Every other step of the pipeline has both a conda environment and a container, so it runs under any profile. Three vendor pipelines run under one kind of profile only, and the pipeline warns at startup when one of them is enabled under the other kind:

| External pipeline | Runs under | Why |
|-------------------|------------|-----|
| Cell Ranger | a container profile (`docker`, `singularity`, `apptainer`) | Cell Ranger is not packaged for conda. Under `conda` it runs the `cellranger` on the compute nodes' `PATH`. |
| split-pipe | `conda` (or `mamba`) | split-pipe is licensed, so there is no public image; it runs from your `splitpipe_conda_env`. Under a container profile it runs the `split-pipe` on the compute nodes' `PATH`. |
| BD Rhapsody | `conda` (or `mamba`), with `singularity` or `apptainer` on the compute nodes | cwltool starts the BD Rhapsody containers itself (`--singularity`), which it cannot do from inside a container. |

---


## Drop-seq tools (Drop-seq)

Nothing to install: Drop-seq tools 3.0.2 (from Bioconda) runs from the pipeline's own container or
conda environment, with STAR, samtools and htslib, under any profile. Set
`perform_dropseq_tools = true` to run it. The pipeline builds the reference Drop-seq tools needs
from `ref_fasta` and `ref_gtf`, maps every sample with `Drop-seq_alignment.sh` and counts it
with `DigitalExpression`. See [Drop-seq tools](PROTOCOLS_AND_WHITELISTS.md#drop-seq-tools-vendor-pipeline)
for how the cells are chosen and what differs from STARsolo.


## sci-rocket (sci-RNA-seq3)

[Github page](https://github.com/odomlab2/sci-rocket/tree/main) & [Documentation](https://odomlab2.github.io/sci-rocket/)


```
# Installation
git clone https://github.com/odomlab2/sci-rocket
```

## BD Single-Cell Multiomics Software (BD Rhapsody)

First, download the ['cwl' folder](https://bitbucket.org/CRSwDev/cwl/src/master/) of the BD Single-Cell Multiomics Software, hosted on Bitbucket. This repository contains the CWL and YML files required to run the BD Rhapsody pipeline locally.

Second, pull the docker image using Docker or Apptainer:

```
# Pull docker image using Apptainer
apptainer pull docker://bdgenomics/rhapsody
```


## split-pipe (Parse Biosciences)
In order to incorporate the commercial Parse Biosciences pipeline (also called split-pipe), first create an account and install the code from the personal account page on the official Parse Biosciences website.

*Important to note, we only tested version 1.3.1.*

Instructions on creating the split-pipe conda environment:

```
# Create conda environment from file
conda env create -p <destination_path>/<env_name> -f assets/split-pipe_conda_env.yml
conda activate <destination_path>/<env_name>

# Move to your split-pipe installation directory
cd /<splitpipe_dir>/

# Install dependencies
pip install . --no-cache-dir

## declare this new environment in your custom_config file as 'splitpipe_conda_env = <destination_path>/<env_name>'
```

To test if the installation of split-pipe was successful:
```
split-pipe -h
```
