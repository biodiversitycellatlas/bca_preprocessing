# Common Issues & Troubleshooting

This page describes common issues encountered when running the Nextflow pipeline, along with their causes and fixes.

If you fix an issue, you can usually continue the pipeline using:

```bash
nextflow run <pipeline> -resume
```

Always inspect `.nextflow.log` for additional debugging details.


---

## Exit Statuses

### Exit status 126 – Permission denied on script in `bin/`

The pipeline fails with an error similar to:

```
Command exit status:
  126

Command error:
  .command.sh: line 14: \
  /path/to/bca_preprocessing/bin/salmon_create_splici_ref.R: Permission denied
```

Exit status **126** indicates that a file exists but **cannot be executed**.

Nextflow automatically prepends the pipeline’s `bin/` directory to the `PATH` and assumes that all scripts inside it are executable. In this case, the script `bin/salmon_create_splici_ref.R` is missing execute permissions.

Make the scripts within the bin/ folder executable from the root of the pipeline repository:

```bash
chmod -R +x bin/
```

## Tool-internal memory ceilings

A scheduler allocation is not the same thing as the ceiling a tool applies to itself.
STAR has one: `--limitBAMsortRAM`, the buffer it sorts the BAM in. Left at `0`, STAR
sets it from the size of the genome index, which has nothing to do with the memory
the job was actually given — on a generous allocation it sorts in far less RAM than
it could, and on a tight one it reserves memory the scheduler never granted and the
task is killed.

The pipeline therefore derives it per task, in
[`lib/BcaResources.groovy`](../lib/BcaResources.groovy): the allocation, minus the
genome index STAR keeps resident for the whole run, minus what STAR still holds when
it sorts (its alignment buffers and the solo structures, estimated from the FASTQs
with `held_per_gb`), and at most half of what the index leaves. The task log records
the resulting arithmetic on one line:

```
limitBAMsortRAM: 5484125964 = allocation 27917287424 - genome index 648205971 - held 21784955489 (0.8 x 25.36 GB input, at least 4294967296)
```

STAR checks its largest sort bin against this budget before it sorts, and stops with
"not enough memory for BAM sorting" when the bin is larger. The figure that error asks
for is the largest bin plus 1 GB; the bin itself is `Max memory needed for sorting` in
the task's `Log.out`. `STARSOLO_ALIGN` exits 75 for this error, not STAR's 102, and is
retried with doubled memory, so the budget doubles too. If a protocol falls short every
time, raise `sort_per_gb` in `dynamic_memory.STARSOLO_ALIGN` (see
[Resource Tuning](RESOURCE_TUNING.md)).

Set [`star_limitBAMsortRAM`](CONFIGURATION_PARAMETERS.md) to a non-zero number of
bytes to pin it instead. A pinned value is used for every sample and on every retry, so
a sample that needs more than that still fails.
