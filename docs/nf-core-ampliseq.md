# Running nf-core/ampliseq with these platform profiles

[nf-core/ampliseq](https://nf-co.re/ampliseq) is a broader community pipeline. It adds:

- QIIME 2 classifiers and diversity
- ITS, 18S, PacBio and Nanopore support
- merging of multiple sequencing runs
- ANCOM and ANCOM-BC
- SBDI/GBIF exports

Use it when you need any of these. MiamiOmics-Amplicon16S stays deliberately smaller and R-centric: phyloseq, vegan and ALDEx2 outputs ready for downstream R work.

This repository's site profiles (`conf/pegasus.config`, `conf/bridges2.config`, `conf/jetstream2.config`) contain only executor, scheduler and container settings, so you can pass them to nf-core/ampliseq with `-c`:

```bash
# Jetstream2 VM (Docker)
nextflow run nf-core/ampliseq -r 2.18.0 \
    -profile docker \
    -c /path/to/MiamiOmics-Amplicon16S/conf/jetstream2.config \
    -params-file ampliseq_params.yaml

# Pegasus (LSF + Apptainer)
nextflow run nf-core/ampliseq -r 2.18.0 \
    -profile singularity \
    -c /path/to/MiamiOmics-Amplicon16S/conf/pegasus.config \
    --lsf_project <project> \
    -params-file ampliseq_params.yaml
```

Here is a minimal `ampliseq_params.yaml` for V4 515F/806R paired-end data. The parameter names belong to nf-core/ampliseq, not to this pipeline; check `nextflow run nf-core/ampliseq -r <version> --help` for your version.

```yaml
input: "samplesheet.tsv"          # nf-core/ampliseq format: sampleID, forwardReads, reverseReads[, run]
metadata: "metadata.tsv"
outdir: "results_ampliseq"

FW_primer: "GTGYCAGCMGCCGCGGTAA"
RV_primer: "GGACTACNVGGGTWTCTAAT"

dada_ref_taxonomy: "silva=138"    # or e.g. "gtdb", "sbdi-gtdb"
picrust: false

# Resource ceilings: set to the machine or queue limits
max_cpus: 32
max_memory: "120.GB"
max_time: "48.h"
```

Practical notes for a cloud VM such as Jetstream2:

- Set `workDir` (`-w`) and `NXF_TEMP` on the attached volume rather than the root disk.
- Cap concurrent memory-heavy steps with `maxForks`, for example taxonomy classifier training.
- Pin the pipeline release with `-r` so that reruns are identical.
