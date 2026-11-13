# Running on different platforms

The same pipeline, software versions and parameters run on every platform; only the `-profile` changes.

| Platform | Scheduler | Containers | Command |
|---|---|---|---|
| University of Miami Pegasus | IBM LSF | Apptainer | `nextflow run . -profile pegasus --lsf_project <project> ...` |
| PSC Bridges-2 (NSF ACCESS) | Slurm | Singularity | `nextflow run . -profile bridges2 --slurm_account <allocation> ...` |
| Indiana Jetstream2 (NSF ACCESS) | none (cloud VM) | Docker | `nextflow run . -profile jetstream2 --max_cpus 32 --max_memory 120.GB ...` |
| Linux / macOS workstation | none | Docker | `nextflow run . -profile docker ...` |
| Any HPC with Singularity | site default | Singularity | `nextflow run . -profile singularity ...` |
| Workstation, tools on PATH | none | none | `nextflow run . -profile local ...` |

Run the built-in test first on any new platform:

```bash
nextflow run . -profile test,docker        # or test,pegasus / test,bridges2 / test,jetstream2
```

Requirements: Nextflow >= 24.04 and Java 17+. Resource defaults are in `conf/base.config`; override them with `-c my_resources.config`.

The same profiles can be passed with `-c` to nf-core/ampliseq when its broader feature set is needed; see [nf-core-ampliseq.md](nf-core-ampliseq.md).
