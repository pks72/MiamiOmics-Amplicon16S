# Test data

`-profile test` (see `conf/test.config`) uses only small public data, downloaded by URL at run time. Nothing large is stored in this repository.

| Item | Source | Size |
|---|---|---|
| 4 paired-end samples (Illumina MiSeq, 2×250, V4 515F/806R, about 2,500 read pairs each) | [nf-core/test-datasets, `ampliseq` branch](https://github.com/nf-core/test-datasets/tree/ampliseq/testdata) (`1_S103`, `1a_S103`, `2_S115`, `2a_S115`) | about 0.3 MB per file |
| Taxonomy reference | DADA2-formatted RDP trainset 18 and species assignment set ([Zenodo 4310151](https://zenodo.org/records/4310151)) | 5.8 MB + 10.9 MB |

The files in `tests/data/` are tiny text files:

- `samplesheet_test.csv`: URLs of the FASTQ files above.
- `metadata_test.tsv`: one variable, `treatment` (`a`, `b`), taken from the nf-core test metadata.
- `contrasts_test.tsv`: one contrast, `b_vs_a`.

The test only checks that the pipeline runs. With 2 samples per group the statistics carry no meaning, and the pipeline flags this in its outputs.

```bash
nextflow run . -profile test,docker   --outdir results_test   # containers
nextflow run . -profile test,local    --outdir results_test   # tools on PATH (cutadapt, R + packages in containers/environment.yml)
nextflow run . -profile test -stub-run --outdir results_stub  # workflow structure only
```
