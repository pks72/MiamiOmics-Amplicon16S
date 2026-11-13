# MiamiOmics-Amplicon16S

**Reproducible 16S rRNA amplicon analysis, from paired-end Illumina FASTQ to ASVs, taxonomy, diversity statistics and differential abundance, on HPC, cloud or a laptop.**

[![CI](https://github.com/pks72/MiamiOmics-Amplicon16S/actions/workflows/ci.yml/badge.svg)](https://github.com/pks72/MiamiOmics-Amplicon16S/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)

## Overview

MiamiOmics-Amplicon16S is a Nextflow DSL2 pipeline for amplicon sequence variant (ASV) analysis of 16S rRNA gene data, for example the V4 region amplified with 515F/806R. You describe the study in configuration files: a samplesheet, a metadata table, a list of contrasts and an optional parameters YAML. The pipeline then runs the same analysis on every platform.

```
FASTQ pairs ──► 1 cutadapt primer removal (per sample)
            ──► 2 DADA2: quality profiles, filterAndTrim, learnErrors, dada, mergePairs, removeBimeraDenovo
                  └─ ASV table (stable IDs ASV000001…), ASV FASTA, read-tracking table
            ──► 3 Taxonomy: DADA2 assignTaxonomy (+ addSpecies), SILVA 138.2 by default
            ──► 4 Phylogeny (optional): DECIPHER alignment → phangorn NJ (or NJ + GTR+G+I ML)
            ──► 5 phyloseq object: audited removal of non-target, mitochondrial and chloroplast ASVs; depth filter; seeded rarefaction
            ──► 6 Alpha diversity: Observed/Shannon/Simpson/Chao1; Welch, Wilcoxon, Cliff's delta, Kruskal–Wallis
            ──► 7 Beta diversity: Bray–Curtis, (un)weighted UniFrac; PCoA; PERMANOVA (vegan::adonis2); betadisper
            ──► 8 Differential abundance: ALDEx2 per contrast (genus level by default)
            ──► 9 PICRUSt2 functional prediction (optional)
            ──► 10 Self-contained HTML summary + software_versions.yml
```

The pipeline is built for reproducibility and auditability:

- Inputs are validated before any computation.
- Every filtering decision is written to an audit table.
- Seeds are fixed.
- The statistical tests are set in advance and are not chosen by their results.
- Results are reported for every contrast, significant or not.
- Taxa are never filtered on differential-abundance results.

## Quick start

Requirements: [Nextflow](https://www.nextflow.io/) ≥ 24.04 (Java 17+), plus Docker, Singularity/Apptainer or the tools on `PATH` (see [Reproducibility](#reproducibility)).

```bash
# 1. Built-in test (4 public V4 samples + small RDP reference; a few minutes)
nextflow run pks72/MiamiOmics-Amplicon16S -profile test,docker --outdir results_test

# 2. Your data
nextflow run pks72/MiamiOmics-Amplicon16S -profile docker \
    --input samplesheet.csv --metadata metadata.tsv --contrasts contrasts.tsv --outdir results

# or with every setting in one YAML file
nextflow run pks72/MiamiOmics-Amplicon16S -profile docker -params-file params.yml
```

Open `results/summary_report/amplicon16s_summary.html` when the run finishes.

## Input

| File | Format | Example |
|---|---|---|
| `--input` | CSV with columns `sample,fastq_1,fastq_2`. Paths may be local files or URLs. | [assets/samplesheet_example.csv](assets/samplesheet_example.csv) |
| `--metadata` | TSV. The first column must be `sample`; the other columns are free variables such as group, timepoint or sex. | [assets/metadata_example.tsv](assets/metadata_example.tsv) |
| `--contrasts` | TSV with columns `contrast_id,variable,group1,group2`. `group1` is compared with `group2`, and positive effects mean higher in `group1`. | [assets/contrasts_example.tsv](assets/contrasts_example.tsv) |
| `-params-file` | YAML with any of the parameters below | [assets/params_example.yml](assets/params_example.yml) |

Sample IDs must match between the samplesheet and the metadata. Contrast variables must be metadata columns, and each group needs at least 2 samples; at least 3 per group are strongly recommended. See [docs/usage.md](docs/usage.md) for details.

## Usage on platforms

The same command runs everywhere; only `-profile` changes. See [docs/platforms.md](docs/platforms.md).

| Platform | Profile | Example |
|---|---|---|
| University of Miami Pegasus (LSF + Apptainer) | `pegasus` | `-profile pegasus --lsf_project <project>` |
| PSC Bridges-2 (Slurm + Singularity) | `bridges2` | `-profile bridges2 --slurm_account <allocation>` |
| Jetstream2 cloud VM (Docker) | `jetstream2` | `-profile jetstream2 --max_cpus 32 --max_memory 120.GB` |
| Workstation with Docker | `docker` | `-profile docker` |
| Any HPC with Singularity | `singularity` | `-profile singularity` |
| Tools already on `PATH` | `local` | `-profile local` |

Some projects need what nf-core/ampliseq adds, such as QIIME 2 classifiers, ITS/18S, PacBio or Nanopore reads, or ANCOM-BC. You can run nf-core/ampliseq with this repository's platform profiles; see [docs/nf-core-ampliseq.md](docs/nf-core-ampliseq.md).

## Outputs

Each step writes its results to its own folder under `--outdir`. [docs/output.md](docs/output.md) describes every file. The main ones are:

| Path | Content |
|---|---|
| `dada2_denoise/ASV_table.tsv`, `ASV_seqs.fasta` | ASV counts (rows = ASV IDs) and sequences |
| `dada2_denoise/track_reads.tsv` | Reads per sample at each step (raw → primer-trimmed → filtered → denoised → merged → non-chimeric) |
| `dada2_taxonomy/ASV_taxonomy.tsv` | Taxonomy with bootstrap confidence and reference SHA-256 |
| `phylogeny/ASV_tree.nwk` | Midpoint-rooted ASV tree |
| `phyloseq_build/phyloseq_*.rds` | phyloseq objects: unfiltered, filtered and rarefied |
| `phyloseq_build/taxa_filtering_audit.tsv` | Why each ASV was kept or removed |
| `alpha_diversity/`, `beta_diversity/` | Metric tables, statistics and figures |
| `differential_abundance/aldex2_<contrast>.tsv` | ALDEx2 results per contrast |
| `picrust2/` | PICRUSt2 predictions (if `--run_picrust2`) |
| `summary_report/amplicon16s_summary.html` | Self-contained HTML report |
| `pipeline_info/` | `software_versions.yml`, execution report, timeline, trace and DAG |

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` / `--metadata` / `--contrasts` | – | Required inputs (see above) |
| `--outdir` | `results` | Output directory |
| `--primer_fwd` / `--primer_rev` | `GTGYCAGCMGCCGCGGTAA` / `GGACTACNVGGGTWTCTAAT` | Primers removed by cutadapt (515F/806R) |
| `--skip_cutadapt` | `false` | Reads are already primer-free; cutadapt then only applies the length filter |
| `--cutadapt_error_rate` / `--cutadapt_min_length` | `0.1` / `50` | cutadapt `-e` and `--minimum-length` |
| `--cutadapt_discard_untrimmed` | `true` | Drop read pairs without the primer |
| `--trunc_len_f` / `--trunc_len_r` | `220` / `160` | DADA2 truncation length, after primer removal (0 = none) |
| `--max_ee_f` / `--max_ee_r` | `2` / `2` | Maximum expected errors |
| `--trunc_q` / `--max_n` / `--min_len` | `2` / `0` / `50` | DADA2 `truncQ`, `maxN`, `minLen` |
| `--pool` | `false` | Sample inference: `false`, `true` or `pseudo` |
| `--min_overlap` | `12` | `mergePairs` minimum overlap |
| `--chimera_method` | `consensus` | `removeBimeraDenovo` method |
| `--learn_errors_nbases` | `1e8` | Bases used by `learnErrors` |
| `--asv_min_len` / `--asv_max_len` | `0` / `0` | Optional ASV length window (0 = off) |
| `--tax_ref` | SILVA 138.2 toGenus trainset (Zenodo 14169026) | DADA2-formatted training FASTA, as a path or URL |
| `--species_ref` | SILVA 138.2 assignSpecies | Exact-match species reference |
| `--skip_species` | `false` | Skip `addSpecies` |
| `--tax_levels` | `Kingdom,…,Genus` | Rank names in the training set |
| `--tax_min_boot` | `50` | Minimum bootstrap confidence |
| `--skip_phylogeny` | `false` | No tree; UniFrac is skipped |
| `--phylogeny_method` | `nj` | `nj` or `gtr` (NJ + GTR+G+I ML; slow for > 2,000 ASVs) |
| `--keep_kingdom` | `Bacteria` | Kingdom kept; `none` disables this filter |
| `--remove_mitochondria` / `--remove_chloroplast` | `true` / `true` | Organelle filters |
| `--min_sample_depth` | `1000` | Samples below this depth after filtering are dropped |
| `--rarefy_depth` | `0` | Rarefaction depth (0 = minimum remaining depth) |
| `--alpha_measures` | `Observed,Shannon,Simpson,Chao1` | `phyloseq::estimate_richness` measures |
| `--beta_distances` | `bray,unifrac,wunifrac` | Also `jaccard` (presence/absence) |
| `--permutations` | `999` | PERMANOVA and betadisper permutations |
| `--adonis_formula` | – | Extra adonis2 model, e.g. `'group + sex'` |
| `--skip_da` | `false` | Skip ALDEx2 |
| `--da_rank` | `Genus` | Rank to agglomerate to before ALDEx2, or `ASV` |
| `--da_min_prevalence` | `0.1` | Minimum prevalence within a contrast |
| `--aldex_mc_samples` / `--aldex_denom` | `128` / `all` | ALDEx2 settings |
| `--run_picrust2` | `false` | Run PICRUSt2 on filtered ASVs |
| `--seed` | `123` | Seed for every stochastic step |

Resource defaults are in [conf/base.config](conf/base.config).

## Reproducibility

- **Containers.** Every process declares a container and a matching conda environment:
  - cutadapt and PICRUSt2 use public BioContainers images.
  - The R steps use one image built from [containers/environment.yml](containers/environment.yml), with Bioconductor versions pinned: `ghcr.io/pks72/miamiomics-amplicon16s:0.9.0`. [containers/Dockerfile](containers/Dockerfile) and [containers/Singularity.def](containers/Singularity.def) build it.
- **Versions.** Each process writes a `versions.yml`, and these are merged into `pipeline_info/software_versions.yml`. DADA2 also saves its `sessionInfo()`.
- **References.** The SHA-256 of every taxonomy reference is recorded in `dada2_taxonomy/reference_checksums.tsv`.
- **Determinism.** All stochastic steps are seeded with `--seed`: error learning, rarefaction, permutations, ALDEx2 Monte Carlo and the GTR tree search.
- **Pinning a run.** Use `-r <tag>`, for example `nextflow run pks72/MiamiOmics-Amplicon16S -r v0.9.0 ...`.

## Publications using this pipeline

Peer-reviewed studies whose 16S analyses used this workflow are listed here once confirmed.

<!-- VERIFY: candidates below are studies from the Department of Surgery, University of Miami, whose 16S analyses used the workflow this pipeline generalizes; confirm before uncommenting. -->

<!-- VERIFY: Kolli U, et al. Gut Microbes. 2023;15(2):2246184. -->
<!-- VERIFY: Antoine D, et al. Brain Behav Immun. 2025;126:3-23. -->

## Citations

If you use this pipeline, please cite the tools it wraps:

- **Nextflow**: Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 2017;35:316–319.
- **cutadapt**: Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 2011;17:10–12.
- **DADA2**: Callahan BJ, et al. DADA2: high-resolution sample inference from Illumina amplicon data. *Nat Methods* 2016;13:581–583.
- **SILVA**: Quast C, et al. The SILVA ribosomal RNA gene database project. *Nucleic Acids Res* 2013;41:D590–D596.
- **RDP classifier** (naive Bayesian method; RDP trainset used by the test profile): Wang Q, et al. *Appl Environ Microbiol* 2007;73:5261–5267.
- **DECIPHER**: Wright ES. Using DECIPHER v2.0 to analyze big biological sequence data in R. *R Journal* 2016;8:352–359.
- **phangorn**: Schliep KP. phangorn: phylogenetic analysis in R. *Bioinformatics* 2011;27:592–593.
- **phyloseq**: McMurdie PJ, Holmes S. *PLoS ONE* 2013;8:e61217.
- **vegan**: Oksanen J, et al. vegan: Community Ecology Package. CRAN.
- **PERMANOVA**: Anderson MJ. *Austral Ecol* 2001;26:32–46. **UniFrac**: Lozupone C, Knight R. *Appl Environ Microbiol* 2005;71:8228–8235.
- **ALDEx2**: Fernandes AD, et al. Unifying the analysis of high-throughput sequencing datasets. *Microbiome* 2014;2:15.
- **PICRUSt2**: Douglas GM, et al. PICRUSt2 for prediction of metagenome functions. *Nat Biotechnol* 2020;38:685–688.
- **Primers**: Parada AE, et al. *Environ Microbiol* 2016;18:1403–1414; Apprill A, et al. *Aquat Microb Ecol* 2015;75:129–137.
- **Test data**: nf-core/test-datasets (ampliseq branch); Straub D, et al. Interpretations of environmental microbial community studies are biased by the selected 16S rRNA (gene) amplicon sequencing pipeline. *Front Microbiol* 2020;11:550420.

## How to cite

Please cite this software using [CITATION.cff](CITATION.cff); GitHub's "Cite this repository" button reads it. A Zenodo DOI will be added at the first release.

## License

[MIT](LICENSE) © 2026 Praveen Kumar Singh, The Miami Project to Cure Paralysis, University of Miami.

## Contact

Please open a [GitHub issue](https://github.com/pks72/MiamiOmics-Amplicon16S/issues) for questions, bug reports or feature requests.
