# Usage

## 1. Prepare the three input tables

**Samplesheet** (`--input`, CSV). One row per sample, with paired-end FASTQ files given as local paths or URLs:

```csv
sample,fastq_1,fastq_2
S01,/data/run1/S01_R1_001.fastq.gz,/data/run1/S01_R2_001.fastq.gz
```

- Sample IDs may contain only letters, digits, `.`, `_` and `-`, and must be unique.
- If a sample was sequenced on several lanes, concatenate the lanes first.

**Metadata** (`--metadata`, TSV). The first column must be `sample`; every sample in the samplesheet needs a row. Other columns are free-form. A column is read as numbers only if every value converts without change (so codes such as `01` stay text); everything else is a category. Contrast variables are always treated as categories, even when their values are numbers.

**Contrasts** (`--contrasts`, TSV). Each row is a pairwise comparison that is run in every statistical module:

| contrast_id | variable | group1 | group2 |
|---|---|---|---|
| treated_vs_control | group | treated | control |

- `variable` must be a metadata column, and `group1` and `group2` must be values of that column.
- Effects are reported as group1 relative to group2; for ALDEx2, a positive effect means higher in group1.
- Each distinct `variable` also gets a global test across all of its levels: Kruskal–Wallis for alpha diversity and PERMANOVA for beta diversity.

`VALIDATE_INPUTS` checks all three tables before any computation and stops with a clear message if something is wrong. The checks are written to `validate_inputs/input_validation.tsv`.

## 2. Choose primers and truncation lengths

- The defaults remove the V4 primers 515F (`GTGYCAGCMGCCGCGGTAA`) and 806R (`GGACTACNVGGGTWTCTAAT`). For other regions, set `--primer_fwd` and `--primer_rev`.
- Each primer is required at the 5' end of its read; the reverse complement of the other primer is also removed from the 3' end when the amplicon is shorter than the read (cutadapt linked adapters).
- Read pairs without the forward or reverse primer are discarded (`--cutadapt_discard_untrimmed true`).
- If the reads are already primer-free, use `--skip_cutadapt`. Cutadapt then only applies the length filter, so read counts are still tracked.

`--trunc_len_f` and `--trunc_len_r` apply to the primer-trimmed reads:

- Choose them from `dada2_denoise/quality_profile_R{1,2}.png`.
- The reads must still overlap by at least `--min_overlap` + about 10 nt: `trunc_len_f + trunc_len_r ≥ amplicon length + 20`.
- For V4 (≈253 nt without primers) on a 2×250 run, `220/160` is a reasonable start.
- Check `dada2_denoise/track_reads.tsv`. If most reads are lost at the `merged` step, the truncation is too aggressive.

## 3. Taxonomy reference

`--tax_ref` and `--species_ref` take any DADA2-formatted reference, as a local path or a URL. Nextflow downloads URLs once and caches them in the work directory. To run offline, download the files and pass local paths.

| Reference | `--tax_ref` | `--species_ref` |
|---|---|---|
| SILVA 138.2 (default) | `https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz` | `https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz` |
| RDP trainset 18 (small; test profile) | `https://zenodo.org/records/4310151/files/rdp_train_set_18.fa.gz` | `https://zenodo.org/records/4310151/files/rdp_species_assignment_18.fa.gz` |

If the training set has a different rank depth, set `--tax_levels` to match. The SHA-256 of each reference is recorded with the results.

## 4. Statistics

The tests are fixed in advance; the pipeline never picks a test according to its result.

- **Alpha diversity** is computed on rarefied counts (`--rarefy_depth`, seeded). If `--rarefy_depth` is above a sample's depth, that sample is left out of the diversity analyses; this is logged and counted in `phyloseq_summary.tsv` (`samples_after_rarefaction`). DADA2 does not output singletons, so Chao1 is close to Observed richness and is best read as such. For each contrast and metric, the pipeline runs a Welch t-test and a Wilcoxon rank-sum test and computes Cliff's delta with a bootstrap 95% CI. Multiple testing is corrected with Benjamini–Hochberg across metrics within each contrast. Kruskal–Wallis is run for each variable.
- **Beta diversity** uses Bray–Curtis distances, plus unweighted and weighted UniFrac when a tree is built.
  - PERMANOVA (`vegan::adonis2`) is run for each variable and each contrast; pairwise p-values are BH-adjusted within each distance.
  - `--adonis_formula` adds a multi-term model with sequential (`by = "terms"`) tests.
  - `betadisper` tests whether groups differ in spread rather than in centre. It is reported as not assessable when a group has fewer than 3 samples.
- **Differential abundance** uses ALDEx2, which is designed for compositional data:
  - It runs on unrarefied counts agglomerated to `--da_rank`.
  - Before testing, features below `--da_min_prevalence` within the contrast's samples are removed. This filter does not look at the outcome.
  - Both BH-adjusted Welch and Wilcoxon results are reported. `aldex2_summary.tsv` also counts features with Wilcoxon BH < 0.05 and |effect| ≥ 1 (`n_sig_wi_effect`), the effect-size cut-off suggested by the ALDEx2 authors.
  - With fewer than 3 samples per group, ALDEx2 p-values are not meaningful; the summary flags these contrasts.
- If samples drop below `--min_sample_depth` and a contrast is left with fewer than 2 samples in a group, that contrast is reported as `skipped` and the run continues.

## 5. Optional steps

- `--skip_phylogeny`: skips tree building, which is useful for very large ASV sets. UniFrac is then omitted.
- `--phylogeny_method gtr`: refines the NJ tree by GTR+G+I maximum likelihood with `phangorn::optim.pml`. This can take hours for thousands of ASVs.
- `--run_picrust2`: runs `picrust2_pipeline.py --stratified` on the filtered ASVs and their unrarefied counts.
  - PICRUSt2 output is predicted from 16S sequences, not measured; treat it as hypothesis-generating.
  - PICRUSt2 refuses input paths that contain spaces. Nextflow work directories normally have none.

## 6. Resuming and resources

- `-resume` reuses completed steps after a parameter change; only the affected downstream steps are re-run.
- Default resources per label are in `conf/base.config`. Override them with `-c my.config`.
- To use multiple cores, raise the `process_medium` CPUs for `DADA2_DENOISE`. DADA2 runs one error model across all samples, as recommended for a single sequencing run.

## 7. Multiple sequencing runs

DADA2 error models are specific to each run. If samples come from several runs, process each run separately, then merge the ASV tables and run the downstream steps on the merged table. nf-core/ampliseq can do this automatically (see [nf-core-ampliseq.md](nf-core-ampliseq.md)).
