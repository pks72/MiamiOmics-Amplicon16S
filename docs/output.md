# Outputs

Each step publishes to `<outdir>/<step>/`. Intermediate FASTQs are kept only for primer trimming.

| Folder | File | Description |
|---|---|---|
| `validate_inputs/` | `input_validation.tsv` | Every validation check, with PASS or FAIL |
| | `metadata_validated.tsv`, `contrasts_validated.tsv` | Inputs as used downstream |
| `cutadapt/` | `<sample>.trimmed_R{1,2}.fastq.gz` | Primer-trimmed reads |
| | `<sample>.cutadapt.{json,log}` | Per-sample trimming reports |
| `dada2_denoise/` | `ASV_table.tsv` | ASV × sample counts. ASV IDs (`ASV000001`, …) are ordered by total abundance |
| | `ASV_seqs.fasta` | ASV sequences; the headers equal the table row names |
| | `track_reads.tsv`, `read_tracking.png` | Read counts per sample at every step and % retained |
| | `dada2_summary.tsv` | ASV counts before and after chimera removal, and the ASV length range |
| | `quality_profile_R{1,2}.png`, `error_model_R{1,2}.png` | Diagnostics |
| | `seqtab_nochim.rds`, `dada2_sessionInfo.txt` | Raw DADA2 sequence table and R session information |
| `dada2_taxonomy/` | `ASV_taxonomy.tsv` | One rank per column, bootstrap confidence (`boot_*`) and the sequence |
| | `taxonomy_summary.tsv` | % of ASVs assigned at each rank |
| | `reference_checksums.tsv` | SHA-256 of the references used |
| `phylogeny/` | `ASV_tree.nwk`, `ASV_alignment.fasta`, `phylogeny_summary.tsv` | Midpoint-rooted tree and alignment |
| `phyloseq_build/` | `phyloseq_unfiltered.rds`, `phyloseq_filtered.rds`, `phyloseq_rarefied.rds` | phyloseq objects to load in R with `readRDS()` |
| | `taxa_filtering_audit.tsv` | Reason each ASV was kept or removed |
| | `relative_abundance_{Phylum,Family,Genus}.tsv`, `taxa_barplot.png` | Composition |
| | `phyloseq_summary.tsv` | ASVs and samples after each filter, and the rarefaction depth |
| | `picrust2_input/` | Filtered ASV sequences and counts, formatted for PICRUSt2 |
| `alpha_diversity/` | `alpha_diversity_values.tsv` | Per-sample metrics |
| | `alpha_pairwise_tests.tsv` | Per contrast and metric: Welch and Wilcoxon (raw and BH) and Cliff's delta with 95% CI |
| | `alpha_global_tests.tsv` | Kruskal–Wallis per variable |
| | `alpha_boxplots_<variable>.png` | Boxplots |
| `beta_diversity/` | `beta_permanova_global.tsv` | adonis2 per variable, plus the optional formula |
| | `beta_permanova_pairwise.tsv` | adonis2 per contrast (BH within each distance) |
| | `beta_betadisper.tsv` | Dispersion tests with an interpretation column |
| | `beta_pcoa_coordinates_<distance>.tsv`, `beta_pcoa_<distance>_<variable>.png` | Ordinations |
| | `distances/` | Distance matrices as `.tsv` and `.rds` |
| `differential_abundance/` | `aldex2_<contrast>.tsv` | Per feature: CLR medians, difference, effect, overlap, Welch and Wilcoxon p (raw and BH) and direction |
| | `aldex2_summary.tsv`, `aldex2_effect_<contrast>.png` | Summary table and effect plots |
| `picrust2/` | `picrust2_output/` | PICRUSt2 predictions (EC, KO, MetaCyc pathways) |
| `summary_report/` | `amplicon16s_summary.html` | Self-contained report with every key table and figure |
| `pipeline_info/` | `software_versions.yml` | Tool versions from every process |
| | `execution_{report,timeline,trace}_*`, `pipeline_dag_*` | Nextflow run records |
