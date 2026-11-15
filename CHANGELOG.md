# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Fixed
- cutadapt: primers are now removed as linked adapters (`-a ^FWD...RC(REV)`, `-A ^REV...RC(FWD)`). Before, separate `-g`/`-a` adapters removed only one per read (cutadapt `-n 1`), so on read-through reads one primer stayed in the read, and a pair with only the 3' sequence counted as trimmed under `--discard-untrimmed`.
- Beta diversity: contrast variables are treated as factors, so groups coded as numbers are no longer fitted as a continuous covariate by adonis2.
- phyloseq: metadata columns become numeric only when the conversion is lossless (codes such as `01` keep matching contrast groups); samples lost to rarefaction and samples with metadata but no reads are now reported (`samples_after_rarefaction`).
- DADA2: `--pool` and `--chimera_method` are validated instead of silently falling back to defaults.

### Added
- `aldex2_summary.tsv`: `n_sig_wi_effect` (Wilcoxon BH < FDR and |effect| >= 1).

## [0.9.0] - 2026-11-13

### Added
- Initial pipeline, with platform profiles (Pegasus, Bridges-2, Jetstream2, Docker, Singularity, local), a test profile and CI.
- Input validation of the samplesheet, metadata and contrasts.
- cutadapt primer removal (IUPAC-aware read-through trimming).
- DADA2 denoising with stable ASV IDs and a read-tracking table.
- DADA2 taxonomy (SILVA 138.2 by default), recording a SHA-256 for each reference.
- DECIPHER/phangorn phylogeny (NJ, or NJ + GTR+G+I).
- phyloseq assembly with an audited filtering table and seeded rarefaction.
- Alpha diversity: Welch, Wilcoxon, Cliff's delta and Kruskal–Wallis.
- Beta diversity: Bray–Curtis and UniFrac, PCoA, adonis2 and betadisper.
- ALDEx2 differential abundance per contrast.
- Optional PICRUSt2.
- Self-contained HTML summary.
- `software_versions.yml` collected from every process.
- Documentation for running nf-core/ampliseq with the same platform profiles.
