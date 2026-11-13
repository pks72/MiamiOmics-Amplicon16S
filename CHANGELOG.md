# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [Unreleased]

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
