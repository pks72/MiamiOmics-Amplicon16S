#!/usr/bin/env nextflow
/*
 * MiamiOmics-Amplicon16S
 * 16S rRNA amplicon (Illumina paired-end) -> cutadapt -> DADA2 ASVs -> taxonomy ->
 * phylogeny -> phyloseq -> alpha/beta diversity -> ALDEx2 -> (PICRUSt2) -> HTML summary.
 * https://github.com/pks72/MiamiOmics-Amplicon16S
 */
nextflow.enable.dsl = 2

include { VALIDATE_INPUTS        } from './modules/local/validate_inputs'
include { CUTADAPT               } from './modules/local/cutadapt'
include { DADA2_DENOISE          } from './modules/local/dada2_denoise'
include { DADA2_TAXONOMY         } from './modules/local/dada2_taxonomy'
include { PHYLOGENY              } from './modules/local/phylogeny'
include { PHYLOSEQ_BUILD         } from './modules/local/phyloseq_build'
include { ALPHA_DIVERSITY        } from './modules/local/alpha_diversity'
include { BETA_DIVERSITY         } from './modules/local/beta_diversity'
include { DIFFERENTIAL_ABUNDANCE } from './modules/local/differential_abundance'
include { PICRUST2               } from './modules/local/picrust2'
include { SUMMARY_REPORT         } from './modules/local/summary_report'

def helpMessage() {
    log.info """
    MiamiOmics-Amplicon16S v${workflow.manifest.version}

    Usage:
      nextflow run pks72/MiamiOmics-Amplicon16S -profile <platform> \\
          --input samplesheet.csv --metadata metadata.tsv --contrasts contrasts.tsv --outdir results
      nextflow run pks72/MiamiOmics-Amplicon16S -profile <platform> -params-file params.yml

    Required:
      --input        CSV with columns sample,fastq_1,fastq_2 (paired-end FASTQ, local paths or URLs)
      --metadata     TSV whose first column is 'sample' (one row per sample)
      --contrasts    TSV with columns contrast_id,variable,group1,group2

    Key options (defaults in nextflow.config; full table in README.md):
      --primer_fwd / --primer_rev       primers removed by cutadapt (default 515F/806R)
      --trunc_len_f / --trunc_len_r     DADA2 truncation lengths after primer removal
      --tax_ref / --species_ref         DADA2-formatted reference (default SILVA 138.2)
      --skip_phylogeny                  skip tree building (UniFrac distances then skipped)
      --run_picrust2                    run PICRUSt2 functional prediction
      -profile                          pegasus | bridges2 | jetstream2 | docker | singularity | local | test
    """.stripIndent()
}

workflow {
    if (params.help) { helpMessage(); return }

    ['input', 'metadata', 'contrasts'].each { p ->
        if (!params[p]) error "Missing required parameter --${p}. Run with --help for usage."
    }

    ch_versions = Channel.empty()
    ch_samplesheet = Channel.value(file(params.input, checkIfExists: true))
    ch_metadata    = Channel.value(file(params.metadata, checkIfExists: true))
    ch_contrasts   = Channel.value(file(params.contrasts, checkIfExists: true))

    // ---- 0. Validate samplesheet / metadata / contrasts --------------------
    VALIDATE_INPUTS(ch_samplesheet, ch_metadata, ch_contrasts)
    ch_versions = ch_versions.mix(VALIDATE_INPUTS.out.versions)

    ch_reads = Channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample || !row.fastq_1 || !row.fastq_2)
                error "Samplesheet rows need sample,fastq_1,fastq_2: ${row}"
            [ [id: row.sample], [ file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true) ] ]
        }

    // ---- 1. Primer trimming --------------------------------------------------
    // (with --skip_cutadapt the same step only applies the length filter and counts reads)
    CUTADAPT(ch_reads)
    ch_trimmed   = CUTADAPT.out.reads
    ch_trim_json = CUTADAPT.out.json
    ch_versions  = ch_versions.mix(CUTADAPT.out.versions)

    // ---- 2. DADA2 denoising (one error model over all samples) ---------------
    ch_all_reads = ch_trimmed.map { meta, reads -> reads }.flatten().collect()
    ch_all_json  = ch_trim_json.map { meta, j -> j }.collect()
    DADA2_DENOISE(ch_all_reads, ch_all_json)
    ch_versions = ch_versions.mix(DADA2_DENOISE.out.versions)

    // ---- 3. Taxonomy -----------------------------------------------------------
    ch_tax_ref     = Channel.value(file(params.tax_ref, checkIfExists: true))
    ch_species_ref = (params.skip_species || !params.species_ref)
        ? Channel.value(file("${projectDir}/assets/NO_FILE"))
        : Channel.value(file(params.species_ref, checkIfExists: true))
    DADA2_TAXONOMY(DADA2_DENOISE.out.fasta, ch_tax_ref, ch_species_ref)
    ch_versions = ch_versions.mix(DADA2_TAXONOMY.out.versions)

    // ---- 4. Phylogeny (optional) ---------------------------------------------
    if (params.skip_phylogeny) {
        ch_tree = Channel.value(file("${projectDir}/assets/NO_FILE"))
    } else {
        PHYLOGENY(DADA2_DENOISE.out.fasta)
        ch_tree     = PHYLOGENY.out.tree
        ch_versions = ch_versions.mix(PHYLOGENY.out.versions)
    }

    // ---- 5. phyloseq object + filtering + rarefaction ------------------------
    PHYLOSEQ_BUILD(
        DADA2_DENOISE.out.asv_table,
        DADA2_TAXONOMY.out.taxonomy,
        ch_tree,
        VALIDATE_INPUTS.out.metadata
    )
    ch_versions = ch_versions.mix(PHYLOSEQ_BUILD.out.versions)

    // ---- 6. Diversity and differential abundance -----------------------------
    ALPHA_DIVERSITY(PHYLOSEQ_BUILD.out.rarefied, VALIDATE_INPUTS.out.contrasts)
    BETA_DIVERSITY(PHYLOSEQ_BUILD.out.rarefied, VALIDATE_INPUTS.out.contrasts)
    ch_versions = ch_versions.mix(ALPHA_DIVERSITY.out.versions, BETA_DIVERSITY.out.versions)

    ch_da_tables = Channel.empty()
    if (!params.skip_da) {
        DIFFERENTIAL_ABUNDANCE(PHYLOSEQ_BUILD.out.filtered, VALIDATE_INPUTS.out.contrasts)
        ch_da_tables = DIFFERENTIAL_ABUNDANCE.out.results.mix(DIFFERENTIAL_ABUNDANCE.out.plots)
        ch_versions  = ch_versions.mix(DIFFERENTIAL_ABUNDANCE.out.versions)
    }

    // ---- 7. PICRUSt2 (optional) ------------------------------------------------
    if (params.run_picrust2) {
        PICRUST2(PHYLOSEQ_BUILD.out.picrust_fasta, PHYLOSEQ_BUILD.out.picrust_table)
        ch_versions = ch_versions.mix(PICRUST2.out.versions)
    }

    // ---- 8. Software versions + HTML summary --------------------------------
    ch_versions_yml = ch_versions
        .unique { it.text }
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", newLine: false, sort: true)

    ch_report_inputs = DADA2_DENOISE.out.track
        .mix(
            DADA2_DENOISE.out.plots,
            DADA2_DENOISE.out.summary,
            DADA2_TAXONOMY.out.summary,
            PHYLOSEQ_BUILD.out.summary,
            PHYLOSEQ_BUILD.out.plots,
            ALPHA_DIVERSITY.out.results,
            ALPHA_DIVERSITY.out.plots,
            BETA_DIVERSITY.out.results,
            BETA_DIVERSITY.out.plots,
            ch_da_tables
        )
        .flatten()
        .collect()
    SUMMARY_REPORT(ch_report_inputs, ch_versions_yml)
}

workflow.onComplete {
    if (params.help || !params.input) return
    log.info(workflow.success
        ? "MiamiOmics-Amplicon16S finished. Results: ${params.outdir}  (summary: ${params.outdir}/summary_report/amplicon16s_summary.html)"
        : "MiamiOmics-Amplicon16S failed. See .nextflow.log and ${params.outdir}/pipeline_info.")
}
