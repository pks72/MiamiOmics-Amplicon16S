#!/usr/bin/env Rscript
# Taxonomic classification of ASVs with the DADA2 naive Bayesian classifier
# (assignTaxonomy) and optional exact-match species assignment (addSpecies).
# Records the SHA-256 of each reference for provenance.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Assign taxonomy to ASV sequences with DADA2 assignTaxonomy (+ optional addSpecies).",
  option_list = list(
    make_option("--fasta", type = "character", help = "ASV FASTA (headers = ASV IDs)"),
    make_option("--tax_ref", type = "character", help = "DADA2-formatted training set (.fa.gz), e.g. SILVA or RDP"),
    make_option("--species_ref", type = "character", default = NULL, help = "Optional DADA2 species assignment FASTA for addSpecies"),
    make_option("--tax_levels", type = "character", default = "Kingdom,Phylum,Class,Order,Family,Genus",
                help = "Comma-separated rank names in the training set [default %default]"),
    make_option("--min_boot", type = "integer", default = 50L, help = "Minimum bootstrap confidence [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--threads", type = "integer", default = 1L, help = "Threads [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("fasta", "tax_ref")) if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
suppressPackageStartupMessages({ library(dada2); library(Biostrings) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
mt <- if (opt$threads > 1) opt$threads else FALSE

dna <- readDNAStringSet(opt$fasta)
ids <- names(dna); seqs <- as.character(dna)
levels <- trimws(strsplit(opt$tax_levels, ",")[[1]])
set.seed(opt$seed)
tax <- assignTaxonomy(seqs, opt$tax_ref, minBoot = opt$min_boot, tryRC = TRUE,
                      taxLevels = levels, outputBootstraps = TRUE, multithread = mt)
boot <- tax$boot; tax <- tax$tax
# Training sets differ in depth; keep the ranks actually present.
tax <- tax[, colSums(!is.na(tax)) > 0 | colnames(tax) %in% levels[1:2], drop = FALSE]
if (!is.null(opt$species_ref) && file.exists(opt$species_ref)) {
  tax <- addSpecies(tax, opt$species_ref, allowMultiple = FALSE, tryRC = TRUE)
}
out <- data.frame(ASV_ID = ids, tax, check.names = FALSE, row.names = NULL)
bt <- as.data.frame(boot); names(bt) <- paste0("boot_", names(bt))
out <- cbind(out, bt[, intersect(names(bt), paste0("boot_", colnames(tax))), drop = FALSE], sequence = seqs)
write.table(out, file.path(opt$outdir, "ASV_taxonomy.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

ranks <- colnames(tax)
summ <- data.frame(rank = ranks, n_assigned = colSums(!is.na(tax)), n_asvs = nrow(tax),
                   pct_assigned = round(100 * colSums(!is.na(tax)) / nrow(tax), 1), row.names = NULL)
write.table(summ, file.path(opt$outdir, "taxonomy_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sha <- function(f) tryCatch(digest_file(f), error = function(e) NA_character_)
digest_file <- function(f) {
  r <- suppressWarnings(system2("sha256sum", shQuote(f), stdout = TRUE, stderr = FALSE))
  if (!length(r)) r <- system2("shasum", c("-a", "256", shQuote(f)), stdout = TRUE)
  strsplit(r[1], "\\s+")[[1]][1]
}
refs <- c(tax_ref = opt$tax_ref, species_ref = if (is.null(opt$species_ref)) NA else opt$species_ref)
write.table(data.frame(reference = names(refs), file = basename(refs),
                       sha256 = vapply(refs, function(f) if (is.na(f)) NA_character_ else sha(f), "")),
            file.path(opt$outdir, "reference_checksums.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Taxonomy: %d ASVs; %s", nrow(tax), paste(sprintf("%s=%.0f%%", summ$rank, summ$pct_assigned), collapse = " ")))
