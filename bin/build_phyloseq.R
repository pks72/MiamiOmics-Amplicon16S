#!/usr/bin/env Rscript
# Assemble a phyloseq object (ASV counts + taxonomy + sample metadata [+ tree]),
# apply audited taxonomic filtering (non-target kingdom, mitochondria, chloroplast)
# and a minimum-depth filter, then rarefy (seeded) for diversity analysis.
# Taxa are never filtered on differential-abundance results.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Build, filter and rarefy a phyloseq object from DADA2 outputs.",
  option_list = list(
    make_option("--asv_table", type = "character", help = "ASV count table TSV (ASV_ID + one column per sample)"),
    make_option("--taxonomy", type = "character", help = "ASV taxonomy TSV (from dada2_taxonomy.R)"),
    make_option("--metadata", type = "character", help = "Sample metadata TSV (first column 'sample')"),
    make_option("--tree", type = "character", default = NULL, help = "Optional Newick tree with ASV IDs as tips"),
    make_option("--keep_kingdom", type = "character", default = "Bacteria", help = "Kingdom to keep; 'none' disables [default %default]"),
    make_option("--remove_mitochondria", type = "character", default = "true", help = "Remove Family/Order Mitochondria [default %default]"),
    make_option("--remove_chloroplast", type = "character", default = "true", help = "Remove Class/Order Chloroplast [default %default]"),
    make_option("--min_sample_depth", type = "integer", default = 1000L, help = "Drop samples below this depth after filtering [default %default]"),
    make_option("--rarefy_depth", type = "integer", default = 0L, help = "Rarefaction depth; 0 = minimum sample depth [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Rarefaction seed [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("asv_table", "taxonomy", "metadata")) if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
suppressPackageStartupMessages({ library(phyloseq); library(ggplot2) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
truthy <- function(x) tolower(x) %in% c("true", "t", "yes", "1")

counts <- read.delim(opt$asv_table, check.names = FALSE, row.names = 1)
counts <- as.matrix(counts)
taxdf <- read.delim(opt$taxonomy, check.names = FALSE, stringsAsFactors = FALSE)
rownames(taxdf) <- taxdf$ASV_ID
ranks <- setdiff(names(taxdf), c("ASV_ID", "sequence", grep("^boot_", names(taxdf), value = TRUE)))
tax <- as.matrix(taxdf[rownames(counts), ranks, drop = FALSE])
md <- read.delim(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
rownames(md) <- md$sample
# Numeric columns become numeric only when the conversion is lossless (so codes such
# as '01' or '1.0' keep matching the contrast group labels); others stay character.
# Downstream scripts treat contrast variables as categorical regardless.
for (v in setdiff(names(md), "sample")) {
  x <- md[[v]]; filled <- !is.na(x) & x != ""
  num <- suppressWarnings(as.numeric(x))
  if (any(filled) && all(!is.na(num[filled])) && all(as.character(num[filled]) == x[filled])) md[[v]] <- num
}
common <- intersect(colnames(counts), md$sample)
if (!length(common)) stop("No sample IDs shared between ASV table and metadata.", call. = FALSE)
no_counts <- setdiff(md$sample, colnames(counts))
if (length(no_counts)) warning("Samples in metadata but absent from the ASV table (no reads left after DADA2): ",
                               paste(no_counts, collapse = ","))
counts <- counts[, common, drop = FALSE]

parts <- list(otu_table(counts, taxa_are_rows = TRUE), tax_table(tax), sample_data(md[common, , drop = FALSE]))
if (!is.null(opt$tree) && file.exists(opt$tree)) {
  tr <- ape::read.tree(opt$tree)
  parts <- c(parts, list(phy_tree(tr)))
}
ps <- do.call(phyloseq, parts)
saveRDS(ps, file.path(opt$outdir, "phyloseq_unfiltered.rds"))

## ---- audited taxonomic filtering ----------------------------------------------------
td <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
col <- function(r) if (r %in% names(td)) td[[r]] else rep(NA_character_, nrow(td))
has <- function(r, pat) !is.na(col(r)) & grepl(pat, col(r), ignore.case = TRUE)
reason <- setNames(rep("kept", ntaxa(ps)), taxa_names(ps))
if (!tolower(opt$keep_kingdom) %in% c("none", "")) {
  reason[is.na(col("Kingdom")) | col("Kingdom") != opt$keep_kingdom] <- "kingdom_not_kept_or_unassigned"
}
if (truthy(opt$remove_mitochondria)) reason[reason == "kept" & (has("Family", "^mitochondria$") | has("Order", "^mitochondria$"))] <- "mitochondria"
if (truthy(opt$remove_chloroplast)) reason[reason == "kept" & (has("Class", "^chloroplast$") | has("Order", "^chloroplast$"))] <- "chloroplast"
psf <- prune_taxa(names(reason)[reason == "kept"], ps)
psf <- prune_taxa(taxa_sums(psf) > 0, psf)
depth_before <- sample_sums(ps)
low <- sample_sums(psf) < opt$min_sample_depth
if (all(low)) stop(sprintf("All samples fall below --min_sample_depth %d.", opt$min_sample_depth), call. = FALSE)
if (any(low)) warning("Samples below min depth dropped: ", paste(sample_names(psf)[low], collapse = ","))
psf <- prune_samples(!low, psf)
psf <- prune_taxa(taxa_sums(psf) > 0, psf)
saveRDS(psf, file.path(opt$outdir, "phyloseq_filtered.rds"))
write.table(data.frame(ASV_ID = names(reason), reason = reason, td[names(reason), intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"), names(td)), drop = FALSE], check.names = FALSE),
            file.path(opt$outdir, "taxa_filtering_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

## ---- rarefaction ------------------------------------------------------------------------
depth <- if (opt$rarefy_depth > 0) opt$rarefy_depth else min(sample_sums(psf))
set.seed(opt$seed)  # rarefy_even_depth(rngseed=) needs an initialised RNG
shallow <- sample_names(psf)[sample_sums(psf) < depth]
if (length(shallow) == nsamples(psf)) stop(sprintf("All samples have fewer than --rarefy_depth %d reads.", depth), call. = FALSE)
if (length(shallow)) warning(sprintf("Samples below rarefaction depth %d removed from diversity analyses: %s",
                                     depth, paste(shallow, collapse = ",")))
psr <- rarefy_even_depth(psf, sample.size = depth, rngseed = opt$seed, replace = FALSE, trimOTUs = TRUE, verbose = FALSE)
saveRDS(psr, file.path(opt$outdir, "phyloseq_rarefied.rds"))

## ---- PICRUSt2 inputs (filtered ASVs, unrarefied counts) ----------------------------------
dir.create(file.path(opt$outdir, "picrust2_input"), showWarnings = FALSE)
ct <- as(otu_table(psf), "matrix")
write.table(data.frame(`#OTU ID` = rownames(ct), ct, check.names = FALSE),
            file.path(opt$outdir, "picrust2_input", "ASV_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sq <- taxdf[rownames(ct), "sequence"]
writeLines(paste0(">", rownames(ct), "\n", sq), file.path(opt$outdir, "picrust2_input", "ASV_seqs.fasta"))

## ---- relative abundance per rank + barplot -----------------------------------------------
rel <- transform_sample_counts(psf, function(x) x / sum(x))
for (rk in intersect(c("Phylum", "Family", "Genus"), rank_names(rel))) {
  g <- tax_glom(rel, rk, NArm = FALSE)
  m <- as(otu_table(g), "matrix"); lab <- as.character(tax_table(g)[, rk]); lab[is.na(lab)] <- "Unassigned"
  agg <- rowsum(m, lab)
  write.table(data.frame(taxon = rownames(agg), agg, check.names = FALSE),
              file.path(opt$outdir, sprintf("relative_abundance_%s.tsv", rk)), sep = "\t", quote = FALSE, row.names = FALSE)
}
bar_rank <- if ("Genus" %in% rank_names(rel)) "Genus" else rank_names(rel)[min(2, length(rank_names(rel)))]
ra <- read.delim(file.path(opt$outdir, sprintf("relative_abundance_%s.tsv", bar_rank)), check.names = FALSE, row.names = 1)
top <- names(sort(rowMeans(ra), decreasing = TRUE))[seq_len(min(15, nrow(ra)))]
ra2 <- rbind(ra[top, , drop = FALSE], Other = colSums(ra[setdiff(rownames(ra), top), , drop = FALSE]))
long <- data.frame(taxon = rep(rownames(ra2), ncol(ra2)), sample = rep(colnames(ra2), each = nrow(ra2)),
                   value = as.vector(as.matrix(ra2)))
long$taxon <- factor(long$taxon, levels = rev(rownames(ra2)))
gb <- ggplot(long, aes(sample, value, fill = taxon)) + geom_col() +
  labs(x = "Sample", y = "Relative abundance", fill = bar_rank, title = sprintf("Top %d %s", length(top), bar_rank)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(opt$outdir, "taxa_barplot.png"), gb, width = max(7, 0.35 * ncol(ra2) + 5), height = 5.5, dpi = 150)

tab <- table(reason)
summ <- data.frame(metric = c("asvs_input", "asvs_after_filtering", "samples_input", "samples_after_depth_filter",
                              "rarefaction_depth", "samples_after_rarefaction", "asvs_after_rarefaction", "tree_included",
                              paste0("removed_", names(tab)[names(tab) != "kept"])),
                   value = c(ntaxa(ps), ntaxa(psf), nsamples(ps), nsamples(psf), depth, nsamples(psr), ntaxa(psr),
                             !is.null(phy_tree(ps, errorIfNULL = FALSE)), as.integer(tab[names(tab) != "kept"])))
write.table(summ, file.path(opt$outdir, "phyloseq_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("phyloseq: %d -> %d ASVs, %d samples; rarefied at %d.", ntaxa(ps), ntaxa(psf), nsamples(psf), depth))
