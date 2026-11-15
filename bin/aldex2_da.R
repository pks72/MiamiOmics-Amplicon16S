#!/usr/bin/env Rscript
# Compositional differential abundance with ALDEx2 for each contrast, on
# unrarefied counts agglomerated to a taxonomic rank (or ASVs). Features below a
# prevalence threshold within the contrast samples are removed beforehand
# (independent of the outcome). Effect sign: positive = higher in group1.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "ALDEx2 differential abundance per contrast from a filtered (unrarefied) phyloseq RDS.",
  option_list = list(
    make_option("--phyloseq", type = "character", help = "Filtered, unrarefied phyloseq RDS"),
    make_option("--contrasts", type = "character", help = "Contrasts TSV: contrast_id,variable,group1,group2"),
    make_option("--rank", type = "character", default = "Genus", help = "Rank to agglomerate to, or 'ASV' [default %default]"),
    make_option("--min_prevalence", type = "double", default = 0.1, help = "Minimum fraction of contrast samples with count > 0 [default %default]"),
    make_option("--mc_samples", type = "integer", default = 128L, help = "ALDEx2 Monte-Carlo Dirichlet instances [default %default]"),
    make_option("--denom", type = "character", default = "all", help = "ALDEx2 denominator: all | iqlr | zero [default %default]"),
    make_option("--fdr", type = "double", default = 0.05, help = "FDR threshold used for summary counts [default %default]"),
    make_option("--effect_threshold", type = "double", default = 1,
                help = "|ALDEx2 effect| also required in the n_sig_wi_effect summary count [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("phyloseq", "contrasts")) if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
suppressPackageStartupMessages({ library(phyloseq); library(ALDEx2); library(ggplot2) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

ps <- readRDS(opt$phyloseq)
ct <- read.delim(opt$contrasts, colClasses = "character")
if (toupper(opt$rank) != "ASV") {
  if (!opt$rank %in% rank_names(ps)) stop("Rank '", opt$rank, "' not in taxonomy: ", paste(rank_names(ps), collapse = ","), call. = FALSE)
  ps <- tax_glom(ps, opt$rank, NArm = FALSE)
}
cnt <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) cnt <- t(cnt)
tx <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
label <- if (toupper(opt$rank) == "ASV") rownames(cnt) else {
  l <- tx[rownames(cnt), opt$rank]; l[is.na(l)] <- "Unassigned"; make.unique(l, sep = "_")
}
lineage_cols <- intersect(c("Phylum", "Class", "Order", "Family", "Genus"), names(tx))
md <- as(sample_data(ps), "data.frame")

summ <- list()
for (i in seq_len(nrow(ct))) {
  r <- ct[i, ]
  s <- rownames(md)[md[[r$variable]] %in% c(r$group1, r$group2)]
  cond <- as.character(md[s, r$variable])
  m <- cnt[, s, drop = FALSE]
  prev <- rowMeans(m > 0)
  m <- m[prev >= opt$min_prevalence & rowSums(m) > 0, , drop = FALSE]
  out_f <- file.path(opt$outdir, sprintf("aldex2_%s.tsv", r$contrast_id))
  ng <- table(factor(cond, levels = c(r$group1, r$group2)))
  why <- if (any(ng < 2)) "skipped: < 2 samples in a group after filtering" else
         if (nrow(m) < 2) "skipped: < 2 features after prevalence filter" else NULL
  if (!is.null(why)) {
    warning("Contrast ", r$contrast_id, ": ", why)
    summ[[i]] <- data.frame(contrast_id = r$contrast_id, rank = opt$rank, n_features = nrow(m), n_sig_wi = NA, n_sig_we = NA,
                            n_sig_wi_effect = NA, status = why)
    next
  }
  set.seed(opt$seed)
  ax <- aldex(round(m), conditions = cond, mc.samples = opt$mc_samples, test = "t", effect = TRUE,
              denom = opt$denom, verbose = FALSE)
  # ALDEx2 orders conditions alphabetically; diff/effect = second level - first level.
  lv <- sort(unique(cond)); sgn <- if (lv[2] == r$group1) 1 else -1
  res <- data.frame(feature_id = rownames(ax), taxon = label[match(rownames(ax), rownames(cnt))],
                    tx[rownames(ax), lineage_cols, drop = FALSE],
                    prevalence = prev[rownames(ax)],
                    clr_median_group1 = ax[[paste0("rab.win.", r$group1)]],
                    clr_median_group2 = ax[[paste0("rab.win.", r$group2)]],
                    diff_btw = sgn * ax$diff.btw, effect = sgn * ax$effect, overlap = ax$overlap,
                    welch_p = ax$we.ep, welch_p_BH = ax$we.eBH, wilcoxon_p = ax$wi.ep, wilcoxon_p_BH = ax$wi.eBH,
                    check.names = FALSE, row.names = NULL)
  res$direction <- ifelse(res$effect > 0, paste("higher in", r$group1), paste("higher in", r$group2))
  res <- res[order(res$wilcoxon_p_BH, -abs(res$effect)), ]
  write.table(res, out_f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  summ[[i]] <- data.frame(contrast_id = r$contrast_id, rank = opt$rank, n_features = nrow(res),
                          n_sig_wi = sum(res$wilcoxon_p_BH < opt$fdr, na.rm = TRUE),
                          n_sig_we = sum(res$welch_p_BH < opt$fdr, na.rm = TRUE),
                          n_sig_wi_effect = sum(res$wilcoxon_p_BH < opt$fdr & abs(res$effect) >= opt$effect_threshold, na.rm = TRUE),
                          status = if (min(table(cond)) < 3) "ok; fewer than 3 samples in a group - ALDEx2 p-values unreliable" else "ok")
  if (min(table(cond)) < 3) warning("Contrast ", r$contrast_id, ": < 3 samples in a group; ALDEx2 Wilcoxon p-values are not meaningful at this size.")
  res$significant <- res$wilcoxon_p_BH < opt$fdr
  g <- ggplot(res, aes(diff_btw, effect, colour = significant)) + geom_point(alpha = 0.8) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D7301F"), drop = FALSE) +
    geom_hline(yintercept = 0, linetype = 2) +
    labs(x = sprintf("Median CLR difference (%s - %s)", r$group1, r$group2), y = "ALDEx2 effect size",
         colour = sprintf("Wilcoxon BH < %.2f", opt$fdr), title = sprintf("ALDEx2 %s (%s)", r$contrast_id, opt$rank)) + theme_bw()
  ggsave(file.path(opt$outdir, sprintf("aldex2_effect_%s.png", r$contrast_id)), g, width = 6.5, height = 5, dpi = 150)
}
write.table(do.call(rbind, summ), file.path(opt$outdir, "aldex2_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
message("ALDEx2 complete for ", nrow(ct), " contrast(s).")
