#!/usr/bin/env Rscript
# Alpha diversity on the rarefied phyloseq object. Per contrast: Welch t-test,
# Wilcoxon rank-sum and Cliff's delta (bootstrap 95% CI), BH-adjusted across
# metrics within each contrast. Per contrast variable: Kruskal-Wallis across all
# levels. The test set is fixed in advance, never chosen by significance.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Alpha diversity metrics, statistics and boxplots from a rarefied phyloseq RDS.",
  option_list = list(
    make_option("--phyloseq", type = "character", help = "Rarefied phyloseq RDS"),
    make_option("--contrasts", type = "character", help = "Contrasts TSV: contrast_id,variable,group1,group2"),
    make_option("--measures", type = "character", default = "Observed,Shannon,Simpson,Chao1",
                help = "Comma-separated phyloseq::estimate_richness measures [default %default]"),
    make_option("--boot", type = "integer", default = 2000L, help = "Bootstrap replicates for Cliff's delta CI [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("phyloseq", "contrasts")) if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
suppressPackageStartupMessages({ library(phyloseq); library(ggplot2) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

ps <- readRDS(opt$phyloseq)
ct <- read.delim(opt$contrasts, colClasses = "character")
measures <- trimws(strsplit(opt$measures, ",")[[1]])
md <- as(sample_data(ps), "data.frame")
adiv <- suppressWarnings(estimate_richness(ps, measures = measures))
adiv <- adiv[, intersect(measures, names(adiv)), drop = FALSE]   # drop se.chao1 etc.
measures <- names(adiv)
adiv <- data.frame(sample = sample_names(ps), adiv, check.names = FALSE)
vars <- unique(ct$variable)
adiv <- cbind(adiv, md[adiv$sample, vars, drop = FALSE])
write.table(adiv, file.path(opt$outdir, "alpha_diversity_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cliffs <- function(x, y) { d <- outer(x, y, "-"); (sum(d > 0) - sum(d < 0)) / (length(x) * length(y)) }
cliffs_ci <- function(x, y, B) {
  v <- replicate(B, cliffs(sample(x, replace = TRUE), sample(y, replace = TRUE)))
  as.numeric(quantile(v, c(0.025, 0.975), na.rm = TRUE))
}
safe_p <- function(expr) tryCatch(suppressWarnings(expr)$p.value, error = function(e) NA_real_)

pw <- list()
for (i in seq_len(nrow(ct))) {
  r <- ct[i, ]; v <- as.character(adiv[[r$variable]])
  for (m in measures) {
    x <- adiv[[m]][v %in% r$group1]; y <- adiv[[m]][v %in% r$group2]
    enough <- length(x) >= 2 && length(y) >= 2   # groups can shrink after the depth filter
    ci <- if (enough) cliffs_ci(x, y, opt$boot) else c(NA, NA)
    pw[[length(pw) + 1]] <- data.frame(
      contrast_id = r$contrast_id, variable = r$variable, group1 = r$group1, group2 = r$group2, metric = m,
      n1 = length(x), n2 = length(y), mean1 = mean(x), mean2 = mean(y), median1 = median(x), median2 = median(y),
      welch_p = if (enough) safe_p(t.test(x, y)) else NA_real_,
      wilcoxon_p = if (enough) safe_p(wilcox.test(x, y, exact = FALSE)) else NA_real_,
      cliffs_delta = if (enough) cliffs(x, y) else NA_real_, cliffs_ci_low = ci[1], cliffs_ci_high = ci[2],
      status = if (enough) "ok" else "skipped: < 2 samples in a group after filtering")
  }
}
pw <- do.call(rbind, pw)
pw$welch_p_BH <- ave(pw$welch_p, pw$contrast_id, FUN = function(p) p.adjust(p, "BH"))
pw$wilcoxon_p_BH <- ave(pw$wilcoxon_p, pw$contrast_id, FUN = function(p) p.adjust(p, "BH"))
write.table(pw, file.path(opt$outdir, "alpha_pairwise_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

gl <- do.call(rbind, lapply(vars, function(v) do.call(rbind, lapply(measures, function(m) {
  g <- factor(adiv[[v]]); ok <- !is.na(g)
  k <- tryCatch(kruskal.test(adiv[[m]][ok], g[ok]), error = function(e) NULL)
  data.frame(variable = v, metric = m, n_levels = nlevels(droplevels(g[ok])),
             kruskal_stat = if (is.null(k)) NA else unname(k$statistic),
             kruskal_p = if (is.null(k)) NA else k$p.value)
}))))
gl$kruskal_p_BH <- ave(gl$kruskal_p, gl$variable, FUN = function(p) p.adjust(p, "BH"))
write.table(gl, file.path(opt$outdir, "alpha_global_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

for (v in vars) {
  long <- do.call(rbind, lapply(measures, function(m) data.frame(sample = adiv$sample, group = as.character(adiv[[v]]),
                                                                  metric = m, value = adiv[[m]])))
  long <- long[!is.na(long$group), ]
  ann <- gl[gl$variable == v, c("metric", "kruskal_p")]
  ann$label <- sprintf("Kruskal-Wallis p = %s", formatC(signif(ann$kruskal_p, 2), format = "g"))
  g <- ggplot(long, aes(group, value, colour = group)) +
    geom_boxplot(outlier.shape = NA, fill = NA) + geom_jitter(width = 0.15, height = 0, size = 2, alpha = 0.8) +
    facet_wrap(~metric, scales = "free_y") +
    geom_text(data = ann, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, hjust = -0.05, vjust = 1.4, size = 3) +
    labs(x = v, y = "Alpha diversity (rarefied)", colour = v) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(opt$outdir, sprintf("alpha_boxplots_%s.png", make.names(v))), g, width = 8, height = 6.5, dpi = 150)
}
message(sprintf("Alpha diversity: %d samples, %d metrics, %d contrasts.", nrow(adiv), length(measures), nrow(ct)))
