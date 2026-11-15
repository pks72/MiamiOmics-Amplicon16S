#!/usr/bin/env Rscript
# Beta diversity on the rarefied phyloseq object: Bray-Curtis (and unweighted /
# weighted UniFrac when a tree is present), PCoA, PERMANOVA (vegan::adonis2) per
# contrast variable, per contrast (pairwise subset) and an optional user formula,
# plus homogeneity of dispersion (betadisper + permutest) so that location and
# dispersion effects can be told apart.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Beta diversity distances, PCoA, PERMANOVA (adonis2) and betadisper from a phyloseq RDS.",
  option_list = list(
    make_option("--phyloseq", type = "character", help = "Rarefied phyloseq RDS"),
    make_option("--contrasts", type = "character", help = "Contrasts TSV: contrast_id,variable,group1,group2"),
    make_option("--distances", type = "character", default = "bray,unifrac,wunifrac",
                help = "Comma-separated: bray, jaccard, unifrac, wunifrac [default %default]"),
    make_option("--permutations", type = "integer", default = 999L, help = "Permutations [default %default]"),
    make_option("--adonis_formula", type = "character", default = NULL,
                help = "Optional right-hand side for an extra adonis2 model, e.g. 'treatment + sex'"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("phyloseq", "contrasts")) if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(ggplot2) })
dir.create(file.path(opt$outdir, "distances"), showWarnings = FALSE, recursive = TRUE)

ps <- readRDS(opt$phyloseq)
ct <- read.delim(opt$contrasts, colClasses = "character")
md <- as(sample_data(ps), "data.frame")
vars <- unique(ct$variable)
# Contrast variables are categorical: a group coded as numbers must not be fitted
# as a continuous covariate (1-df regression) in adonis2.
for (v in vars) md[[v]] <- factor(md[[v]])
has_tree <- !is.null(phy_tree(ps, errorIfNULL = FALSE))
dists <- trimws(strsplit(opt$distances, ",")[[1]])
if (!has_tree && any(dists %in% c("unifrac", "wunifrac"))) {
  message("No phylogenetic tree: UniFrac distances skipped.")
  dists <- setdiff(dists, c("unifrac", "wunifrac"))
}
calc <- function(p, d) switch(d,
  bray = phyloseq::distance(p, "bray"), jaccard = phyloseq::distance(p, "jaccard", binary = TRUE),
  unifrac = phyloseq::UniFrac(p, weighted = FALSE), wunifrac = phyloseq::UniFrac(p, weighted = TRUE),
  stop("Unknown distance: ", d))
tidy_adonis <- function(a, extra) cbind(extra, term = rownames(a), as.data.frame(a), row.names = NULL)

glob <- pair <- disp <- list()
for (d in dists) {
  set.seed(opt$seed)
  D <- calc(ps, d)
  saveRDS(D, file.path(opt$outdir, "distances", sprintf("%s.rds", d)))
  write.table(as.matrix(D), file.path(opt$outdir, "distances", sprintf("%s.tsv", d)), sep = "\t", quote = FALSE, col.names = NA)
  pc <- ape::pcoa(D); ve <- pc$values$Relative_eig
  co <- data.frame(sample = rownames(pc$vectors), Axis1 = pc$vectors[, 1],
                   Axis2 = if (ncol(pc$vectors) > 1) pc$vectors[, 2] else 0)
  co <- cbind(co, md[co$sample, vars, drop = FALSE])
  write.table(co, file.path(opt$outdir, sprintf("beta_pcoa_coordinates_%s.tsv", d)), sep = "\t", quote = FALSE, row.names = FALSE)

  for (v in vars) {
    keep <- !is.na(md[[v]]); mdv <- droplevels(md[keep, , drop = FALSE])
    Dv <- as.dist(as.matrix(D)[rownames(mdv), rownames(mdv)])
    if (length(unique(mdv[[v]])) < 2) {
      warning("Variable ", v, ": fewer than 2 levels after filtering; PERMANOVA skipped.")
      lab <- sprintf("PERMANOVA %s: not run (< 2 groups)", v)
    } else {
      set.seed(opt$seed)
      a <- adonis2(as.formula(sprintf("Dv ~ `%s`", v)), data = mdv, permutations = opt$permutations)
      glob[[length(glob) + 1]] <- tidy_adonis(a, data.frame(distance = d, model = v))
      set.seed(opt$seed)
      bd <- tryCatch(permutest(betadisper(Dv, factor(mdv[[v]])), permutations = opt$permutations)$tab, error = function(e) NULL)
      small <- min(table(mdv[[v]])) < 3   # with 2 samples/group both lie equidistant from the centroid
      if (!is.null(bd)) disp[[length(disp) + 1]] <- data.frame(distance = d, variable = v, F = bd$F[1],
                                                               p = if (small) NA_real_ else bd$`Pr(>F)`[1], small_groups = small)
      lab <- sprintf("PERMANOVA %s: R2 = %.3f, p = %s", v, a$R2[1], formatC(signif(a$`Pr(>F)`[1], 2), format = "g"))
    }
    co$group <- as.character(co[[v]])
    g <- ggplot(co[!is.na(co$group), ], aes(Axis1, Axis2, colour = group)) + geom_point(size = 3) +
      labs(x = sprintf("PCoA 1 [%.1f%%]", 100 * ve[1]), y = sprintf("PCoA 2 [%.1f%%]", 100 * ve[2]),
           colour = v, title = sprintf("%s distance", d), subtitle = lab) + theme_bw()
    if (all(table(co$group) >= 4)) g <- g + stat_ellipse(type = "t", level = 0.95)
    ggsave(file.path(opt$outdir, sprintf("beta_pcoa_%s_%s.png", d, make.names(v))), g, width = 6.5, height = 5, dpi = 150)
  }
  if (!is.null(opt$adonis_formula) && nzchar(opt$adonis_formula)) {
    set.seed(opt$seed)
    a <- adonis2(as.formula(paste("D ~", opt$adonis_formula)), data = md, permutations = opt$permutations, by = "terms")
    glob[[length(glob) + 1]] <- tidy_adonis(a, data.frame(distance = d, model = opt$adonis_formula))
  }
  for (i in seq_len(nrow(ct))) {
    r <- ct[i, ]; s <- rownames(md)[md[[r$variable]] %in% c(r$group1, r$group2)]
    ng <- table(factor(md[s, r$variable], levels = c(r$group1, r$group2)))
    if (any(ng < 2)) {
      pair[[length(pair) + 1]] <- data.frame(distance = d, contrast_id = r$contrast_id, group1 = r$group1, group2 = r$group2,
                                             n = length(s), R2 = NA, F = NA, p = NA)
      next
    }
    Ds <- as.dist(as.matrix(D)[s, s]); mds <- droplevels(md[s, , drop = FALSE])
    set.seed(opt$seed)
    a <- adonis2(as.formula(sprintf("Ds ~ `%s`", r$variable)), data = mds, permutations = opt$permutations)
    pair[[length(pair) + 1]] <- data.frame(distance = d, contrast_id = r$contrast_id, group1 = r$group1, group2 = r$group2,
                                           n = length(s), R2 = a$R2[1], F = a$F[1], p = a$`Pr(>F)`[1])
  }
}
glob <- if (length(glob)) do.call(rbind, glob) else data.frame(distance = character(), model = character())
pair <- do.call(rbind, pair)
pair$p_BH <- ave(pair$p, pair$distance, FUN = function(p) p.adjust(p, "BH"))
write.table(glob, file.path(opt$outdir, "beta_permanova_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(pair, file.path(opt$outdir, "beta_permanova_pairwise.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
disp <- if (length(disp)) do.call(rbind, disp) else
  data.frame(distance = character(), variable = character(), F = numeric(), p = numeric(), small_groups = logical())
disp$interpretation <- ifelse(disp$small_groups, "not assessable: fewer than 3 samples in a group",
  ifelse(!is.na(disp$p) & disp$p < 0.05, "dispersion differs: PERMANOVA may reflect spread as well as location",
         "no evidence of dispersion difference"))
write.table(disp, file.path(opt$outdir, "beta_betadisper.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
message(sprintf("Beta diversity: %s; %d variables; %d contrasts.", paste(dists, collapse = ","), length(vars), nrow(ct)))
