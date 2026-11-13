#!/usr/bin/env Rscript
# De novo ASV phylogeny: DECIPHER multiple alignment -> phangorn ML distances ->
# neighbour-joining tree, optionally refined by GTR+G+I maximum likelihood
# (optim.pml). Midpoint-rooted for UniFrac. Tip labels = ASV IDs.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Build an ASV phylogeny with DECIPHER + phangorn (NJ, or NJ + GTR+G+I ML).",
  option_list = list(
    make_option("--fasta", type = "character", help = "ASV FASTA (headers = ASV IDs)"),
    make_option("--method", type = "character", default = "nj", help = "nj | gtr [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--threads", type = "integer", default = 1L, help = "Threads for DECIPHER [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
if (is.null(opt$fasta)) stop("--fasta is required (see --help)", call. = FALSE)
if (!opt$method %in% c("nj", "gtr")) stop("--method must be 'nj' or 'gtr'", call. = FALSE)
suppressPackageStartupMessages({ library(Biostrings); library(DECIPHER); library(phangorn) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

dna <- readDNAStringSet(opt$fasta)
if (length(dna) < 3) stop("At least 3 ASVs are needed to build a tree.", call. = FALSE)
aln <- AlignSeqs(dna, anchor = NA, processors = opt$threads, verbose = FALSE)
writeXStringSet(aln, file.path(opt$outdir, "ASV_alignment.fasta"))
phy <- phyDat(as(aln, "matrix"), type = "DNA")
tree <- NJ(dist.ml(phy))
loglik <- NA_real_
if (opt$method == "gtr") {
  fit <- pml(tree, data = phy)
  fit <- update(fit, k = 4, inv = 0.2)
  fit <- optim.pml(fit, model = "GTR", optInv = TRUE, optGamma = TRUE,
                   rearrangement = "stochastic", control = pml.control(trace = 0))
  tree <- fit$tree; loglik <- fit$logLik
}
tree <- phangorn::midpoint(tree)
stopifnot(setequal(tree$tip.label, names(dna)))
ape::write.tree(tree, file.path(opt$outdir, "ASV_tree.nwk"))
write.table(data.frame(metric = c("n_asvs", "alignment_width", "method", "gtr_logLik"),
                       value = c(length(dna), width(aln)[1], opt$method, round(loglik, 2))),
            file.path(opt$outdir, "phylogeny_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Phylogeny (%s): %d tips, alignment width %d.", opt$method, length(tree$tip.label), width(aln)[1]))
