#!/usr/bin/env Rscript
# DADA2 paired-end workflow on primer-trimmed reads: quality profiles, filterAndTrim,
# learnErrors, dada (independent/pooled/pseudo), mergePairs, removeBimeraDenovo.
# Writes a stable-ID ASV table (ASV000001.. by decreasing abundance), the ASV
# FASTA (headers == table row names) and a per-sample read-tracking table.
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "DADA2 filter / learn errors / denoise / merge / chimera removal for paired-end 16S reads.",
  option_list = list(
    make_option("--reads_dir", type = "character", help = "Directory of <sample>.trimmed_R1/R2.fastq.gz (or *_R1*/*_R2* FASTQ)"),
    make_option("--cutadapt_dir", type = "character", default = NULL, help = "Optional directory of <sample>.cutadapt.json reports"),
    make_option("--trunc_len_f", type = "integer", default = 220L, help = "Forward truncation length (0 = none) [default %default]"),
    make_option("--trunc_len_r", type = "integer", default = 160L, help = "Reverse truncation length (0 = none) [default %default]"),
    make_option("--max_ee_f", type = "double", default = 2, help = "Max expected errors, forward [default %default]"),
    make_option("--max_ee_r", type = "double", default = 2, help = "Max expected errors, reverse [default %default]"),
    make_option("--trunc_q", type = "integer", default = 2L, help = "Truncate at first base with quality <= truncQ [default %default]"),
    make_option("--max_n", type = "integer", default = 0L, help = "Max Ns allowed [default %default]"),
    make_option("--min_len", type = "integer", default = 50L, help = "Minimum read length after trimming [default %default]"),
    make_option("--pool", type = "character", default = "false", help = "Sample inference: false | true | pseudo [default %default]"),
    make_option("--min_overlap", type = "integer", default = 12L, help = "mergePairs minOverlap [default %default]"),
    make_option("--chimera_method", type = "character", default = "consensus", help = "consensus | pooled | per-sample [default %default]"),
    make_option("--nbases", type = "double", default = 1e8, help = "learnErrors nbases [default %default]"),
    make_option("--asv_min_len", type = "integer", default = 0L, help = "Drop ASVs shorter than this (0 = off) [default %default]"),
    make_option("--asv_max_len", type = "integer", default = 0L, help = "Drop ASVs longer than this (0 = off) [default %default]"),
    make_option("--quality_plot_samples", type = "integer", default = 4L, help = "Samples shown in quality profiles [default %default]"),
    make_option("--seed", type = "integer", default = 123L, help = "Random seed [default %default]"),
    make_option("--threads", type = "integer", default = 1L, help = "Threads [default %default]"),
    make_option("--outdir", type = "character", default = ".", help = "Output directory [default %default]")
  )))
if (is.null(opt$reads_dir)) stop("--reads_dir is required (see --help)", call. = FALSE)
pool <- switch(tolower(opt$pool), "true" = TRUE, "pseudo" = "pseudo", "false" = FALSE,
               stop("--pool must be false, true or pseudo (got '", opt$pool, "')", call. = FALSE))
if (!opt$chimera_method %in% c("consensus", "pooled", "per-sample"))
  stop("--chimera_method must be consensus, pooled or per-sample", call. = FALSE)
if (isTRUE(pool) && opt$chimera_method != "pooled")
  message("Note: with --pool true the DADA2 authors recommend --chimera_method pooled.")
suppressPackageStartupMessages({ library(dada2); library(ggplot2) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)
mt <- if (opt$threads > 1) opt$threads else FALSE

## ---- locate read pairs -------------------------------------------------------
fnFs <- sort(list.files(opt$reads_dir, pattern = "(\\.trimmed_R1|_R1(_001)?|_1)\\.f(ast)?q\\.gz$", full.names = TRUE))
fnRs <- sort(list.files(opt$reads_dir, pattern = "(\\.trimmed_R2|_R2(_001)?|_2)\\.f(ast)?q\\.gz$", full.names = TRUE))
if (!length(fnFs) || length(fnFs) != length(fnRs)) stop("Could not pair R1/R2 FASTQ files in ", opt$reads_dir, call. = FALSE)
sn <- sub("(\\.trimmed_R1|_R1(_001)?|_1)\\.f(ast)?q\\.gz$", "", basename(fnFs))
stopifnot(identical(sn, sub("(\\.trimmed_R2|_R2(_001)?|_2)\\.f(ast)?q\\.gz$", "", basename(fnRs))))
names(fnFs) <- names(fnRs) <- sn
message(sprintf("DADA2: %d samples", length(sn)))

## ---- quality profiles ----------------------------------------------------------
qs <- head(seq_along(fnFs), opt$quality_plot_samples)
nonempty <- function(f) file.info(f)$size > 100
qs <- qs[nonempty(fnFs[qs])]
if (length(qs)) {
  ggsave(file.path(opt$outdir, "quality_profile_R1.png"), plotQualityProfile(fnFs[qs]), width = 9, height = 6, dpi = 150)
  ggsave(file.path(opt$outdir, "quality_profile_R2.png"), plotQualityProfile(fnRs[qs]), width = 9, height = 6, dpi = 150)
}

## ---- filterAndTrim ---------------------------------------------------------------
fdir <- file.path(opt$outdir, "filtered"); dir.create(fdir, showWarnings = FALSE)
filtFs <- file.path(fdir, paste0(sn, "_F_filt.fastq.gz")); names(filtFs) <- sn
filtRs <- file.path(fdir, paste0(sn, "_R_filt.fastq.gz")); names(filtRs) <- sn
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(opt$trunc_len_f, opt$trunc_len_r), maxN = opt$max_n,
                     maxEE = c(opt$max_ee_f, opt$max_ee_r), truncQ = opt$trunc_q, minLen = opt$min_len,
                     rm.phix = TRUE, compress = TRUE, multithread = mt)
rownames(out) <- sn
keep <- out[, "reads.out"] > 0 & file.exists(filtFs) & file.exists(filtRs)
if (!any(keep)) stop("No reads passed filterAndTrim; check --trunc_len_f/--trunc_len_r against read lengths.", call. = FALSE)
if (any(!keep)) warning("Samples with no reads after filtering (dropped): ", paste(sn[!keep], collapse = ","))
filtFs <- filtFs[keep]; filtRs <- filtRs[keep]; sk <- sn[keep]

## ---- error models + denoising --------------------------------------------------
errF <- learnErrors(filtFs, nbases = opt$nbases, multithread = mt, randomize = TRUE)
errR <- learnErrors(filtRs, nbases = opt$nbases, multithread = mt, randomize = TRUE)
ggsave(file.path(opt$outdir, "error_model_R1.png"), plotErrors(errF, nominalQ = TRUE), width = 8, height = 7, dpi = 150)
ggsave(file.path(opt$outdir, "error_model_R2.png"), plotErrors(errR, nominalQ = TRUE), width = 8, height = 7, dpi = 150)
dadaFs <- dada(filtFs, err = errF, pool = pool, multithread = mt)
dadaRs <- dada(filtRs, err = errR, pool = pool, multithread = mt)
if (length(sk) == 1) { dadaFs <- setNames(list(dadaFs), sk); dadaRs <- setNames(list(dadaRs), sk) }
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, minOverlap = opt$min_overlap)
if (length(sk) == 1) mergers <- setNames(list(mergers), sk)
seqtab <- makeSequenceTable(mergers)

## ---- optional length filter + chimera removal -----------------------------------
len <- nchar(colnames(seqtab))
lk <- rep(TRUE, length(len))
if (opt$asv_min_len > 0) lk <- lk & len >= opt$asv_min_len
if (opt$asv_max_len > 0) lk <- lk & len <= opt$asv_max_len
seqtab_len <- seqtab[, lk, drop = FALSE]
nochim <- removeBimeraDenovo(seqtab_len, method = opt$chimera_method, multithread = mt, verbose = TRUE)
if (ncol(nochim) == 0) stop("No ASVs remain after chimera removal.", call. = FALSE)

## ---- stable ASV IDs, table + FASTA -----------------------------------------------
ord <- order(colSums(nochim), decreasing = TRUE)
nochim <- nochim[, ord, drop = FALSE]
seqs <- colnames(nochim); ids <- sprintf("ASV%06d", seq_along(seqs))
saveRDS(nochim, file.path(opt$outdir, "seqtab_nochim.rds"))
counts <- t(nochim); rownames(counts) <- ids
write.table(data.frame(ASV_ID = ids, counts, check.names = FALSE), file.path(opt$outdir, "ASV_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(paste0(">", ids, "\n", seqs), file.path(opt$outdir, "ASV_seqs.fasta"))

## ---- read tracking -----------------------------------------------------------------
getN <- function(x) sum(getUniques(x))
cut_in <- setNames(rep(NA_real_, length(sn)), sn)
if (!is.null(opt$cutadapt_dir) && dir.exists(opt$cutadapt_dir)) {
  js <- list.files(opt$cutadapt_dir, pattern = "\\.cutadapt\\.json$", full.names = TRUE)
  for (j in js) {
    s <- sub("\\.cutadapt\\.json$", "", basename(j))
    if (s %in% sn) cut_in[s] <- jsonlite::fromJSON(j)$read_counts$input
  }
}
track <- data.frame(sample = sn, raw_pairs = unname(cut_in[sn]), after_primer_trim = out[sn, "reads.in"],
                    filtered = out[sn, "reads.out"], denoised_F = NA_real_, denoised_R = NA_real_,
                    merged = NA_real_, non_chimeric = NA_real_)
track$denoised_F[keep] <- vapply(dadaFs[sk], getN, numeric(1))
track$denoised_R[keep] <- vapply(dadaRs[sk], getN, numeric(1))
track$merged[keep] <- vapply(mergers[sk], getN, numeric(1))
track$non_chimeric[match(rownames(nochim), track$sample)] <- rowSums(nochim)
denom <- ifelse(is.na(track$raw_pairs), track$after_primer_trim, track$raw_pairs)
track$pct_retained <- round(100 * track$non_chimeric / denom, 1)
write.table(track, file.path(opt$outdir, "track_reads.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

g <- ggplot(track, aes(x = reorder(sample, -non_chimeric), y = non_chimeric)) +
  geom_col(fill = "#2C7FB8") + geom_text(aes(label = paste0(pct_retained, "%")), vjust = -0.3, size = 3) +
  labs(x = "Sample", y = "Non-chimeric reads", title = "Reads retained through DADA2 (label = % of input)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(opt$outdir, "read_tracking.png"), g, width = max(6, 0.35 * nrow(track) + 3), height = 5, dpi = 150)

summ <- data.frame(metric = c("samples_input", "samples_after_filter", "asvs_before_chimera", "asvs_after_length_filter",
                              "asvs_final", "reads_before_chimera", "reads_final", "fraction_reads_non_chimeric",
                              "asv_length_min", "asv_length_median", "asv_length_max"),
                   value = c(length(sn), sum(keep), ncol(seqtab), ncol(seqtab_len), ncol(nochim), sum(seqtab),
                             sum(nochim), round(sum(nochim) / sum(seqtab), 4), min(nchar(seqs)),
                             median(nchar(seqs)), max(nchar(seqs))))
write.table(summ, file.path(opt$outdir, "dada2_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(opt$outdir, "dada2_sessionInfo.txt"))
unlink(fdir, recursive = TRUE)
message(sprintf("DADA2 done: %d ASVs, %.1f%% of merged reads non-chimeric.", ncol(nochim), 100 * sum(nochim) / sum(seqtab)))
