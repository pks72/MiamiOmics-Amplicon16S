#!/usr/bin/env Rscript
# Validate the samplesheet, sample metadata and contrasts before any computation.
# Fails fast with an informative message; writes cleaned metadata/contrasts and a
# per-check report. Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Validate samplesheet (sample,fastq_1,fastq_2), metadata TSV and contrasts TSV.",
  option_list = list(
    make_option("--samplesheet", type = "character", help = "Samplesheet CSV with columns sample,fastq_1,fastq_2"),
    make_option("--metadata",    type = "character", help = "Metadata TSV; first column must be 'sample'"),
    make_option("--contrasts",   type = "character", help = "Contrasts TSV: contrast_id,variable,group1,group2"),
    make_option("--min_group_size", type = "integer", default = 2L, help = "Minimum samples per contrast group [default %default]"),
    make_option("--outdir",      type = "character", default = ".", help = "Output directory [default %default]")
  )))
for (a in c("samplesheet", "metadata", "contrasts"))
  if (is.null(opt[[a]])) stop("--", a, " is required (see --help)", call. = FALSE)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

checks <- data.frame(check = character(), status = character(), detail = character())
add <- function(check, ok, detail = "") {
  checks[nrow(checks) + 1, ] <<- list(check, if (ok) "PASS" else "FAIL", detail)
  invisible(ok)
}
fail_if_any <- function() {
  write.table(checks, file.path(opt$outdir, "input_validation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  bad <- checks[checks$status == "FAIL", ]
  if (nrow(bad)) stop("Input validation failed:\n  ", paste(bad$check, bad$detail, sep = ": ", collapse = "\n  "), call. = FALSE)
}

## ---- samplesheet -----------------------------------------------------------
ss <- read.csv(opt$samplesheet, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
add("samplesheet_columns", all(c("sample", "fastq_1", "fastq_2") %in% names(ss)),
    paste("found:", paste(names(ss), collapse = ",")))
fail_if_any()
add("samplesheet_nonempty", nrow(ss) > 0, sprintf("%d rows", nrow(ss)))
add("sample_ids_unique", !anyDuplicated(ss$sample),
    paste(unique(ss$sample[duplicated(ss$sample)]), collapse = ","))
add("sample_ids_valid", all(grepl("^[A-Za-z0-9._-]+$", ss$sample)),
    "sample IDs may contain only letters, digits, '.', '_' and '-'")
add("fastq_paths_present", all(nzchar(ss$fastq_1) & nzchar(ss$fastq_2)), "fastq_1 and fastq_2 must be non-empty")
add("fastq_extension", all(grepl("\\.f(ast)?q(\\.gz)?$", c(ss$fastq_1, ss$fastq_2))),
    "FASTQ files must end in .fastq(.gz) or .fq(.gz)")
fail_if_any()

## ---- metadata --------------------------------------------------------------
md <- read.delim(opt$metadata, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
add("metadata_first_column_sample", names(md)[1] == "sample", paste("first column:", names(md)[1]))
fail_if_any()
add("metadata_ids_unique", !anyDuplicated(md$sample), paste(unique(md$sample[duplicated(md$sample)]), collapse = ","))
miss_md <- setdiff(ss$sample, md$sample)
add("all_samples_have_metadata", length(miss_md) == 0, paste(miss_md, collapse = ","))
extra <- setdiff(md$sample, ss$sample)
if (length(extra)) message("Note: ", length(extra), " metadata rows have no FASTQ and are dropped: ", paste(extra, collapse = ","))
fail_if_any()
md <- md[match(ss$sample, md$sample), , drop = FALSE]

## ---- contrasts -------------------------------------------------------------
ct <- read.delim(opt$contrasts, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE,
                 colClasses = "character")
need <- c("contrast_id", "variable", "group1", "group2")
add("contrasts_columns", all(need %in% names(ct)), paste("found:", paste(names(ct), collapse = ",")))
fail_if_any()
add("contrasts_nonempty", nrow(ct) > 0, "at least one contrast is required")
add("contrast_ids_unique", !anyDuplicated(ct$contrast_id), paste(ct$contrast_id[duplicated(ct$contrast_id)], collapse = ","))
add("contrast_ids_valid", all(grepl("^[A-Za-z0-9._-]+$", ct$contrast_id)), "contrast_id: letters, digits, '.', '_', '-' only")
for (i in seq_len(nrow(ct))) {
  r <- ct[i, ]
  if (!add(sprintf("contrast_%s_variable", r$contrast_id), r$variable %in% names(md),
           sprintf("variable '%s' not a metadata column", r$variable))) next
  v <- as.character(md[[r$variable]])
  for (g in c(r$group1, r$group2)) {
    n <- sum(v == g, na.rm = TRUE)
    add(sprintf("contrast_%s_group_%s", r$contrast_id, g), n >= opt$min_group_size,
        sprintf("%d samples (minimum %d)", n, opt$min_group_size))
  }
  add(sprintf("contrast_%s_distinct_groups", r$contrast_id), r$group1 != r$group2, "group1 equals group2")
}
fail_if_any()

write.table(md, file.path(opt$outdir, "metadata_validated.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ct[, need], file.path(opt$outdir, "contrasts_validated.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Validation passed: %d samples, %d metadata columns, %d contrasts.", nrow(ss), ncol(md) - 1, nrow(ct)))
