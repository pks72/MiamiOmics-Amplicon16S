#!/usr/bin/env Rscript
# Build a single self-contained HTML summary (tables + embedded PNG figures) from
# the pipeline outputs. Uses base R + jsonlite only (no pandoc needed).
# Part of MiamiOmics-Amplicon16S (MIT licence).
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Assemble a self-contained HTML report from MiamiOmics-Amplicon16S outputs.",
  option_list = list(
    make_option("--input_dir", type = "character", help = "Directory containing the result TSV/PNG files"),
    make_option("--versions", type = "character", default = NULL, help = "software_versions.yml"),
    make_option("--pipeline_version", type = "character", default = "", help = "Pipeline version string"),
    make_option("--max_rows", type = "integer", default = 25L, help = "Rows shown per table [default %default]"),
    make_option("--output", type = "character", default = "amplicon16s_summary.html", help = "Output HTML [default %default]")
  )))
if (is.null(opt$input_dir)) stop("--input_dir is required (see --help)", call. = FALSE)

esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); gsub(">", "&gt;", x) }
f <- function(name) { p <- file.path(opt$input_dir, name); if (file.exists(p)) p else NULL }
fmt <- function(v) if (is.numeric(v)) ifelse(is.na(v), "NA", ifelse(abs(v) < 1e-3 & v != 0, formatC(v, format = "e", digits = 2),
                                                                   format(round(v, 4), trim = TRUE))) else esc(as.character(v))
table_html <- function(path, title, note = NULL, cols = NULL) {
  if (is.null(path)) return("")
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(cols)) d <- d[, intersect(cols, names(d)), drop = FALSE]
  n <- nrow(d); d <- head(d, opt$max_rows)
  hdr <- paste0("<tr>", paste0("<th>", esc(names(d)), "</th>", collapse = ""), "</tr>")
  rows <- if (nrow(d)) vapply(seq_len(nrow(d)), function(i)
    paste0("<tr>", paste0("<td>", vapply(d[i, , drop = FALSE], fmt, ""), "</td>", collapse = ""), "</tr>"), "") else ""
  more <- if (n > opt$max_rows) sprintf("<p class='note'>Showing %d of %d rows; full table: <code>%s</code></p>", opt$max_rows, n, basename(path)) else ""
  paste0("<h3>", esc(title), "</h3>", if (!is.null(note)) paste0("<p class='note'>", note, "</p>"),
         "<div class='tw'><table>", hdr, paste(rows, collapse = ""), "</table></div>", more)
}
img_html <- function(paths) paste(vapply(paths, function(p)
  sprintf("<figure><img src='data:image/png;base64,%s'/><figcaption>%s</figcaption></figure>",
          jsonlite::base64_enc(readBin(p, "raw", file.info(p)$size)), esc(basename(p))), ""), collapse = "")
pngs <- function(pattern) sort(list.files(opt$input_dir, pattern = pattern, full.names = TRUE))

sections <- c(
  "<h2>1. Read processing (cutadapt + DADA2)</h2>",
  table_html(f("track_reads.tsv"), "Reads retained per sample"),
  table_html(f("dada2_summary.tsv"), "ASV inference summary"),
  img_html(pngs("^(read_tracking|quality_profile_R[12]|error_model_R[12])\\.png$")),
  "<h2>2. Taxonomy and filtering</h2>",
  table_html(f("taxonomy_summary.tsv"), "Taxonomic assignment rate per rank"),
  table_html(f("phyloseq_summary.tsv"), "phyloseq filtering and rarefaction"),
  img_html(pngs("^taxa_barplot\\.png$")),
  "<h2>3. Alpha diversity</h2>",
  table_html(f("alpha_global_tests.tsv"), "Kruskal-Wallis per variable"),
  table_html(f("alpha_pairwise_tests.tsv"), "Pairwise contrasts (Welch, Wilcoxon, Cliff's delta)",
             cols = c("contrast_id", "metric", "n1", "n2", "median1", "median2", "welch_p", "wilcoxon_p", "wilcoxon_p_BH", "cliffs_delta", "cliffs_ci_low", "cliffs_ci_high")),
  img_html(pngs("^alpha_boxplots_.*\\.png$")),
  "<h2>4. Beta diversity</h2>",
  table_html(f("beta_permanova_global.tsv"), "PERMANOVA (adonis2)"),
  table_html(f("beta_permanova_pairwise.tsv"), "Pairwise PERMANOVA per contrast"),
  table_html(f("beta_betadisper.tsv"), "Homogeneity of dispersion (betadisper)",
             note = "A significant dispersion test means PERMANOVA differences may partly reflect spread rather than location."),
  img_html(pngs("^beta_pcoa_.*\\.png$")),
  "<h2>5. Differential abundance (ALDEx2)</h2>",
  table_html(f("aldex2_summary.tsv"), "Features tested and significant per contrast (BH-adjusted)"),
  paste(vapply(setdiff(basename(pngs("^aldex2_.*\\.tsv$")), "aldex2_summary.tsv"), function(b)
    table_html(f(b), sub("\\.tsv$", "", b), cols = c("taxon", "effect", "diff_btw", "wilcoxon_p", "wilcoxon_p_BH", "welch_p_BH", "direction", "prevalence")), ""), collapse = ""),
  img_html(pngs("^aldex2_effect_.*\\.png$"))
)
vers <- if (!is.null(opt$versions) && file.exists(opt$versions)) paste0("<h2>Software versions</h2><pre>", esc(paste(readLines(opt$versions), collapse = "\n")), "</pre>") else ""
css <- "body{font-family:Helvetica,Arial,sans-serif;max-width:1100px;margin:2em auto;color:#222;padding:0 1em}
h1{border-bottom:3px solid #2C7FB8}h2{margin-top:2em;color:#2C7FB8}table{border-collapse:collapse;font-size:12px}
th,td{border:1px solid #ccc;padding:3px 6px;text-align:left}th{background:#eef4f9}.tw{overflow-x:auto}
figure{display:inline-block;margin:.5em;vertical-align:top}img{max-width:520px;border:1px solid #ddd}
figcaption{font-size:11px;color:#666}.note{font-size:12px;color:#555}pre{background:#f6f6f6;padding:1em;font-size:12px}"
html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>MiamiOmics-Amplicon16S summary</title><style>", css, "</style></head><body>",
          sprintf("<h1>MiamiOmics-Amplicon16S summary report</h1><p class='note'>Pipeline version %s; generated %s.</p>",
                  esc(opt$pipeline_version), format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
          "<p class='note'>Statistical results are reported for every pre-specified contrast regardless of significance. Small groups give little power; interpret effect sizes together with p-values. PICRUSt2 outputs, if produced, are predictions, not measurements.</p>",
          sections, vers, "</body></html>")
writeLines(html, opt$output)
message("Report written: ", opt$output)
