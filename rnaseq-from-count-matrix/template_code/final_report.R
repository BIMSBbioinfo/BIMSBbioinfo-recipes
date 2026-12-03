#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Final Report"
PROCESSED_DIR     <- file.path("data", "processed")
OUT_DIR           <- file.path("outputs", "report")
REPORT_FILE       <- file.path(OUT_DIR, "report.html")
REPORT_TITLE      <- "RNA-seq differential expression report (from count matrix)"
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
RESERVED_COLUMNS  <- c("sample", "sample_type")
TOP_GENES_PER_CONTRAST <- 10
# Thresholds for the notes and the shaded cells
HIGHLIGHT_LIBRARY_FRACTION  <- 0.5   # library size below this fraction of the median
HIGHLIGHT_DETECTED_FRACTION <- 0.7   # genes with counts below this fraction of the median
SIZE_FACTOR_RANGE           <- c(0.5, 2)

# Files this report is built from, with the node that writes each one.
SOURCES <- list(
  run_settings      = c(file.path(PROCESSED_DIR, "run_settings.tsv"), "Validate Inputs"),
  input_summary     = c(file.path("outputs", "validation", "input_summary.tsv"), "Validate Inputs"),
  validation_report = c(file.path("outputs", "validation", "validation_report.csv"), "Validate Inputs"),
  raw_counts        = c(file.path("outputs", "counts", "raw_counts.tsv"), "Validate Inputs"),
  normalization     = c(file.path("outputs", "qc", "samples", "normalization_summary.tsv"), "Normalize Counts"),
  size_factors      = c(file.path("outputs", "counts", "size_factors.tsv"), "Normalize Counts"),
  pca_plot          = c(file.path("outputs", "qc", "samples", "pca_plot.png"), "Normalize Counts"),
  distance_plot     = c(file.path("outputs", "qc", "samples", "sample_distance_plot.png"), "Normalize Counts"),
  contrast_summary  = c(file.path("outputs", "differential_expression", "contrast_summary.tsv"), "Differential Expression")
)
DE_DIR <- file.path("outputs", "differential_expression")

log_warnings    <- character(0)
log_errors      <- character(0)
outputs_written <- character(0)
counts          <- list()

finish <- function(status) {
  cat(NODE_NAME, " node complete.\n", sep = "")
  cat("Status: ", status, "\n", sep = "")
  for (nm in names(counts)) cat(nm, ": ", counts[[nm]], "\n", sep = "")
  cat("Warnings: ", length(log_warnings), "\n", sep = "")
  for (w in log_warnings) cat("  [warning] ", w, "\n", sep = "")
  cat("Errors: ", length(log_errors), "\n", sep = "")
  for (e in log_errors) cat("  [error] ", e, "\n", sep = "")
  cat("Outputs written: ", length(outputs_written), "\n", sep = "")
  for (o in outputs_written) cat("  [output] ", o, "\n", sep = "")
  if (status != "PASS") quit(save = "no", status = 1)
}

# Remove this node's outputs from earlier runs first, so a failed run never leaves stale results behind.
unlink(OUT_DIR, recursive = TRUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

# Every section needs its upstream node to have run; all missing files are listed together.
absent_files <- character(0)
for (nm in names(SOURCES)) {
  if (!file.exists(SOURCES[[nm]][1])) {
    absent_files <- c(absent_files, paste0(SOURCES[[nm]][1], " (", SOURCES[[nm]][2], ")"))
  }
}
if (!file.exists(SAMPLE_TABLE_FILE)) absent_files <- c(absent_files, paste0(SAMPLE_TABLE_FILE, " (Validate Inputs)"))
if (length(absent_files) > 0) {
  log_errors <- c(log_errors, paste0("Missing input file(s); run the node named in brackets first: ", paste(absent_files, collapse = "; ")))
  finish("FAIL")
}

read_tsv <- function(path, sep = "\t") {
  utils::read.table(path, header = TRUE, sep = sep, quote = if (sep == ",") "\"" else "", comment.char = "",
                    colClasses = "character", na.strings = character(0), check.names = FALSE,
                    stringsAsFactors = FALSE, fill = TRUE)
}
src_path <- function(name) SOURCES[[name]][1]
kv <- function(tbl, key_col) stats::setNames(tbl$value, tbl[[key_col]])
get_kv <- function(v, key) if (key %in% names(v) && nzchar(v[[key]])) v[[key]] else "not recorded"

esc <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
fmt_int <- function(x) format(suppressWarnings(as.numeric(x)), big.mark = ",", scientific = FALSE, trim = TRUE)
num <- function(x) suppressWarnings(as.numeric(x))

html_table <- function(df, flags = NULL, raw_cols = character(0)) {
  if (nrow(df) == 0) return("<p><em>No rows.</em></p>")
  head_row <- paste0("<tr>", paste0("<th>", esc(colnames(df)), "</th>", collapse = ""), "</tr>")
  body <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(seq_len(ncol(df)), function(j) {
      value <- if (colnames(df)[j] %in% raw_cols) as.character(df[i, j]) else esc(df[i, j])
      cls <- if (!is.null(flags) && isTRUE(flags[i, j])) " class=\"flag\"" else ""
      paste0("<td", cls, ">", value, "</td>")
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))
  paste0("<table>", head_row, paste(body, collapse = ""), "</table>")
}

n_images <- 0
img_tag <- function(path, alt, width = 440) {
  raw <- readBin(path, "raw", n = file.size(path))
  n_images <<- n_images + 1
  paste0("<img src=\"data:image/png;base64,", jsonlite::base64_enc(raw), "\" width=\"", width, "\" alt=\"", esc(alt), "\">")
}
link <- function(path, label) paste0("<a href=\"../", sub("^outputs/", "", path), "\">", esc(label), "</a>")

samples      <- read_tsv(SAMPLE_TABLE_FILE)
run_settings <- kv(read_tsv(src_path("run_settings")), "setting")
input_sum    <- kv(read_tsv(src_path("input_summary")), "metric")
validation   <- read_tsv(src_path("validation_report"), ",")
norm_sum     <- kv(read_tsv(src_path("normalization")), "metric")
size_fac     <- read_tsv(src_path("size_factors"))
contrasts    <- read_tsv(src_path("contrast_summary"))
raw_counts   <- utils::read.table(src_path("raw_counts"), header = TRUE, sep = "\t", quote = "", comment.char = "",
                                  check.names = FALSE, stringsAsFactors = FALSE)
count_matrix <- as.matrix(raw_counts[, samples$sample, drop = FALSE])

# Per-sample numbers of the count matrix
lib_size <- colSums(count_matrix)
detected <- colSums(count_matrix > 0)
sf       <- num(size_fac$size_factor[match(samples$sample, size_fac$sample)])

# Notes: everything an analyst should look at before trusting the results.
notes <- character(0)
if ("severity" %in% colnames(validation)) {
  w <- validation[validation$severity == "WARNING", , drop = FALSE]
  if (nrow(w) > 0) notes <- c(notes, paste0(w$item, ": ", w$message))
}
small_lib <- samples$sample[lib_size < HIGHLIGHT_LIBRARY_FRACTION * median(lib_size)]
low_det   <- samples$sample[detected < HIGHLIGHT_DETECTED_FRACTION * median(detected)]
odd_sf    <- samples$sample[!is.na(sf) & (sf < SIZE_FACTOR_RANGE[1] | sf > SIZE_FACTOR_RANGE[2])]
if (length(small_lib) > 0) notes <- c(notes, paste0("Library size below ", round(100 * HIGHLIGHT_LIBRARY_FRACTION), "% of the median for: ", paste(small_lib, collapse = ", ")))
if (length(low_det) > 0) notes <- c(notes, paste0("Fewer than ", round(100 * HIGHLIGHT_DETECTED_FRACTION), "% of the median number of genes with counts for: ", paste(low_det, collapse = ", ")))
if (length(odd_sf) > 0) notes <- c(notes, paste0("Size factor outside ", SIZE_FACTOR_RANGE[1], " to ", SIZE_FACTOR_RANGE[2], " for: ", paste(odd_sf, collapse = ", ")))
if (identical(get_kv(norm_sum, "transformation"), "log2(normalized + 1)")) {
  notes <- c(notes, "The variance-stabilizing transformation could not be used, so the sample plots use log2(normalized counts + 1).")
}
no_sig <- contrasts$contrast_name[which(num(contrasts$significant) == 0)]
if (length(no_sig) > 0) notes <- c(notes, paste0("No significant genes for: ", paste(no_sig, collapse = ", ")))

# Section content
cov_cols <- setdiff(colnames(samples), RESERVED_COLUMNS)
sample_view <- data.frame(sample = samples$sample, sample_type = samples$sample_type,
                          samples[, cov_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)

count_view <- data.frame(sample = samples$sample, library_size = fmt_int(lib_size), genes_with_counts = fmt_int(detected),
                         percent_genes_detected = round(100 * detected / nrow(count_matrix), 1), size_factor = round(sf, 3),
                         stringsAsFactors = FALSE)
count_flags <- matrix(FALSE, nrow(count_view), ncol(count_view))
count_flags[, 2] <- lib_size < HIGHLIGHT_LIBRARY_FRACTION * median(lib_size)
count_flags[, 3] <- detected < HIGHLIGHT_DETECTED_FRACTION * median(detected)
count_flags[, 5] <- !is.na(sf) & (sf < SIZE_FACTOR_RANGE[1] | sf > SIZE_FACTOR_RANGE[2])

contrast_sections <- character(0)
for (i in seq_len(nrow(contrasts))) {
  cn <- contrasts$contrast_name[i]
  cdir <- file.path(DE_DIR, cn)
  needed_files <- file.path(cdir, c("deseq2_results.tsv", "ma_plot.png", "volcano_plot.png", "report.html"))
  absent <- needed_files[!file.exists(needed_files)]
  if (length(absent) > 0) {
    log_errors <- c(log_errors, paste0("Missing result file(s) for contrast '", cn, "': ", paste(absent, collapse = ", "),
                                       ". Re-run Differential Expression."))
    finish("FAIL")
  }
  res <- read_tsv(file.path(cdir, "deseq2_results.tsv"))
  top <- head(res, TOP_GENES_PER_CONTRAST)
  keep_cols <- intersect(c("feature_id", "gene_name", "baseMean", "log2FoldChange", "pvalue", "padj"), colnames(top))
  top <- top[, keep_cols, drop = FALSE]
  for (col in intersect(c("baseMean", "log2FoldChange", "pvalue", "padj"), colnames(top))) {
    top[[col]] <- formatC(num(top[[col]]), format = "g", digits = 3)
  }
  stat_tbl <- data.frame(tested_features = contrasts$tested_features[i], significant = contrasts$significant[i],
                         up = contrasts$up[i], down = contrasts$down[i], padj_cutoff = contrasts$padj_cutoff[i],
                         stringsAsFactors = FALSE)
  contrast_sections <- c(
    contrast_sections,
    paste0("<h3>", esc(cn), "</h3>"),
    paste0("<p>", esc(contrasts$case[i]), " versus ", esc(contrasts$control[i]), "; design <code>",
           esc(contrasts$design_formula[i]), "</code>.</p>"),
    html_table(stat_tbl),
    "<div class=\"plots\">",
    img_tag(file.path(cdir, "ma_plot.png"), paste("MA plot", cn)),
    img_tag(file.path(cdir, "volcano_plot.png"), paste("Volcano plot", cn)),
    "</div>",
    paste0("<h4>Top ", nrow(top), " genes by adjusted p-value</h4>"),
    html_table(top),
    paste0("<p>", link(file.path(cdir, "deseq2_results.tsv"), "Full results table"), " | ",
           link(file.path(cdir, "report.html"), "Contrast report"), "</p>")
  )
}

total_sig <- sum(num(contrasts$significant))
gtf_file  <- get_kv(run_settings, "gtf")

settings_tbl <- data.frame(
  setting = c("Count matrix", "Genes", "Samples", "Samples left out of the matrix", "Genes without counts in any sample",
              "Values rounded to integers", "Sample types", "Contrasts", "Gene annotation (GTF)",
              "Size-factor method", "Transformation for sample plots"),
  value = c(basename(get_kv(run_settings, "count_matrix")), fmt_int(get_kv(input_sum, "genes")), get_kv(input_sum, "samples"),
            get_kv(input_sum, "samples_left_out"), fmt_int(get_kv(input_sum, "genes_without_counts")),
            fmt_int(get_kv(input_sum, "values_rounded")), get_kv(input_sum, "sample_types"), get_kv(input_sum, "contrasts"),
            if (gtf_file == "not recorded") "not provided (no gene names)" else basename(gtf_file),
            get_kv(norm_sum, "size_factor_method"), get_kv(norm_sum, "transformation")),
  stringsAsFactors = FALSE
)

style <- "
body { font-family: Arial, Helvetica, sans-serif; max-width: 1000px; margin: 2em auto; padding: 0 1em; color: #222; line-height: 1.45; }
h1 { margin-bottom: 0.2em; } h2 { border-bottom: 1px solid #ccc; padding-bottom: 0.2em; margin-top: 2em; }
table { border-collapse: collapse; margin: 0.6em 0 1em 0; font-size: 0.9em; }
th, td { border: 1px solid #bbb; padding: 4px 8px; text-align: left; vertical-align: top; }
th { background: #f0f0f0; } td.flag { background: #fde2e2; font-weight: bold; }
.cards { display: flex; flex-wrap: wrap; gap: 12px; } .card { border: 1px solid #ccc; border-radius: 6px; padding: 8px 14px; min-width: 130px; }
.card .value { font-size: 1.5em; font-weight: bold; } .notes { background: #fff6e0; border: 1px solid #e6c36a; padding: 6px 14px; border-radius: 6px; }
.plots img { margin-right: 10px; border: 1px solid #ddd; } nav a { margin-right: 12px; } code { background: #f3f3f3; padding: 1px 4px; }
.small { color: #666; font-size: 0.85em; }
"

notes_block <- if (length(notes) == 0) {
  "<p>No warnings were recorded by the earlier steps.</p>"
} else {
  paste0("<div class=\"notes\"><ul>", paste0("<li>", esc(notes), "</li>", collapse = ""), "</ul></div>")
}


files_list <- c(
  link(file.path("outputs", "counts", "raw_counts.tsv"), "Raw counts"),
  link(file.path("outputs", "counts", "normalized_counts.tsv"), "Normalized counts"),
  link(file.path("outputs", "counts", "vst_counts.tsv"), "Variance-stabilized counts"),
  link(file.path("outputs", "differential_expression", "report_index.html"), "Differential expression index"),
  link(file.path("outputs", "validation", "validation_report.csv"), "Validation report")
)

html <- c(
  "<!doctype html>", "<html>", "<head>", "<meta charset=\"utf-8\">", paste0("<title>", REPORT_TITLE, "</title>"),
  paste0("<style>", style, "</style>"), "</head>", "<body>",
  paste0("<h1>", REPORT_TITLE, "</h1>"),
  "<nav><a href=\"#summary\">Summary</a><a href=\"#setup\">Setup</a><a href=\"#samples\">Sample QC</a><a href=\"#de\">Differential expression</a><a href=\"#files\">Files</a></nav>",
  "<h2 id=\"summary\">Summary</h2>",
  "<div class=\"cards\">",
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "samples")), "</div>samples</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", fmt_int(nrow(count_matrix)), "</div>genes</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "contrasts")), "</div>contrasts</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", total_sig, "</div>significant results (all contrasts)</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", length(notes), "</div>notes</div>"),
  "</div>",
  "<h3>Notes</h3>", notes_block,
  "<h2 id=\"setup\">Setup</h2>", html_table(settings_tbl),
  "<h3>Samples</h3>", html_table(sample_view),
  "<h2 id=\"samples\">Sample QC</h2>",
  "<h3>Counts and size factors</h3>", html_table(count_view, count_flags),
  paste0("<p class=\"small\">Shaded: library size below ", round(100 * HIGHLIGHT_LIBRARY_FRACTION), "% of the median, fewer than ",
         round(100 * HIGHLIGHT_DETECTED_FRACTION), "% of the median number of genes with counts, or a size factor outside ",
         SIZE_FACTOR_RANGE[1], " to ", SIZE_FACTOR_RANGE[2], ".</p>"),
  "<div class=\"plots\">",
  img_tag(src_path("pca_plot"), "PCA plot", 480),
  img_tag(src_path("distance_plot"), "Sample distance plot", 480),
  "</div>",
  "<h2 id=\"de\">Differential expression</h2>",
  contrast_sections,
  "<h2 id=\"files\">Files</h2>",
  paste0("<ul>", paste0("<li>", files_list, "</li>", collapse = ""), "</ul>"),
  "</body>", "</html>"
)
writeLines(html, REPORT_FILE)
outputs_written <- c(outputs_written, REPORT_FILE)

counts[["Samples"]] <- nrow(samples)
counts[["Genes"]] <- fmt_int(nrow(count_matrix))
counts[["Contrasts"]] <- nrow(contrasts)
counts[["Notes flagged"]] <- length(notes)
counts[["Plots embedded"]] <- n_images
counts[["Report size (MB)"]] <- round(file.size(REPORT_FILE) / 1024^2, 2)

finish("PASS")