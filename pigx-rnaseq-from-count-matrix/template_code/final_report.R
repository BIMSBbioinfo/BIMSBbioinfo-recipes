#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Final Report"
PROCESSED_DIR     <- file.path("data", "processed")
OUT_DIR           <- file.path("outputs", "report")
REPORT_FILE       <- file.path(OUT_DIR, "report.html")
REPORT_TITLE      <- "RNA-seq differential expression report (PiGx RNAseq replica, from count matrix)"
# Thresholds for the notes and the shaded cells
HIGHLIGHT_LIBRARY_FRACTION  <- 0.5   # library size below this fraction of the median
HIGHLIGHT_DETECTED_FRACTION <- 0.7   # genes with counts below this fraction of the median
SIZE_FACTOR_RANGE           <- c(0.5, 2)
options(scipen = 999)

# Files this report is built from, with the node that writes each one.
SOURCES <- list(
  run_settings      = c(file.path(PROCESSED_DIR, "run_settings.tsv"), "Validate Inputs"),
  input_summary     = c(file.path("outputs", "validation", "input_summary.tsv"), "Validate Inputs"),
  validation_report = c(file.path("outputs", "validation", "validation_report.csv"), "Validate Inputs"),
  coldata           = c(file.path(PROCESSED_DIR, "colData.tsv"), "Validate Inputs"),
  counts            = c(file.path(PROCESSED_DIR, "counts.tsv"), "Validate Inputs"),
  size_factors      = c(file.path("outputs", "counts", "normalized", "deseq_size_factors.txt"), "Normalize Counts"),
  de_summary        = c(file.path("outputs", "differential_expression", "de_summary.tsv"), "Differential Expression Reports")
)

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

# Every section needs its upstream node to have run; all missing files are listed together.
absent_files <- character(0)
for (nm in names(SOURCES)) {
  if (!file.exists(SOURCES[[nm]][1])) {
    absent_files <- c(absent_files, paste0(SOURCES[[nm]][1], " (", SOURCES[[nm]][2], ")"))
  }
}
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
# Links are relative to outputs/report/, where the report is written.
link <- function(path, label) paste0("<a href=\"../", sub("^outputs/", "", path), "\">", esc(label), "</a>")


run_settings <- kv(read_tsv(src_path("run_settings")), "setting")
input_sum    <- kv(read_tsv(src_path("input_summary")), "metric")
validation   <- read_tsv(src_path("validation_report"), ",")
de_summary   <- read_tsv(src_path("de_summary"))
col_data     <- utils::read.table(src_path("coldata"), header = TRUE, row.names = 1, sep = "\t", quote = "\"",
                                  comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
count_matrix <- utils::read.table(src_path("counts"), header = TRUE, row.names = 1, sep = "\t", quote = "",
                                  comment.char = "", check.names = FALSE)
size_fac     <- utils::read.table(src_path("size_factors"))
organism     <- get_kv(run_settings, "organism")

# Per-sample numbers of the count matrix
lib_size <- colSums(count_matrix)
detected <- colSums(count_matrix > 0)
sf       <- size_fac[colnames(count_matrix), 1]

# Notes: everything an analyst should look at before trusting the results.
notes <- character(0)
if ("severity" %in% colnames(validation)) {
  w <- validation[validation$severity == "WARNING", , drop = FALSE]
  if (nrow(w) > 0) notes <- c(notes, paste0(w$item, ": ", w$message))
}
small_lib <- names(lib_size)[lib_size < HIGHLIGHT_LIBRARY_FRACTION * median(lib_size)]
low_det   <- names(detected)[detected < HIGHLIGHT_DETECTED_FRACTION * median(detected)]
odd_sf    <- colnames(count_matrix)[sf < SIZE_FACTOR_RANGE[1] | sf > SIZE_FACTOR_RANGE[2]]
if (length(small_lib) > 0) notes <- c(notes, paste0("Library size below ", round(100 * HIGHLIGHT_LIBRARY_FRACTION), "% of the median for: ", paste(small_lib, collapse = ", ")))
if (length(low_det) > 0) notes <- c(notes, paste0("Fewer than ", round(100 * HIGHLIGHT_DETECTED_FRACTION), "% of the median number of genes with counts for: ", paste(low_det, collapse = ", ")))
if (length(odd_sf) > 0) notes <- c(notes, paste0("Size factor outside ", SIZE_FACTOR_RANGE[1], " to ", SIZE_FACTOR_RANGE[2], " for: ", paste(odd_sf, collapse = ", ")))
if (organism == "not recorded") {
  notes <- c(notes, "No organism is set, so GO term enrichment was skipped in the differential expression reports.")
} else if ("go_status" %in% colnames(de_summary)) {
  go_not_done <- de_summary$go_status[grepl("^not done", de_summary$go_status)]
  if (length(go_not_done) > 0) {
    notes <- c(notes, paste0("GO term enrichment could not be done for ", length(go_not_done), " of ", nrow(de_summary),
                             " reports (", paste(unique(go_not_done), collapse = "; "), ")."))
  } else if (all(de_summary$go_status == "no enriched terms")) {
    notes <- c(notes, paste0("g:Profiler found no enriched GO terms for organism '", organism, "' in any report."))
  }
}
no_sig <- de_summary[which(num(de_summary$significant) == 0), , drop = FALSE]
if (nrow(no_sig) > 0) notes <- c(notes, paste0("No significant genes for: ", paste(no_sig$analysis, collapse = ", ")))

# Section content
cov_cols <- setdiff(colnames(col_data), c("sample_type", "group"))
sample_view <- data.frame(sample = rownames(col_data), sample_type = col_data$sample_type,
                          col_data[, cov_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)

count_view <- data.frame(sample = colnames(count_matrix), library_size = fmt_int(lib_size), genes_with_counts = fmt_int(detected),
                         percent_genes_detected = round(100 * detected / nrow(count_matrix), 1), size_factor = round(sf, 3),
                         stringsAsFactors = FALSE)
count_flags <- matrix(FALSE, nrow(count_view), ncol(count_view))
count_flags[, 2] <- lib_size < HIGHLIGHT_LIBRARY_FRACTION * median(lib_size)
count_flags[, 3] <- detected < HIGHLIGHT_DETECTED_FRACTION * median(detected)
count_flags[, 5] <- sf < SIZE_FACTOR_RANGE[1] | sf > SIZE_FACTOR_RANGE[2]

de_view <- data.frame(analysis = de_summary$analysis, case = de_summary$case, control = de_summary$control,
                      covariates = de_summary$covariates, genes_tested = de_summary$genes_tested,
                      significant = de_summary$significant, up = de_summary$up, down = de_summary$down,
                      report = link(de_summary$report, "report"), results = link(de_summary$results, "results"),
                      stringsAsFactors = FALSE)
if ("go_status" %in% colnames(de_summary)) de_view$GO <- de_summary$go_status

n_reports <- nrow(de_summary)
total_sig <- sum(num(de_summary$significant), na.rm = TRUE)
gtf_file  <- get_kv(run_settings, "gtf")

settings_tbl <- data.frame(
  setting = c("Count matrix", "Genes", "Samples", "Samples left out of the matrix", "Genes without counts in any sample",
              "Values rounded to integers", "Sample types", "Analyses", "Gene annotation (GTF)", "Organism (GO enrichment)"),
  value = c(basename(get_kv(run_settings, "count_matrix")), fmt_int(get_kv(input_sum, "genes")), get_kv(input_sum, "samples"),
            get_kv(input_sum, "samples_left_out"), fmt_int(get_kv(input_sum, "genes_without_counts")),
            fmt_int(get_kv(input_sum, "values_rounded")), get_kv(input_sum, "sample_types"), get_kv(input_sum, "contrasts"),
            if (gtf_file == "not recorded") "not provided (identifiers used as gene names)" else basename(gtf_file),
            if (organism == "not recorded") "not set (GO skipped)" else organism),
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
nav a { margin-right: 12px; } code { background: #f3f3f3; padding: 1px 4px; }
.small { color: #666; font-size: 0.85em; }
"

notes_block <- if (length(notes) == 0) {
  "<p>No warnings were recorded by the earlier steps.</p>"
} else {
  paste0("<div class=\"notes\"><ul>", paste0("<li>", esc(notes), "</li>", collapse = ""), "</ul></div>")
}

collated <- list.files(file.path("outputs", "differential_expression"), pattern = "^collated.*\\.deseq_results\\.tsv$",
                       full.names = TRUE)
files_list <- c(
  link(file.path("outputs", "counts", "normalized", "deseq_normalized_counts.tsv"), "Normalized counts"),
  link(file.path("outputs", "counts", "normalized", "deseq_size_factors.txt"), "Size factors"),
  vapply(collated, function(p) link(p, paste0("Collated results: ", basename(p))), character(1)),
  link(file.path("outputs", "differential_expression", "de_summary.tsv"), "Summary of all differential expression reports"),
  link(src_path("validation_report"), "Validation report")
)

html <- c(
  "<!doctype html>", "<html>", "<head>", "<meta charset=\"utf-8\">", paste0("<title>", REPORT_TITLE, "</title>"),
  paste0("<style>", style, "</style>"), "</head>", "<body>",
  paste0("<h1>", REPORT_TITLE, "</h1>"),
  "<nav><a href=\"#summary\">Summary</a><a href=\"#input\">Input</a><a href=\"#de\">Differential expression</a><a href=\"#files\">Files</a></nav>",
  "<h2 id=\"summary\">Summary</h2>",
  "<div class=\"cards\">",
  paste0("<div class=\"card\"><div class=\"value\">", ncol(count_matrix), "</div>samples</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", fmt_int(nrow(count_matrix)), "</div>genes</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "contrasts")), "</div>analyses</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", n_reports, "</div>differential expression reports</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", length(notes), "</div>notes</div>"),
  "</div>",
  "<h3>Notes</h3>", notes_block,
  "<h2 id=\"input\">Input</h2>", html_table(settings_tbl),
  "<h3>Samples</h3>", html_table(sample_view),
  "<h3>Counts and size factors</h3>", html_table(count_view, count_flags),
  paste0("<p class=\"small\">Shaded: library size below ", round(100 * HIGHLIGHT_LIBRARY_FRACTION), "% of the median, fewer than ",
         round(100 * HIGHLIGHT_DETECTED_FRACTION), "% of the median number of genes with counts, or a size factor outside ",
         SIZE_FACTOR_RANGE[1], " to ", SIZE_FACTOR_RANGE[2], ".</p>"),
  "<h2 id=\"de\">Differential expression</h2>",
  paste0("<p>Each report holds the DESeq2 results, diagnostic plots and GO term enrichment of one analysis. ",
         total_sig, " significant results in total (adjusted p-value below 0.05, summed over all reports).</p>"),
  html_table(de_view, raw_cols = c("report", "results")),
  "<h2 id=\"files\">Files</h2>",
  paste0("<ul>", paste0("<li>", files_list, "</li>", collapse = ""), "</ul>"),
  "</body>", "</html>"
)
writeLines(html, REPORT_FILE)
outputs_written <- c(outputs_written, REPORT_FILE)

counts[["Samples"]] <- ncol(count_matrix)
counts[["Genes"]] <- fmt_int(nrow(count_matrix))
counts[["Analyses"]] <- get_kv(input_sum, "contrasts")
counts[["Reports linked"]] <- n_reports
counts[["Notes flagged"]] <- length(notes)
counts[["Report size (MB)"]] <- round(file.size(REPORT_FILE) / 1024^2, 2)

finish("PASS")