#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Differential Expression"
PROCESSED_DIR     <- file.path("data", "processed")
OUT_DIR           <- file.path("outputs", "differential_expression")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
CONTRASTS_FILE    <- file.path(PROCESSED_DIR, "contrasts.tsv")
REFERENCE_FILE    <- file.path(PROCESSED_DIR, "run_settings.tsv")   # holds the path of the optional annotation (setting gtf)
RAW_COUNTS_FILE   <- file.path("outputs", "counts", "raw_counts.tsv")
SUMMARY_FILE      <- file.path(OUT_DIR, "contrast_summary.tsv")
INDEX_FILE        <- file.path(OUT_DIR, "report_index.html")
RESERVED_COLUMNS  <- c("sample", "read1", "read2", "paired_end", "sample_type")
PADJ_CUTOFF       <- 0.05
MIN_TOTAL_COUNT   <- 1
TOP_N             <- 20
PLOT_WIDTH        <- 8
PLOT_HEIGHT       <- 6
PLOT_DPI          <- 150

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
    library(DESeq2)
    library(ggplot2)
    library(rtracklayer)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

save_plot <- function(path, plot, ...) {
  err <- tryCatch({
    ggsave(path, plot, ...)
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(err)) {
    log_errors <<- c(log_errors, paste0("Could not save ", path, ": ", err))
    finish("FAIL")
  }
  outputs_written <<- c(outputs_written, path)
}

for (spec in list(c(SAMPLE_TABLE_FILE, "Validate Inputs"), c(CONTRASTS_FILE, "Validate Inputs"),
                  c(RAW_COUNTS_FILE, "Validate Inputs"))) {
  if (!file.exists(spec[1])) {
    log_errors <- c(log_errors, paste0("Missing ", spec[1], ". Run the ", spec[2], " node first."))
    finish("FAIL")
  }
}
sample_table <- utils::read.delim(SAMPLE_TABLE_FILE, colClasses = "character", na.strings = character(0),
                                  quote = "", comment.char = "", stringsAsFactors = FALSE)
contrasts <- utils::read.delim(CONTRASTS_FILE, colClasses = "character", na.strings = character(0),
                               quote = "", comment.char = "", stringsAsFactors = FALSE)
counts_df <- utils::read.delim(RAW_COUNTS_FILE, check.names = FALSE, quote = "", comment.char = "",
                               stringsAsFactors = FALSE)
if (!all(c("sample", "sample_type") %in% colnames(sample_table)) ||
    !all(c("contrast_name", "case", "control", "design_formula") %in% colnames(contrasts)) ||
    !("feature_id" %in% colnames(counts_df)) || nrow(contrasts) == 0) {
  log_errors <- c(log_errors, "The sample table, contrast table or count matrix is incomplete. Re-run Validate Inputs.")
  finish("FAIL")
}
sample_ids <- sample_table$sample
missing_samples <- setdiff(sample_ids, colnames(counts_df))
if (length(missing_samples) > 0) {
  log_errors <- c(log_errors, paste0("Sample(s) missing from the count matrix: ", paste(missing_samples, collapse = ", "),
                                     ". Re-run Validate Inputs."))
  finish("FAIL")
}
count_matrix <- round(as.matrix(counts_df[, sample_ids, drop = FALSE]))
rownames(count_matrix) <- counts_df$feature_id

cov_cols <- setdiff(colnames(sample_table), RESERVED_COLUMNS)
col_data <- sample_table[, c("sample", "sample_type", cov_cols), drop = FALSE]
col_data[] <- lapply(col_data, factor)
rownames(col_data) <- sample_ids

# Gene names from the annotation, when it carries a gene_name attribute.
gene_names <- NULL
ref_tbl  <- tryCatch(utils::read.delim(REFERENCE_FILE, colClasses = "character", quote = "", stringsAsFactors = FALSE),
                     error = function(e) NULL)
gtf_path <- if (!is.null(ref_tbl)) ref_tbl$value[ref_tbl$setting == "gtf"] else character(0)
if (length(gtf_path) == 1 && file.exists(gtf_path)) {
  gene_names <- tryCatch({
    gtf <- rtracklayer::import(gtf_path, format = "gtf", feature.type = "exon", colnames = c("type", "gene_id", "gene_name"))
    meta <- S4Vectors::mcols(gtf)
    if (!("gene_name" %in% colnames(meta))) {
      NULL
    } else {
      ok  <- !is.na(meta$gene_name) & nzchar(meta$gene_name) & !is.na(meta$gene_id) & !duplicated(meta$gene_id)
      out <- as.character(meta$gene_name[ok])
      names(out) <- as.character(meta$gene_id[ok])
      out
    }
  }, error = function(e) NULL)
}
if (is.null(gene_names) && length(gtf_path) == 1 && nzchar(gtf_path) && file.exists(gtf_path)) {
  log_warnings <- c(log_warnings, "The annotation has no gene_name attribute; gene names are not added to the results.")
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
format_cell <- function(x) if (is.numeric(x)) formatC(x, format = "g", digits = 4) else as.character(x)

summary_rows <- vector("list", nrow(contrasts))
for (i in seq_len(nrow(contrasts))) {
  contrast_name  <- contrasts$contrast_name[i]
  case           <- contrasts$case[i]
  control        <- contrasts$control[i]
  design_formula <- contrasts$design_formula[i]
  contrast_dir   <- file.path(OUT_DIR, contrast_name)
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  cd <- col_data
  cd$sample_type <- relevel(cd$sample_type, ref = control)

  dds_warnings <- character(0)
  fit <- tryCatch({
    dds <- suppressMessages(DESeqDataSetFromMatrix(countData = count_matrix, colData = cd,
                                                    design = stats::as.formula(design_formula)))
    dds <- dds[rowSums(counts(dds)) > MIN_TOTAL_COUNT, ]
    dds <- withCallingHandlers(
      suppressMessages(DESeq(dds)),
      warning = function(w) {
        dds_warnings <<- c(dds_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(dds = dds, res = results(dds, contrast = c("sample_type", case, control), alpha = PADJ_CUTOFF))
  }, error = function(e) conditionMessage(e))
  if (is.character(fit)) {
    log_errors <- c(log_errors, paste0("DESeq2 failed for contrast '", contrast_name, "': ", fit))
    finish("FAIL")
  }
  if (length(dds_warnings) > 0) {
    log_warnings <- c(log_warnings, paste0(contrast_name, ": ", unique(dds_warnings)))
  }

  res_df <- as.data.frame(fit$res)
  res_df <- data.frame(feature_id = rownames(res_df), res_df, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(gene_names)) {
    res_df <- data.frame(feature_id = res_df$feature_id, gene_name = unname(gene_names[res_df$feature_id]),
                         res_df[, -1, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  }
  res_df <- res_df[order(res_df$padj), ]
  results_path <- file.path(contrast_dir, "deseq2_results.tsv")
  write.table(res_df, results_path, sep = "\t", quote = FALSE, row.names = FALSE)
  outputs_written <- c(outputs_written, results_path)

  sig <- !is.na(res_df$padj) & res_df$padj < PADJ_CUTOFF
  res_df$significant <- sig
  theme_set(theme_bw())

  ma_plot <- ggplot(res_df[!is.na(res_df$baseMean) & res_df$baseMean > 0, ],
                    aes(x = baseMean, y = log2FoldChange, color = significant)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_point(alpha = 0.7, na.rm = TRUE) +
    scale_x_log10() +
    scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "firebrick")) +
    labs(title = paste("MA plot:", contrast_name), x = "Mean of normalized counts", y = "log2 fold change",
         color = paste("padj <", PADJ_CUTOFF))
  save_plot(file.path(contrast_dir, "ma_plot.png"), ma_plot, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
  save_plot(file.path(contrast_dir, "ma_plot.pdf"), ma_plot, width = PLOT_WIDTH, height = PLOT_HEIGHT)

  res_df$minus_log10_padj <- -log10(pmax(res_df$padj, 1e-300))
  volcano <- ggplot(res_df, aes(x = log2FoldChange, y = minus_log10_padj, color = significant)) +
    geom_point(alpha = 0.7, na.rm = TRUE) +
    scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "firebrick")) +
    labs(title = paste("Volcano plot:", contrast_name), x = "log2 fold change", y = "-log10 adjusted p-value",
         color = paste("padj <", PADJ_CUTOFF))
  save_plot(file.path(contrast_dir, "volcano_plot.png"), volcano, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
  save_plot(file.path(contrast_dir, "volcano_plot.pdf"), volcano, width = PLOT_WIDTH, height = PLOT_HEIGHT)

  pvalue_plot <- ggplot(res_df, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "grey40", color = "white", na.rm = TRUE) +
    labs(title = paste("P-value histogram:", contrast_name), x = "p-value", y = "Feature count")
  save_plot(file.path(contrast_dir, "pvalue_histogram.png"), pvalue_plot, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
  save_plot(file.path(contrast_dir, "pvalue_histogram.pdf"), pvalue_plot, width = PLOT_WIDTH, height = PLOT_HEIGHT)

  tested <- nrow(res_df)
  n_sig  <- sum(sig)
  n_up   <- sum(sig & res_df$log2FoldChange > 0)
  n_down <- sum(sig & res_df$log2FoldChange < 0)

  top_rows <- head(res_df[, setdiff(colnames(res_df), c("significant", "minus_log10_padj")), drop = FALSE], TOP_N)
  top_fmt  <- as.data.frame(lapply(top_rows, format_cell), stringsAsFactors = FALSE)
  top_table <- paste(apply(top_fmt, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  }), collapse = "\n")

  report_html <- c(
    "<!doctype html>", "<html>", "<head>", "<meta charset=\"utf-8\">",
    paste0("<title>DESeq2 report: ", contrast_name, "</title>"), "</head>", "<body>",
    paste0("<h1>DESeq2 report: ", contrast_name, "</h1>"),
    paste0("<p><strong>Contrast:</strong> sample_type / ", html_escape(case), " vs ", html_escape(control), "</p>"),
    paste0("<p><strong>Design formula:</strong> ", html_escape(design_formula), "</p>"),
    paste0("<p><strong>Tested features:</strong> ", tested, "</p>"),
    paste0("<p><strong>Significant features, padj &lt; ", PADJ_CUTOFF, ":</strong> ", n_sig, "</p>"),
    paste0("<p><strong>Up:</strong> ", n_up, " | <strong>Down:</strong> ", n_down, "</p>"),
    "<h2>Plots</h2>",
    "<img src=\"ma_plot.png\" width=\"460\" alt=\"MA plot\">",
    "<img src=\"volcano_plot.png\" width=\"460\" alt=\"Volcano plot\">",
    "<img src=\"pvalue_histogram.png\" width=\"460\" alt=\"P-value histogram\">",
    "<h2>Results</h2>",
    "<p><a href=\"deseq2_results.tsv\">Full DESeq2 results table</a></p>",
    paste0("<h2>Top ", TOP_N, " Features</h2>"),
    "<table border=\"1\" cellpadding=\"4\" cellspacing=\"0\">",
    paste0("<tr>", paste0("<th>", html_escape(colnames(top_rows)), "</th>", collapse = ""), "</tr>"),
    top_table, "</table>", "</body>", "</html>"
  )
  report_path <- file.path(contrast_dir, "report.html")
  writeLines(report_html, report_path)
  outputs_written <- c(outputs_written, report_path)

  summary_rows[[i]] <- data.frame(contrast_name = contrast_name, case = case, control = control,
                                  design_formula = design_formula, tested_features = tested,
                                  significant = n_sig, up = n_up, down = n_down, padj_cutoff = PADJ_CUTOFF,
                                  stringsAsFactors = FALSE)
  counts[[paste0("Contrast ", contrast_name)]] <- paste0(tested, " tested, ", n_sig, " significant (", n_up, " up, ", n_down, " down)")
}

summary_tbl <- do.call(rbind, summary_rows)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

index_rows <- vapply(seq_len(nrow(summary_tbl)), function(i) {
  s <- summary_tbl[i, ]
  paste0("<tr><td><a href=\"", s$contrast_name, "/report.html\">", s$contrast_name, "</a></td><td>",
         html_escape(s$case), " vs ", html_escape(s$control), "</td><td>", s$tested_features, "</td><td>",
         s$significant, "</td><td>", s$up, "</td><td>", s$down, "</td></tr>")
}, character(1))
index_html <- c(
  "<!doctype html>", "<html>",
  "<head><meta charset=\"utf-8\"><title>Differential expression reports</title></head>", "<body>",
  "<h1>Differential expression reports</h1>",
  paste0("<p>Significance threshold: adjusted p-value &lt; ", PADJ_CUTOFF, ".</p>"),
  "<table border=\"1\" cellpadding=\"4\" cellspacing=\"0\">",
  "<tr><th>Contrast</th><th>Comparison</th><th>Tested</th><th>Significant</th><th>Up</th><th>Down</th></tr>",
  index_rows, "</table>", "</body>", "</html>"
)
writeLines(index_html, INDEX_FILE)
outputs_written <- c(outputs_written, INDEX_FILE)

counts <- c(list(`Contrasts` = nrow(summary_tbl), `Samples` = length(sample_ids),
                 `Gene names added` = if (is.null(gene_names)) "no" else "yes"), counts)

finish("PASS")