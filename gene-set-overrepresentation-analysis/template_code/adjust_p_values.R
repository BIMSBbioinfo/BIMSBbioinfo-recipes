#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "adjust_p_values_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

trim <- function(x) trimws(as.character(x))

is_blank <- function(x) {
  is.null(x) || length(x) == 0 || is.na(x[1]) || trim(x[1]) == ""
}

path_value <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) return(path_value(x[[key]]))
    }
    if (length(x) == 1) return(path_value(x[[1]]))
    return("")
  }
  if (length(x) > 1) return(paste(as.character(x), collapse = ","))
  gsub("\\\\", "/", trim(x[1]))
}

read_input_value <- function(config, key, default = "") {
  value <- config[[key]]
  if (is.null(value)) return(default)
  out <- path_value(value)
  if (is_blank(out)) default else out
}

as_num <- function(x, default) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y)) default else y
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      na.strings = c("", "NA")
    )
  } else {
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      quote = "",
      na.strings = c("", "NA")
    )
  }
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

df_to_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) return("<p>No rows.</p>")
  df <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table><thead>", header, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

issues <- list()

add_issue <- function(severity, check_name, item = "", message = "") {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    item = item,
    message = message,
    stringsAsFactors = FALSE
  )
}

issue_table <- function() {
  if (length(issues) == 0) {
    return(data.frame(
      severity = character(),
      check_name = character(),
      item = character(),
      message = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, issues)
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

multiple_test_method <- read_input_value(config, "MULTIPLE_TEST_METHOD", "BH")
significance_fdr <- as_num(read_input_value(config, "SIGNIFICANCE_FDR", "0.05"), 0.05)

allowed_methods <- c("BH", "BY", "bonferroni", "holm", "hochberg", "hommel", "fdr", "none")
if (!(multiple_test_method %in% allowed_methods)) {
  add_issue("ERROR", "multiple_test_method_allowed", "MULTIPLE_TEST_METHOD", paste("Unsupported method:", multiple_test_method))
}
if (significance_fdr <= 0 || significance_fdr > 1) {
  add_issue("ERROR", "significance_fdr_valid", "SIGNIFICANCE_FDR", "FDR threshold must be > 0 and <= 1.")
}

input_path <- file.path(processed_dir, "overrepresentation_test_unadjusted.tsv")
if (!file.exists(input_path)) {
  add_issue("ERROR", "unadjusted_results_present", input_path, "Missing unadjusted ORA result table.")
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "p_value_adjustment_issues.csv"), row.names = FALSE)
  stop("P-value adjustment failed before reading inputs. See data/processed/p_value_adjustment_issues.csv", call. = FALSE)
}

results <- read_table_auto(input_path)

required_cols <- c(
  "gene_set_id",
  "gene_set_name",
  "selected_gene_count",
  "background_gene_count",
  "gene_set_background_count",
  "selected_overlap_count",
  "fold_enrichment",
  "odds_ratio",
  "fisher_p_value",
  "hypergeometric_p_value",
  "supporting_genes"
)

missing_cols <- setdiff(required_cols, colnames(results))
if (length(missing_cols) > 0) {
  add_issue(
    "ERROR",
    "required_columns_present",
    input_path,
    paste("Missing required columns:", paste(missing_cols, collapse = ", "))
  )
}

if (nrow(results) == 0) {
  add_issue("ERROR", "unadjusted_results_nonempty", input_path, "Unadjusted ORA result table is empty.")
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "p_value_adjustment_issues.csv"), row.names = FALSE)
  stop("P-value adjustment failed because required columns are missing.", call. = FALSE)
}

results$fisher_p_value <- suppressWarnings(as.numeric(results$fisher_p_value))
results$hypergeometric_p_value <- suppressWarnings(as.numeric(results$hypergeometric_p_value))
results$fold_enrichment <- suppressWarnings(as.numeric(results$fold_enrichment))
results$odds_ratio <- suppressWarnings(as.numeric(results$odds_ratio))
results$selected_overlap_count <- suppressWarnings(as.integer(results$selected_overlap_count))
results$gene_set_background_count <- suppressWarnings(as.integer(results$gene_set_background_count))

bad_p <- is.na(results$fisher_p_value) | results$fisher_p_value < 0 | results$fisher_p_value > 1 |
  is.na(results$hypergeometric_p_value) | results$hypergeometric_p_value < 0 | results$hypergeometric_p_value > 1

if (any(bad_p)) {
  add_issue(
    "ERROR",
    "p_values_valid",
    input_path,
    paste(sum(bad_p), "rows have missing or invalid p-values.")
  )
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "p_value_adjustment_issues.csv"), row.names = FALSE)
  stop("P-value adjustment failed because p-values are invalid.", call. = FALSE)
}

adjust_method_for_r <- multiple_test_method
if (adjust_method_for_r == "none") {
  results$fisher_adjusted_p_value <- results$fisher_p_value
  results$hypergeometric_adjusted_p_value <- results$hypergeometric_p_value
} else {
  results$fisher_adjusted_p_value <- p.adjust(results$fisher_p_value, method = adjust_method_for_r)
  results$hypergeometric_adjusted_p_value <- p.adjust(results$hypergeometric_p_value, method = adjust_method_for_r)
}

results$primary_p_value <- results$fisher_p_value
results$primary_adjusted_p_value <- results$fisher_adjusted_p_value
results$primary_test <- "fisher_exact_greater"

results$significant <- !is.na(results$primary_adjusted_p_value) &
  results$primary_adjusted_p_value <= significance_fdr &
  !is.na(results$selected_overlap_count) &
  results$selected_overlap_count > 0

results$enrichment_call <- ifelse(
  results$significant,
  "significant_overrepresentation",
  ifelse(results$selected_overlap_count > 0, "not_significant", "no_selected_overlap")
)

results$minus_log10_adjusted_p_value <- ifelse(
  is.na(results$primary_adjusted_p_value),
  NA_real_,
  -log10(pmax(results$primary_adjusted_p_value, .Machine$double.xmin))
)

results$correction_method <- multiple_test_method
results$significance_fdr <- significance_fdr
results$p_value_adjustment_node_version <- node_version

results <- results[order(
  results$primary_adjusted_p_value,
  -results$selected_overlap_count,
  -results$fold_enrichment,
  results$gene_set_name
), , drop = FALSE]

results$adjusted_rank <- seq_len(nrow(results))
results$significant_rank <- NA_integer_
if (any(results$significant)) {
  results$significant_rank[results$significant] <- seq_len(sum(results$significant))
}

significant_results <- results[results$significant, , drop = FALSE]
nonsignificant_results <- results[!results$significant, , drop = FALSE]

write_tsv(results, file.path(processed_dir, "overrepresentation_results_adjusted.tsv"))
write.csv(results, file.path(processed_dir, "overrepresentation_results_adjusted.csv"), row.names = FALSE)
write_tsv(significant_results, file.path(processed_dir, "significant_enriched_gene_sets.tsv"))
write_tsv(nonsignificant_results, file.path(processed_dir, "nonsignificant_tested_gene_sets.tsv"))

if (nrow(significant_results) == 0) {
  add_issue("WARNING", "no_significant_gene_sets", "", paste("No gene sets passed FDR <=", significance_fdr))
}

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "p_value_adjustment_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "correction_method",
    "significance_fdr",
    "gene_sets_tested",
    "significant_gene_sets",
    "nonsignificant_gene_sets",
    "minimum_adjusted_p_value",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    multiple_test_method,
    significance_fdr,
    nrow(results),
    nrow(significant_results),
    nrow(nonsignificant_results),
    if (nrow(results) == 0) "" else signif(min(results$primary_adjusted_p_value, na.rm = TRUE), 4),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "p_value_adjustment_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "p_value_adjustment_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>P-value adjustment</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>P-value adjustment</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Adjusted enrichment results</h2>", df_to_html(results),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "p_value_adjustment_report.html"))

message("P-value adjustment complete.")
message("Status: ", status)
message("Correction method: ", multiple_test_method)
message("Gene sets tested: ", nrow(results))
message("Significant gene sets: ", nrow(significant_results))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("P-value adjustment failed. See data/processed/p_value_adjustment_issues.csv", call. = FALSE)
}