#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "summarize_enriched_terms_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

trim <- function(x) trimws(as.character(x))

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

first_n_genes <- function(x, n = 12) {
  if (is.na(x) || trim(x) == "") return("")
  genes <- unlist(strsplit(as.character(x), ";", fixed = TRUE))
  genes <- trim(genes)
  genes <- genes[genes != ""]
  if (length(genes) == 0) return("")
  if (length(genes) <= n) return(paste(genes, collapse = ";"))
  paste0(paste(head(genes, n), collapse = ";"), ";...+", length(genes) - n)
}

term_label <- function(name) {
  x <- gsub("^HALLMARK_", "", name)
  x <- gsub("^REACTOME_", "", x)
  x <- gsub("^KEGG_", "", x)
  x <- gsub("_", " ", x)
  tools::toTitleCase(tolower(x))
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

input_path <- file.path(processed_dir, "overrepresentation_results_adjusted.tsv")
if (!file.exists(input_path)) {
  stop("Adjusted ORA results not found: data/processed/overrepresentation_results_adjusted.tsv", call. = FALSE)
}

results <- read_table_auto(input_path)

required_cols <- c(
  "gene_set_id",
  "gene_set_name",
  "source",
  "selected_gene_count",
  "background_gene_count",
  "gene_set_background_count",
  "selected_overlap_count",
  "fold_enrichment",
  "odds_ratio",
  "primary_p_value",
  "primary_adjusted_p_value",
  "significant",
  "enrichment_call",
  "supporting_genes",
  "adjusted_rank"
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
  add_issue("ERROR", "adjusted_results_nonempty", input_path, "Adjusted result table is empty.")
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "enriched_term_summary_issues.csv"), row.names = FALSE)
  stop("Cannot summarize adjusted ORA results. See data/processed/enriched_term_summary_issues.csv", call. = FALSE)
}

results$selected_gene_count <- suppressWarnings(as.integer(results$selected_gene_count))
results$background_gene_count <- suppressWarnings(as.integer(results$background_gene_count))
results$gene_set_background_count <- suppressWarnings(as.integer(results$gene_set_background_count))
results$selected_overlap_count <- suppressWarnings(as.integer(results$selected_overlap_count))
results$fold_enrichment <- suppressWarnings(as.numeric(results$fold_enrichment))
results$odds_ratio <- suppressWarnings(as.numeric(results$odds_ratio))
results$primary_p_value <- suppressWarnings(as.numeric(results$primary_p_value))
results$primary_adjusted_p_value <- suppressWarnings(as.numeric(results$primary_adjusted_p_value))
results$significant <- as.character(results$significant) %in% c("TRUE", "true", "1", "yes", "Yes")

results <- results[order(
  results$primary_adjusted_p_value,
  -results$selected_overlap_count,
  -results$fold_enrichment,
  results$gene_set_name
), , drop = FALSE]

results$summary_rank <- seq_len(nrow(results))
results$display_term <- vapply(results$gene_set_name, term_label, character(1))
results$supporting_gene_count <- results$selected_overlap_count
results$supporting_genes_compact <- vapply(results$supporting_genes, first_n_genes, character(1), n = 12)

results$enrichment_strength <- "not_significant"
results$enrichment_strength[results$significant & results$primary_adjusted_p_value <= 0.001] <- "strong"
results$enrichment_strength[
  results$significant &
    results$primary_adjusted_p_value > 0.001 &
    results$primary_adjusted_p_value <= 0.01
] <- "moderate"
results$enrichment_strength[
  results$significant &
    results$primary_adjusted_p_value > 0.01
] <- "nominal_fdr_significant"
results$enrichment_strength[results$selected_overlap_count == 0] <- "no_selected_overlap"

review_summary <- data.frame(
  rank = results$summary_rank,
  gene_set_id = results$gene_set_id,
  gene_set_name = results$gene_set_name,
  display_term = results$display_term,
  source = results$source,
  enrichment_call = results$enrichment_call,
  enrichment_strength = results$enrichment_strength,
  selected_overlap_count = results$selected_overlap_count,
  gene_set_background_count = results$gene_set_background_count,
  selected_gene_count = results$selected_gene_count,
  background_gene_count = results$background_gene_count,
  fold_enrichment = round(results$fold_enrichment, 4),
  odds_ratio = round(results$odds_ratio, 4),
  p_value = signif(results$primary_p_value, 4),
  adjusted_p_value = signif(results$primary_adjusted_p_value, 4),
  supporting_genes = results$supporting_genes_compact,
  stringsAsFactors = FALSE
)

significant_summary <- review_summary[results$significant, , drop = FALSE]
top_tested_summary <- head(review_summary, 25)

gene_rows <- list()
for (i in seq_len(nrow(results))) {
  genes <- unlist(strsplit(as.character(results$supporting_genes[i]), ";", fixed = TRUE))
  genes <- trim(genes)
  genes <- genes[genes != ""]
  if (length(genes) == 0) next

  gene_rows[[length(gene_rows) + 1]] <- data.frame(
    gene_symbol = genes,
    gene_set_id = results$gene_set_id[i],
    gene_set_name = results$gene_set_name[i],
    display_term = results$display_term[i],
    significant = results$significant[i],
    adjusted_p_value = results$primary_adjusted_p_value[i],
    stringsAsFactors = FALSE
  )
}

supporting_gene_summary <- if (length(gene_rows) == 0) {
  data.frame(
    gene_symbol = character(),
    significant_term_count = integer(),
    tested_term_count = integer(),
    significant_terms = character(),
    top_terms = character(),
    stringsAsFactors = FALSE
  )
} else {
  gene_long <- do.call(rbind, gene_rows)
  split_gene <- split(gene_long, gene_long$gene_symbol)
  do.call(rbind, lapply(names(split_gene), function(gene) {
    g <- split_gene[[gene]]
    sig <- g[g$significant, , drop = FALSE]
    data.frame(
      gene_symbol = gene,
      significant_term_count = nrow(sig),
      tested_term_count = nrow(g),
      significant_terms = if (nrow(sig) == 0) "" else paste(sig$display_term[order(sig$adjusted_p_value)], collapse = ";"),
      top_terms = paste(head(g$display_term[order(g$adjusted_p_value)], 8), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
}

supporting_gene_summary <- supporting_gene_summary[order(
  -supporting_gene_summary$significant_term_count,
  -supporting_gene_summary$tested_term_count,
  supporting_gene_summary$gene_symbol
), , drop = FALSE]

if (nrow(significant_summary) == 0) {
  add_issue("WARNING", "no_significant_terms", "", "No enriched terms were significant after multiple-testing correction.")
}

write_tsv(review_summary, file.path(processed_dir, "enriched_term_summary.tsv"))
write.csv(review_summary, file.path(processed_dir, "enriched_term_summary.csv"), row.names = FALSE)
write_tsv(significant_summary, file.path(processed_dir, "significant_enriched_term_summary.tsv"))
write_tsv(top_tested_summary, file.path(processed_dir, "top_tested_enriched_terms.tsv"))
write_tsv(supporting_gene_summary, file.path(processed_dir, "supporting_gene_enrichment_summary.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "enriched_term_summary_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "terms_tested",
    "significant_terms",
    "selected_genes",
    "background_genes",
    "top_term",
    "top_adjusted_p_value",
    "supporting_genes_in_significant_terms",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(results),
    nrow(significant_summary),
    if (nrow(results) == 0) 0 else unique(results$selected_gene_count)[1],
    if (nrow(results) == 0) 0 else unique(results$background_gene_count)[1],
    if (nrow(results) == 0) "" else results$gene_set_name[1],
    if (nrow(results) == 0) "" else signif(results$primary_adjusted_p_value[1], 4),
    if (nrow(significant_summary) == 0) 0 else length(unique(unlist(strsplit(paste(significant_summary$supporting_genes, collapse = ";"), ";", fixed = TRUE)))),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "enriched_term_summary_metrics.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "enriched_term_summary_metrics.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Enriched term summary</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Enriched term summary</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Significant enriched terms</h2>", df_to_html(significant_summary),
  "<h2>Top tested terms</h2>", df_to_html(top_tested_summary),
  "<h2>Supporting genes</h2>", df_to_html(supporting_gene_summary),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "enriched_term_summary_report.html"))

message("Enriched term summary complete.")
message("Status: ", status)
message("Terms tested: ", nrow(results))
message("Significant terms: ", nrow(significant_summary))
message("Top term: ", if (nrow(results) == 0) "" else results$gene_set_name[1])
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Enriched term summary failed. See data/processed/enriched_term_summary_issues.csv", call. = FALSE)
}