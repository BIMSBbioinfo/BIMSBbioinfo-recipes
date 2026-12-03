#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "run_overrepresentation_test_v1.0"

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

standardize_symbol <- function(x) {
  toupper(trim(x))
}

safe_div <- function(a, b) {
  ifelse(is.na(b) | b == 0, NA_real_, a / b)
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

required_files <- c(
  selected_gene_list = file.path(processed_dir, "selected_gene_list.tsv"),
  background_gene_universe = file.path(processed_dir, "background_gene_universe.tsv"),
  gene_set_members = file.path(processed_dir, "gene_set_collection_members_test_ready.tsv"),
  gene_set_audit = file.path(processed_dir, "gene_set_collection_audit.tsv")
)

for (label in names(required_files)) {
  if (!file.exists(required_files[[label]])) {
    add_issue("ERROR", "required_file_present", label, paste("Missing file:", required_files[[label]]))
  }
}

if (length(issues) > 0 && any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "overrepresentation_test_issues.csv"), row.names = FALSE)
  stop("Required inputs for overrepresentation testing are missing.", call. = FALSE)
}

selected <- read_table_auto(required_files[["selected_gene_list"]])
background <- read_table_auto(required_files[["background_gene_universe"]])
members <- read_table_auto(required_files[["gene_set_members"]])
set_audit <- read_table_auto(required_files[["gene_set_audit"]])

for (pair in list(
  c("selected_gene_list.tsv", "gene_symbol"),
  c("background_gene_universe.tsv", "gene_symbol"),
  c("gene_set_collection_members_test_ready.tsv", "gene_set_id"),
  c("gene_set_collection_members_test_ready.tsv", "gene_set_name"),
  c("gene_set_collection_members_test_ready.tsv", "gene_symbol")
)) {
  file_label <- pair[1]
  col <- pair[2]
  df <- switch(
    file_label,
    "selected_gene_list.tsv" = selected,
    "background_gene_universe.tsv" = background,
    "gene_set_collection_members_test_ready.tsv" = members
  )
  if (!(col %in% colnames(df))) {
    add_issue("ERROR", "required_column_present", file_label, paste("Missing required column:", col))
  }
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "overrepresentation_test_issues.csv"), row.names = FALSE)
  stop("Required columns for overrepresentation testing are missing.", call. = FALSE)
}

selected_genes <- unique(standardize_symbol(selected$gene_symbol))
selected_genes <- selected_genes[!is.na(selected_genes) & selected_genes != ""]

background_genes <- unique(standardize_symbol(background$gene_symbol))
background_genes <- background_genes[!is.na(background_genes) & background_genes != ""]

selected_in_background <- intersect(selected_genes, background_genes)
selected_outside_background <- setdiff(selected_genes, background_genes)

if (length(selected_outside_background) > 0) {
  add_issue(
    "WARNING",
    "selected_outside_background_ignored",
    "selected_gene_list.tsv",
    paste("Selected genes outside background ignored:", paste(selected_outside_background, collapse = ", "))
  )
}

selected_genes <- selected_in_background

if (length(selected_genes) == 0) {
  add_issue("ERROR", "selected_gene_count", "selected_gene_list.tsv", "No selected genes remain inside the tested background.")
}
if (length(background_genes) == 0) {
  add_issue("ERROR", "background_gene_count", "background_gene_universe.tsv", "Background universe is empty.")
}

members$gene_symbol <- standardize_symbol(members$gene_symbol)
members <- unique(members[members$gene_symbol %in% background_genes, , drop = FALSE])

if (nrow(members) == 0) {
  add_issue("ERROR", "gene_set_membership_count", "gene_set_collection_members_test_ready.tsv", "No test-ready gene-set memberships remain after background filtering.")
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "overrepresentation_test_issues.csv"), row.names = FALSE)
  stop("Overrepresentation test cannot run with empty selected/background/membership inputs.", call. = FALSE)
}

N <- length(background_genes)
K <- length(selected_genes)

set_ids <- sort(unique(members$gene_set_id))
results <- list()
membership_rows <- list()

for (gene_set_id in set_ids) {
  m <- members[members$gene_set_id == gene_set_id, , drop = FALSE]
  set_genes <- unique(m$gene_symbol)
  set_genes <- intersect(set_genes, background_genes)

  selected_overlap <- intersect(selected_genes, set_genes)
  selected_not_set <- setdiff(selected_genes, set_genes)
  set_not_selected <- setdiff(set_genes, selected_genes)
  neither <- setdiff(background_genes, union(selected_genes, set_genes))

  a <- length(selected_overlap)
  b <- length(selected_not_set)
  c <- length(set_not_selected)
  d <- length(neither)

  n <- length(set_genes)

  contingency <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  fisher_p <- tryCatch(
    fisher.test(contingency, alternative = "greater")$p.value,
    error = function(e) NA_real_
  )
  fisher_or <- tryCatch(
    unname(fisher.test(contingency, alternative = "greater")$estimate),
    error = function(e) NA_real_
  )

  hyper_p <- phyper(q = a - 1, m = n, n = N - n, k = K, lower.tail = FALSE)

  selected_fraction <- safe_div(a, K)
  background_fraction <- safe_div(n, N)
  fold_enrichment <- safe_div(selected_fraction, background_fraction)

  gene_set_name <- if ("gene_set_name" %in% colnames(m)) unique(as.character(m$gene_set_name))[1] else gene_set_id
  source <- if ("source" %in% colnames(m)) unique(as.character(m$source))[1] else ""

  desc <- ""
  if ("gene_set_description" %in% colnames(set_audit)) {
    idx <- match(gene_set_id, set_audit$gene_set_id)
    if (!is.na(idx)) desc <- as.character(set_audit$gene_set_description[idx])
  }

  results[[length(results) + 1]] <- data.frame(
    gene_set_id = gene_set_id,
    gene_set_name = gene_set_name,
    gene_set_description = desc,
    source = source,
    selected_gene_count = K,
    background_gene_count = N,
    gene_set_background_count = n,
    selected_overlap_count = a,
    selected_not_in_gene_set_count = b,
    gene_set_not_selected_count = c,
    background_neither_count = d,
    selected_fraction = selected_fraction,
    background_fraction = background_fraction,
    fold_enrichment = fold_enrichment,
    odds_ratio = fisher_or,
    fisher_p_value = fisher_p,
    hypergeometric_p_value = hyper_p,
    supporting_genes = paste(sort(selected_overlap), collapse = ";"),
    test_direction = "overrepresentation",
    test_status = "tested",
    node_version = node_version,
    stringsAsFactors = FALSE
  )

  if (a > 0) {
    membership_rows[[length(membership_rows) + 1]] <- data.frame(
      gene_set_id = gene_set_id,
      gene_set_name = gene_set_name,
      supporting_gene = sort(selected_overlap),
      stringsAsFactors = FALSE
    )
  }
}

result_df <- if (length(results) == 0) data.frame() else do.call(rbind, results)
supporting_df <- if (length(membership_rows) == 0) {
  data.frame(gene_set_id = character(), gene_set_name = character(), supporting_gene = character(), stringsAsFactors = FALSE)
} else {
  do.call(rbind, membership_rows)
}

if (nrow(result_df) == 0) {
  add_issue("ERROR", "no_tests_run", "gene_set_collection_members_test_ready.tsv", "No gene sets were tested.")
} else {
  result_df <- result_df[order(result_df$fisher_p_value, -result_df$selected_overlap_count, result_df$gene_set_name), , drop = FALSE]
  result_df$unadjusted_rank <- seq_len(nrow(result_df))

  if (any(result_df$selected_overlap_count == 0)) {
    add_issue(
      "WARNING",
      "gene_sets_without_selected_overlap",
      "",
      paste(sum(result_df$selected_overlap_count == 0), "tested gene sets had zero selected-gene overlap.")
    )
  }
}

write_tsv(result_df, file.path(processed_dir, "overrepresentation_test_unadjusted.tsv"))
write_tsv(supporting_df, file.path(processed_dir, "overrepresentation_supporting_genes.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "overrepresentation_test_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "selected_genes_tested",
    "background_genes",
    "gene_sets_tested",
    "gene_sets_with_selected_overlap",
    "minimum_fisher_p_value",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    length(selected_genes),
    length(background_genes),
    nrow(result_df),
    if (nrow(result_df) == 0) 0 else sum(result_df$selected_overlap_count > 0),
    if (nrow(result_df) == 0) "" else signif(min(result_df$fisher_p_value, na.rm = TRUE), 4),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "overrepresentation_test_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "overrepresentation_test_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Overrepresentation test</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Overrepresentation test</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Unadjusted enrichment results</h2>", df_to_html(result_df),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "overrepresentation_test_report.html"))

message("Overrepresentation test complete.")
message("Status: ", status)
message("Selected genes tested: ", length(selected_genes))
message("Background genes: ", length(background_genes))
message("Gene sets tested: ", nrow(result_df))
message("Gene sets with selected overlap: ", if (nrow(result_df) == 0) 0 else sum(result_df$selected_overlap_count > 0))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Overrepresentation test failed. See data/processed/overrepresentation_test_issues.csv", call. = FALSE)
}