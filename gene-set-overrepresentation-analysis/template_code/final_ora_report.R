#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "final_ora_report_v1.0"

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

make_link <- function(path, label = basename(path)) {
  if (!file.exists(path)) return(html_escape(label))
  rel <- path
  if (startsWith(rel, "outputs/")) rel <- sub("^outputs/", "", rel)
  paste0("<a href=\"", html_escape(rel), "\">", html_escape(label), "</a>")
}

file_size <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  as.numeric(file.info(path)$size)
}

file_mtime <- function(path) {
  if (!file.exists(path)) return("")
  as.character(file.info(path)$mtime)
}

copy_to_outputs <- function(source, destination_name) {
  destination <- file.path(outputs_dir, destination_name)
  if (file.exists(source)) {
    file.copy(source, destination, overwrite = TRUE)
    return(destination)
  }
  ""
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

config <- list()
if (file.exists("input.json")) {
  config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)
} else {
  add_issue("WARNING", "input_json_present", "input.json", "input.json was not found; provenance will be incomplete.")
}

input_parameters <- data.frame(
  parameter = c(
    "SELECTED_GENES_FILE",
    "BACKGROUND_GENES_FILE",
    "SPECIES",
    "GENE_ID_TYPE",
    "GENE_SET_SOURCE",
    "CUSTOM_GENE_SETS_GMT",
    "MSIGDB_COLLECTIONS",
    "MIN_GENE_SET_SIZE",
    "MAX_GENE_SET_SIZE",
    "MULTIPLE_TEST_METHOD",
    "SIGNIFICANCE_FDR",
    "TOP_TERMS_TO_PLOT"
  ),
  value = c(
    read_input_value(config, "SELECTED_GENES_FILE"),
    read_input_value(config, "BACKGROUND_GENES_FILE"),
    read_input_value(config, "SPECIES", "Homo sapiens"),
    read_input_value(config, "GENE_ID_TYPE", "hgnc_symbol"),
    read_input_value(config, "GENE_SET_SOURCE", "custom_gmt"),
    read_input_value(config, "CUSTOM_GENE_SETS_GMT"),
    read_input_value(config, "MSIGDB_COLLECTIONS"),
    read_input_value(config, "MIN_GENE_SET_SIZE", "5"),
    read_input_value(config, "MAX_GENE_SET_SIZE", "500"),
    read_input_value(config, "MULTIPLE_TEST_METHOD", "BH"),
    read_input_value(config, "SIGNIFICANCE_FDR", "0.05"),
    read_input_value(config, "TOP_TERMS_TO_PLOT", "20")
  ),
  stringsAsFactors = FALSE
)

machine_outputs <- data.frame(
  label = c(
    "selected_gene_list",
    "background_gene_universe",
    "gene_set_collection_audit",
    "gene_set_collection_members_test_ready",
    "overrepresentation_unadjusted_results",
    "overrepresentation_adjusted_results",
    "significant_enriched_gene_sets",
    "enriched_term_summary",
    "supporting_gene_enrichment_summary",
    "plot_manifest"
  ),
  source_path = c(
    file.path(processed_dir, "selected_gene_list.tsv"),
    file.path(processed_dir, "background_gene_universe.tsv"),
    file.path(processed_dir, "gene_set_collection_audit.tsv"),
    file.path(processed_dir, "gene_set_collection_members_test_ready.tsv"),
    file.path(processed_dir, "overrepresentation_test_unadjusted.tsv"),
    file.path(processed_dir, "overrepresentation_results_adjusted.tsv"),
    file.path(processed_dir, "significant_enriched_gene_sets.tsv"),
    file.path(processed_dir, "enriched_term_summary.tsv"),
    file.path(processed_dir, "supporting_gene_enrichment_summary.tsv"),
    file.path(processed_dir, "enrichment_plot_manifest.tsv")
  ),
  output_name = c(
    "selected_gene_list.tsv",
    "background_gene_universe.tsv",
    "gene_set_collection_audit.tsv",
    "gene_set_collection_members_test_ready.tsv",
    "overrepresentation_test_unadjusted.tsv",
    "overrepresentation_results_adjusted.tsv",
    "significant_enriched_gene_sets.tsv",
    "enriched_term_summary.tsv",
    "supporting_gene_enrichment_summary.tsv",
    "enrichment_plot_manifest.tsv"
  ),
  required = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE
)

machine_outputs$present <- file.exists(machine_outputs$source_path)
machine_outputs$output_path <- ""

for (i in seq_len(nrow(machine_outputs))) {
  if (machine_outputs$present[i]) {
    machine_outputs$output_path[i] <- copy_to_outputs(machine_outputs$source_path[i], machine_outputs$output_name[i])
  } else if (machine_outputs$required[i]) {
    add_issue("ERROR", "required_output_present", machine_outputs$label[i], paste("Missing required output:", machine_outputs$source_path[i]))
  }
}

report_files <- data.frame(
  label = c(
    "input_validation_report",
    "selected_gene_list_report",
    "background_gene_universe_report",
    "gene_set_collection_report",
    "overrepresentation_test_report",
    "p_value_adjustment_report",
    "enriched_term_summary_report",
    "enrichment_plots_report"
  ),
  path = c(
    file.path(outputs_dir, "gene_set_input_validation_report.html"),
    file.path(outputs_dir, "selected_gene_list_preparation_report.html"),
    file.path(outputs_dir, "background_gene_universe_preparation_report.html"),
    file.path(outputs_dir, "gene_set_collection_report.html"),
    file.path(outputs_dir, "overrepresentation_test_report.html"),
    file.path(outputs_dir, "p_value_adjustment_report.html"),
    file.path(outputs_dir, "enriched_term_summary_report.html"),
    file.path(outputs_dir, "enrichment_plots_report.html")
  ),
  required = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)
report_files$present <- file.exists(report_files$path)

summary_path <- file.path(processed_dir, "enriched_term_summary.tsv")
sig_path <- file.path(processed_dir, "significant_enriched_term_summary.tsv")
plot_manifest_path <- file.path(processed_dir, "enrichment_plot_manifest.tsv")

enriched_summary <- if (file.exists(summary_path)) read_table_auto(summary_path) else data.frame()
significant_summary <- if (file.exists(sig_path)) read_table_auto(sig_path) else data.frame()
plot_manifest <- if (file.exists(plot_manifest_path)) read_table_auto(plot_manifest_path) else data.frame()

if (nrow(enriched_summary) > 0 && all(c("adjusted_p_value", "fold_enrichment", "selected_overlap_count") %in% colnames(enriched_summary))) {
  enriched_summary$adjusted_p_value <- suppressWarnings(as.numeric(enriched_summary$adjusted_p_value))
  enriched_summary$fold_enrichment <- suppressWarnings(as.numeric(enriched_summary$fold_enrichment))
  enriched_summary$selected_overlap_count <- suppressWarnings(as.integer(enriched_summary$selected_overlap_count))
  enriched_summary <- enriched_summary[order(enriched_summary$adjusted_p_value, -enriched_summary$selected_overlap_count, -enriched_summary$fold_enrichment), , drop = FALSE]
}

provenance <- list(
  node_version = node_version,
  generated_at = as.character(Sys.time()),
  input_parameters = input_parameters,
  machine_outputs = machine_outputs,
  report_files = report_files,
  plot_manifest = plot_manifest
)

jsonlite::write_json(
  provenance,
  path = file.path(processed_dir, "ora_data_provenance.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
file.copy(file.path(processed_dir, "ora_data_provenance.json"), file.path(outputs_dir, "ora_data_provenance.json"), overwrite = TRUE)

manifest <- rbind(
  data.frame(
    label = machine_outputs$label,
    path = machine_outputs$output_path,
    source_path = machine_outputs$source_path,
    required = machine_outputs$required,
    present = machine_outputs$present,
    size_bytes = vapply(machine_outputs$output_path, file_size, numeric(1)),
    modified_time = vapply(machine_outputs$output_path, file_mtime, character(1)),
    stringsAsFactors = FALSE
  ),
  data.frame(
    label = report_files$label,
    path = report_files$path,
    source_path = report_files$path,
    required = report_files$required,
    present = report_files$present,
    size_bytes = vapply(report_files$path, file_size, numeric(1)),
    modified_time = vapply(report_files$path, file_mtime, character(1)),
    stringsAsFactors = FALSE
  )
)

write_tsv(manifest, file.path(processed_dir, "final_ora_output_manifest.tsv"))
write_tsv(manifest, file.path(outputs_dir, "output_manifest.tsv"))
write_tsv(input_parameters, file.path(outputs_dir, "input_parameters.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "final_ora_report_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "terms_tested",
    "significant_terms",
    "machine_outputs_tracked",
    "required_outputs_missing",
    "report_files_tracked",
    "plots_linked",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(enriched_summary),
    nrow(significant_summary),
    nrow(machine_outputs),
    sum(machine_outputs$required & !machine_outputs$present),
    nrow(report_files),
    if (nrow(plot_manifest) == 0) 0 else sum(as.character(plot_manifest$created) %in% c("TRUE", "true", "1")),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "final_ora_report_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "final_ora_report_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

file.copy(file.path(processed_dir, "final_ora_report_summary.json"), file.path(outputs_dir, "summary.json"), overwrite = TRUE)

report_links <- paste(apply(report_files, 1, function(row) {
  if (!as.character(row[["present"]]) %in% c("TRUE", "true", "1")) return("")
  paste0("<li>", make_link(row[["path"]], row[["label"]]), "</li>")
}), collapse = "\n")

machine_links <- paste(apply(machine_outputs, 1, function(row) {
  if (!as.character(row[["present"]]) %in% c("TRUE", "true", "1")) {
    return(paste0("<li>", html_escape(row[["label"]]), " missing</li>"))
  }
  paste0("<li>", make_link(row[["output_path"]], row[["output_name"]]), " - ", html_escape(row[["label"]]), "</li>")
}), collapse = "\n")

plot_sections <- ""
if (nrow(plot_manifest) > 0 && all(c("file", "title", "description", "created") %in% colnames(plot_manifest))) {
  plot_sections <- paste(apply(plot_manifest, 1, function(row) {
    if (!as.character(row[["created"]]) %in% c("TRUE", "true", "1")) return("")
    src <- as.character(row[["file"]])
    if (startsWith(src, "outputs/")) src <- sub("^outputs/", "", src)
    paste0(
      "<section class=\"plot\"><h3>", html_escape(row[["title"]]), "</h3>",
      "<p>", html_escape(row[["description"]]), "</p>",
      "<img src=\"", html_escape(src), "\" alt=\"", html_escape(row[["title"]]), "\">",
      "</section>"
    )
  }), collapse = "\n")
}

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Gene-set overrepresentation analysis report</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827;max-width:1200px}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "section{margin-top:28px}",
  ".plot img{max-width:100%;height:auto;border:1px solid #e5e7eb}",
  ".grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:18px}",
  ".panel{border:1px solid #e5e7eb;padding:14px}",
  "</style>",
  "</head><body>",
  "<h1>Gene-set overrepresentation analysis report</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<div class=\"grid\">",
  "<div class=\"panel\"><h2>Run summary</h2>", df_to_html(summary), "</div>",
  "<div class=\"panel\"><h2>Input parameters</h2>", df_to_html(input_parameters), "</div>",
  "</div>",
  "<section><h2>Significant enriched terms</h2>", df_to_html(significant_summary), "</section>",
  "<section><h2>Top tested terms</h2>", df_to_html(enriched_summary), "</section>",
  "<section><h2>Plots</h2>", plot_sections, "</section>",
  "<section><h2>Machine-readable outputs</h2><ul>", machine_links, "</ul></section>",
  "<section><h2>Node reports</h2><ul>", report_links, "</ul></section>",
  "<section><h2>Issues</h2>", df_to_html(issues_df), "</section>",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "report.html"))
file.copy(file.path(outputs_dir, "report.html"), file.path(outputs_dir, "index.html"), overwrite = TRUE)

message("Final ORA report written to: outputs/report.html")
message("Status: ", status)
message("Terms tested: ", nrow(enriched_summary))
message("Significant terms: ", nrow(significant_summary))
message("Required outputs missing: ", sum(machine_outputs$required & !machine_outputs$present))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Final ORA report failed. See data/processed/final_ora_report_issues.csv", call. = FALSE)
}