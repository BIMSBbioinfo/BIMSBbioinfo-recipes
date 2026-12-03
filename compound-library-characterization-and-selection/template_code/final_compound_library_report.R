#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The jsonlite package is required.", call. = FALSE)
}

node_version <- "final_compound_library_report_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "compound_library_plots")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

read_tsv <- function(path) {
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, file = path, row.names = FALSE, na = "")
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

file_link <- function(path, label = NULL) {
  if (is.null(label)) {
    label <- path
  }
  paste0("<a href=\"", html_escape(gsub("\\\\", "/", path)), "\">", html_escape(label), "</a>")
}

issue_rows <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issue_rows <<- rbind(
    issue_rows,
    data.frame(
      severity = severity,
      check_name = check_name,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

copy_output <- function(source, destination, required = TRUE, label = "") {
  exists <- file.exists(source)
  copied <- FALSE

  if (exists) {
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    copied <- file.copy(source, destination, overwrite = TRUE)
  } else if (required) {
    add_issue("ERROR", "required_output_available", source, paste("Required file missing:", source))
  } else {
    add_issue("WARNING", "optional_output_available", source, paste("Optional file missing:", source))
  }

  data.frame(
    label = label,
    source = source,
    destination = destination,
    required = toupper(as.character(required)),
    source_exists = toupper(as.character(exists)),
    copied = toupper(as.character(copied)),
    stringsAsFactors = FALSE
  )
}

required_files <- c(
  file.path(processed_dir, "compound_library_input.tsv"),
  file.path(processed_dir, "resolved_compound_structures.tsv"),
  file.path(processed_dir, "standardized_compound_library.tsv"),
  file.path(processed_dir, "deduplicated_compound_library.tsv"),
  file.path(processed_dir, "compound_molecular_descriptors.tsv"),
  file.path(processed_dir, "compound_fingerprints.tsv"),
  file.path(processed_dir, "compound_pairwise_similarity.tsv"),
  file.path(processed_dir, "compound_distance_matrix.tsv"),
  file.path(processed_dir, "compound_cluster_assignments.tsv"),
  file.path(processed_dir, "compound_cluster_summary.tsv"),
  file.path(processed_dir, "selected_diverse_compound_subset.tsv"),
  file.path(processed_dir, "compound_diverse_selection_trace.tsv"),
  file.path(processed_dir, "compound_library_plot_manifest.tsv")
)

optional_files <- c(
  file.path(processed_dir, "constraint_excluded_compounds.tsv"),
  file.path(processed_dir, "nonselected_diverse_compound_candidates.tsv"),
  file.path(processed_dir, "compound_duplicate_groups.tsv"),
  file.path(processed_dir, "compound_descriptor_distribution_summary.tsv"),
  file.path(processed_dir, "compound_nearest_neighbor_summary.tsv"),
  file.path(processed_dir, "compound_selection_constraint_summary.tsv"),
  file.path(processed_dir, "compound_similarity_summary.tsv"),
  file.path(processed_dir, "compound_cluster_run_summary.tsv"),
  file.path(processed_dir, "compound_diverse_selection_summary.tsv"),
  file.path(processed_dir, "compound_library_plot_summary.tsv")
)

for (path in required_files) {
  if (!file.exists(path)) {
    add_issue("ERROR", "required_file_available", path, "Required upstream workflow output is missing.")
  }
}

for (path in optional_files) {
  if (!file.exists(path)) {
    add_issue("WARNING", "optional_file_available", path, "Optional workflow output is missing.")
  }
}

selected_path <- file.path(processed_dir, "selected_diverse_compound_subset.tsv")
selected_df <- if (file.exists(selected_path)) read_tsv(selected_path) else data.frame()
descriptor_df <- if (file.exists(file.path(processed_dir, "compound_molecular_descriptors.tsv"))) {
  read_tsv(file.path(processed_dir, "compound_molecular_descriptors.tsv"))
} else {
  data.frame()
}
constraint_df <- if (file.exists(file.path(processed_dir, "compound_constraint_audit.tsv"))) {
  read_tsv(file.path(processed_dir, "compound_constraint_audit.tsv"))
} else {
  data.frame()
}
cluster_df <- if (file.exists(file.path(processed_dir, "compound_cluster_summary.tsv"))) {
  read_tsv(file.path(processed_dir, "compound_cluster_summary.tsv"))
} else {
  data.frame()
}
selection_trace_df <- if (file.exists(file.path(processed_dir, "compound_diverse_selection_trace.tsv"))) {
  read_tsv(file.path(processed_dir, "compound_diverse_selection_trace.tsv"))
} else {
  data.frame()
}
plot_manifest_df <- if (file.exists(file.path(processed_dir, "compound_library_plot_manifest.tsv"))) {
  read_tsv(file.path(processed_dir, "compound_library_plot_manifest.tsv"))
} else {
  data.frame()
}

if (nrow(selected_df) == 0) {
  add_issue("ERROR", "selected_subset_nonempty", selected_path, "Selected compound subset is empty or unavailable.")
}

if (nrow(selected_df) > 0) {
  required_selected_cols <- c("compound_id", "compound_name", "selection_rank", "cluster_id", "selection_reason")
  missing_selected_cols <- setdiff(required_selected_cols, colnames(selected_df))
  if (length(missing_selected_cols) > 0) {
    add_issue(
      "ERROR",
      "selected_subset_required_columns",
      selected_path,
      paste("Missing columns:", paste(missing_selected_cols, collapse = ", "))
    )
  }
}

manifest_rows <- do.call(
  rbind,
  list(
    copy_output(
      file.path(processed_dir, "selected_diverse_compound_subset.tsv"),
      file.path(outputs_dir, "selected_diverse_compound_subset.tsv"),
      TRUE,
      "selected_diverse_compound_subset_tsv"
    ),
    copy_output(
      file.path(processed_dir, "selected_diverse_compound_subset.tsv"),
      file.path(outputs_dir, "selected_diverse_compound_subset.csv"),
      TRUE,
      "selected_diverse_compound_subset_csv_source"
    ),
    copy_output(
      file.path(processed_dir, "compound_diverse_selection_trace.tsv"),
      file.path(outputs_dir, "compound_diverse_selection_trace.tsv"),
      TRUE,
      "selection_trace"
    ),
    copy_output(
      file.path(processed_dir, "compound_cluster_summary.tsv"),
      file.path(outputs_dir, "compound_cluster_summary.tsv"),
      TRUE,
      "cluster_summary"
    ),
    copy_output(
      file.path(processed_dir, "compound_molecular_descriptors.tsv"),
      file.path(outputs_dir, "compound_molecular_descriptors.tsv"),
      TRUE,
      "molecular_descriptors"
    ),
    copy_output(
      file.path(processed_dir, "compound_pairwise_similarity.tsv"),
      file.path(outputs_dir, "compound_pairwise_similarity.tsv"),
      TRUE,
      "pairwise_similarity"
    ),
    copy_output(
      file.path(processed_dir, "compound_constraint_audit.tsv"),
      file.path(outputs_dir, "compound_constraint_audit.tsv"),
      TRUE,
      "constraint_audit"
    ),
    copy_output(
      file.path(processed_dir, "constraint_excluded_compounds.tsv"),
      file.path(outputs_dir, "constraint_excluded_compounds.tsv"),
      FALSE,
      "constraint_excluded_compounds"
    ),
    copy_output(
      file.path(processed_dir, "nonselected_diverse_compound_candidates.tsv"),
      file.path(outputs_dir, "nonselected_diverse_compound_candidates.tsv"),
      FALSE,
      "nonselected_candidates"
    )
  )
)

if (nrow(selected_df) > 0) {
  write_csv(selected_df, file.path(outputs_dir, "selected_diverse_compound_subset.csv"))
}

provenance <- list(
  status = "",
  node_version = node_version,
  workflow = "compound_library_characterization_and_selection",
  generated_at = as.character(Sys.time()),
  inputs = list(
    compound_library = "input/compound_library.tsv",
    selection_parameters = "input/selection_parameters.tsv",
    selection_constraints = "input/selection_constraints.tsv",
    substructure_filters = "input/substructure_filters.tsv",
    public_library_query = "input/public_library_query.tsv"
  ),
  core_steps = list(
    input_validation = "data/processed/compound_library_input_validation_summary.json",
    structure_resolution = "data/processed/compound_structure_resolution_summary.json",
    standardization = "data/processed/compound_standardization_summary.json",
    descriptors = "data/processed/compound_descriptor_summary.json",
    fingerprints = "data/processed/compound_fingerprint_manifest.json",
    constraints = "data/processed/compound_selection_constraint_summary.json",
    similarity = "data/processed/compound_similarity_summary.json",
    clustering = "data/processed/compound_cluster_run_summary.json",
    selection = "data/processed/compound_diverse_selection_summary.json",
    plotting = "data/processed/compound_library_plot_summary.json"
  ),
  important_outputs = list(
    selected_subset = "outputs/selected_diverse_compound_subset.csv",
    selection_trace = "outputs/compound_diverse_selection_trace.tsv",
    report = "outputs/report.html"
  )
)

plot_links <- ""
if (nrow(plot_manifest_df) > 0) {
  plot_links <- paste(
    apply(plot_manifest_df, 1, function(row) {
      path <- gsub("\\\\", "/", row[["file"]])
      paste0(
        "<section>",
        "<h3>", html_escape(row[["title"]]), "</h3>",
        "<p>", html_escape(row[["description"]]), "</p>",
        "<img src=\"", html_escape(path), "\" alt=\"", html_escape(row[["title"]]), "\">",
        "</section>"
      )
    }),
    collapse = "\n"
  )
} else {
  plot_links <- "<p>No plot manifest available.</p>"
}

key_links <- data.frame(
  output = c(
    "Selected diverse subset",
    "Selection trace",
    "Cluster summary",
    "Molecular descriptors",
    "Pairwise similarity",
    "Constraint audit",
    "Excluded compounds",
    "Plot report"
  ),
  file = c(
    "outputs/selected_diverse_compound_subset.csv",
    "outputs/compound_diverse_selection_trace.tsv",
    "outputs/compound_cluster_summary.tsv",
    "outputs/compound_molecular_descriptors.tsv",
    "outputs/compound_pairwise_similarity.tsv",
    "outputs/compound_constraint_audit.tsv",
    "outputs/constraint_excluded_compounds.tsv",
    "outputs/compound_library_plot_report.html"
  ),
  stringsAsFactors = FALSE
)

link_rows <- apply(key_links, 1, function(row) {
  exists <- file.exists(row[["file"]])
  paste0(
    "<tr><td>", html_escape(row[["output"]]), "</td><td>",
    if (exists) file_link(row[["file"]], row[["file"]]) else html_escape(row[["file"]]),
    "</td><td>", ifelse(exists, "available", "missing"), "</td></tr>"
  )
})

error_count <- sum(issue_rows$severity == "ERROR")
warning_count <- sum(issue_rows$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"
provenance$status <- status

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "input_compounds",
    "constraint_audit_compounds",
    "selected_compounds",
    "clusters",
    "plots",
    "required_outputs_missing",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    ifelse(nrow(descriptor_df) > 0, nrow(descriptor_df), ""),
    ifelse(nrow(constraint_df) > 0, nrow(constraint_df), ""),
    ifelse(nrow(selected_df) > 0, nrow(selected_df), ""),
    ifelse(nrow(cluster_df) > 0, nrow(cluster_df), ""),
    ifelse(nrow(plot_manifest_df) > 0, nrow(plot_manifest_df), ""),
    sum(issue_rows$severity == "ERROR" & issue_rows$check_name %in% c("required_file_available", "required_output_available")),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "final_compound_library_report_summary.tsv"))
write_tsv(issue_rows, file.path(processed_dir, "final_compound_library_report_issues.csv"))
write_tsv(manifest_rows, file.path(outputs_dir, "final_compound_library_report_manifest.tsv"))
write_tsv(manifest_rows, file.path(processed_dir, "final_compound_library_report_manifest.tsv"))

jsonlite::write_json(
  provenance,
  path = file.path(outputs_dir, "data_provenance.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

jsonlite::write_json(
  list(
    status = status,
    node_version = node_version,
    input_compounds = ifelse(nrow(descriptor_df) > 0, nrow(descriptor_df), NA),
    selected_compounds = ifelse(nrow(selected_df) > 0, nrow(selected_df), NA),
    clusters = ifelse(nrow(cluster_df) > 0, nrow(cluster_df), NA),
    plots = ifelse(nrow(plot_manifest_df) > 0, nrow(plot_manifest_df), NA),
    warnings = warning_count,
    errors = error_count
  ),
  path = file.path(processed_dir, "final_compound_library_report_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

selected_preview_cols <- intersect(
  c(
    "selection_rank",
    "compound_id",
    "compound_name",
    "cluster_id",
    "cluster_size",
    "molecular_weight",
    "clogp",
    "tpsa",
    "qed",
    "selection_phase",
    "selection_reason"
  ),
  colnames(selected_df)
)

trace_preview_cols <- intersect(
  c(
    "compound_id",
    "compound_name",
    "selection_rank",
    "selection_phase",
    "cluster_id",
    "cluster_size",
    "is_cluster_medoid",
    "max_similarity_to_previous_selected",
    "selection_reason"
  ),
  colnames(selection_trace_df)
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Compound library characterization and selection</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:22px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "img{max-width:100%;height:auto;border:1px solid #ddd;margin:10px 0 24px 0}",
  "section{margin-bottom:28px}",
  "code{background:#f3f4f6;padding:1px 4px}",
  ".status{font-weight:bold}",
  "</style></head><body>\n",
  "<h1>Compound library characterization and selection</h1>\n",
  "<p>Status: <span class=\"status\">", html_escape(status), "</span></p>\n",
  "<p>This report summarizes the deterministic selection of a chemically diverse compound subset from the submitted library. Public database records may help fill missing structures or properties, but they do not prove physical inventory availability; inventory status is handled from the submitted library metadata.</p>\n",
  "<h2>Run summary</h2>\n",
  table_html(summary),
  "<h2>Key output files</h2>\n",
  "<table><thead><tr><th>Output</th><th>File</th><th>Status</th></tr></thead><tbody>",
  paste(link_rows, collapse = "\n"),
  "</tbody></table>\n",
  "<h2>Selected diverse compound subset</h2>\n",
  table_html(selected_df[, selected_preview_cols, drop = FALSE]),
  "<h2>Selection rationale</h2>\n",
  table_html(selection_trace_df[, trace_preview_cols, drop = FALSE]),
  "<h2>Chemical-space clusters</h2>\n",
  table_html(cluster_df),
  "<h2>Plots</h2>\n",
  plot_links,
  "<h2>Output manifest</h2>\n",
  table_html(manifest_rows),
  "<h2>Issues</h2>\n",
  table_html(issue_rows),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "report.html"))

message("Final compound library report written to: outputs/report.html")
message("Status: ", status)
message("Selected compounds: ", ifelse(nrow(selected_df) > 0, nrow(selected_df), 0))
message("Clusters: ", ifelse(nrow(cluster_df) > 0, nrow(cluster_df), 0))
message("Plots: ", ifelse(nrow(plot_manifest_df) > 0, nrow(plot_manifest_df), 0))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Final compound library report failed. See data/processed/final_compound_library_report_issues.csv", call. = FALSE)
}