#!/usr/bin/env Rscript
# language: R

node_version <- "final_analog_discovery_report_v1.2"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = as.character(severity),
      check_name = as.character(check_name),
      item = as.character(item),
      message = as.character(message),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

as_num <- function(x) {
  suppressWarnings(as.numeric(clean(x)))
}

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, file = path, row.names = FALSE, na = "")
}

write_json_simple <- function(obj, path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(obj, path = path, pretty = TRUE, auto_unbox = TRUE, null = "null")
  } else {
    add_issue("WARNING", "jsonlite_available", "json_output", "jsonlite is unavailable; JSON output was minimized.")
    writeLines("{\"jsonlite_available\":false}", path)
  }
}

file_md5 <- function(path) {
  if (!file.exists(path)) {
    return("")
  }
  unname(tools::md5sum(path))
}

file_size <- function(path) {
  if (!file.exists(path)) {
    return("")
  }
  as.character(file.info(path)$size)
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

select_existing <- function(df, cols) {
  cols <- cols[cols %in% colnames(df)]
  if (length(cols) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }
  df[, cols, drop = FALSE]
}

read_metrics <- function(path) {
  df <- read_tsv(path)
  if (nrow(df) == 0 || !"metric" %in% colnames(df) || !"value" %in% colnames(df)) {
    return(list())
  }

  out <- as.list(clean(df$value))
  names(out) <- clean(df$metric)
  out
}

metric_value <- function(metrics, key, default = "") {
  value <- metrics[[key]]
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  clean(value[[1]])
}

required_files <- c(
  standardized_query_structure = file.path(processed_dir, "standardized_query_structure.tsv"),
  analog_evidence_summary = file.path(processed_dir, "analog_evidence_summary.tsv"),
  analog_cluster_representatives = file.path(processed_dir, "analog_cluster_representatives.tsv"),
  analog_cluster_summary = file.path(processed_dir, "analog_cluster_summary.tsv"),
  analog_property_summary = file.path(processed_dir, "analog_property_summary.tsv"),
  analog_plot_manifest = file.path(processed_dir, "analog_plot_manifest.tsv")
)

optional_files <- c(
  analog_review_flags = file.path(processed_dir, "analog_review_flags.tsv"),
  analog_review_flag_summary = file.path(processed_dir, "analog_review_flag_summary.tsv"),
  top_analog_activity_evidence = file.path(processed_dir, "top_analog_activity_evidence.tsv"),
  chembl_analog_activity_retrieved = file.path(processed_dir, "chembl_analog_activity_retrieved.tsv"),
  analog_ranking_component_scores = file.path(processed_dir, "analog_ranking_component_scores.tsv"),
  ranked_analog_candidates_all = file.path(processed_dir, "ranked_analog_candidates_all.tsv"),
  analog_discovery_effective_parameters = file.path(processed_dir, "analog_discovery_effective_parameters.tsv"),
  query_fingerprint_summary = file.path(processed_dir, "query_fingerprint_summary.tsv"),
  analog_local_similarity_summary = file.path(processed_dir, "analog_local_similarity_summary.tsv"),
  analog_ranking_summary = file.path(processed_dir, "analog_ranking_summary.tsv"),
  analog_clustering_summary = file.path(processed_dir, "analog_clustering_summary.tsv"),
  analog_evidence_summary_metrics = file.path(processed_dir, "analog_evidence_summary_metrics.tsv"),
  analog_plotting_summary = file.path(processed_dir, "analog_plotting_summary.tsv")
)

for (nm in names(required_files)) {
  if (!file.exists(required_files[[nm]])) {
    add_issue("ERROR", "required_file_available", nm, paste("Missing:", required_files[[nm]]))
  }
}

if (any(issues$severity == "ERROR")) {
  write_tsv(issues, file.path(processed_dir, "final_analog_report_issues.csv"))
  stop("Final analog report failed before reading inputs.", call. = FALSE)
}

query_df <- read_tsv(required_files[["standardized_query_structure"]])
analog_df <- read_tsv(required_files[["analog_evidence_summary"]])
cluster_rep_df <- read_tsv(required_files[["analog_cluster_representatives"]])
cluster_df <- read_tsv(required_files[["analog_cluster_summary"]])
property_df <- read_tsv(required_files[["analog_property_summary"]])
plot_manifest_df <- read_tsv(required_files[["analog_plot_manifest"]])
review_df <- read_tsv(optional_files[["analog_review_flags"]])
review_flag_summary_df <- read_tsv(optional_files[["analog_review_flag_summary"]])
activity_df <- read_tsv(optional_files[["top_analog_activity_evidence"]])
ranking_components_df <- read_tsv(optional_files[["analog_ranking_component_scores"]])
params_df <- read_tsv(optional_files[["analog_discovery_effective_parameters"]])

if (nrow(query_df) != 1) {
  add_issue("WARNING", "one_query_structure_row", required_files[["standardized_query_structure"]], paste("Expected 1 row; observed", nrow(query_df)))
}

if (nrow(analog_df) == 0) {
  add_issue("ERROR", "analog_evidence_summary_nonempty", required_files[["analog_evidence_summary"]], "No ranked analog evidence rows are available.")
}

required_analog_cols <- c(
  "analog_rank",
  "analog_candidate_id",
  "analog_composite_rank_score",
  "local_tanimoto_similarity",
  "cluster_id",
  "standardized_canonical_smiles"
)

missing_analog_cols <- setdiff(required_analog_cols, colnames(analog_df))
if (length(missing_analog_cols) > 0) {
  add_issue("ERROR", "analog_evidence_summary_columns", required_files[["analog_evidence_summary"]], paste("Missing columns:", paste(missing_analog_cols, collapse = "; ")))
}

if (any(issues$severity == "ERROR")) {
  write_tsv(issues, file.path(processed_dir, "final_analog_report_issues.csv"))
  stop("Final analog report failed after reading inputs.", call. = FALSE)
}

analog_df$analog_rank_num <- as_num(analog_df$analog_rank)
analog_df <- analog_df[order(analog_df$analog_rank_num, analog_df$analog_candidate_id), , drop = FALSE]

ranked_export <- select_existing(
  analog_df,
  c(
    "analog_rank",
    "analog_candidate_id",
    "analog_pref_name",
    "primary_chembl_id",
    "primary_pubchem_cid",
    "standardized_inchikey",
    "standardized_canonical_smiles",
    "analog_composite_rank_score",
    "local_tanimoto_similarity",
    "best_public_similarity_fraction",
    "analog_source_count",
    "analog_sources",
    "cluster_id",
    "cluster_member_role",
    "molecular_formula",
    "molecular_weight",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "qed",
    "chembl_activity_record_count",
    "preferred_activity_record_count",
    "standardized_potency_activity_count",
    "best_standard_potency_nM",
    "best_pchembl_value",
    "best_activity_type",
    "best_target_name",
    "best_assay_confidence_score",
    "activity_target_names",
    "mechanism_summary",
    "max_clinical_phase",
    "bioactivity_annotation_status",
    "activity_evidence_depth",
    "review_flags",
    "selection_rationale"
  )
)

write_csv(ranked_export, file.path(outputs_dir, "ranked_analogs.csv"))
write_csv(cluster_rep_df, file.path(outputs_dir, "analog_cluster_representatives.csv"))
write_csv(cluster_df, file.path(outputs_dir, "analog_cluster_summary.csv"))
write_csv(property_df, file.path(outputs_dir, "analog_property_summary.csv"))
write_csv(review_df, file.path(outputs_dir, "analog_review_flags.csv"))
write_csv(review_flag_summary_df, file.path(outputs_dir, "analog_review_flag_summary.csv"))
write_csv(activity_df, file.path(outputs_dir, "top_analog_activity_evidence.csv"))
write_csv(ranking_components_df, file.path(outputs_dir, "analog_ranking_component_scores.csv"))
write_csv(params_df, file.path(outputs_dir, "analog_discovery_parameters.csv"))

summary_paths <- c(
  query_fingerprint = optional_files[["query_fingerprint_summary"]],
  local_similarity = optional_files[["analog_local_similarity_summary"]],
  ranking = optional_files[["analog_ranking_summary"]],
  clustering = optional_files[["analog_clustering_summary"]],
  evidence = optional_files[["analog_evidence_summary_metrics"]],
  plotting = optional_files[["analog_plotting_summary"]]
)

summary_metrics <- lapply(summary_paths, read_metrics)

query_row <- if (nrow(query_df) > 0) query_df[1, , drop = FALSE] else data.frame(stringsAsFactors = FALSE)

query_summary <- select_existing(
  query_row,
  c(
    "query_id",
    "query_name",
    "query_input_type",
    "pubchem_cid",
    "chembl_id",
    "therapeutic_context",
    "structure_source",
    "standardization_status",
    "standardized_inchikey",
    "standardized_canonical_smiles"
  )
)

workflow_summary <- data.frame(
  metric = c(
    "query_name",
    "ranked_analogs",
    "cluster_representatives",
    "clusters",
    "review_flagged_analogs",
    "review_flag_categories",
    "preferred_activity_available_analogs",
    "standardized_activity_not_preferred_analogs",
    "top_activity_evidence_rows",
    "plots",
    "fingerprint_method",
    "fingerprint_bits",
    "local_similarity_threshold",
    "top_analog",
    "top_score",
    "top_local_tanimoto"
  ),
  value = c(
    if ("query_name" %in% colnames(query_row)) clean(query_row$query_name[1]) else "",
    nrow(analog_df),
    nrow(cluster_rep_df),
    nrow(cluster_df),
    nrow(review_df),
    nrow(review_flag_summary_df),
    metric_value(summary_metrics$evidence, "preferred_activity_available_analogs"),
    metric_value(summary_metrics$evidence, "standardized_activity_not_preferred_analogs"),
    nrow(activity_df),
    nrow(plot_manifest_df),
    metric_value(summary_metrics$query_fingerprint, "fingerprint_method"),
    metric_value(summary_metrics$query_fingerprint, "fingerprint_n_bits"),
    metric_value(summary_metrics$local_similarity, "local_similarity_threshold"),
    if (nrow(analog_df) > 0) clean(analog_df$analog_candidate_id[1]) else "",
    if ("analog_composite_rank_score" %in% colnames(analog_df) && nrow(analog_df) > 0) clean(analog_df$analog_composite_rank_score[1]) else "",
    if ("local_tanimoto_similarity" %in% colnames(analog_df) && nrow(analog_df) > 0) clean(analog_df$local_tanimoto_similarity[1]) else ""
  ),
  stringsAsFactors = FALSE
)

source_files <- c(required_files, optional_files)
source_manifest <- data.frame(
  label = names(source_files),
  path = unname(source_files),
  exists = file.exists(unname(source_files)),
  size_bytes = vapply(unname(source_files), file_size, character(1)),
  md5 = vapply(unname(source_files), file_md5, character(1)),
  role = c(rep("required", length(required_files)), rep("optional", length(optional_files))),
  stringsAsFactors = FALSE
)

output_manifest <- data.frame(
  label = c(
    "ranked_analogs",
    "analog_cluster_representatives",
    "analog_cluster_summary",
    "analog_property_summary",
    "analog_review_flags",
    "analog_review_flag_summary",
    "top_analog_activity_evidence",
    "analog_ranking_component_scores",
    "analog_discovery_parameters",
    "analog_discovery_plots_report",
    "analog_discovery_provenance",
    "final_report"
  ),
  path = c(
    file.path(outputs_dir, "ranked_analogs.csv"),
    file.path(outputs_dir, "analog_cluster_representatives.csv"),
    file.path(outputs_dir, "analog_cluster_summary.csv"),
    file.path(outputs_dir, "analog_property_summary.csv"),
    file.path(outputs_dir, "analog_review_flags.csv"),
    file.path(outputs_dir, "analog_review_flag_summary.csv"),
    file.path(outputs_dir, "top_analog_activity_evidence.csv"),
    file.path(outputs_dir, "analog_ranking_component_scores.csv"),
    file.path(outputs_dir, "analog_discovery_parameters.csv"),
    file.path(outputs_dir, "analog_discovery_plots_report.html"),
    file.path(outputs_dir, "analog_discovery_provenance.json"),
    file.path(outputs_dir, "report.html")
  ),
  description = c(
    "Main ranked analog table for review.",
    "One representative analog per cluster.",
    "Cluster-level chemical-space summary.",
    "Summary of molecular-property ranges among ranked analogs.",
    "Analog rows requiring review or caution.",
    "Counts and descriptions of review-flag categories.",
    "Top ChEMBL activity evidence attached to ranked analogs.",
    "Raw, normalized and weighted values used by the deterministic ranking rule.",
    "Validated workflow parameters used for this run.",
    "HTML index of generated plots.",
    "Machine-readable provenance and method summary for the analog discovery run.",
    "Final browsable report."
  ),
  stringsAsFactors = FALSE
)

plot_sections <- ""
if (nrow(plot_manifest_df) > 0 && "file" %in% colnames(plot_manifest_df)) {
  plot_sections <- paste(
    apply(plot_manifest_df, 1, function(row) {
      plot_file <- clean(row[["file"]])
      src <- if (grepl("^outputs/", plot_file)) sub("^outputs/", "", plot_file) else plot_file
      paste0(
        "<section>",
        "<h3>", html_escape(row[["plot_name"]]), "</h3>",
        "<p>", html_escape(row[["description"]]), "</p>",
        "<img src=\"", html_escape(src), "\" alt=\"", html_escape(row[["plot_name"]]), "\">",
        "</section>"
      )
    }),
    collapse = "\n"
  )
}

top_cols <- c(
  "analog_rank",
  "analog_candidate_id",
  "analog_pref_name",
  "analog_composite_rank_score",
  "local_tanimoto_similarity",
  "cluster_id",
  "chembl_activity_record_count",
  "preferred_activity_record_count",
  "activity_evidence_depth",
  "best_standard_potency_nM",
  "best_target_name",
  "review_flags"
)

rep_cols <- c(
  "cluster_id",
  "representative_candidate_id",
  "representative_pref_name",
  "analog_rank",
  "analog_composite_rank_score",
  "local_tanimoto_similarity",
  "cluster_size",
  "chembl_activity_record_count",
  "preferred_activity_record_count",
  "best_target_name",
  "review_flags"
)

html <- paste0(
  "<!doctype html>\n",
  "<html>\n",
  "<head>\n",
  "<meta charset=\"utf-8\">\n",
  "<title>Compound similarity and analog discovery report</title>\n",
  "<style>\n",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827;background:#ffffff}\n",
  "h1,h2,h3{color:#111827}\n",
  "table{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}\n",
  "th,td{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}\n",
  "th{background:#f3f4f6}\n",
  "code{background:#f3f4f6;padding:1px 4px}\n",
  "img{max-width:100%;height:auto;border:1px solid #e5e7eb;margin-top:8px}\n",
  "section{margin-top:24px}\n",
  ".note{background:#f9fafb;border:1px solid #e5e7eb;padding:12px;margin:16px 0}\n",
  "</style>\n",
  "</head>\n",
  "<body>\n",
  "<h1>Compound similarity and analog discovery report</h1>\n",
  "<p class=\"note\">This workflow resolves a query compound, searches public analog sources, standardizes structures, computes RDKit fingerprints, calculates local similarity, ranks analogs deterministically, clusters chemical space, retrieves ChEMBL bioactivity annotations, and summarizes review-ready analog evidence. Public records do not establish physical inventory.</p>\n",
  "<h2>Workflow summary</h2>\n",
  table_html(workflow_summary),
  "<h2>Query compound</h2>\n",
  table_html(query_summary),
  "<h2>Top ranked analogs</h2>\n",
  table_html(select_existing(analog_df, top_cols), max_rows = 25),
  "<h2>Review flag summary</h2>\n",
  table_html(review_flag_summary_df, max_rows = 50),
  "<h2>Cluster representatives</h2>\n",
  table_html(select_existing(cluster_rep_df, rep_cols), max_rows = 50),
  "<h2>Property summary</h2>\n",
  table_html(property_df, max_rows = 50),
  "<h2>Plots</h2>\n",
  plot_sections,
  "<h2>Output files</h2>\n",
  table_html(output_manifest),
  "<h2>Input and provenance files</h2>\n",
  table_html(source_manifest),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "\n</body>\n",
  "</html>\n"
)

writeLines(html, file.path(outputs_dir, "report.html"))

write_json_simple(
  list(
    status = ifelse(any(issues$severity == "ERROR"), "FAIL", ifelse(any(issues$severity == "WARNING"), "WARNING", "PASS")),
    node_version = node_version,
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    query = if (nrow(query_summary) > 0) as.list(query_summary[1, , drop = TRUE]) else list(),
    workflow_summary = as.list(setNames(workflow_summary$value, workflow_summary$metric)),
    source_manifest = source_manifest,
    method_notes = list(
      public_sources = "ChEMBL and PubChem candidate retrieval where available.",
      local_similarity = "RDKit fingerprints and local Tanimoto similarity; fingerprint parameters are recorded in query_fingerprint_summary.tsv.",
      ranking = "Deterministic weighted ranking from analog_ranking_rules_validated.tsv.",
      review_flags = "Review flags identify analogs needing manual interpretation because of weak preferred activity support, unusual target annotations, or property liabilities.",
      inventory_note = "A public compound record does not establish that the compound is present in a physical inventory."
    )
  ),
  file.path(outputs_dir, "analog_discovery_provenance.json")
)

output_manifest$exists <- file.exists(output_manifest$path)
output_manifest$size_bytes <- vapply(output_manifest$path, file_size, character(1))
output_manifest$md5 <- vapply(output_manifest$path, file_md5, character(1))

write_tsv(workflow_summary, file.path(processed_dir, "final_analog_report_summary.tsv"))
write_tsv(source_manifest, file.path(processed_dir, "final_analog_report_source_manifest.tsv"))
write_tsv(output_manifest, file.path(processed_dir, "final_analog_report_output_manifest.tsv"))
write_tsv(issues, file.path(processed_dir, "final_analog_report_issues.csv"))
write_tsv(output_manifest, file.path(outputs_dir, "analog_discovery_output_manifest.tsv"))

write_json_simple(
  list(
    status = ifelse(any(issues$severity == "ERROR"), "FAIL", ifelse(any(issues$severity == "WARNING"), "WARNING", "PASS")),
    node_version = node_version,
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    query = if (nrow(query_summary) > 0) as.list(query_summary[1, , drop = TRUE]) else list(),
    workflow_summary = as.list(setNames(workflow_summary$value, workflow_summary$metric)),
    source_manifest = source_manifest,
    output_manifest = output_manifest,
    method_notes = list(
      public_sources = "ChEMBL and PubChem candidate retrieval where available.",
      local_similarity = "RDKit fingerprints and local Tanimoto similarity; fingerprint parameters are recorded in query_fingerprint_summary.tsv.",
      ranking = "Deterministic weighted ranking from analog_ranking_rules_validated.tsv.",
      review_flags = "Review flags identify analogs needing manual interpretation because of weak preferred activity support, unusual target annotations, or property liabilities.",
      inventory_note = "A public compound record does not establish that the compound is present in a physical inventory."
    )
  ),
  file.path(processed_dir, "final_analog_report_provenance.json")
)

error_count <- sum(issues$severity == "ERROR")
warning_count <- sum(issues$severity == "WARNING")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

message("Final analog discovery report written to: outputs/report.html")
message("Status: ", status)
message("Ranked analogs: ", nrow(analog_df))
message("Cluster representatives: ", nrow(cluster_rep_df))
message("Clusters: ", nrow(cluster_df))
message("Review flag categories: ", nrow(review_flag_summary_df))
message("Top activity evidence rows: ", nrow(activity_df))
message("Tracked outputs: ", nrow(output_manifest))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Final analog discovery report failed. See data/processed/final_analog_report_issues.csv", call. = FALSE)
}