#!/usr/bin/env Rscript
# language: R

node_version <- "final_target_to_compound_report_v1.1"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      stringsAsFactors = FALSE
    )
  )
}

read_tsv <- function(path, required = FALSE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "Required input file is missing.", path)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  tryCatch(
    read.delim(
      path,
      sep = "\t",
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) {
      add_issue(
        if (required) "ERROR" else "WARNING",
        "Could not read input file.",
        paste(path, conditionMessage(e))
      )
      data.frame(stringsAsFactors = FALSE)
    }
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

clip_text <- function(x, max_chars = 150) {
  x <- clean(x)
  too_long <- nchar(x) > max_chars
  x[too_long] <- paste0(substr(x[too_long], 1, max_chars - 3), "...")
  x
}

first_value <- function(df, col, default = "") {
  if (!col %in% colnames(df) || nrow(df) == 0) {
    return(default)
  }
  value <- clean(df[[col]][1])
  if (length(value) == 0 || value == "") {
    return(default)
  }
  value
}

has_cols <- function(df, cols) {
  all(cols %in% colnames(df))
}

require_cols <- function(df, cols, label) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    add_issue(
      "ERROR",
      paste("Required columns missing from", label),
      paste(missing, collapse = ";")
    )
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
    return(NA_real_)
  }
  file.info(path)$size
}

copy_tsv_to_csv <- function(source_path, output_name, required = FALSE) {
  df <- read_tsv(source_path, required = required)
  output_path <- file.path(outputs_dir, output_name)

  if (length(colnames(df)) == 0) {
    if (required) {
      add_issue("ERROR", "Required table could not be exported.", source_path)
    }
    return(output_path)
  }

  write.csv(df, output_path, row.names = FALSE, na = "")
  output_path
}

df_to_html <- function(df, columns = NULL, max_rows = 25, max_chars = 150) {
  if (nrow(df) == 0 || length(colnames(df)) == 0) {
    return("<p>No rows available.</p>")
  }

  if (!is.null(columns)) {
    keep <- intersect(columns, colnames(df))
    if (length(keep) == 0) {
      return("<p>No requested columns available.</p>")
    }
    df <- df[, keep, drop = FALSE]
  }

  df <- df[seq_len(min(nrow(df), max_rows)), , drop = FALSE]

  header <- paste0(
    "<tr>",
    paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""),
    "</tr>"
  )

  rows <- apply(df, 1, function(row) {
    paste0(
      "<tr>",
      paste0("<td>", html_escape(clip_text(row, max_chars)), "</td>", collapse = ""),
      "</tr>"
    )
  })

  paste0(
    "<table>",
    header,
    paste(rows, collapse = "\n"),
    "</table>"
  )
}

target_query <- read_tsv(file.path(processed_dir, "target_query_validated.tsv"), required = TRUE)
resolved_target <- read_tsv(file.path(processed_dir, "resolved_target.tsv"), required = TRUE)
target_metadata <- read_tsv(file.path(processed_dir, "chembl_target_metadata.tsv"), required = FALSE)
target_components <- read_tsv(file.path(processed_dir, "chembl_target_components.tsv"), required = FALSE)

ranked <- read_tsv(file.path(processed_dir, "ranked_test_compounds.tsv"), required = TRUE)
ranked_all <- read_tsv(file.path(processed_dir, "ranked_test_compounds_all.tsv"), required = FALSE)
ranking_components <- read_tsv(file.path(processed_dir, "compound_ranking_component_scores.tsv"), required = TRUE)
structures <- read_tsv(file.path(processed_dir, "compound_structures_properties.tsv"), required = TRUE)
assay_context <- read_tsv(file.path(processed_dir, "compound_assay_context_summary.tsv"), required = TRUE)
selectivity <- read_tsv(file.path(processed_dir, "compound_selectivity_summary.tsv"), required = TRUE)
evidence_gaps <- read_tsv(file.path(processed_dir, "compound_evidence_gaps.tsv"), required = TRUE)
gap_summary <- read_tsv(file.path(processed_dir, "compound_evidence_gap_summary.tsv"), required = TRUE)
manual_review <- read_tsv(file.path(processed_dir, "compound_manual_review_queue.tsv"), required = TRUE)
plot_manifest <- read_tsv(file.path(processed_dir, "target_compound_plot_manifest.tsv"), required = FALSE)

require_cols(
  ranked,
  c(
    "compound_rank",
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "canonical_smiles",
    "target_chembl_id",
    "target_pref_name",
    "best_potency_for_ranking_nM",
    "best_filtered_standard_type",
    "target_confidence_for_ranking",
    "assay_relevance_for_ranking",
    "mechanism_match_class",
    "selectivity_label",
    "composite_rank_score",
    "review_flags",
    "selection_rationale"
  ),
  "ranked_test_compounds.tsv"
)

require_cols(
  gap_summary,
  c("evidence_gap", "compound_count", "description"),
  "compound_evidence_gap_summary.tsv"
)

if (has_cols(evidence_gaps, c("evidence_gap", "severity", "description"))) {
  evidence_gap_mode <- "long_gap_records"
} else if (has_cols(evidence_gaps, c("evidence_gaps", "evidence_gap_severity", "evidence_gap_explanation"))) {
  evidence_gap_mode <- "compound_level_gap_summary"
} else {
  evidence_gap_mode <- "unknown"
  add_issue(
    "ERROR",
    "Evidence-gap table has an unsupported schema.",
    paste(colnames(evidence_gaps), collapse = ";")
  )
}

if (nrow(ranked) == 0) {
  add_issue("ERROR", "No ranked compounds are available.", "ranked_test_compounds.tsv has zero rows.")
}

if ("compound_rank" %in% colnames(ranked)) {
  ranked$compound_rank_num <- num(ranked$compound_rank)
  ranked <- ranked[order(ranked$compound_rank_num, na.last = TRUE), , drop = FALSE]
}

target_name <- first_value(target_query, "target_identifier", first_value(resolved_target, "target_identifier", "not_stated"))
species <- first_value(target_query, "species", first_value(resolved_target, "requested_species", "not_stated"))
desired_mechanism <- first_value(target_query, "desired_mechanism", first_value(resolved_target, "desired_mechanism", "not_stated"))
selected_target_id <- first_value(resolved_target, "target_chembl_id", first_value(ranked, "target_chembl_id", "not_stated"))
selected_target_name <- first_value(resolved_target, "pref_name", first_value(ranked, "target_pref_name", "not_stated"))

shortlist_count <- nrow(ranked)
all_ranked_count <- nrow(ranked_all)
manual_review_count <- nrow(manual_review)

unknown_selectivity_count <- if ("selectivity_label" %in% colnames(ranked)) {
  sum(clean(ranked$selectivity_label) == "unknown_selectivity")
} else {
  0
}

potent_offtarget_count <- if ("selectivity_label" %in% colnames(ranked)) {
  sum(clean(ranked$selectivity_label) == "potent_offtarget_detected")
} else {
  0
}

missing_mechanism_count <- if ("mechanism_match_class" %in% colnames(ranked)) {
  sum(clean(ranked$mechanism_match_class) == "missing_mechanism")
} else {
  0
}

top_compound <- first_value(ranked, "molecule_chembl_id", "not_stated")
top_compound_name <- first_value(ranked, "compound_pref_name", top_compound)
top_score <- first_value(ranked, "composite_rank_score", "not_stated")

copy_tsv_to_csv(file.path(processed_dir, "ranked_test_compounds.tsv"), "target_compound_shortlist.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "ranked_test_compounds.tsv"), "ranked_test_compounds.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "ranked_test_compounds_all.tsv"), "ranked_test_compounds_all.csv", required = FALSE)
copy_tsv_to_csv(file.path(processed_dir, "compound_structures_properties.tsv"), "compound_structures_properties.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_assay_context_summary.tsv"), "compound_assay_context_summary.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_selectivity_summary.tsv"), "compound_selectivity_summary.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_ranking_component_scores.tsv"), "compound_ranking_component_scores.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_evidence_gaps.tsv"), "compound_evidence_gaps.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_evidence_gap_summary.tsv"), "compound_evidence_gap_summary.csv", required = TRUE)
copy_tsv_to_csv(file.path(processed_dir, "compound_manual_review_queue.tsv"), "compound_manual_review_queue.csv", required = TRUE)

provenance <- list(
  node_version = node_version,
  generated_at = as.character(Sys.time()),
  target_query = list(
    target_identifier = target_name,
    species = species,
    desired_mechanism = desired_mechanism,
    selected_chembl_target_id = selected_target_id,
    selected_target_name = selected_target_name
  ),
  workflow_summary = list(
    shortlist_compounds = shortlist_count,
    all_ranked_candidate_compounds = all_ranked_count,
    manual_review_compounds = manual_review_count,
    unknown_selectivity_compounds = unknown_selectivity_count,
    potent_offtarget_detected_compounds = potent_offtarget_count,
    missing_mechanism_compounds = missing_mechanism_count,
    evidence_gap_schema = evidence_gap_mode
  ),
  data_sources = list(
    chembl = "ChEMBL target, compound, assay, activity, mechanism, and off-target activity records retrieved by upstream nodes.",
    pubchem = "PubChem structure/property retrieval used only where upstream nodes needed missing public structure annotations.",
    local_compute = "Assay filtering, potency harmonization, mechanism compatibility, selectivity labeling, evidence-gap labeling, and compound ranking were computed by code."
  ),
  ranking_principle = "Candidate compounds are ranked by configured evidence rules using potency, target confidence, assay relevance, mechanism match, evidence depth, selectivity support, and property penalties.",
  caveats = c(
    "A public compound record does not prove the compound exists in the user's physical inventory.",
    "unknown_selectivity means no suitable off-target measurements were retrieved; it is not evidence of selectivity.",
    "potent_offtarget_detected is an evidence gap requiring review before experimental use.",
    "missing_mechanism means ChEMBL activity exists but no curated mechanism annotation was available for that compound."
  ),
  key_input_files = c(
    "input/target_query.tsv",
    "input/activity_filters.tsv",
    "input/mechanism_terms.tsv",
    "input/selectivity_settings.tsv",
    "input/ranking_rules.tsv",
    "input/report_settings.tsv"
  ),
  key_processed_files = c(
    "data/processed/resolved_target.tsv",
    "data/processed/target_activities_filtered.tsv",
    "data/processed/deduplicated_target_compounds.tsv",
    "data/processed/compound_structures_properties.tsv",
    "data/processed/compound_selectivity_summary.tsv",
    "data/processed/ranked_test_compounds.tsv",
    "data/processed/compound_evidence_gaps.tsv",
    "data/processed/compound_manual_review_queue.tsv"
  )
)

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    provenance,
    path = file.path(outputs_dir, "target_compound_provenance.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
} else {
  add_issue("ERROR", "jsonlite is not available.", "Required provenance JSON could not be written.")
}

top_table <- df_to_html(
  ranked,
  columns = c(
    "compound_rank",
    "molecule_chembl_id",
    "compound_pref_name",
    "best_potency_for_ranking_nM",
    "best_filtered_standard_type",
    "target_confidence_for_ranking",
    "assay_relevance_for_ranking",
    "mechanism_match_class",
    "selectivity_label",
    "composite_rank_score",
    "review_flags",
    "selection_rationale"
  ),
  max_rows = 25,
  max_chars = 150
)

gap_table <- df_to_html(
  gap_summary,
  columns = c("evidence_gap", "compound_count", "description"),
  max_rows = 50,
  max_chars = 220
)

review_cols <- if (has_cols(manual_review, c("evidence_gaps", "evidence_gap_severity", "evidence_gap_explanation"))) {
  c(
    "compound_rank",
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "evidence_gap_severity",
    "evidence_gaps",
    "evidence_gap_explanation",
    "review_recommendation"
  )
} else {
  c(
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "evidence_gap",
    "severity",
    "description",
    "recommended_review_action"
  )
}

review_table <- df_to_html(
  manual_review,
  columns = review_cols,
  max_rows = 50,
  max_chars = 180
)

plot_cards <- ""
if (nrow(plot_manifest) > 0 && all(c("file", "title", "status") %in% colnames(plot_manifest))) {
  plot_rows <- plot_manifest[clean(plot_manifest$status) == "PASS", , drop = FALSE]
  if (nrow(plot_rows) > 0) {
    plot_cards <- paste(
      apply(plot_rows, 1, function(row) {
        plot_path <- clean(row[["file"]])
        rel <- sub(paste0("^", outputs_dir, "/"), "", gsub("\\\\", "/", plot_path))
        paste0(
          "<section class=\"plot-card\">",
          "<h3>", html_escape(row[["title"]]), "</h3>",
          "<a href=\"", html_escape(rel), "\"><img src=\"", html_escape(rel), "\" alt=\"", html_escape(row[["title"]]), "\"></a>",
          "</section>"
        )
      }),
      collapse = "\n"
    )
  }
}

if (plot_cards == "") {
  plot_cards <- "<p>No plots available.</p>"
}

download_links <- paste0(
  "<ul>",
  "<li><a href=\"target_compound_shortlist.csv\">target_compound_shortlist.csv</a></li>",
  "<li><a href=\"ranked_test_compounds.csv\">ranked_test_compounds.csv</a></li>",
  "<li><a href=\"ranked_test_compounds_all.csv\">ranked_test_compounds_all.csv</a></li>",
  "<li><a href=\"compound_structures_properties.csv\">compound_structures_properties.csv</a></li>",
  "<li><a href=\"compound_assay_context_summary.csv\">compound_assay_context_summary.csv</a></li>",
  "<li><a href=\"compound_selectivity_summary.csv\">compound_selectivity_summary.csv</a></li>",
  "<li><a href=\"compound_ranking_component_scores.csv\">compound_ranking_component_scores.csv</a></li>",
  "<li><a href=\"compound_evidence_gaps.csv\">compound_evidence_gaps.csv</a></li>",
  "<li><a href=\"compound_evidence_gap_summary.csv\">compound_evidence_gap_summary.csv</a></li>",
  "<li><a href=\"compound_manual_review_queue.csv\">compound_manual_review_queue.csv</a></li>",
  "<li><a href=\"target_compound_provenance.json\">target_compound_provenance.json</a></li>",
  "<li><a href=\"target_compound_output_manifest.tsv\">target_compound_output_manifest.tsv</a></li>",
  "</ul>"
)

summary_cards <- paste0(
  "<div class=\"cards\">",
  "<div><strong>Target</strong><span>", html_escape(target_name), "</span></div>",
  "<div><strong>Species</strong><span>", html_escape(species), "</span></div>",
  "<div><strong>Desired mechanism</strong><span>", html_escape(desired_mechanism), "</span></div>",
  "<div><strong>Selected ChEMBL target</strong><span>", html_escape(selected_target_id), "</span></div>",
  "<div><strong>Shortlist compounds</strong><span>", shortlist_count, "</span></div>",
  "<div><strong>Top compound</strong><span>", html_escape(top_compound_name), "</span></div>",
  "<div><strong>Top score</strong><span>", html_escape(top_score), "</span></div>",
  "<div><strong>Manual review compounds</strong><span>", manual_review_count, "</span></div>",
  "</div>"
)

caveat_html <- paste0(
  "<ul>",
  "<li>A public compound record does not prove the compound exists in the user's physical inventory.</li>",
  "<li><code>unknown_selectivity</code> means no suitable off-target measurements were retrieved; it is not evidence of selectivity.</li>",
  "<li><code>potent_offtarget_detected</code> means review the off-target activity context before experimental use.</li>",
  "<li><code>missing_mechanism</code> means target activity exists but no curated ChEMBL mechanism annotation was available.</li>",
  "</ul>"
)

status_pre_manifest <- if (any(issues$severity == "ERROR")) "FAIL" else if (any(issues$severity == "WARNING")) "WARNING" else "PASS"

issue_table <- function() {
  if (nrow(issues) == 0) {
    return("<p>No final-report issues.</p>")
  }
  df_to_html(issues, columns = c("severity", "issue", "detail"), max_rows = 80, max_chars = 220)
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Target-to-compound identification report</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin:0 0 8px 0;}h2{margin-top:34px;border-bottom:1px solid #ddd;padding-bottom:6px;}h3{margin-top:18px;}",
  ".status{font-size:18px;margin:8px 0 20px 0;}",
  ".cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin:18px 0 24px 0;}",
  ".cards div{border:1px solid #ddd;padding:12px;background:#fafafa;}",
  ".cards strong{display:block;font-size:12px;text-transform:uppercase;color:#555;margin-bottom:4px;}",
  ".cards span{font-size:16px;}",
  "table{border-collapse:collapse;width:100%;font-size:12px;margin:12px 0 22px 0;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}",
  "code{font-size:12px;background:#f7f7f7;padding:1px 3px;}",
  ".plot-card{margin:20px 0 30px 0;padding-bottom:18px;border-bottom:1px solid #ddd;}",
  ".plot-card img{max-width:100%;border:1px solid #ddd;background:white;}",
  ".note{background:#fff8e6;border:1px solid #e8cf83;padding:12px;margin:16px 0;}",
  "a{color:#0645ad;text-decoration:none;}a:hover{text-decoration:underline;}",
  "</style></head><body>\n",
  "<h1>Target-to-compound identification report</h1>\n",
  "<p class=\"status\">Status: <strong>", html_escape(status_pre_manifest), "</strong></p>\n",
  summary_cards,
  "<div class=\"note\"><strong>Interpretation caveats</strong>", caveat_html, "</div>",
  "<h2>Shortlisted Candidate Compounds</h2>\n",
  top_table,
  "<h2>Evidence Gap Summary</h2>\n",
  gap_table,
  "<h2>Manual Review Queue</h2>\n",
  review_table,
  "<h2>Plots</h2>\n",
  plot_cards,
  "<h2>Machine-readable Outputs</h2>\n",
  download_links,
  "<h2>Final Report Issues</h2>\n",
  issue_table(),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "report.html"))

tracked_specs <- data.frame(
  label = c(
    "final_report",
    "target_compound_shortlist",
    "ranked_test_compounds",
    "ranked_test_compounds_all",
    "compound_structures_properties",
    "compound_assay_context_summary",
    "compound_selectivity_summary",
    "compound_ranking_component_scores",
    "compound_evidence_gaps",
    "compound_evidence_gap_summary",
    "compound_manual_review_queue",
    "target_compound_plots_report",
    "target_compound_provenance",
    "target_compound_output_manifest"
  ),
  path = c(
    file.path(outputs_dir, "report.html"),
    file.path(outputs_dir, "target_compound_shortlist.csv"),
    file.path(outputs_dir, "ranked_test_compounds.csv"),
    file.path(outputs_dir, "ranked_test_compounds_all.csv"),
    file.path(outputs_dir, "compound_structures_properties.csv"),
    file.path(outputs_dir, "compound_assay_context_summary.csv"),
    file.path(outputs_dir, "compound_selectivity_summary.csv"),
    file.path(outputs_dir, "compound_ranking_component_scores.csv"),
    file.path(outputs_dir, "compound_evidence_gaps.csv"),
    file.path(outputs_dir, "compound_evidence_gap_summary.csv"),
    file.path(outputs_dir, "compound_manual_review_queue.csv"),
    file.path(outputs_dir, "target_compound_plots_report.html"),
    file.path(outputs_dir, "target_compound_provenance.json"),
    file.path(outputs_dir, "target_compound_output_manifest.tsv")
  ),
  required = c(
    TRUE,
    TRUE, TRUE, FALSE,
    TRUE, TRUE, TRUE, TRUE,
    TRUE, TRUE, TRUE,
    FALSE,
    TRUE, TRUE
  ),
  role = c(
    "human_readable_final_report",
    "primary_compound_shortlist",
    "primary_compound_shortlist_alias",
    "all_ranked_candidate_compounds",
    "compound_structures_and_properties",
    "assay_context_summary",
    "selectivity_summary",
    "ranking_component_scores",
    "compound_level_evidence_gaps",
    "evidence_gap_counts",
    "manual_review_queue",
    "plot_index",
    "data_provenance",
    "output_manifest"
  ),
  stringsAsFactors = FALSE
)

if (nrow(plot_manifest) > 0 && "file" %in% colnames(plot_manifest)) {
  plot_files <- unique(clean(plot_manifest$file))
  plot_files <- plot_files[plot_files != ""]
  if (length(plot_files) > 0) {
    tracked_specs <- rbind(
      tracked_specs,
      data.frame(
        label = paste0("plot_", seq_along(plot_files)),
        path = plot_files,
        required = FALSE,
        role = "plot",
        stringsAsFactors = FALSE
      )
    )
  }
}

manifest <- data.frame(
  label = tracked_specs$label,
  path = tracked_specs$path,
  role = tracked_specs$role,
  required = tracked_specs$required,
  exists = file.exists(tracked_specs$path),
  size_bytes = vapply(tracked_specs$path, file_size, numeric(1)),
  md5 = vapply(tracked_specs$path, file_md5, character(1)),
  stringsAsFactors = FALSE
)

write.table(
  manifest,
  file = file.path(outputs_dir, "target_compound_output_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

manifest <- data.frame(
  label = tracked_specs$label,
  path = tracked_specs$path,
  role = tracked_specs$role,
  required = tracked_specs$required,
  exists = file.exists(tracked_specs$path),
  size_bytes = vapply(tracked_specs$path, file_size, numeric(1)),
  md5 = vapply(tracked_specs$path, file_md5, character(1)),
  stringsAsFactors = FALSE
)

write.table(
  manifest,
  file = file.path(outputs_dir, "target_compound_output_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  manifest,
  file = file.path(processed_dir, "target_compound_output_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

missing_required <- manifest[manifest$required & !manifest$exists, , drop = FALSE]
if (nrow(missing_required) > 0) {
  add_issue(
    "ERROR",
    "Required final output file is missing.",
    paste(missing_required$path, collapse = ";")
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

write.table(
  issues,
  file = file.path(processed_dir, "final_target_compound_report_issues.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary <- data.frame(
  metric = c(
    "node_version",
    "status",
    "target",
    "species",
    "desired_mechanism",
    "selected_chembl_target_id",
    "shortlist_compounds",
    "all_ranked_candidate_compounds",
    "manual_review_compounds",
    "unknown_selectivity_compounds",
    "potent_offtarget_detected_compounds",
    "missing_mechanism_compounds",
    "tracked_outputs",
    "required_outputs_missing",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    target_name,
    species,
    desired_mechanism,
    selected_target_id,
    shortlist_count,
    all_ranked_count,
    manual_review_count,
    unknown_selectivity_count,
    potent_offtarget_count,
    missing_mechanism_count,
    nrow(manifest),
    sum(manifest$required & !manifest$exists),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary,
  file = file.path(processed_dir, "final_target_compound_report_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      target = target_name,
      species = species,
      desired_mechanism = desired_mechanism,
      selected_chembl_target_id = selected_target_id,
      selected_target_name = selected_target_name,
      shortlist_compounds = shortlist_count,
      all_ranked_candidate_compounds = all_ranked_count,
      manual_review_compounds = manual_review_count,
      unknown_selectivity_compounds = unknown_selectivity_count,
      potent_offtarget_detected_compounds = potent_offtarget_count,
      missing_mechanism_compounds = missing_mechanism_count,
      tracked_outputs = nrow(manifest),
      required_outputs_missing = sum(manifest$required & !manifest$exists),
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "final_target_compound_report_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

message("Final target-to-compound report written to: ", file.path(outputs_dir, "report.html"))
message("Status: ", status)
message("Target: ", target_name)
message("Selected ChEMBL target: ", selected_target_id)
message("Shortlist compounds: ", shortlist_count)
message("Manual-review compounds: ", manual_review_count)
message("Tracked outputs: ", nrow(manifest))
message("Required outputs missing: ", sum(manifest$required & !manifest$exists))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Final target-to-compound report failed. See data/processed/final_target_compound_report_issues.tsv", call. = FALSE)
}