#!/usr/bin/env Rscript
# language: R

node_version <- "filter_assay_context_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cached_dir <- "data/cached/chembl"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cached_dir, recursive = TRUE, showWarnings = FALSE)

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

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na", "inf", "-inf")
}

as_num <- function(x) {
  suppressWarnings(as.numeric(clean(x)))
}

number_string <- function(x, digits = 6) {
  if (length(x) == 0 || is.na(x) || is.infinite(x)) {
    return("")
  }
  sprintf(paste0("%.", digits, "f"), as.numeric(x))
}

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  df <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(df) <- clean(colnames(df))
  for (col in colnames(df)) {
    df[[col]] <- clean(df[[col]])
  }

  df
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
    writeLines("{\"jsonlite_available\":false}", path)
  }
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

require_columns <- function(df, required_cols, label) {
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    add_issue(
      "ERROR",
      "required_columns_available",
      label,
      paste("Missing columns:", paste(missing_cols, collapse = "; "))
    )
  }
}

split_values <- function(x) {
  value <- clean(x)
  if (is_blank(value)) {
    return(character())
  }
  value <- gsub("[;,|]", "\n", value)
  values <- trimws(unlist(strsplit(value, "\n", fixed = TRUE)))
  values[values != ""]
}

filter_values <- function(filters, field_name) {
  rows <- filters[filters$field == field_name, , drop = FALSE]
  if (nrow(rows) == 0) {
    return(character())
  }
  unique(unlist(lapply(rows$value, split_values)))
}

filter_threshold <- function(filters, field_name) {
  rows <- filters[filters$field == field_name, , drop = FALSE]
  if (nrow(rows) == 0) {
    return(NA_real_)
  }
  as_num(rows$value[1])
}

pass_in_filter <- function(value, allowed) {
  if (length(allowed) == 0) {
    return(TRUE)
  }
  clean(value) %in% allowed
}

first_nonblank <- function(x) {
  values <- clean(x[!is_blank(x)])
  if (length(values) == 0) {
    return("")
  }
  values[1]
}

unique_join <- function(x, sep = ";") {
  values <- unique(clean(x[!is_blank(x)]))
  paste(values, collapse = sep)
}

activity_path <- file.path(processed_dir, "target_activities_raw.tsv")
compound_path <- file.path(processed_dir, "compound_structures_properties.tsv")
filters_path <- file.path(processed_dir, "activity_filters_validated.tsv")

if (!file.exists(activity_path)) {
  add_issue("ERROR", "target_activities_available", activity_path, "Run Retrieve Target Activities and Assays before this node.")
}

if (!file.exists(compound_path)) {
  add_issue("ERROR", "compound_structures_properties_available", compound_path, "Run Retrieve Compound Structures and Properties before this node.")
}

if (!file.exists(filters_path)) {
  add_issue("ERROR", "activity_filters_available", filters_path, "Run Validate Target-to-compound Inputs before this node.")
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "assay_context_filter_issues.csv"))
  stop("Assay context filtering failed before reading inputs.", call. = FALSE)
}

activity <- read_tsv(activity_path)
compounds <- read_tsv(compound_path)
filters <- read_tsv(filters_path)

require_columns(
  activity,
  c(
    "molecule_chembl_id",
    "activity_id",
    "target_organism",
    "assay_type",
    "target_confidence_score",
    "standard_type",
    "standard_relation",
    "standard_units",
    "standard_value_nM",
    "pchembl_value",
    "document_chembl_id"
  ),
  "target_activities_raw"
)

require_columns(
  compounds,
  c(
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "canonical_smiles",
    "best_standard_potency_nM",
    "mechanism_match_class",
    "mechanism_match_score"
  ),
  "compound_structures_properties"
)

require_columns(
  filters,
  c("filter_name", "field", "operator", "value", "required", "description"),
  "activity_filters"
)

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "assay_context_filter_issues.csv"))
  stop("Assay context filtering failed after reading inputs.", call. = FALSE)
}

candidate_ids <- unique(compounds$molecule_chembl_id)
activity <- activity[activity$molecule_chembl_id %in% candidate_ids, , drop = FALSE]

allowed_units <- filter_values(filters, "standard_units")
allowed_types <- filter_values(filters, "standard_type")
allowed_relations <- filter_values(filters, "standard_relation")
allowed_organisms <- filter_values(filters, "target_organism")
allowed_assay_types <- filter_values(filters, "assay_type")
target_conf_min <- filter_threshold(filters, "target_confidence_score")
assay_conf_min <- filter_threshold(filters, "assay_confidence_score")
potency_max <- filter_threshold(filters, "standard_value_nM")

activity$standard_value_nM_num <- as_num(activity$standard_value_nM)
activity$pchembl_value_num <- as_num(activity$pchembl_value)
activity$target_confidence_score_num <- as_num(activity$target_confidence_score)
activity$assay_confidence_score_num <- as_num(activity$assay_confidence_score)

activity$passes_standard_units <- vapply(activity$standard_units, pass_in_filter, logical(1), allowed = allowed_units)
activity$passes_standard_type <- vapply(activity$standard_type, pass_in_filter, logical(1), allowed = allowed_types)
activity$passes_standard_relation <- vapply(activity$standard_relation, pass_in_filter, logical(1), allowed = allowed_relations)
activity$passes_target_organism <- vapply(activity$target_organism, pass_in_filter, logical(1), allowed = allowed_organisms)
activity$passes_assay_type <- vapply(activity$assay_type, pass_in_filter, logical(1), allowed = allowed_assay_types)

activity$passes_target_confidence <- if (is.na(target_conf_min)) {
  TRUE
} else {
  !is.na(activity$target_confidence_score_num) & activity$target_confidence_score_num >= target_conf_min
}

activity$passes_assay_confidence <- if (is.na(assay_conf_min)) {
  TRUE
} else {
  !is.na(activity$assay_confidence_score_num) & activity$assay_confidence_score_num >= assay_conf_min
}

activity$passes_potency_limit <- if (is.na(potency_max)) {
  TRUE
} else {
  !is.na(activity$standard_value_nM_num) & activity$standard_value_nM_num <= potency_max
}

pass_cols <- c(
  "passes_standard_units",
  "passes_standard_type",
  "passes_standard_relation",
  "passes_target_organism",
  "passes_assay_type",
  "passes_target_confidence",
  "passes_assay_confidence",
  "passes_potency_limit"
)

activity$assay_relevance_score <- rowMeans(activity[, pass_cols, drop = FALSE])
activity$passes_all_activity_filters <- apply(activity[, pass_cols, drop = FALSE], 1, all)

activity$filter_failure_reasons <- apply(activity[, pass_cols, drop = FALSE], 1, function(row) {
  failed <- names(row)[!as.logical(row)]
  failed <- gsub("^passes_", "", failed)
  paste(failed, collapse = ";")
})

filtered <- activity[activity$passes_all_activity_filters, , drop = FALSE]

filtered <- filtered[
  order(
    filtered$molecule_chembl_id,
    ifelse(is.na(filtered$standard_value_nM_num), Inf, filtered$standard_value_nM_num),
    ifelse(is.na(filtered$pchembl_value_num), Inf, -filtered$pchembl_value_num),
    filtered$activity_id
  ),
  ,
  drop = FALSE
]

activity_summary_rows <- list()
for (molecule_id in candidate_ids) {
  rows <- activity[activity$molecule_chembl_id == molecule_id, , drop = FALSE]
  keep <- filtered[filtered$molecule_chembl_id == molecule_id, , drop = FALSE]
  compound <- compounds[compounds$molecule_chembl_id == molecule_id, , drop = FALSE]
  compound <- compound[1, , drop = FALSE]

  best <- if (nrow(keep) > 0) keep[1, , drop = FALSE] else if (nrow(rows) > 0) rows[order(ifelse(is.na(rows$standard_value_nM_num), Inf, rows$standard_value_nM_num)), , drop = FALSE][1, , drop = FALSE] else data.frame(stringsAsFactors = FALSE)

  activity_summary_rows[[length(activity_summary_rows) + 1]] <- data.frame(
    compound_candidate_id = first_nonblank(compound$compound_candidate_id),
    molecule_chembl_id = molecule_id,
    compound_pref_name = first_nonblank(compound$compound_pref_name),
    raw_activity_record_count = nrow(rows),
    filtered_activity_record_count = nrow(keep),
    assay_relevance_score = if (nrow(rows) > 0) number_string(max(rows$assay_relevance_score, na.rm = TRUE)) else "0.000000",
    mean_assay_relevance_score = if (nrow(rows) > 0) number_string(mean(rows$assay_relevance_score, na.rm = TRUE)) else "0.000000",
    best_filtered_activity_id = if (nrow(keep) > 0) clean(best$activity_id[1]) else "",
    best_filtered_assay_chembl_id = if (nrow(keep) > 0) clean(best$assay_chembl_id[1]) else "",
    best_filtered_standard_type = if (nrow(keep) > 0) clean(best$standard_type[1]) else "",
    best_filtered_standard_relation = if (nrow(keep) > 0) clean(best$standard_relation[1]) else "",
    best_filtered_potency_nM = if (nrow(keep) > 0) clean(best$standard_value_nM[1]) else "",
    best_filtered_pchembl_value = if (nrow(keep) > 0) clean(best$pchembl_value[1]) else "",
    best_filtered_target_confidence_score = if (nrow(keep) > 0) clean(best$target_confidence_score[1]) else "",
    best_filtered_assay_confidence_score = if (nrow(keep) > 0) clean(best$assay_confidence_score[1]) else "",
    activity_filter_status = if (nrow(keep) > 0) "passes_filters" else "no_activity_record_passing_filters",
    top_filter_failure_reasons = if (nrow(keep) == 0 && nrow(rows) > 0) unique_join(rows$filter_failure_reasons, sep = " | ") else "",
    stringsAsFactors = FALSE
  )
}

activity_summary <- do.call(rbind, activity_summary_rows)

filtered_output_cols <- c(
  "molecule_chembl_id",
  "activity_id",
  "assay_chembl_id",
  "assay_type",
  "assay_description",
  "assay_confidence_score",
  "assay_confidence_description",
  "target_chembl_id",
  "target_pref_name",
  "target_organism",
  "target_confidence_score",
  "standard_type",
  "standard_relation",
  "standard_value",
  "standard_units",
  "standard_value_nM",
  "pchembl_value",
  "activity_comment",
  "data_validity_comment",
  "document_chembl_id",
  "assay_relevance_score"
)

activity_output_cols <- c(
  filtered_output_cols,
  pass_cols,
  "passes_all_activity_filters",
  "filter_failure_reasons"
)

activity[, pass_cols] <- lapply(activity[, pass_cols, drop = FALSE], function(x) ifelse(x, "TRUE", "FALSE"))
activity$passes_all_activity_filters <- ifelse(activity$passes_all_activity_filters, "TRUE", "FALSE")
filtered[, pass_cols] <- lapply(filtered[, pass_cols, drop = FALSE], function(x) ifelse(x, "TRUE", "FALSE"))
filtered$passes_all_activity_filters <- ifelse(filtered$passes_all_activity_filters, "TRUE", "FALSE")

write_tsv(activity[, activity_output_cols[activity_output_cols %in% colnames(activity)], drop = FALSE], file.path(processed_dir, "target_activities_filter_audit.tsv"))
write_tsv(filtered[, filtered_output_cols[filtered_output_cols %in% colnames(filtered)], drop = FALSE], file.path(processed_dir, "target_activities_filtered.tsv"))
write_tsv(activity_summary, file.path(processed_dir, "compound_assay_context_summary.tsv"))

write_tsv(activity[, activity_output_cols[activity_output_cols %in% colnames(activity)], drop = FALSE], file.path(cached_dir, "target_activities_filter_audit.tsv"))
write_tsv(filtered[, filtered_output_cols[filtered_output_cols %in% colnames(filtered)], drop = FALSE], file.path(cached_dir, "target_activities_filtered.tsv"))
write_tsv(activity_summary, file.path(cached_dir, "compound_assay_context_summary.tsv"))

if (nrow(filtered) == 0) {
  add_issue("ERROR", "filtered_activity_nonempty", "target_activities_filtered.tsv", "No activity records passed the configured assay context filters.")
}

no_pass <- sum(activity_summary$activity_filter_status == "no_activity_record_passing_filters")
if (no_pass > 0) {
  add_issue("WARNING", "compound_filter_coverage", "compound_assay_context_summary.tsv", paste(no_pass, "candidate compounds have no activity row passing all filters."))
}

error_count <- sum(issues$severity == "ERROR")
warning_count <- sum(issues$severity == "WARNING")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

write_csv(issues, file.path(processed_dir, "assay_context_filter_issues.csv"))

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "candidate_compounds",
    "raw_candidate_activity_rows",
    "filtered_activity_rows",
    "compounds_with_filtered_activity",
    "compounds_without_filtered_activity",
    "mean_assay_relevance_score",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    length(candidate_ids),
    nrow(activity),
    nrow(filtered),
    sum(activity_summary$activity_filter_status == "passes_filters"),
    no_pass,
    number_string(mean(as_num(activity_summary$assay_relevance_score), na.rm = TRUE)),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "assay_context_filter_summary.tsv"))
write_json_simple(
  as.list(setNames(summary$value, summary$metric)),
  file.path(processed_dir, "assay_context_filter_summary.json")
)

preview_cols <- c(
  "compound_candidate_id",
  "molecule_chembl_id",
  "compound_pref_name",
  "raw_activity_record_count",
  "filtered_activity_record_count",
  "assay_relevance_score",
  "best_filtered_potency_nM",
  "best_filtered_pchembl_value",
  "activity_filter_status",
  "top_filter_failure_reasons"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Assay context filtering</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}",
  "th,td{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Assay context filtering</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Compound assay-context summary</h2>\n",
  table_html(activity_summary[, preview_cols[preview_cols %in% colnames(activity_summary)], drop = FALSE], max_rows = 120),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "assay_context_filter_report.html"))

message("Assay context filtering complete.")
message("Status: ", status)
message("Candidate compounds: ", length(candidate_ids))
message("Raw candidate activity rows: ", nrow(activity))
message("Filtered activity rows: ", nrow(filtered))
message("Compounds with filtered activity: ", sum(activity_summary$activity_filter_status == "passes_filters"))
message("Compounds without filtered activity: ", no_pass)
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if (status == "FAIL") {
  stop("Assay context filtering failed. See data/processed/assay_context_filter_issues.csv", call. = FALSE)
}