#!/usr/bin/env Rscript
# language: R

node_version <- "standardize_and_deduplicate_target_compounds_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cached_dir <- "data/cached/compound_candidates"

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
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

as_num <- function(x) {
  suppressWarnings(as.numeric(clean(x)))
}

number_string <- function(x, digits = 6) {
  if (length(x) == 0 || is.na(x)) {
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

unique_join <- function(x, sep = ";") {
  values <- unique(clean(x[!is_blank(x)]))
  paste(values, collapse = sep)
}

first_nonblank <- function(x) {
  values <- clean(x[!is_blank(x)])
  if (length(values) == 0) {
    return("")
  }
  values[1]
}

best_class <- function(classes) {
  classes <- unique(clean(classes[!is_blank(classes)]))
  priority <- c("preferred", "compatible", "unmatched", "cautionary", "excluded", "not_evaluated")
  hit <- priority[priority %in% classes]
  if (length(hit) == 0) {
    return("missing_mechanism")
  }
  hit[1]
}

mechanism_score_for_class <- function(cls) {
  if (cls == "preferred") return(1.00)
  if (cls == "compatible") return(0.75)
  if (cls == "unmatched") return(0.40)
  if (cls == "cautionary") return(0.25)
  if (cls == "excluded") return(0.00)
  0.50
}

activity_path <- file.path(processed_dir, "target_activities_raw.tsv")
mechanism_path <- file.path(processed_dir, "target_mechanism_compounds.tsv")

if (!file.exists(activity_path)) {
  add_issue("ERROR", "target_activities_available", activity_path, "Run Retrieve Target Activities and Assays before this node.")
}

if (!file.exists(mechanism_path)) {
  add_issue("WARNING", "target_mechanism_compounds_available", mechanism_path, "Mechanism annotations are missing; mechanism evidence will be marked missing.")
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "compound_deduplication_issues.csv"))
  stop("Compound deduplication failed before reading inputs.", call. = FALSE)
}

activity <- read_tsv(activity_path)
mechanism <- read_tsv(mechanism_path)

require_columns(
  activity,
  c(
    "target_chembl_id",
    "target_pref_name",
    "target_organism",
    "molecule_chembl_id",
    "activity_id",
    "assay_chembl_id",
    "assay_type",
    "assay_confidence_score",
    "target_confidence_score",
    "standard_type",
    "standard_relation",
    "standard_value_nM",
    "pchembl_value",
    "document_chembl_id"
  ),
  "target_activities_raw"
)

if (nrow(mechanism) > 0) {
  require_columns(
    mechanism,
    c(
      "molecule_chembl_id",
      "molecule_pref_name",
      "action_types",
      "mechanisms_of_action",
      "best_mechanism_match_class",
      "best_mechanism_match_score",
      "max_phase"
    ),
    "target_mechanism_compounds"
  )
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "compound_deduplication_issues.csv"))
  stop("Compound deduplication failed after reading inputs.", call. = FALSE)
}

activity <- activity[!is_blank(activity$molecule_chembl_id), , drop = FALSE]

if (nrow(activity) == 0) {
  add_issue("ERROR", "activity_has_molecule_ids", activity_path, "No activity rows have molecule_chembl_id.")
}

activity$standard_value_nM_num <- as_num(activity$standard_value_nM)
activity$pchembl_value_num <- as_num(activity$pchembl_value)
activity$target_confidence_score_num <- as_num(activity$target_confidence_score)
activity$assay_confidence_score_num <- as_num(activity$assay_confidence_score)

activity$has_standardized_potency <- !is.na(activity$standard_value_nM_num) & activity$standard_value_nM_num > 0
activity$activity_sort_potency <- ifelse(activity$has_standardized_potency, activity$standard_value_nM_num, Inf)
activity$activity_sort_pchembl <- ifelse(is.na(activity$pchembl_value_num), -Inf, -activity$pchembl_value_num)
activity$activity_sort_confidence <- ifelse(is.na(activity$target_confidence_score_num), -Inf, -activity$target_confidence_score_num)

activity <- activity[
  order(
    activity$molecule_chembl_id,
    activity$activity_sort_potency,
    activity$activity_sort_pchembl,
    activity$activity_sort_confidence,
    activity$activity_id
  ),
  ,
  drop = FALSE
]

molecule_ids <- unique(activity$molecule_chembl_id)
candidate_rows <- vector("list", length(molecule_ids))

mechanism_by_molecule <- list()
if (nrow(mechanism) > 0 && "molecule_chembl_id" %in% colnames(mechanism)) {
  mechanism_by_molecule <- split(mechanism, mechanism$molecule_chembl_id)
}

for (i in seq_along(molecule_ids)) {
  molecule_id <- molecule_ids[i]
  rows <- activity[activity$molecule_chembl_id == molecule_id, , drop = FALSE]
  best <- rows[1, , drop = FALSE]

  mech_rows <- mechanism_by_molecule[[molecule_id]]
  if (is.null(mech_rows)) {
    mech_rows <- data.frame(stringsAsFactors = FALSE)
  }

  mechanism_class <- if (nrow(mech_rows) > 0) {
    best_class(mech_rows$best_mechanism_match_class)
  } else {
    "missing_mechanism"
  }

  mechanism_score <- if (nrow(mech_rows) > 0 && "best_mechanism_match_score" %in% colnames(mech_rows)) {
    scores <- as_num(mech_rows$best_mechanism_match_score)
    if (all(is.na(scores))) mechanism_score_for_class(mechanism_class) else max(scores, na.rm = TRUE)
  } else {
    mechanism_score_for_class(mechanism_class)
  }

  candidate_rows[[i]] <- data.frame(
    compound_candidate_id = sprintf("CMPD%05d", i),
    molecule_chembl_id = molecule_id,
    molecule_pref_name = if (nrow(mech_rows) > 0 && "molecule_pref_name" %in% colnames(mech_rows)) first_nonblank(mech_rows$molecule_pref_name) else "",
    target_chembl_id = first_nonblank(rows$target_chembl_id),
    target_pref_name = first_nonblank(rows$target_pref_name),
    target_organism = first_nonblank(rows$target_organism),
    activity_record_count = nrow(rows),
    standardized_potency_record_count = sum(rows$has_standardized_potency, na.rm = TRUE),
    assay_count = length(unique(rows$assay_chembl_id[!is_blank(rows$assay_chembl_id)])),
    document_count = length(unique(rows$document_chembl_id[!is_blank(rows$document_chembl_id)])),
    activity_type_count = length(unique(rows$standard_type[!is_blank(rows$standard_type)])),
    best_activity_id = clean(best$activity_id[1]),
    best_assay_chembl_id = clean(best$assay_chembl_id[1]),
    best_assay_type = clean(best$assay_type[1]),
    best_assay_confidence_score = clean(best$assay_confidence_score[1]),
    best_target_confidence_score = clean(best$target_confidence_score[1]),
    best_standard_type = clean(best$standard_type[1]),
    best_standard_relation = clean(best$standard_relation[1]),
    best_standard_potency_nM = clean(best$standard_value_nM[1]),
    best_pchembl_value = clean(best$pchembl_value[1]),
    best_document_chembl_id = clean(best$document_chembl_id[1]),
    activity_types_observed = unique_join(rows$standard_type),
    assay_types_observed = unique_join(rows$assay_type),
    source_activity_ids = unique_join(rows$activity_id),
    source_assay_ids = unique_join(rows$assay_chembl_id),
    source_document_ids = unique_join(rows$document_chembl_id),
    action_types = if (nrow(mech_rows) > 0 && "action_types" %in% colnames(mech_rows)) unique_join(mech_rows$action_types) else "",
    mechanisms_of_action = if (nrow(mech_rows) > 0 && "mechanisms_of_action" %in% colnames(mech_rows)) unique_join(mech_rows$mechanisms_of_action, sep = " | ") else "",
    mechanism_match_class = mechanism_class,
    mechanism_match_score = number_string(mechanism_score, digits = 2),
    max_clinical_phase = if (nrow(mech_rows) > 0 && "max_phase" %in% colnames(mech_rows)) first_nonblank(mech_rows$max_phase) else "",
    selectivity_comments_from_mechanism = if (nrow(mech_rows) > 0 && "selectivity_comments" %in% colnames(mech_rows)) unique_join(mech_rows$selectivity_comments, sep = " | ") else "",
    candidate_source = "chembl_target_activity",
    stringsAsFactors = FALSE
  )
}

candidate_df <- do.call(rbind, candidate_rows)

candidate_df$best_standard_potency_nM_num <- as_num(candidate_df$best_standard_potency_nM)
candidate_df$best_pchembl_value_num <- as_num(candidate_df$best_pchembl_value)
candidate_df$mechanism_match_score_num <- as_num(candidate_df$mechanism_match_score)

candidate_df <- candidate_df[
  order(
    ifelse(is.na(candidate_df$best_standard_potency_nM_num), Inf, candidate_df$best_standard_potency_nM_num),
    ifelse(is.na(candidate_df$best_pchembl_value_num), Inf, -candidate_df$best_pchembl_value_num),
    ifelse(is.na(candidate_df$mechanism_match_score_num), Inf, -candidate_df$mechanism_match_score_num),
    candidate_df$molecule_chembl_id
  ),
  ,
  drop = FALSE
]

candidate_df$compound_candidate_id <- sprintf("CMPD%05d", seq_len(nrow(candidate_df)))

candidate_df <- candidate_df[
  ,
  setdiff(colnames(candidate_df), c("best_standard_potency_nM_num", "best_pchembl_value_num", "mechanism_match_score_num")),
  drop = FALSE
]

if (sum(candidate_df$mechanism_match_class == "missing_mechanism") > 0) {
  add_issue(
    "WARNING",
    "mechanism_annotation_completeness",
    "target_mechanism_compounds.tsv",
    paste(sum(candidate_df$mechanism_match_class == "missing_mechanism"), "compounds lack target-level mechanism annotation.")
  )
}

if (sum(as_num(candidate_df$best_standard_potency_nM) <= 100, na.rm = TRUE) == 0) {
  add_issue("WARNING", "potent_compounds_present", "target_activities_raw.tsv", "No deduplicated compounds have best standardized potency <= 100 nM.")
}

write_tsv(candidate_df, file.path(processed_dir, "deduplicated_target_compounds.tsv"))
write_tsv(candidate_df, file.path(cached_dir, "deduplicated_target_compounds.tsv"))

error_count <- sum(issues$severity == "ERROR")
warning_count <- sum(issues$severity == "WARNING")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

write_csv(issues, file.path(processed_dir, "compound_deduplication_issues.csv"))

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "input_activity_rows",
    "unique_compounds",
    "deduplicated_compounds",
    "compounds_with_standardized_potency",
    "compounds_with_mechanism_annotation",
    "compounds_with_preferred_mechanism",
    "compounds_missing_mechanism",
    "best_potency_nM",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(activity),
    length(molecule_ids),
    nrow(candidate_df),
    sum(!is_blank(candidate_df$best_standard_potency_nM)),
    sum(candidate_df$mechanism_match_class != "missing_mechanism"),
    sum(candidate_df$mechanism_match_class == "preferred"),
    sum(candidate_df$mechanism_match_class == "missing_mechanism"),
    min(as_num(candidate_df$best_standard_potency_nM), na.rm = TRUE),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "compound_deduplication_summary.tsv"))
write_json_simple(
  as.list(setNames(summary$value, summary$metric)),
  file.path(processed_dir, "compound_deduplication_summary.json")
)

preview_cols <- c(
  "compound_candidate_id",
  "molecule_chembl_id",
  "molecule_pref_name",
  "best_standard_potency_nM",
  "best_pchembl_value",
  "best_standard_type",
  "activity_record_count",
  "assay_count",
  "document_count",
  "mechanism_match_class",
  "mechanism_match_score",
  "action_types"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Compound deduplication</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}",
  "th,td{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Standardized and deduplicated compounds</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Top compound candidates</h2>\n",
  table_html(candidate_df[, preview_cols[preview_cols %in% colnames(candidate_df)], drop = FALSE], max_rows = 100),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "compound_deduplication_report.html"))

message("Target compound deduplication complete.")
message("Status: ", status)
message("Input activity rows: ", nrow(activity))
message("Deduplicated compounds: ", nrow(candidate_df))
message("Compounds with standardized potency: ", sum(!is_blank(candidate_df$best_standard_potency_nM)))
message("Compounds with mechanism annotation: ", sum(candidate_df$mechanism_match_class != "missing_mechanism"))
message("Compounds missing mechanism annotation: ", sum(candidate_df$mechanism_match_class == "missing_mechanism"))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/, data/cached/compound_candidates/, and outputs/.")

if (status == "FAIL") {
  stop("Target compound deduplication failed. See data/processed/compound_deduplication_issues.csv", call. = FALSE)
}