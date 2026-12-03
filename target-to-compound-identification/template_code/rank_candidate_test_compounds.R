#!/usr/bin/env Rscript
# language: R

node_version <- "rank_candidate_test_compounds_v1.1"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cached_dir <- "data/cached/compound_ranking"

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
  x_num <- suppressWarnings(as.numeric(clean(x)))
  out <- rep("", length(x_num))
  ok <- !is.na(x_num) & !is.infinite(x_num)
  out[ok] <- sprintf(paste0("%.", digits, "f"), x_num[ok])
  out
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

normalize_linear <- function(x, bad, good, higher_is_better = TRUE) {
  x <- as_num(x)
  bad <- as.numeric(bad)
  good <- as.numeric(good)

  out <- rep(0, length(x))
  ok <- !is.na(x) & !is.na(bad) & !is.na(good) & bad != good

  if (higher_is_better) {
    out[ok] <- (x[ok] - bad) / (good - bad)
  } else {
    out[ok] <- (bad - x[ok]) / (bad - good)
  }

  pmax(0, pmin(1, out))
}

normalize_potency <- function(x, good = 1, bad = 10000) {
  x <- as_num(x)
  out <- rep(0, length(x))
  ok <- !is.na(x) & x > 0

  log_good <- log10(good)
  log_bad <- log10(bad)

  out[ok] <- (log_bad - log10(x[ok])) / (log_bad - log_good)
  pmax(0, pmin(1, out))
}

evidence_depth_score <- function(x, good = 10) {
  x <- as_num(x)
  x[is.na(x)] <- 0
  pmax(0, pmin(1, log1p(x) / log1p(good)))
}

property_penalty <- function(mw, clogp, tpsa) {
  penalty <- rep(0, length(mw))
  mw <- as_num(mw)
  clogp <- as_num(clogp)
  tpsa <- as_num(tpsa)

  penalty[!is.na(mw) & mw > 700] <- penalty[!is.na(mw) & mw > 700] + 0.10
  penalty[!is.na(clogp) & clogp > 5] <- penalty[!is.na(clogp) & clogp > 5] + 0.08
  penalty[!is.na(tpsa) & tpsa > 140] <- penalty[!is.na(tpsa) & tpsa > 140] + 0.05

  pmin(0.25, penalty)
}

make_review_flags <- function(df) {
  flags <- vector("character", nrow(df))

  for (i in seq_len(nrow(df))) {
    row_flags <- character()

    if (clean(df$selectivity_label[i]) == "unknown_selectivity") {
      row_flags <- c(row_flags, "unknown_selectivity")
    }

    if (clean(df$selectivity_label[i]) == "potent_offtarget_detected") {
      row_flags <- c(row_flags, "potent_offtarget_detected")
    }

    if (clean(df$mechanism_match_class[i]) == "missing_mechanism") {
      row_flags <- c(row_flags, "missing_mechanism")
    }

    if (clean(df$mechanism_match_class[i]) == "excluded") {
      row_flags <- c(row_flags, "excluded_mechanism")
    }

    if (is.na(as_num(df$best_filtered_potency_nM[i]))) {
      row_flags <- c(row_flags, "missing_filtered_potency")
    }

    mw <- as_num(df$molecular_weight[i])
    clogp <- as_num(df$clogp[i])
    tpsa <- as_num(df$tpsa[i])

    if (!is.na(mw) && mw > 700) {
      row_flags <- c(row_flags, "high_molecular_weight")
    }
    if (!is.na(clogp) && clogp > 5) {
      row_flags <- c(row_flags, "high_clogp")
    }
    if (!is.na(tpsa) && tpsa > 140) {
      row_flags <- c(row_flags, "high_tpsa")
    }

    flags[i] <- paste(unique(row_flags), collapse = ";")
  }

  flags
}

properties_path <- file.path(processed_dir, "compound_structures_properties.tsv")
assay_summary_path <- file.path(processed_dir, "compound_assay_context_summary.tsv")
selectivity_path <- file.path(processed_dir, "compound_selectivity_summary.tsv")
rules_path <- file.path(processed_dir, "ranking_rules_validated.tsv")
report_settings_path <- file.path(processed_dir, "report_settings_validated.tsv")

if (!file.exists(properties_path)) {
  add_issue("ERROR", "compound_structures_properties_available", properties_path, "Run Retrieve Compound Structures and Properties before this node.")
}

if (!file.exists(assay_summary_path)) {
  add_issue("ERROR", "compound_assay_context_summary_available", assay_summary_path, "Run Filter Assay Context before this node.")
}

if (!file.exists(selectivity_path)) {
  add_issue("ERROR", "compound_selectivity_summary_available", selectivity_path, "Run Retrieve Off-target and Selectivity Evidence before this node.")
}

if (!file.exists(rules_path)) {
  add_issue("ERROR", "ranking_rules_available", rules_path, "Run Validate Target-to-compound Inputs before this node.")
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "compound_ranking_issues.csv"))
  stop("Compound ranking failed before reading inputs.", call. = FALSE)
}

properties <- read_tsv(properties_path)
assay_summary <- read_tsv(assay_summary_path)
selectivity <- read_tsv(selectivity_path)
rules <- read_tsv(rules_path)
report_settings <- read_tsv(report_settings_path)

require_columns(
  properties,
  c(
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "canonical_smiles",
    "molecular_weight",
    "clogp",
    "tpsa",
    "best_standard_potency_nM",
    "mechanism_match_class",
    "mechanism_match_score"
  ),
  "compound_structures_properties"
)

require_columns(
  assay_summary,
  c(
    "molecule_chembl_id",
    "filtered_activity_record_count",
    "assay_relevance_score",
    "best_filtered_potency_nM",
    "best_filtered_pchembl_value",
    "best_filtered_target_confidence_score",
    "best_filtered_assay_confidence_score",
    "activity_filter_status"
  ),
  "compound_assay_context_summary"
)

require_columns(
  selectivity,
  c(
    "molecule_chembl_id",
    "selectivity_label",
    "selectivity_evidence_score",
    "potent_offtarget_count",
    "best_offtarget_name",
    "best_offtarget_potency_nM"
  ),
  "compound_selectivity_summary"
)

require_columns(
  rules,
  c("component", "weight", "direction", "primary_field", "good_value", "bad_value", "description"),
  "ranking_rules"
)

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "compound_ranking_issues.csv"))
  stop("Compound ranking failed after reading inputs.", call. = FALSE)
}

merged <- merge(
  properties,
  assay_summary,
  by = "molecule_chembl_id",
  all.x = TRUE,
  suffixes = c("", "_assay")
)

merged <- merge(
  merged,
  selectivity,
  by = "molecule_chembl_id",
  all.x = TRUE,
  suffixes = c("", "_selectivity")
)

if ("compound_candidate_id_assay" %in% colnames(merged)) {
  merged$compound_candidate_id <- ifelse(!is_blank(merged$compound_candidate_id), merged$compound_candidate_id, merged$compound_candidate_id_assay)
}

if ("compound_pref_name_assay" %in% colnames(merged)) {
  merged$compound_pref_name <- ifelse(!is_blank(merged$compound_pref_name), merged$compound_pref_name, merged$compound_pref_name_assay)
}

merged$best_potency_for_ranking_nM <- ifelse(
  !is_blank(merged$best_filtered_potency_nM),
  merged$best_filtered_potency_nM,
  merged$best_standard_potency_nM
)

merged$target_confidence_for_ranking <- merged$best_filtered_target_confidence_score
merged$assay_relevance_for_ranking <- merged$assay_relevance_score
merged$evidence_depth_for_ranking <- merged$filtered_activity_record_count
merged$mechanism_match_for_ranking <- merged$mechanism_match_score
merged$selectivity_for_ranking <- merged$selectivity_evidence_score

merged$potency_subscore <- normalize_potency(merged$best_potency_for_ranking_nM, good = 1, bad = 10000)
merged$target_confidence_subscore <- normalize_linear(merged$target_confidence_for_ranking, bad = 0, good = 9, higher_is_better = TRUE)
merged$assay_relevance_subscore <- normalize_linear(merged$assay_relevance_for_ranking, bad = 0, good = 1, higher_is_better = TRUE)
merged$mechanism_match_subscore <- normalize_linear(merged$mechanism_match_for_ranking, bad = 0, good = 1, higher_is_better = TRUE)
merged$evidence_depth_subscore <- evidence_depth_score(merged$evidence_depth_for_ranking, good = 10)
merged$selectivity_support_subscore <- normalize_linear(merged$selectivity_for_ranking, bad = 0, good = 1, higher_is_better = TRUE)

rule_weights <- setNames(as_num(rules$weight), rules$component)
weight <- function(name, default) {
  value <- rule_weights[[name]]
  if (is.null(value) || is.na(value)) {
    return(default)
  }
  value
}

merged$property_penalty <- property_penalty(merged$molecular_weight, merged$clogp, merged$tpsa)

merged$composite_rank_score <- 100 * (
  weight("potency", 0.35) * merged$potency_subscore +
    weight("target_confidence", 0.20) * merged$target_confidence_subscore +
    weight("assay_relevance", 0.15) * merged$assay_relevance_subscore +
    weight("mechanism_match", 0.15) * merged$mechanism_match_subscore +
    weight("evidence_depth", 0.10) * merged$evidence_depth_subscore +
    weight("selectivity_support", 0.05) * merged$selectivity_support_subscore
)

merged$composite_rank_score <- pmax(0, merged$composite_rank_score * (1 - merged$property_penalty))
merged$review_flags <- make_review_flags(merged)

merged$selection_rationale <- paste0(
  "Potency ", clean(merged$best_potency_for_ranking_nM), " nM; ",
  "target confidence ", clean(merged$target_confidence_for_ranking), "; ",
  "assay relevance ", clean(number_string(merged$assay_relevance_subscore)), "; ",
  "mechanism ", clean(merged$mechanism_match_class), "; ",
  "selectivity ", clean(merged$selectivity_label), "."
)

merged <- merged[
  order(
    -merged$composite_rank_score,
    as_num(merged$best_potency_for_ranking_nM),
    merged$molecule_chembl_id
  ),
  ,
  drop = FALSE
]

merged$compound_rank <- seq_len(nrow(merged))

top_n <- 25
if (nrow(report_settings) > 0 && "setting" %in% colnames(report_settings)) {
  idx <- which(report_settings$setting == "output_top_n")
  if (length(idx) > 0) {
    parsed <- as_num(report_settings$value[idx[1]])
    if (!is.na(parsed) && parsed > 0) {
      top_n <- as.integer(parsed)
    }
  }
}

ranked <- merged[seq_len(min(nrow(merged), top_n)), , drop = FALSE]

ranking_cols <- c(
  "compound_rank",
  "compound_candidate_id",
  "molecule_chembl_id",
  "compound_pref_name",
  "canonical_smiles",
  "standard_inchikey",
  "target_chembl_id",
  "target_pref_name",
  "best_potency_for_ranking_nM",
  "best_filtered_pchembl_value",
  "best_filtered_activity_id",
  "best_filtered_assay_chembl_id",
  "best_filtered_standard_type",
  "target_confidence_for_ranking",
  "assay_relevance_for_ranking",
  "mechanism_match_class",
  "mechanism_match_score",
  "selectivity_label",
  "selectivity_evidence_score",
  "best_offtarget_name",
  "best_offtarget_potency_nM",
  "filtered_activity_record_count",
  "activity_record_count",
  "molecular_weight",
  "clogp",
  "tpsa",
  "chembl_max_phase",
  "composite_rank_score",
  "potency_subscore",
  "target_confidence_subscore",
  "assay_relevance_subscore",
  "mechanism_match_subscore",
  "evidence_depth_subscore",
  "selectivity_support_subscore",
  "property_penalty",
  "review_flags",
  "selection_rationale"
)

ranking_cols <- ranking_cols[ranking_cols %in% colnames(merged)]

compound_ids_rep <- rep(merged$compound_candidate_id, each = 6)
molecule_ids_rep <- rep(merged$molecule_chembl_id, each = 6)
component_rep <- rep(c(
  "potency",
  "target_confidence",
  "assay_relevance",
  "mechanism_match",
  "evidence_depth",
  "selectivity_support"
), times = nrow(merged))

raw_values <- as.vector(rbind(
  clean(merged$best_potency_for_ranking_nM),
  clean(merged$target_confidence_for_ranking),
  clean(merged$assay_relevance_for_ranking),
  clean(merged$mechanism_match_for_ranking),
  clean(merged$evidence_depth_for_ranking),
  clean(merged$selectivity_for_ranking)
))

normalized_values <- as.vector(rbind(
  number_string(merged$potency_subscore),
  number_string(merged$target_confidence_subscore),
  number_string(merged$assay_relevance_subscore),
  number_string(merged$mechanism_match_subscore),
  number_string(merged$evidence_depth_subscore),
  number_string(merged$selectivity_support_subscore)
))

weights <- rep(c(
  weight("potency", 0.35),
  weight("target_confidence", 0.20),
  weight("assay_relevance", 0.15),
  weight("mechanism_match", 0.15),
  weight("evidence_depth", 0.10),
  weight("selectivity_support", 0.05)
), times = nrow(merged))

component_rows <- data.frame(
  compound_candidate_id = compound_ids_rep,
  molecule_chembl_id = molecule_ids_rep,
  component = component_rep,
  raw_value = raw_values,
  normalized_subscore = normalized_values,
  weight = weights,
  stringsAsFactors = FALSE
)

component_rows$weighted_points <- number_string(as_num(component_rows$normalized_subscore) * as_num(component_rows$weight) * 100)

write_tsv(merged[, ranking_cols, drop = FALSE], file.path(processed_dir, "ranked_test_compounds_all.tsv"))
write_tsv(ranked[, ranking_cols, drop = FALSE], file.path(processed_dir, "ranked_test_compounds.tsv"))
write_tsv(component_rows, file.path(processed_dir, "compound_ranking_component_scores.tsv"))

write_tsv(merged[, ranking_cols, drop = FALSE], file.path(cached_dir, "ranked_test_compounds_all.tsv"))
write_tsv(ranked[, ranking_cols, drop = FALSE], file.path(cached_dir, "ranked_test_compounds.tsv"))
write_tsv(component_rows, file.path(cached_dir, "compound_ranking_component_scores.tsv"))

write_csv(ranked[, ranking_cols, drop = FALSE], file.path(outputs_dir, "ranked_test_compounds.csv"))
write_csv(component_rows, file.path(outputs_dir, "compound_ranking_component_scores.csv"))

if (sum(merged$selectivity_label == "unknown_selectivity", na.rm = TRUE) > 0) {
  add_issue(
    "WARNING",
    "unknown_selectivity_retained",
    "compound_selectivity_summary.tsv",
    paste(sum(merged$selectivity_label == "unknown_selectivity", na.rm = TRUE), "ranked candidates have unknown selectivity evidence.")
  )
}

if (sum(merged$mechanism_match_class == "missing_mechanism", na.rm = TRUE) > 0) {
  add_issue(
    "WARNING",
    "missing_mechanism_retained",
    "target_mechanism_compounds.tsv",
    paste(sum(merged$mechanism_match_class == "missing_mechanism", na.rm = TRUE), "ranked candidates lack explicit ChEMBL mechanism annotation.")
  )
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

write_csv(issues, file.path(processed_dir, "compound_ranking_issues.csv"))

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "candidate_compounds_ranked",
    "shortlist_compounds",
    "top_compound",
    "top_compound_score",
    "top_compound_potency_nM",
    "unknown_selectivity_compounds",
    "potent_offtarget_detected_compounds",
    "missing_mechanism_compounds",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(merged),
    nrow(ranked),
    if (nrow(ranked) > 0) ranked$molecule_chembl_id[1] else "",
    if (nrow(ranked) > 0) number_string(ranked$composite_rank_score[1]) else "",
    if (nrow(ranked) > 0) clean(ranked$best_potency_for_ranking_nM[1]) else "",
    sum(merged$selectivity_label == "unknown_selectivity", na.rm = TRUE),
    sum(merged$selectivity_label == "potent_offtarget_detected", na.rm = TRUE),
    sum(merged$mechanism_match_class == "missing_mechanism", na.rm = TRUE),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "compound_ranking_summary.tsv"))
write_json_simple(
  as.list(setNames(summary$value, summary$metric)),
  file.path(processed_dir, "compound_ranking_summary.json")
)

preview_cols <- c(
  "compound_rank",
  "compound_candidate_id",
  "molecule_chembl_id",
  "compound_pref_name",
  "composite_rank_score",
  "best_potency_for_ranking_nM",
  "mechanism_match_class",
  "selectivity_label",
  "best_offtarget_name",
  "review_flags",
  "selection_rationale"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Ranked candidate test compounds</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}",
  "th,td{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Ranked candidate test compounds</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Top compound shortlist</h2>\n",
  table_html(ranked[, preview_cols[preview_cols %in% colnames(ranked)], drop = FALSE], max_rows = 50),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "compound_ranking_report.html"))

message("Candidate test-compound ranking complete.")
message("Status: ", status)
message("Candidate compounds ranked: ", nrow(merged))
message("Shortlist compounds: ", nrow(ranked))
message("Top compound: ", if (nrow(ranked) > 0) ranked$molecule_chembl_id[1] else "")
message("Top score: ", if (nrow(ranked) > 0) number_string(ranked$composite_rank_score[1]) else "")
message("Unknown selectivity compounds: ", sum(merged$selectivity_label == "unknown_selectivity", na.rm = TRUE))
message("Missing mechanism compounds: ", sum(merged$mechanism_match_class == "missing_mechanism", na.rm = TRUE))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/, data/cached/compound_ranking/, and outputs/.")

if (status == "FAIL") {
  stop("Candidate test-compound ranking failed. See data/processed/compound_ranking_issues.csv", call. = FALSE)
}