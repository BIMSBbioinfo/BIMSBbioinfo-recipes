#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
config_dir <- "config"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

features_path <- file.path(processed_dir, "scoring_target_features.tsv")
targets_path <- file.path(processed_dir, "scoring_cohort_targets.tsv")
drug_record_path <- file.path(processed_dir, "drug_and_modality_record.tsv")
literature_labels_path <- file.path(processed_dir, "literature_evidence_extracted_labels.tsv")
config_path <- file.path(config_dir, "scoring_config.yaml")

scores_path <- file.path(processed_dir, "deterministic_target_scores.tsv")
ranked_path <- file.path(processed_dir, "ranked_target_scores.tsv")
normal_ranked_path <- file.path(processed_dir, "normal_ranked_target_scores.tsv")
target_scores_tsv_path <- file.path(processed_dir, "target_scores.tsv")
target_scores_csv_path <- file.path(processed_dir, "target_scores.csv")
components_path <- file.path(processed_dir, "target_score_components.tsv")
audit_path <- file.path(processed_dir, "target_score_audit_trail.tsv")
bucket_path <- file.path(processed_dir, "bucket_scorability.tsv")
formula_path <- file.path(processed_dir, "score_formula.tsv")
provenance_path <- file.path(processed_dir, "deterministic_scoring_provenance.tsv")
issues_path <- file.path(processed_dir, "calculate_deterministic_scores_issues.csv")
summary_json_path <- file.path(processed_dir, "calculate_deterministic_scores_summary.json")
summary_tsv_path <- file.path(processed_dir, "calculate_deterministic_scores_summary.tsv")
config_snapshot_path <- file.path(processed_dir, "scoring_config_snapshot.yaml")
report_path <- file.path(outputs_dir, "calculate_deterministic_scores_report.html")

node_version <- "calculate_deterministic_scores_v3.1"
default_rule_version <- "target_prioritization_v1.0"

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop("Required input file does not exist: ", path, call. = FALSE)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    fill = TRUE,
    colClasses = "character"
  )
}

write_tsv <- function(df, path) {
  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

write_json <- function(x, path) {
  jsonlite::write_json(
    x,
    path = path,
    pretty = TRUE,
    auto_unbox = TRUE,
    na = "null"
  )
}

clean <- function(x, default = "") {
  if (length(x) == 0) {
    return(default)
  }
  x <- as.character(x[1])
  if (is.na(x)) {
    return(default)
  }
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  x <- trimws(x)
  if (x == "") default else x
}

clean_vec <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  trimws(x)
}

explicit_value <- function(x, default = "not_available") {
  value <- clean(x, "")
  if (value == "") default else value
}

as_num <- function(x, default = NA_real_) {
  value <- clean(x, "")
  if (value == "") {
    return(default)
  }
  out <- suppressWarnings(as.numeric(value))
  if (length(out) == 0 || is.na(out)) {
    default
  } else {
    out
  }
}

html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

clip01 <- function(x) {
  if (is.na(x) || !is.finite(x)) {
    return(NA_real_)
  }
  max(0, min(1, x))
}

score_linear <- function(value, bad, good) {
  if (is.na(value) || is.na(bad) || is.na(good) || good == bad) {
    return(NA_real_)
  }
  clip01((value - bad) / (good - bad))
}

collapse_unique <- function(x, empty = "not_available") {
  x <- unique(clean_vec(x))
  x <- x[x != "" & !tolower(x) %in% c("na", "nan", "null")]
  if (length(x) == 0) {
    empty
  } else {
    paste(x, collapse = ";")
  }
}

contains <- function(x, pattern) {
  grepl(pattern, clean(x, ""), ignore.case = TRUE, perl = TRUE)
}

contains_vec <- function(x, pattern) {
  grepl(pattern, clean_vec(x), ignore.case = TRUE, perl = TRUE)
}

yaml_lines <- if (file.exists(config_path)) readLines(config_path, warn = FALSE) else character()

yaml_top_value <- function(key, default = "") {
  pattern <- paste0("^", key, ":\\s*(.+?)\\s*$")
  hit <- grep(pattern, yaml_lines, perl = TRUE, value = TRUE)
  if (length(hit) == 0) {
    return(default)
  }
  clean(sub(pattern, "\\1", hit[1], perl = TRUE), default)
}

yaml_section_value <- function(section, key, default = NA_character_) {
  section_pattern <- paste0("^", section, ":\\s*$")
  start_idx <- grep(section_pattern, yaml_lines, perl = TRUE)

  if (length(start_idx) == 0) {
    return(default)
  }

  start <- start_idx[1] + 1
  if (start > length(yaml_lines)) {
    return(default)
  }

  next_top <- grep("^[A-Za-z0-9_]+:\\s*$", yaml_lines[start:length(yaml_lines)], perl = TRUE)
  end <- length(yaml_lines)
  if (length(next_top) > 0) {
    end <- start + next_top[1] - 2
  }

  if (end < start) {
    return(default)
  }

  block <- yaml_lines[start:end]
  pattern <- paste0("^\\s+", key, ":\\s*(.+?)\\s*$")
  hit <- grep(pattern, block, perl = TRUE, value = TRUE)

  if (length(hit) == 0) {
    return(default)
  }

  clean(sub(pattern, "\\1", hit[1], perl = TRUE), default)
}

yaml_number <- function(section, key, default) {
  value <- yaml_section_value(section, key, as.character(default))
  value <- gsub('"', "", value, fixed = TRUE)
  value <- gsub("'", "", value, fixed = TRUE)
  parsed <- suppressWarnings(as.numeric(value))
  if (length(parsed) == 0 || is.na(parsed)) {
    default
  } else {
    parsed
  }
}

scoring_rule_version <- yaml_top_value("scoring_rule_version", default_rule_version)

features <- read_tsv(features_path, required = TRUE)
targets <- read_tsv(targets_path, required = TRUE)
drug_record <- read_tsv(drug_record_path, required = FALSE)
literature_labels <- read_tsv(literature_labels_path, required = FALSE)

required_feature_cols <- c(
  "approved_symbol",
  "feature_name",
  "raw_value",
  "normalized_subscore",
  "data_source",
  "source_version",
  "retrieval_date",
  "sample_count",
  "scoring_rule_version",
  "quality_flag"
)

missing_feature_cols <- setdiff(required_feature_cols, colnames(features))
if (length(missing_feature_cols) > 0) {
  stop(
    "scoring_target_features.tsv missing required columns: ",
    paste(missing_feature_cols, collapse = ", "),
    call. = FALSE
  )
}

required_target_cols <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "gene_name",
  "cancer_type",
  "requested_modality",
  "assigned_best_modality",
  "eligibility_decision",
  "score_inclusion",
  "hard_exclude_reasons",
  "review_required_reasons",
  "informational_flags"
)

missing_target_cols <- setdiff(required_target_cols, colnames(targets))
if (length(missing_target_cols) > 0) {
  stop(
    "scoring_cohort_targets.tsv missing required columns: ",
    paste(missing_target_cols, collapse = ", "),
    call. = FALSE
  )
}

features$approved_symbol <- clean_vec(features$approved_symbol)
features$feature_name <- clean_vec(features$feature_name)
targets$approved_symbol <- clean_vec(targets$approved_symbol)

if (nrow(targets) == 0) {
  stop("No targets available in scoring_cohort_targets.tsv.", call. = FALSE)
}

if (file.exists(config_path)) {
  file.copy(config_path, config_snapshot_path, overwrite = TRUE)
}

weights <- c(
  dependency = yaml_number("overall_weights", "dependency", 30),
  tumor_selectivity_and_normal_safety = yaml_number("overall_weights", "tumor_selectivity_and_normal_safety", 25),
  patient_prevalence_and_genomics = yaml_number("overall_weights", "patient_prevalence_and_genomics", 20),
  tractability_and_clinical_precedent = yaml_number("overall_weights", "tractability_and_clinical_precedent", 15),
  experimental_literature = yaml_number("overall_weights", "experimental_literature", 10)
)

weight_sum <- sum(weights)
if (!isTRUE(all.equal(weight_sum, 100))) {
  weights <- weights * (100 / weight_sum)
}

dep_strength_weight <- yaml_number("dependency", "strength_weight", 0.45)
dep_prevalence_weight <- yaml_number("dependency", "dependent_model_prevalence_weight", 0.35)
dep_selectivity_weight <- yaml_number("dependency", "lineage_selectivity_weight", 0.20)
dep_bad <- yaml_number("dependency", "median_chronos_bad_threshold", -0.30)
dep_good <- yaml_number("dependency", "median_chronos_good_threshold", -1.00)
min_models <- yaml_number("dependency", "minimum_models_required", 5)
low_conf_upper <- yaml_number("dependency", "low_confidence_model_count_upper", 9)

safety_matched_weight <- yaml_number("safety", "matched_selectivity_weight", 0.30)
safety_critical_weight <- yaml_number("safety", "critical_selectivity_weight", 0.30)
safety_rna_weight <- yaml_number("safety", "critical_rna_safety_weight", 0.15)
safety_protein_weight <- yaml_number("safety", "protein_safety_weight", 0.15)
safety_known_weight <- yaml_number("safety", "known_safety_weight", 0.10)
good_log2fc <- yaml_number("safety", "good_log2fc", 3)
critical_safe_tpm <- yaml_number("safety", "critical_normal_rna_safe_tpm", 1)
critical_unsafe_tpm <- yaml_number("safety", "critical_normal_rna_unsafe_tpm", 10)
missing_safety_default <- yaml_number("safety", "missing_protein_safety_subscore", 0.25)

patient_expr_weight <- yaml_number("patient_evidence", "expression_coverage_weight", 0.40)
patient_genomic_weight <- yaml_number("patient_evidence", "genomic_coverage_weight", 0.30)
patient_biomarker_weight <- yaml_number("patient_evidence", "biomarker_coverage_weight", 0.20)
patient_replication_weight <- yaml_number("patient_evidence", "replication_weight", 0.10)
expr_bad <- yaml_number("patient_evidence", "expression_fraction_bad_threshold", 0.20)
expr_good <- yaml_number("patient_evidence", "expression_fraction_good_threshold", 0.80)
genomic_bad <- yaml_number("patient_evidence", "genomic_fraction_bad_threshold", 0.01)
genomic_good <- yaml_number("patient_evidence", "genomic_fraction_good_threshold", 0.20)

tract_modality_weight <- yaml_number("tractability", "modality_tractability_weight", 0.40)
tract_ligand_weight <- yaml_number("tractability", "ligand_evidence_weight", 0.20)
tract_structure_weight <- yaml_number("tractability", "structure_or_epitope_weight", 0.20)
tract_clinical_weight <- yaml_number("tractability", "clinical_precedent_weight", 0.20)

replication_bonus_per_lab <- yaml_number("literature", "replication_bonus_per_lab", 0.05)
replication_bonus_max <- yaml_number("literature", "replication_bonus_max", 0.20)
rescue_bonus_value <- yaml_number("literature", "rescue_bonus", 0.10)
target_engagement_bonus_value <- yaml_number("literature", "target_engagement_bonus", 0.05)
contradiction_penalty_per_study <- yaml_number("literature", "contradiction_penalty_per_study", 0.10)
contradiction_penalty_max <- yaml_number("literature", "contradiction_penalty_max", 0.40)
single_unusual_model_penalty <- yaml_number("literature", "single_unusual_model_penalty", 0.15)

feature_rows <- function(gene, feature_names) {
  features[
    features$approved_symbol == gene &
      features$feature_name %in% feature_names,
    ,
    drop = FALSE
  ]
}

feature_present <- function(gene, feature_names) {
  rows <- feature_rows(gene, feature_names)
  if (nrow(rows) == 0) {
    return(FALSE)
  }

  values <- c(clean_vec(rows$raw_value), clean_vec(rows$normalized_subscore))
  values <- values[values != "" & !tolower(values) %in% c("not_available", "not applicable", "not_applicable", "none", "na")]
  length(values) > 0
}

feature_raw <- function(gene, feature_names, default = "") {
  rows <- feature_rows(gene, feature_names)
  if (nrow(rows) == 0) {
    return(default)
  }

  for (value in rows$raw_value) {
    value <- clean(value, "")
    if (value != "") {
      return(value)
    }
  }

  default
}

feature_num <- function(gene, feature_names, column = "raw_value", default = NA_real_) {
  rows <- feature_rows(gene, feature_names)
  if (nrow(rows) == 0 || !column %in% colnames(rows)) {
    return(default)
  }

  for (value in rows[[column]]) {
    parsed <- as_num(value, NA_real_)
    if (!is.na(parsed)) {
      return(parsed)
    }
  }

  default
}

target_value <- function(row, col, default = "") {
  if (!col %in% colnames(row)) {
    return(default)
  }
  clean(row[[col]][1], default)
}

drug_row <- function(gene) {
  if (nrow(drug_record) == 0 || !"approved_symbol" %in% colnames(drug_record)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  rows <- drug_record[clean_vec(drug_record$approved_symbol) == gene, , drop = FALSE]
  if (nrow(rows) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  rows[1, , drop = FALSE]
}

drug_value <- function(gene, col, default = "") {
  row <- drug_row(gene)
  if (nrow(row) == 0 || !col %in% colnames(row)) {
    return(default)
  }
  clean(row[[col]][1], default)
}

drug_num <- function(gene, col, default = NA_real_) {
  as_num(drug_value(gene, col, ""), default)
}

source_trace <- function(gene, feature_names) {
  rows <- feature_rows(gene, feature_names)

  if (nrow(rows) > 0) {
    sample_values <- suppressWarnings(as.numeric(rows$sample_count))
    sample_values <- sample_values[!is.na(sample_values)]

    sample_count <- if (length(sample_values) == 0) {
      "not_applicable"
    } else {
      as.character(max(sample_values))
    }

    return(list(
      data_sources = collapse_unique(rows$data_source),
      data_source_paths = if ("data_source_path" %in% colnames(rows)) collapse_unique(rows$data_source_path) else "not_available",
      source_versions = collapse_unique(rows$source_version),
      retrieval_dates = collapse_unique(rows$retrieval_date),
      sample_count = sample_count,
      quality_flags = collapse_unique(rows$quality_flag)
    ))
  }

  dr <- drug_row(gene)
  if (nrow(dr) > 0 && any(feature_names %in% colnames(dr))) {
    review_flags <- if ("review_flags" %in% colnames(dr)) clean(dr$review_flags[1], "none") else "none"
    return(list(
      data_sources = "drug_and_modality",
      data_source_paths = drug_record_path,
      source_versions = "drug_and_modality_record",
      retrieval_dates = as.character(Sys.Date()),
      sample_count = "not_applicable",
      quality_flags = review_flags
    ))
  }

  if (any(grepl("literature", feature_names, ignore.case = TRUE))) {
    return(list(
      data_sources = "structured_literature_labels",
      data_source_paths = literature_labels_path,
      source_versions = if (file.exists(literature_labels_path)) "literature_label_table" else "not_available",
      retrieval_dates = as.character(Sys.Date()),
      sample_count = "not_applicable",
      quality_flags = if (file.exists(literature_labels_path)) "available" else "missing_optional_positive_evidence"
    ))
  }

  list(
    data_sources = "not_available",
    data_source_paths = "not_available",
    source_versions = "not_available",
    retrieval_dates = "not_available",
    sample_count = "not_available",
    quality_flags = "missing_feature"
  )
}

accepted_literature_rows <- function(gene) {
  if (nrow(literature_labels) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  gene_col <- intersect(c("approved_symbol", "gene", "Gene"), colnames(literature_labels))
  if (length(gene_col) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  rows <- literature_labels[clean_vec(literature_labels[[gene_col[1]]]) == gene, , drop = FALSE]

  if ("label_status" %in% colnames(rows)) {
    rows <- rows[tolower(clean_vec(rows$label_status)) %in% c("accepted", "approved", "curated"), , drop = FALSE]
  }

  if ("needs_extraction_review" %in% colnames(rows)) {
    rows <- rows[!tolower(clean_vec(rows$needs_extraction_review)) %in% c("yes", "true", "1"), , drop = FALSE]
  }

  rows
}

lit_col <- function(rows, candidates) {
  hit <- intersect(candidates, colnames(rows))
  if (length(hit) == 0) {
    return(rep("", nrow(rows)))
  }
  clean_vec(rows[[hit[1]]])
}

lit_yes <- function(rows, candidates) {
  tolower(lit_col(rows, candidates)) %in% c("yes", "true", "1")
}

component_rows <- list()
bucket_rows <- list()
audit_rows <- list()
issue_rows <- list()
score_rows <- list()

add_issue <- function(severity, category, gene, message, action) {
  issue_rows[[length(issue_rows) + 1]] <<- data.frame(
    severity = severity,
    category = category,
    approved_symbol = gene,
    message = message,
    action = action,
    stringsAsFactors = FALSE
  )
}

add_component <- function(
  gene,
  bucket,
  component,
  raw_value,
  subscore,
  component_weight,
  bucket_points,
  points_awarded,
  feature_names,
  missing_data_policy,
  quality_flag,
  scoring_rule
) {
  trace <- source_trace(gene, feature_names)

  raw_text <- explicit_value(raw_value, "not_available")
  subscore_text <- if (is.na(subscore) || !is.finite(subscore)) "not_scorable" else sprintf("%.4f", subscore)
  points_text <- sprintf("%.4f", ifelse(is.na(points_awarded) || !is.finite(points_awarded), 0, points_awarded))

  component_rows[[length(component_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    score_bucket = bucket,
    component_name = component,
    raw_value = raw_text,
    normalized_subscore = subscore_text,
    component_weight_within_bucket = sprintf("%.4f", component_weight),
    bucket_weight_points = sprintf("%.4f", bucket_points),
    points_awarded = points_text,
    feature_names = paste(feature_names, collapse = ";"),
    data_sources = explicit_value(trace$data_sources),
    data_source_paths = explicit_value(trace$data_source_paths),
    source_versions = explicit_value(trace$source_versions),
    retrieval_dates = explicit_value(trace$retrieval_dates),
    sample_count = explicit_value(trace$sample_count, "not_applicable"),
    scoring_rule_version = explicit_value(scoring_rule_version),
    missing_data_policy = explicit_value(missing_data_policy),
    quality_flag = explicit_value(quality_flag),
    scoring_rule = explicit_value(scoring_rule),
    stringsAsFactors = FALSE
  )

  audit_rows[[length(audit_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    score_bucket = bucket,
    component_name = component,
    raw_value = raw_text,
    normalized_subscore = subscore_text,
    points_awarded = points_text,
    input_features = paste(feature_names, collapse = ";"),
    data_sources = explicit_value(trace$data_sources),
    source_versions = explicit_value(trace$source_versions),
    retrieval_dates = explicit_value(trace$retrieval_dates),
    sample_count = explicit_value(trace$sample_count, "not_applicable"),
    missing_data_policy = explicit_value(missing_data_policy),
    quality_flag = explicit_value(quality_flag),
    scoring_rule = explicit_value(scoring_rule),
    stringsAsFactors = FALSE
  )
}

add_bucket <- function(
  gene,
  bucket,
  required_for_final_rank,
  status,
  points_possible,
  points_awarded,
  missing_required,
  conservative_defaults,
  insufficient_sample_size,
  final_rank_blocking,
  notes
) {
  bucket_rows[[length(bucket_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    score_bucket = bucket,
    required_for_final_rank = required_for_final_rank,
    scorability_status = status,
    points_possible = sprintf("%.4f", points_possible),
    points_awarded = sprintf("%.4f", points_awarded),
    missing_required_features = if (length(missing_required) == 0) "none" else paste(missing_required, collapse = ";"),
    conservative_defaults_applied = if (length(conservative_defaults) == 0) "none" else paste(conservative_defaults, collapse = ";"),
    insufficient_sample_size_flag = insufficient_sample_size,
    final_rank_blocking = final_rank_blocking,
    scoring_rule_version = scoring_rule_version,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

protein_safety_from_text <- function(value) {
  value <- tolower(clean(value, ""))

  if (value == "" || contains(value, "missing|not available|unavailable")) {
    return(NA_real_)
  }
  if (contains(value, "not detected|none|negative")) {
    return(1.00)
  }
  if (contains(value, "low|uncertain")) {
    return(0.70)
  }
  if (contains(value, "medium") && !contains(value, "critical")) {
    return(0.40)
  }
  if (contains(value, "high|critical")) {
    return(0.00)
  }

  NA_real_
}

clinical_precedent_score <- function(gene, max_phase) {
  approved <- tolower(drug_value(gene, "approved_drug_evidence", ""))
  preclinical <- tolower(drug_value(gene, "clinical_candidate_evidence", ""))

  if (approved %in% c("yes", "true", "1") || (!is.na(max_phase) && max_phase >= 4)) {
    return(1.00)
  }
  if (!is.na(max_phase) && max_phase >= 3) {
    return(0.90)
  }
  if (!is.na(max_phase) && max_phase >= 2) {
    return(0.75)
  }
  if (!is.na(max_phase) && max_phase >= 1) {
    return(0.55)
  }
  if (preclinical %in% c("yes", "true", "1", "preclinical")) {
    return(0.25)
  }

  0.00
}

ligand_score <- function(gene) {
  known_compounds <- feature_num(gene, "known_compounds_count", default = drug_num(gene, "known_compounds_count", 0))
  best_potency_nm <- feature_num(gene, "best_potency_nm", default = drug_num(gene, "best_potency_nm", NA_real_))
  selectivity <- feature_num(gene, "selectivity_score_0_1", default = drug_num(gene, "selectivity_score_0_1", NA_real_))
  independent_studies <- feature_num(gene, "independent_study_count", default = drug_num(gene, "independent_study_count", 0))
  probe <- tolower(drug_value(gene, "chemical_probe_evidence", ""))

  if (!is.na(known_compounds) && known_compounds > 0 &&
      !is.na(best_potency_nm) && best_potency_nm <= 100 &&
      !is.na(selectivity) && selectivity >= 0.70 &&
      !is.na(independent_studies) && independent_studies >= 2) {
    return(1.00)
  }

  if (probe %in% c("yes", "true", "1", "qualified_probe", "potent_compounds_available")) {
    return(0.70)
  }

  if (!is.na(known_compounds) && known_compounds > 0 &&
      !is.na(best_potency_nm) && best_potency_nm <= 10000) {
    return(0.40)
  }

  if ((!is.na(known_compounds) && known_compounds > 0) ||
      (!is.na(best_potency_nm) && best_potency_nm > 0)) {
    return(0.20)
  }

  0.00
}

structure_score <- function(gene) {
  structure_evidence <- tolower(drug_value(gene, "structure_or_binding_site_evidence", ""))
  structural_annotation <- tolower(drug_value(gene, "structural_annotation", ""))
  binding_site <- tolower(drug_value(gene, "binding_site_evidence", ""))

  if (structure_evidence %in% c("yes", "strong", "present") &&
      !(binding_site %in% c("", "no", "none", "not_available"))) {
    return(1.00)
  }

  if (!(structural_annotation %in% c("", "no", "none", "not_available")) ||
      structure_evidence %in% c("yes", "present")) {
    return(0.70)
  }

  if (contains(structure_evidence, "predicted") ||
      contains(structural_annotation, "alphafold|predicted")) {
    return(0.40)
  }

  0.00
}

modality_score <- function(gene) {
  value <- feature_num(gene, "assigned_best_modality_score_0_1", default = NA_real_)
  if (!is.na(value)) {
    return(clip01(value))
  }

  value <- feature_num(gene, "chembl_tractability_score_0_1", default = NA_real_)
  if (!is.na(value)) {
    return(clip01(value))
  }

  text <- tolower(drug_value(gene, "modality_quality", ""))
  if (contains(text, "strong|high")) return(1.00)
  if (contains(text, "predicted|moderate")) return(0.60)
  if (contains(text, "weak|indirect")) return(0.30)

  0.00
}

literature_base_score <- function(rows) {
  if (nrow(rows) == 0) {
    return(0)
  }

  direction <- tolower(lit_col(rows, c("evidence_direction", "direction")))
  intervention <- tolower(lit_col(rows, c("intervention", "intervention_type")))
  model <- tolower(lit_col(rows, c("model", "model_system")))
  number_models <- suppressWarnings(as.numeric(lit_col(rows, c("number_of_models", "number_models"))))
  number_models[is.na(number_models)] <- 1

  human <- lit_yes(rows, c("human_therapeutic_evidence"))
  in_vivo <- lit_yes(rows, c("in_vivo_evidence"))
  rescue <- lit_yes(rows, c("rescue_experiment"))
  supportive <- direction %in% c("supportive", "positive", "mixed")

  base <- rep(0, nrow(rows))

  base[human & supportive] <- pmax(base[human & supportive], 1.00)

  engineered_mouse <- contains_vec(model, "engineered mouse|gemm|genetically engineered")
  base[engineered_mouse & supportive] <- pmax(base[engineered_mouse & supportive], 0.85)

  pdx_or_xenograft <- contains_vec(model, "pdx|xenograft")
  base[pdx_or_xenograft & in_vivo & supportive] <- pmax(base[pdx_or_xenograft & in_vivo & supportive], 0.80)

  organoid <- contains_vec(model, "organoid|ex vivo|ex-vivo|patient-derived")
  base[organoid & supportive] <- pmax(base[organoid & supportive], 0.65)

  genetic <- contains_vec(intervention, "crispr|knockout|knockdown|sirna|shrna|genetic")
  multiple_models <- number_models >= 2

  base[genetic & multiple_models & rescue & supportive] <- pmax(
    base[genetic & multiple_models & rescue & supportive],
    0.60
  )

  base[genetic & multiple_models & !rescue & supportive] <- pmax(
    base[genetic & multiple_models & !rescue & supportive],
    0.45
  )

  base[genetic & !multiple_models & supportive] <- pmax(
    base[genetic & !multiple_models & supportive],
    0.30
  )

  correlative <- contains_vec(intervention, "correlation|expression_association|association|biomarker") |
    contains_vec(model, "patient_cohort|cohort")

  base[correlative & supportive] <- pmax(base[correlative & supportive], 0.10)

  max(base, na.rm = TRUE)
}

literature_score <- function(gene) {
  rows <- accepted_literature_rows(gene)

  if (nrow(rows) == 0) {
    return(list(
      score = 0,
      status = "missing_optional_positive_evidence",
      raw = "accepted_labels=0",
      label_count = 0
    ))
  }

  base <- literature_base_score(rows)

  labs <- suppressWarnings(as.numeric(lit_col(rows, c("independent_laboratory_count", "independent_labs"))))
  labs <- labs[!is.na(labs)]
  replication_bonus <- if (length(labs) == 0) {
    0
  } else {
    min(replication_bonus_max, max(0, max(labs) - 1) * replication_bonus_per_lab)
  }

  rescue_bonus <- if (any(lit_yes(rows, c("rescue_experiment")))) rescue_bonus_value else 0

  engagement_bonus <- if (any(lit_yes(rows, c("target_engagement_evidence", "target_engagement")))) {
    target_engagement_bonus_value
  } else {
    0
  }

  direction <- tolower(lit_col(rows, c("evidence_direction", "direction")))
  contradiction_count <- sum(direction %in% c("negative", "contradictory"), na.rm = TRUE)
  contradiction_penalty <- min(contradiction_penalty_max, contradiction_count * contradiction_penalty_per_study)

  model <- tolower(lit_col(rows, c("model", "model_system")))
  unusual_single_model <- nrow(rows) == 1 &&
    !any(lit_yes(rows, c("human_therapeutic_evidence", "in_vivo_evidence"))) &&
    !contains(model[1], "multiple|patient|cohort|organoid|pdx|xenograft|engineered mouse")

  model_penalty <- if (unusual_single_model) single_unusual_model_penalty else 0

  final <- clip01(base + replication_bonus + rescue_bonus + engagement_bonus - contradiction_penalty - model_penalty)

  list(
    score = final,
    status = "scorable_from_accepted_structured_labels",
    raw = paste0(
      "accepted_labels=", nrow(rows),
      ";base=", round(base, 4),
      ";replication_bonus=", round(replication_bonus, 4),
      ";rescue_bonus=", round(rescue_bonus, 4),
      ";target_engagement_bonus=", round(engagement_bonus, 4),
      ";contradiction_penalty=", round(contradiction_penalty, 4),
      ";model_limitation_penalty=", round(model_penalty, 4)
    ),
    label_count = nrow(rows)
  )
}

target_symbols <- unique(targets$approved_symbol[targets$approved_symbol != ""])

for (gene in target_symbols) {
  row <- targets[targets$approved_symbol == gene, , drop = FALSE][1, , drop = FALSE]

  ensembl_gene_id <- target_value(row, "ensembl_gene_id")
  gene_name <- target_value(row, "gene_name")
  cancer_type <- target_value(row, "cancer_type")
  requested_modality <- target_value(row, "requested_modality")
  assigned_best_modality <- target_value(row, "assigned_best_modality")
  eligibility_decision <- target_value(row, "eligibility_decision", "unknown")
  score_inclusion <- target_value(row, "score_inclusion", "include_with_review")
  hard_exclude_reasons <- target_value(row, "hard_exclude_reasons", "none")
  review_required_reasons <- target_value(row, "review_required_reasons", "none")
  informational_flags <- target_value(row, "informational_flags", "none")

  rank_blockers <- character()
  if (eligibility_decision == "hard_exclude" || score_inclusion == "exclude_from_scoring") {
    rank_blockers <- c(rank_blockers, "hard_excluded_by_eligibility_gates")
  } else if (eligibility_decision != "eligible") {
    rank_blockers <- c(rank_blockers, "requires_review_before_normal_ranking")
  }

  dependency_required <- c(
    "depmap_relevant_cell_line_count",
    "depmap_median_chronos_gene_effect",
    "depmap_fraction_dependency_probability_ge_0_5",
    "depmap_cancer_lineage_selectivity"
  )

  dependency_missing <- dependency_required[!vapply(
    dependency_required,
    function(x) feature_present(gene, x),
    logical(1)
  )]

  dep_models <- feature_num(gene, "depmap_relevant_cell_line_count")
  median_chronos <- feature_num(gene, "depmap_median_chronos_gene_effect")
  dependent_fraction <- feature_num(gene, "depmap_fraction_dependency_probability_ge_0_5")
  selectivity_difference <- feature_num(gene, "depmap_cancer_lineage_selectivity")

  dependency_status <- "scorable"
  dependency_insufficient_sample <- "no"
  dependency_final_rank_blocking <- "no"

  dep_strength <- score_linear(median_chronos, dep_bad, dep_good)
  dep_prevalence <- score_linear(dependent_fraction, 0.10, 0.70)
  dep_selectivity <- clip01(selectivity_difference / 0.50)

  if (length(dependency_missing) > 0) {
    dependency_status <- "not_scorable_missing_required_data"
    dependency_final_rank_blocking <- "yes"
    rank_blockers <- c(rank_blockers, "dependency_bucket_missing_required_data")
    dep_strength <- NA_real_
    dep_prevalence <- NA_real_
    dep_selectivity <- NA_real_

    add_issue(
      "ERROR",
      "missing_required_dependency_data",
      gene,
      paste("Missing required dependency features:", paste(dependency_missing, collapse = ", ")),
      "Do not release a final rank until required dependency data are supplied or reviewed."
    )
  } else if (!is.na(dep_models) && dep_models < min_models) {
    dependency_status <- "scorable_insufficient_sample_size"
    dependency_insufficient_sample <- "yes"
    dependency_final_rank_blocking <- "yes"
    rank_blockers <- c(rank_blockers, "fewer_than_five_depmap_models_requires_review")

    add_issue(
      "WARNING",
      "insufficient_depmap_models",
      gene,
      paste0("Dependency score retained with only ", dep_models, " relevant DepMap model(s)."),
      "Retain score but reduce confidence and require review before normal ranking."
    )
  } else if (!is.na(dep_models) && dep_models <= low_conf_upper) {
    dependency_status <- "scorable_low_confidence_sample_size"
    dependency_insufficient_sample <- "yes"

    add_issue(
      "WARNING",
      "low_depmap_model_count",
      gene,
      paste0("Dependency score calculated with ", dep_models, " relevant DepMap models."),
      "Retain score but reduce confidence downstream."
    )
  }

  dependency_score_0_1 <- if (dependency_status == "not_scorable_missing_required_data") {
    0
  } else {
    sum(
      dep_strength_weight * ifelse(is.na(dep_strength), 0, dep_strength),
      dep_prevalence_weight * ifelse(is.na(dep_prevalence), 0, dep_prevalence),
      dep_selectivity_weight * ifelse(is.na(dep_selectivity), 0, dep_selectivity),
      na.rm = TRUE
    )
  }

  dependency_points <- dependency_score_0_1 * weights[["dependency"]]

  add_component(
    gene, "dependency", "chronos_dependency_strength",
    median_chronos, dep_strength, dep_strength_weight, weights[["dependency"]],
    ifelse(is.na(dep_strength), 0, dep_strength * dep_strength_weight * weights[["dependency"]]),
    "depmap_median_chronos_gene_effect",
    ifelse(length(dependency_missing) > 0, "missing_required_data_bucket_not_scorable", "required_raw_feature_scored"),
    dependency_status,
    "strength = clip((-median_Chronos - 0.30) / 0.70, 0, 1)"
  )

  add_component(
    gene, "dependency", "dependent_model_prevalence",
    dependent_fraction, dep_prevalence, dep_prevalence_weight, weights[["dependency"]],
    ifelse(is.na(dep_prevalence), 0, dep_prevalence * dep_prevalence_weight * weights[["dependency"]]),
    "depmap_fraction_dependency_probability_ge_0_5",
    ifelse(length(dependency_missing) > 0, "missing_required_data_bucket_not_scorable", "required_raw_feature_scored"),
    dependency_status,
    "prevalence = clip((dependent_fraction - 0.10) / 0.60, 0, 1)"
  )

  add_component(
    gene, "dependency", "lineage_selectivity",
    selectivity_difference, dep_selectivity, dep_selectivity_weight, weights[["dependency"]],
    ifelse(is.na(dep_selectivity), 0, dep_selectivity * dep_selectivity_weight * weights[["dependency"]]),
    "depmap_cancer_lineage_selectivity",
    ifelse(length(dependency_missing) > 0, "missing_required_data_bucket_not_scorable", "required_raw_feature_scored"),
    dependency_status,
    "selectivity = clip(selectivity_difference / 0.50, 0, 1)"
  )

  add_bucket(
    gene,
    "dependency",
    "yes",
    dependency_status,
    weights[["dependency"]],
    dependency_points,
    dependency_missing,
    character(),
    dependency_insufficient_sample,
    dependency_final_rank_blocking,
    "Dependency data are required for ordinary final ranking."
  )

  tumour_median <- feature_num(gene, "tumour_median_tpm")
  matched_normal_p95 <- feature_num(gene, "matched_normal_p95_tpm")
  critical_normal_p95 <- feature_num(gene, c("highest_critical_tissue_rna_p95_tpm", "gtex_highest_critical_normal_p95_tpm"))

  matched_log2fc <- if (!is.na(tumour_median) && !is.na(matched_normal_p95)) {
    log2((tumour_median + 1) / (matched_normal_p95 + 1))
  } else {
    feature_num(gene, "tumour_to_matched_normal_log2fc")
  }

  critical_log2fc <- if (!is.na(tumour_median) && !is.na(critical_normal_p95)) {
    log2((tumour_median + 1) / (critical_normal_p95 + 1))
  } else {
    feature_num(gene, "tumour_to_highest_critical_normal_log2fc")
  }

  matched_selectivity <- clip01(matched_log2fc / good_log2fc)
  critical_selectivity <- clip01(critical_log2fc / good_log2fc)
  critical_rna_safety <- 1 - clip01((critical_normal_p95 - critical_safe_tpm) / (critical_unsafe_tpm - critical_safe_tpm))

  protein_raw <- feature_raw(gene, "protein_safety_subscore_0_1", "")
  protein_safety <- feature_num(gene, "protein_safety_subscore_0_1", "raw_value", NA_real_)
  if (is.na(protein_safety)) {
    protein_safety <- feature_num(gene, "protein_safety_subscore_0_1", "normalized_subscore", NA_real_)
  }
  if (is.na(protein_safety)) {
    protein_safety <- protein_safety_from_text(protein_raw)
  }

  known_tissue_penalty <- feature_num(gene, "known_tissue_safety_penalty_0_1", default = NA_real_)
  open_targets_penalty <- feature_num(gene, "open_targets_safety_penalty_0_1", default = NA_real_)

  safety_missing <- character()
  conservative_safety_defaults <- character()

  if (is.na(tumour_median)) safety_missing <- c(safety_missing, "tumour_median_tpm")
  if (is.na(critical_normal_p95)) safety_missing <- c(safety_missing, "highest_critical_tissue_rna_p95_tpm")
  if (is.na(critical_log2fc)) safety_missing <- c(safety_missing, "tumour_to_highest_critical_normal_log2fc")

  if (is.na(protein_safety)) {
    protein_safety <- missing_safety_default
    conservative_safety_defaults <- c(conservative_safety_defaults, "protein_safety_subscore_0_1")
    rank_blockers <- c(rank_blockers, "missing_protein_safety_data_requires_review")

    add_issue(
      "WARNING",
      "missing_protein_safety_data",
      gene,
      paste0("Protein safety evidence missing; conservative subscore ", missing_safety_default, " applied."),
      "Require review before ordinary final ranking."
    )
  }

  if (is.na(known_tissue_penalty) && is.na(open_targets_penalty)) {
    known_safety <- missing_safety_default
    conservative_safety_defaults <- c(conservative_safety_defaults, "known_safety_annotations")
    rank_blockers <- c(rank_blockers, "missing_known_safety_annotation_data_requires_review")

    add_issue(
      "WARNING",
      "missing_known_safety_data",
      gene,
      paste0("Curated safety annotations missing; conservative subscore ", missing_safety_default, " applied."),
      "Require review before ordinary final ranking."
    )
  } else {
    known_tissue_penalty <- ifelse(is.na(known_tissue_penalty), 0, known_tissue_penalty)
    open_targets_penalty <- ifelse(is.na(open_targets_penalty), 0, open_targets_penalty)
    known_safety <- clip01(1 - known_tissue_penalty - open_targets_penalty)
  }

  safety_status <- "scorable"
  safety_final_rank_blocking <- "no"

  if (length(safety_missing) > 0) {
    safety_status <- "not_scorable_missing_required_data"
    safety_final_rank_blocking <- "yes"
    rank_blockers <- c(rank_blockers, "safety_bucket_missing_required_data")

    add_issue(
      "ERROR",
      "missing_required_safety_data",
      gene,
      paste("Missing required safety features:", paste(safety_missing, collapse = ", ")),
      "Do not release a final rank until required safety data are supplied or reviewed."
    )
  } else if (length(conservative_safety_defaults) > 0) {
    safety_status <- "scorable_with_conservative_missing_safety_default"
  }

  safety_score_0_1 <- if (safety_status == "not_scorable_missing_required_data") {
    0
  } else {
    sum(
      safety_matched_weight * ifelse(is.na(matched_selectivity), 0, matched_selectivity),
      safety_critical_weight * ifelse(is.na(critical_selectivity), 0, critical_selectivity),
      safety_rna_weight * ifelse(is.na(critical_rna_safety), 0, critical_rna_safety),
      safety_protein_weight * ifelse(is.na(protein_safety), missing_safety_default, protein_safety),
      safety_known_weight * ifelse(is.na(known_safety), missing_safety_default, known_safety),
      na.rm = TRUE
    )
  }

  safety_points <- safety_score_0_1 * weights[["tumor_selectivity_and_normal_safety"]]

  add_component(
    gene, "tumor_selectivity_and_normal_safety", "tumour_versus_matched_normal_selectivity",
    matched_log2fc, matched_selectivity, safety_matched_weight, weights[["tumor_selectivity_and_normal_safety"]],
    ifelse(is.na(matched_selectivity), 0, matched_selectivity * safety_matched_weight * weights[["tumor_selectivity_and_normal_safety"]]),
    c("tumour_median_tpm", "matched_normal_p95_tpm", "tumour_to_matched_normal_log2fc"),
    "missing_optional_positive_evidence_scores_zero",
    safety_status,
    "matched_selectivity = clip(matched_log2FC / 3, 0, 1)"
  )

  add_component(
    gene, "tumor_selectivity_and_normal_safety", "tumour_versus_critical_normal_selectivity",
    critical_log2fc, critical_selectivity, safety_critical_weight, weights[["tumor_selectivity_and_normal_safety"]],
    ifelse(is.na(critical_selectivity), 0, critical_selectivity * safety_critical_weight * weights[["tumor_selectivity_and_normal_safety"]]),
    c("tumour_median_tpm", "highest_critical_tissue_rna_p95_tpm", "tumour_to_highest_critical_normal_log2fc"),
    ifelse(length(safety_missing) > 0, "missing_required_data_bucket_not_scorable", "required_raw_feature_scored"),
    safety_status,
    "critical_selectivity = clip(critical_log2FC / 3, 0, 1)"
  )

  add_component(
    gene, "tumor_selectivity_and_normal_safety", "absolute_critical_normal_rna_safety",
    critical_normal_p95, critical_rna_safety, safety_rna_weight, weights[["tumor_selectivity_and_normal_safety"]],
    ifelse(is.na(critical_rna_safety), 0, critical_rna_safety * safety_rna_weight * weights[["tumor_selectivity_and_normal_safety"]]),
    c("highest_critical_tissue_rna_p95_tpm", "gtex_highest_critical_normal_p95_tpm"),
    ifelse(length(safety_missing) > 0, "missing_required_data_bucket_not_scorable", "required_raw_feature_scored"),
    safety_status,
    "critical_RNA_safety = 1 - clip((highest_critical_normal_p95_TPM - 1) / 9, 0, 1)"
  )

  add_component(
    gene, "tumor_selectivity_and_normal_safety", "normal_tissue_protein_safety",
    protein_raw, protein_safety, safety_protein_weight, weights[["tumor_selectivity_and_normal_safety"]],
    protein_safety * safety_protein_weight * weights[["tumor_selectivity_and_normal_safety"]],
    "protein_safety_subscore_0_1",
    ifelse("protein_safety_subscore_0_1" %in% conservative_safety_defaults, "missing_safety_data_conservative_subscore_0_25", "safety_feature_scored"),
    safety_status,
    "Protein safety mapping uses 1.00, 0.70, 0.40, 0.00, or 0.25 if missing."
  )

  add_component(
    gene, "tumor_selectivity_and_normal_safety", "known_safety_annotations",
    paste0(
      "known_tissue_penalty=", explicit_value(known_tissue_penalty),
      ";open_targets_penalty=", explicit_value(open_targets_penalty)
    ),
    known_safety, safety_known_weight, weights[["tumor_selectivity_and_normal_safety"]],
    known_safety * safety_known_weight * weights[["tumor_selectivity_and_normal_safety"]],
    c("known_tissue_safety_penalty_0_1", "open_targets_safety_penalty_0_1"),
    ifelse("known_safety_annotations" %in% conservative_safety_defaults, "missing_safety_data_conservative_subscore_0_25", "curated_penalties_subtracted_from_one"),
    safety_status,
    "known_safety = clip(1 - known_tissue_penalty - open_targets_safety_penalty, 0, 1)"
  )

  add_bucket(
    gene,
    "tumor_selectivity_and_normal_safety",
    "yes",
    safety_status,
    weights[["tumor_selectivity_and_normal_safety"]],
    safety_points,
    safety_missing,
    conservative_safety_defaults,
    "no",
    safety_final_rank_blocking,
    "Required safety data are needed for ordinary final ranking; missing safety data are conservative."
  )

  expression_fraction <- feature_num(gene, c("tumour_expression_fraction_tpm_ge_1", "tcga_gdc_fraction_tumours_above_expression_threshold"))
  compatible_alteration_fraction <- feature_num(gene, "tcga_gdc_mechanism_compatible_alteration_frequency")
  evaluable_patients <- feature_num(gene, "tcga_gdc_evaluable_patient_count")

  expression_coverage <- score_linear(expression_fraction, expr_bad, expr_good)
  genomic_coverage <- score_linear(compatible_alteration_fraction, genomic_bad, genomic_good)
  biomarker_coverage <- feature_num(gene, "biomarker_defined_population_score_0_1", default = 0)
  replication <- feature_num(gene, "external_patient_cohort_replication_score_0_1", default = 0)

  patient_missing <- character()
  if (is.na(evaluable_patients)) {
    patient_missing <- c(patient_missing, "tcga_gdc_evaluable_patient_count")
  }

  patient_status <- if (length(patient_missing) > 0) "not_scorable_missing_required_data" else "scorable"

  if (length(patient_missing) > 0) {
    add_issue(
      "ERROR",
      "missing_required_patient_data",
      gene,
      paste("Missing patient evidence features:", paste(patient_missing, collapse = ", ")),
      "Patient bucket receives zero; remaining buckets are not reweighted."
    )
  }

  expression_coverage <- ifelse(is.na(expression_coverage), 0, expression_coverage)
  genomic_coverage <- ifelse(is.na(genomic_coverage), 0, genomic_coverage)
  biomarker_coverage <- ifelse(is.na(biomarker_coverage), 0, clip01(biomarker_coverage))
  replication <- ifelse(is.na(replication), 0, clip01(replication))

  patient_score_0_1 <- if (patient_status == "not_scorable_missing_required_data") {
    0
  } else {
    sum(
      patient_expr_weight * expression_coverage,
      patient_genomic_weight * genomic_coverage,
      patient_biomarker_weight * biomarker_coverage,
      patient_replication_weight * replication
    )
  }

  patient_points <- patient_score_0_1 * weights[["patient_prevalence_and_genomics"]]
  patient_coverage_score <- max(expression_coverage, genomic_coverage, biomarker_coverage, na.rm = TRUE)
  if (!is.finite(patient_coverage_score)) {
    patient_coverage_score <- 0
  }

  add_component(
    gene, "patient_prevalence_and_genomics", "tumour_expression_coverage",
    expression_fraction, expression_coverage, patient_expr_weight, weights[["patient_prevalence_and_genomics"]],
    expression_coverage * patient_expr_weight * weights[["patient_prevalence_and_genomics"]],
    c("tumour_expression_fraction_tpm_ge_1", "tcga_gdc_fraction_tumours_above_expression_threshold"),
    "missing_optional_positive_evidence_scores_zero",
    patient_status,
    "expression_coverage = clip((expression_fraction - 0.20) / 0.60, 0, 1)"
  )

  add_component(
    gene, "patient_prevalence_and_genomics", "mechanism_compatible_alteration_prevalence",
    compatible_alteration_fraction, genomic_coverage, patient_genomic_weight, weights[["patient_prevalence_and_genomics"]],
    genomic_coverage * patient_genomic_weight * weights[["patient_prevalence_and_genomics"]],
    "tcga_gdc_mechanism_compatible_alteration_frequency",
    "missing_optional_positive_evidence_scores_zero",
    patient_status,
    "genomic_coverage = clip((compatible_alteration_fraction - 0.01) / 0.19, 0, 1)"
  )

  add_component(
    gene, "patient_prevalence_and_genomics", "biomarker_defined_patient_coverage",
    "not_available", biomarker_coverage, patient_biomarker_weight, weights[["patient_prevalence_and_genomics"]],
    biomarker_coverage * patient_biomarker_weight * weights[["patient_prevalence_and_genomics"]],
    "biomarker_defined_population_score_0_1",
    "missing_optional_positive_evidence_scores_zero",
    patient_status,
    "If no validated biomarker exists, biomarker_coverage = 0."
  )

  add_component(
    gene, "patient_prevalence_and_genomics", "independent_patient_cohort_replication",
    "not_available", replication, patient_replication_weight, weights[["patient_prevalence_and_genomics"]],
    replication * patient_replication_weight * weights[["patient_prevalence_and_genomics"]],
    "external_patient_cohort_replication_score_0_1",
    "missing_optional_positive_evidence_scores_zero",
    patient_status,
    "No external patient cohort = 0; same direction in one cohort = 0.5; at least two cohorts = 1."
  )

  add_bucket(
    gene,
    "patient_prevalence_and_genomics",
    "no",
    patient_status,
    weights[["patient_prevalence_and_genomics"]],
    patient_points,
    patient_missing,
    character(),
    "no",
    "no",
    "Missing optional positive patient evidence scores zero and does not reweight other features."
  )

  tract_modality <- modality_score(gene)
  tract_ligand <- ligand_score(gene)
  tract_structure <- structure_score(gene)

  max_phase <- feature_num(
    gene,
    c("max_clinical_phase", "open_targets_maximum_clinical_phase"),
    default = drug_num(gene, "max_clinical_phase", 0)
  )

  tract_clinical <- clinical_precedent_score(gene, max_phase)

  tractability_score_0_1 <- sum(
    tract_modality_weight * tract_modality,
    tract_ligand_weight * tract_ligand,
    tract_structure_weight * tract_structure,
    tract_clinical_weight * tract_clinical
  )

  tractability_points <- tractability_score_0_1 * weights[["tractability_and_clinical_precedent"]]

  add_component(
    gene, "tractability_and_clinical_precedent", "modality_specific_tractability",
    assigned_best_modality, tract_modality, tract_modality_weight, weights[["tractability_and_clinical_precedent"]],
    tract_modality * tract_modality_weight * weights[["tractability_and_clinical_precedent"]],
    c("assigned_best_modality_score_0_1", "chembl_tractability_score_0_1"),
    "missing_optional_positive_evidence_scores_zero",
    "scorable",
    "Strong = 1.00, predicted = 0.60, weak or indirect = 0.30, no evidence = 0.00."
  )

  add_component(
    gene, "tractability_and_clinical_precedent", "quality_ligand_or_probe_evidence",
    paste0(
      "known_compounds=", explicit_value(feature_num(gene, "known_compounds_count", default = drug_num(gene, "known_compounds_count", 0))),
      ";best_potency_nm=", explicit_value(feature_num(gene, "best_potency_nm", default = drug_num(gene, "best_potency_nm", NA_real_))),
      ";selectivity=", explicit_value(feature_num(gene, "selectivity_score_0_1", default = drug_num(gene, "selectivity_score_0_1", NA_real_)))
    ),
    tract_ligand, tract_ligand_weight, weights[["tractability_and_clinical_precedent"]],
    tract_ligand * tract_ligand_weight * weights[["tractability_and_clinical_precedent"]],
    c("known_compounds_count", "best_potency_nm", "selectivity_score_0_1", "independent_study_count"),
    "missing_optional_positive_evidence_scores_zero",
    "scorable",
    "Selective high-quality ligand = 1.00; probe = 0.70; limited selectivity activity = 0.40; weak compounds = 0.20; none = 0.00."
  )

  add_component(
    gene, "tractability_and_clinical_precedent", "structural_or_epitope_evidence",
    paste0(
      "structure_or_binding_site_evidence=", explicit_value(drug_value(gene, "structure_or_binding_site_evidence", "")),
      ";binding_site_evidence=", explicit_value(drug_value(gene, "binding_site_evidence", ""))
    ),
    tract_structure, tract_structure_weight, weights[["tractability_and_clinical_precedent"]],
    tract_structure * tract_structure_weight * weights[["tractability_and_clinical_precedent"]],
    "structure_or_binding_site_evidence",
    "missing_optional_positive_evidence_scores_zero",
    "scorable",
    "Relevant ligand or epitope structure = 1.00; structure without binding evidence = 0.70; predicted = 0.40; none = 0.00."
  )

  add_component(
    gene, "tractability_and_clinical_precedent", "clinical_precedent",
    max_phase, tract_clinical, tract_clinical_weight, weights[["tractability_and_clinical_precedent"]],
    tract_clinical * tract_clinical_weight * weights[["tractability_and_clinical_precedent"]],
    c("max_clinical_phase", "open_targets_maximum_clinical_phase"),
    "missing_optional_positive_evidence_scores_zero",
    "scorable",
    "Approved = 1.00; phase III = 0.90; phase II = 0.75; phase I = 0.55; preclinical = 0.25; none = 0.00."
  )

  add_bucket(
    gene,
    "tractability_and_clinical_precedent",
    "no",
    "scorable",
    weights[["tractability_and_clinical_precedent"]],
    tractability_points,
    character(),
    character(),
    "no",
    "no",
    "Missing optional tractability evidence scores zero and does not reweight other features."
  )

  lit <- literature_score(gene)
  literature_score_0_1 <- lit$score
  literature_points <- literature_score_0_1 * weights[["experimental_literature"]]

  if (lit$label_count == 0) {
    add_issue(
      "WARNING",
      "structured_literature_labels_missing",
      gene,
      "No accepted structured literature labels are available; raw PubMed record counts are not scored.",
      "Experimental literature bucket receives zero until accepted paper-level labels are available."
    )
  }

  add_component(
    gene, "experimental_literature", "accepted_structured_literature_evidence",
    lit$raw, literature_score_0_1, 1.00, weights[["experimental_literature"]],
    literature_points,
    "literature_llm_extracted_label_count",
    ifelse(lit$label_count == 0, "missing_optional_positive_evidence_scores_zero", "accepted_structured_labels_scored"),
    lit$status,
    "Code scores accepted labels from strongest causal evidence plus defined bonuses and penalties; paper count alone never increases score."
  )

  add_bucket(
    gene,
    "experimental_literature",
    "no",
    lit$status,
    weights[["experimental_literature"]],
    literature_points,
    character(),
    character(),
    "no",
    "no",
    "Literature contributes only through accepted structured labels."
  )

  total_score <- sum(
    dependency_points,
    safety_points,
    patient_points,
    tractability_points,
    literature_points,
    na.rm = TRUE
  )

  missing_required_buckets <- character()
  if (dependency_status == "not_scorable_missing_required_data") {
    missing_required_buckets <- c(missing_required_buckets, "dependency")
  }
  if (safety_status == "not_scorable_missing_required_data") {
    missing_required_buckets <- c(missing_required_buckets, "tumor_selectivity_and_normal_safety")
  }
  if (patient_status == "not_scorable_missing_required_data") {
    missing_required_buckets <- c(missing_required_buckets, "patient_prevalence_and_genomics")
  }

  if (length(missing_required_buckets) > 0) {
    score_status <- "provisional_score_missing_required_bucket"
  } else if (eligibility_decision == "eligible") {
    score_status <- "scored_eligible"
  } else if (eligibility_decision == "review_required") {
    score_status <- "scored_requires_review"
  } else {
    score_status <- "scored_not_in_normal_ranking"
  }

  if (length(missing_required_buckets) > 0) {
    rank_blockers <- c(rank_blockers, paste0("missing_required_bucket:", missing_required_buckets))
  }

  rank_release_status <- if (length(rank_blockers) == 0) {
    "rank_releasable"
  } else {
    "rank_withheld_pending_review"
  }

  normal_ranking_eligible <- ifelse(rank_release_status == "rank_releasable", "yes", "no")

  rank_order_category <- if (eligibility_decision == "eligible") {
    1
  } else if (eligibility_decision == "review_required") {
    2
  } else {
    3
  }

  score_rows[[length(score_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ensembl_gene_id,
    gene_name = gene_name,
    cancer_type = cancer_type,
    requested_modality = requested_modality,
    assigned_best_modality = assigned_best_modality,
    eligibility_decision = eligibility_decision,
    score_inclusion = score_inclusion,
    hard_exclude_reasons = hard_exclude_reasons,
    review_required_reasons = review_required_reasons,
    informational_flags = informational_flags,
    dependency_score_0_1 = round(dependency_score_0_1, 4),
    tumor_normal_safety_score_0_1 = round(safety_score_0_1, 4),
    patient_genomic_score_0_1 = round(patient_score_0_1, 4),
    tractability_score_0_1 = round(tractability_score_0_1, 4),
    literature_score_0_1 = round(literature_score_0_1, 4),
    dependency_score_points = round(dependency_points, 4),
    tumor_selectivity_and_normal_safety_points = round(safety_points, 4),
    patient_prevalence_and_genomics_points = round(patient_points, 4),
    tractability_and_clinical_precedent_points = round(tractability_points, 4),
    experimental_literature_points = round(literature_points, 4),
    total_score_0_100 = round(total_score, 4),
    total_score = round(total_score, 4),
    patient_coverage_score_0_1 = round(patient_coverage_score, 4),
    confidence_score_0_1 = NA_real_,
    confidence_category = "pending_assess_confidence_node",
    score_status = score_status,
    rank_order_category = rank_order_category,
    normal_ranking_eligible = normal_ranking_eligible,
    rank_release_status = rank_release_status,
    rank_withheld_reason = if (length(rank_blockers) == 0) "none" else paste(unique(rank_blockers), collapse = ";"),
    missing_required_buckets = if (length(missing_required_buckets) == 0) "none" else paste(missing_required_buckets, collapse = ";"),
    not_scorable_buckets = if (length(missing_required_buckets) == 0) "none" else paste(missing_required_buckets, collapse = ";"),
    conservative_missing_safety_default_applied = if (length(conservative_safety_defaults) == 0) "no" else "yes",
    conservative_missing_safety_defaults = if (length(conservative_safety_defaults) == 0) "none" else paste(conservative_safety_defaults, collapse = ";"),
    insufficient_sample_size_flag = dependency_insufficient_sample,
    depmap_relevant_cell_line_count = ifelse(is.na(dep_models), "not_available", as.character(dep_models)),
    tcga_gdc_evaluable_patient_count = ifelse(is.na(evaluable_patients), "not_available", as.character(evaluable_patients)),
    accepted_literature_label_count = lit$label_count,
    scoring_rule_version = scoring_rule_version,
    node_version = node_version,
    stringsAsFactors = FALSE
  )
}

scores <- do.call(rbind, score_rows)
components <- if (length(component_rows) == 0) data.frame(stringsAsFactors = FALSE) else do.call(rbind, component_rows)
buckets <- if (length(bucket_rows) == 0) data.frame(stringsAsFactors = FALSE) else do.call(rbind, bucket_rows)
audit <- if (length(audit_rows) == 0) data.frame(stringsAsFactors = FALSE) else do.call(rbind, audit_rows)

issues <- if (length(issue_rows) == 0) {
  data.frame(
    severity = character(),
    category = character(),
    approved_symbol = character(),
    message = character(),
    action = character(),
    stringsAsFactors = FALSE
  )
} else {
  do.call(rbind, issue_rows)
}

ranked <- scores[
  order(
    scores$rank_order_category,
    -as.numeric(scores$total_score_0_100),
    -as.numeric(scores$patient_coverage_score_0_1),
    scores$approved_symbol
  ),
  ,
  drop = FALSE
]

ranked$provisional_rank_before_confidence <- seq_len(nrow(ranked))
ranked$rank <- ranked$provisional_rank_before_confidence

normal_ranked <- ranked[ranked$normal_ranking_eligible == "yes", , drop = FALSE]
if (nrow(normal_ranked) > 0) {
  normal_ranked$normal_rank_before_confidence <- seq_len(nrow(normal_ranked))
}

formula_rows <- data.frame(
  score_bucket = c(
    "dependency",
    "tumor_selectivity_and_normal_safety",
    "patient_prevalence_and_genomics",
    "tractability_and_clinical_precedent",
    "experimental_literature"
  ),
  points_possible = as.numeric(weights),
  component_formula = c(
    "30 * (0.45 * clip((-median_Chronos - 0.30) / 0.70) + 0.35 * clip((dependent_fraction - 0.10) / 0.60) + 0.20 * clip(selectivity_difference / 0.50))",
    "25 * (0.30 * clip(matched_log2FC / 3) + 0.30 * clip(critical_log2FC / 3) + 0.15 * (1 - clip((critical_normal_p95_TPM - 1) / 9)) + 0.15 * protein_safety + 0.10 * clip(1 - safety_penalties))",
    "20 * (0.40 * clip((expression_fraction - 0.20) / 0.60) + 0.30 * clip((compatible_alteration_fraction - 0.01) / 0.19) + 0.20 * biomarker_coverage + 0.10 * replication)",
    "15 * (0.40 * modality_tractability + 0.20 * ligand_evidence + 0.20 * structural_or_epitope_evidence + 0.20 * clinical_precedent)",
    "10 * literature_value from accepted structured labels only"
  ),
  missing_data_rule = c(
    "Missing required dependency data makes the bucket not scorable. Insufficient model count keeps the score but blocks normal ranking until review and reduces confidence downstream.",
    "Missing required RNA safety data makes the bucket not scorable. Missing protein or curated safety evidence receives conservative subscore 0.25 and requires review.",
    "Missing required patient count makes the bucket not scorable. Missing optional positive evidence scores zero.",
    "Missing optional tractability evidence scores zero.",
    "Missing accepted literature labels scores zero. Raw PubMed paper count never increases the score."
  ),
  scoring_rule_version = scoring_rule_version,
  stringsAsFactors = FALSE
)

provenance <- data.frame(
  input_name = c(
    "post_gate_scoring_features",
    "post_gate_scoring_cohort",
    "drug_and_modality_record",
    "literature_extracted_labels",
    "scoring_config"
  ),
  path = c(
    features_path,
    targets_path,
    drug_record_path,
    literature_labels_path,
    config_path
  ),
  required = c("yes", "yes", "no", "no", "yes"),
  exists = c(
    file.exists(features_path),
    file.exists(targets_path),
    file.exists(drug_record_path),
    file.exists(literature_labels_path),
    file.exists(config_path)
  ),
  role = c(
    "Long-format raw features and quality flags after eligibility gates.",
    "Target-level eligibility decisions evaluated before score sorting.",
    "Drug, modality, structure and clinical precedent fields.",
    "Accepted structured literature labels. Optional until extraction is available.",
    "Versioned scoring weights and thresholds."
  ),
  node_version = node_version,
  run_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)

write_tsv(scores, scores_path)
write_tsv(ranked, ranked_path)
write_tsv(normal_ranked, normal_ranked_path)
write_tsv(scores, target_scores_tsv_path)
write.csv(scores, target_scores_csv_path, row.names = FALSE, quote = TRUE)
write_tsv(components, components_path)
write_tsv(buckets, bucket_path)
write_tsv(audit, audit_path)
write_tsv(formula_rows, formula_path)
write_tsv(provenance, provenance_path)
write.csv(issues, issues_path, row.names = FALSE, quote = TRUE, na = "")

summary <- list(
  status = if (any(issues$severity == "ERROR")) "WARNING" else if (nrow(issues) > 0) "WARNING" else "PASS",
  targets_scored = nrow(scores),
  eligible_targets = sum(scores$eligibility_decision == "eligible"),
  review_required_targets = sum(scores$eligibility_decision == "review_required"),
  hard_excluded_targets_in_scoring_input = sum(scores$eligibility_decision == "hard_exclude"),
  normal_ranking_eligible_targets = sum(scores$normal_ranking_eligible == "yes"),
  rank_withheld_targets = sum(scores$rank_release_status != "rank_releasable"),
  targets_with_missing_required_buckets = sum(scores$missing_required_buckets != "none"),
  targets_with_conservative_missing_safety_default = sum(scores$conservative_missing_safety_default_applied == "yes"),
  targets_with_insufficient_sample_size_flag = sum(scores$insufficient_sample_size_flag == "yes"),
  issue_count = nrow(issues),
  scoring_rule_version = scoring_rule_version,
  node_version = node_version,
  outputs = list(
    deterministic_target_scores = scores_path,
    ranked_target_scores = ranked_path,
    normal_ranked_target_scores = normal_ranked_path,
    target_scores_tsv = target_scores_tsv_path,
    target_scores_csv = target_scores_csv_path,
    score_components = components_path,
    bucket_scorability = bucket_path,
    score_audit_trail = audit_path,
    score_formula = formula_path,
    provenance = provenance_path,
    issues = issues_path,
    report = report_path
  )
)

write_json(summary, summary_json_path)

summary_tsv <- data.frame(
  metric = names(summary)[names(summary) != "outputs"],
  value = vapply(summary[names(summary) != "outputs"], function(x) paste(x, collapse = ";"), character(1)),
  stringsAsFactors = FALSE
)
write_tsv(summary_tsv, summary_tsv_path)

render_table <- function(df, cols, limit = 30) {
  if (nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  cols <- intersect(cols, colnames(df))
  df <- df[seq_len(min(limit, nrow(df))), cols, drop = FALSE]

  header <- paste0("<tr>", paste0("<th>", html_escape(cols), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table>", header, paste(rows, collapse = "\n"), "</table>")
}

issues_html <- if (nrow(issues) == 0) {
  "<p>No scoring issues were recorded.</p>"
} else {
  render_table(
    issues,
    c("severity", "category", "approved_symbol", "message", "action"),
    50
  )
}

ranked_html <- render_table(
  ranked,
  c(
    "rank",
    "approved_symbol",
    "eligibility_decision",
    "total_score_0_100",
    "dependency_score_points",
    "tumor_selectivity_and_normal_safety_points",
    "patient_prevalence_and_genomics_points",
    "tractability_and_clinical_precedent_points",
    "experimental_literature_points",
    "patient_coverage_score_0_1",
    "normal_ranking_eligible",
    "rank_release_status",
    "rank_withheld_reason",
    "assigned_best_modality"
  ),
  30
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Deterministic Target Scores</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;line-height:1.4}",
  "table{border-collapse:collapse;margin:12px 0;width:100%;font-size:12px}",
  "th,td{border:1px solid #ccc;padding:6px;text-align:left;vertical-align:top}",
  "th{background:#f2f2f2}",
  "code{background:#f7f7f7;padding:2px 4px}",
  "</style></head><body>\n",
  "<h1>Deterministic target scores</h1>\n",
  "<p>This node calculates transparent rule-based scores after eligibility and safety gates. Missing required data do not increase scores, missing optional positive evidence scores zero, missing safety evidence is conservative, and final confidence-aware ranking is completed downstream.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Status: <code>", html_escape(summary$status), "</code></li>",
  "<li>Targets scored: <code>", summary$targets_scored, "</code></li>",
  "<li>Eligible targets: <code>", summary$eligible_targets, "</code></li>",
  "<li>Review-required targets: <code>", summary$review_required_targets, "</code></li>",
  "<li>Normal-ranking eligible targets: <code>", summary$normal_ranking_eligible_targets, "</code></li>",
  "<li>Rank-withheld targets: <code>", summary$rank_withheld_targets, "</code></li>",
  "<li>Targets with missing required buckets: <code>", summary$targets_with_missing_required_buckets, "</code></li>",
  "<li>Targets with conservative missing-safety defaults: <code>", summary$targets_with_conservative_missing_safety_default, "</code></li>",
  "</ul>\n",
  "<h2>Provisional ranking before confidence assessment</h2>\n",
  ranked_html,
  "<h2>Issues</h2>\n",
  issues_html,
  "<h2>Output files</h2>\n",
  "<ul>",
  "<li><code>", html_escape(scores_path), "</code></li>",
  "<li><code>", html_escape(ranked_path), "</code></li>",
  "<li><code>", html_escape(normal_ranked_path), "</code></li>",
  "<li><code>", html_escape(components_path), "</code></li>",
  "<li><code>", html_escape(bucket_path), "</code></li>",
  "<li><code>", html_escape(audit_path), "</code></li>",
  "<li><code>", html_escape(formula_path), "</code></li>",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = report_path)

message("Calculated deterministic target scores.")
message("Status: ", summary$status)
message("Targets scored: ", summary$targets_scored)
message("Normal-ranking eligible targets: ", summary$normal_ranking_eligible_targets)
message("Rank-withheld targets: ", summary$rank_withheld_targets)
message("Outputs written to data/processed/ and outputs/.")