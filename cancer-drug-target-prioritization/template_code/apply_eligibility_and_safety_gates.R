#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

target_features_path <- file.path(processed_dir, "target_features.tsv")
target_record_path <- file.path(processed_dir, "integrated_target_feature_record.tsv")
integration_qc_path <- file.path(processed_dir, "feature_integration_quality_control.tsv")
validated_targets_path <- file.path(processed_dir, "validated_targets.tsv")
normal_safety_record_path <- file.path(processed_dir, "normal_tissue_and_protein_safety_record.tsv")
rna_protein_discrepancies_path <- file.path(processed_dir, "rna_protein_discrepancies.tsv")
drug_record_path <- file.path(processed_dir, "drug_and_modality_record.tsv")
tcga_record_path <- file.path(processed_dir, "tcga_gdc_patient_genomics_record.tsv")
literature_labels_path <- file.path(processed_dir, "literature_evidence_extracted_labels.tsv")
scoring_config_path <- "config/scoring_config.yaml"
mechanism_rules_path <- "config/mechanism_rules.tsv"

gate_results_out <- file.path(processed_dir, "eligibility_gate_results.tsv")
target_flags_out <- file.path(processed_dir, "target_flags.tsv")
target_flags_csv_out <- file.path(processed_dir, "target_flags.csv")
target_flags_outputs_csv <- file.path(outputs_dir, "target_flags.csv")
gated_features_out <- file.path(processed_dir, "gated_target_features.tsv")
scoring_features_out <- file.path(processed_dir, "scoring_target_features.tsv")
scoring_targets_out <- file.path(processed_dir, "scoring_cohort_targets.tsv")
excluded_targets_out <- file.path(processed_dir, "excluded_targets.tsv")
review_targets_out <- file.path(processed_dir, "review_required_targets.tsv")
critical_tissue_flags_out <- file.path(processed_dir, "critical_tissue_safety_flags.tsv")
common_essential_flags_out <- file.path(processed_dir, "depmap_common_essential_flags.tsv")
open_targets_safety_flags_out <- file.path(processed_dir, "open_targets_safety_flags.tsv")
provenance_out <- file.path(processed_dir, "eligibility_and_safety_gate_provenance.tsv")
issues_out <- file.path(processed_dir, "apply_eligibility_and_safety_gates_issues.csv")
summary_json_out <- file.path(processed_dir, "apply_eligibility_and_safety_gates_summary.json")
summary_tsv_out <- file.path(processed_dir, "apply_eligibility_and_safety_gates_summary.tsv")
summary_alias_json_out <- file.path(processed_dir, "eligibility_summary.json")
summary_alias_tsv_out <- file.path(processed_dir, "eligibility_summary.tsv")
report_out <- file.path(outputs_dir, "apply_eligibility_and_safety_gates_report.html")

rule_version <- "eligibility_and_safety_gates_v1.3_literature_aware"

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop("Required file does not exist: ", path, call. = FALSE)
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

write_tsv <- function(x, path) {
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

clean <- function(x, default = "") {
  if (length(x) == 0) return(default)
  x <- as.character(x[1])
  if (is.na(x)) return(default)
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

lower <- function(x) {
  tolower(clean(x))
}

lower_vec <- function(x) {
  tolower(clean_vec(x))
}

as_num <- function(x, default = NA_real_) {
  value <- clean(x, "")
  if (value == "") return(default)
  out <- suppressWarnings(as.numeric(value))
  if (length(out) == 0 || is.na(out)) default else out
}

as_num_vec <- function(x, default = NA_real_) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- trimws(x)
  out <- suppressWarnings(as.numeric(x))
  out[x == "" | is.na(out)] <- default
  out
}

is_yes <- function(x) {
  lower(x) %in% c("yes", "true", "1", "y")
}

signal_present <- function(x) {
  value <- lower(x)
  value != "" && !value %in% c("none", "no", "false", "0", "na", "not_available", "not available", "not_stated")
}

paste_unique <- function(x) {
  x <- unique(clean_vec(x))
  x <- x[x != ""]
  x <- x[!lower_vec(x) %in% c("none", "na", "not_available", "not available")]
  if (length(x) == 0) "none" else paste(x, collapse = ";")
}

pick_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) NA_character_ else hit[1]
}

html_escape <- function(x) {
  x <- clean_vec(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

yaml_number <- function(path, key, default) {
  if (!file.exists(path)) return(default)

  lines <- readLines(path, warn = FALSE)
  pattern <- paste0("^\\s*", key, "\\s*:\\s*([-0-9.]+)")
  hit <- grep(pattern, lines, value = TRUE)

  if (length(hit) == 0) return(default)

  value <- suppressWarnings(as.numeric(sub(pattern, "\\1", hit[1])))
  if (is.na(value)) default else value
}

row_count <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  max(length(readLines(path, warn = FALSE)) - 1L, 0L)
}

record_value <- function(df, gene, column, default = "") {
  if (nrow(df) == 0 || !column %in% colnames(df)) return(default)

  gene_col <- pick_col(df, c("approved_symbol", "approved_hgnc_symbol", "gene"))
  if (is.na(gene_col)) return(default)

  rows <- df[clean_vec(df[[gene_col]]) == gene, , drop = FALSE]
  if (nrow(rows) == 0) return(default)

  clean(rows[[column]][1], default)
}

feature_rows <- function(features, gene, names) {
  features[
    clean_vec(features$approved_symbol) == gene &
      clean_vec(features$feature_name) %in% names,
    ,
    drop = FALSE
  ]
}

feature_raw <- function(features, gene, names, default = "") {
  rows <- feature_rows(features, gene, names)
  if (nrow(rows) == 0) return(default)

  value <- clean(rows$raw_value[1])
  if (value == "") default else value
}

feature_num <- function(features, gene, names, value_column = "raw_value", default = NA_real_) {
  rows <- feature_rows(features, gene, names)
  if (nrow(rows) == 0 || !value_column %in% colnames(rows)) return(default)

  for (value in rows[[value_column]]) {
    parsed <- suppressWarnings(as.numeric(value))
    if (!is.na(parsed)) return(parsed)
  }

  default
}

accepted_literature_rows <- function(labels, gene) {
  if (nrow(labels) == 0) return(labels[FALSE, , drop = FALSE])

  gene_col <- pick_col(labels, c("approved_symbol", "gene"))
  if (is.na(gene_col)) return(labels[FALSE, , drop = FALSE])

  rows <- labels[clean_vec(labels[[gene_col]]) == gene, , drop = FALSE]

  if ("fallback_record" %in% colnames(rows)) {
    rows <- rows[!lower_vec(rows$fallback_record) %in% c("true", "yes", "1"), , drop = FALSE]
  }

  if ("label_status" %in% colnames(rows)) {
    rows <- rows[lower_vec(rows$label_status) %in% c("accepted", "approved", "curated"), , drop = FALSE]
  }

  if ("needs_extraction_review" %in% colnames(rows)) {
    rows <- rows[!lower_vec(rows$needs_extraction_review) %in% c("true", "yes", "1"), , drop = FALSE]
  }

  rows
}

all_literature_rows_for_gene <- function(labels, gene) {
  if (nrow(labels) == 0) return(labels[FALSE, , drop = FALSE])
  gene_col <- pick_col(labels, c("approved_symbol", "gene"))
  if (is.na(gene_col)) return(labels[FALSE, , drop = FALSE])
  labels[clean_vec(labels[[gene_col]]) == gene, , drop = FALSE]
}

literature_yes <- function(rows, col) {
  if (nrow(rows) == 0 || !col %in% colnames(rows)) return(rep(FALSE, nrow(rows)))
  lower_vec(rows[[col]]) %in% c("yes", "true", "1")
}

literature_text <- function(rows, col) {
  if (nrow(rows) == 0 || !col %in% colnames(rows)) return(rep("", nrow(rows)))
  lower_vec(rows[[col]])
}

target_features <- read_tsv(target_features_path, required = TRUE)
target_record <- read_tsv(target_record_path, required = TRUE)
validated_targets <- read_tsv(validated_targets_path, required = TRUE)
integration_qc <- read_tsv(integration_qc_path, required = FALSE)
normal_safety_record <- read_tsv(normal_safety_record_path, required = FALSE)
rna_protein_discrepancies <- read_tsv(rna_protein_discrepancies_path, required = FALSE)
drug_record <- read_tsv(drug_record_path, required = FALSE)
tcga_record <- read_tsv(tcga_record_path, required = FALSE)
literature_labels <- read_tsv(literature_labels_path, required = FALSE)
mechanism_rules <- read_tsv(mechanism_rules_path, required = FALSE)

required_feature_cols <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "cancer_type",
  "evidence_domain",
  "feature_name",
  "raw_value",
  "normalized_subscore",
  "data_source",
  "source_version",
  "retrieval_date",
  "sample_count",
  "quality_flag"
)

missing_feature_cols <- setdiff(required_feature_cols, colnames(target_features))
if (length(missing_feature_cols) > 0) {
  stop(
    "target_features.tsv missing required columns: ",
    paste(missing_feature_cols, collapse = ", "),
    call. = FALSE
  )
}

if (!"scoring_use" %in% colnames(target_features)) {
  target_features$scoring_use <- ""
}

target_features$approved_symbol <- clean_vec(target_features$approved_symbol)
target_features$feature_name <- clean_vec(target_features$feature_name)
target_features$cancer_type <- clean_vec(target_features$cancer_type)

validated_symbol_col <- pick_col(validated_targets, c("approved_hgnc_symbol", "approved_symbol", "gene"))
if (is.na(validated_symbol_col)) {
  stop("validated_targets.tsv must contain approved_hgnc_symbol, approved_symbol, or gene.", call. = FALSE)
}
validated_targets[[validated_symbol_col]] <- clean_vec(validated_targets[[validated_symbol_col]])

record_symbol_col <- pick_col(target_record, c("approved_symbol", "approved_hgnc_symbol", "gene"))
if (is.na(record_symbol_col)) {
  stop("integrated_target_feature_record.tsv must contain approved_symbol or gene.", call. = FALSE)
}
target_record[[record_symbol_col]] <- clean_vec(target_record[[record_symbol_col]])

genes <- unique(c(
  validated_targets[[validated_symbol_col]],
  target_record[[record_symbol_col]],
  target_features$approved_symbol
))
genes <- genes[genes != ""]

if (length(genes) == 0) {
  stop("No target genes were found for eligibility gating.", call. = FALSE)
}

minimum_models_required <- yaml_number(scoring_config_path, "minimum_models_required", 5)
low_confidence_model_count_upper <- yaml_number(scoring_config_path, "low_confidence_model_count_upper", 9)
common_essential_global_dependent_fraction <- yaml_number(scoring_config_path, "common_essential_global_dependent_fraction", 0.9)
critical_normal_rna_unsafe_tpm <- yaml_number(scoring_config_path, "critical_normal_rna_unsafe_tpm", 10)

surface_modality_pattern <- "adc|antibody_drug_conjugate|antibody-drug|antibody|bispecific|car[-_ ]?t|cart"
cell_killing_surface_pattern <- "adc|antibody_drug_conjugate|antibody-drug|bispecific|car[-_ ]?t|cart|cell[-_ ]?killing|cytotoxic"

gate_rows <- list()
issue_rows <- list()
target_flag_rows <- list()

add_issue <- function(severity, item, detail) {
  issue_rows[[length(issue_rows) + 1]] <<- data.frame(
    severity = severity,
    item = item,
    detail = detail,
    stringsAsFactors = FALSE
  )
}

add_gate <- function(gene, cancer_type, gate_category, gate_type, gate_decision, evidence_features, evidence_values, rationale) {
  gate_rows[[length(gate_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    cancer_type = cancer_type,
    gate_category = gate_category,
    gate_type = gate_type,
    gate_decision = gate_decision,
    evidence_features = paste_unique(evidence_features),
    evidence_values = paste_unique(evidence_values),
    scoring_rule_version = rule_version,
    rationale = clean(rationale),
    stringsAsFactors = FALSE
  )
}

for (gene in genes) {
  cancer_type <- record_value(validated_targets, gene, "cancer_type", "")
  if (cancer_type == "") cancer_type <- record_value(target_record, gene, "cancer_type", "")

  ensembl_gene_id <- record_value(validated_targets, gene, "ensembl_gene_id", "")
  if (ensembl_gene_id == "") ensembl_gene_id <- record_value(target_record, gene, "ensembl_gene_id", "")

  gene_name <- record_value(validated_targets, gene, "gene_name", "")
  mapping_status <- lower(record_value(validated_targets, gene, "mapping_status", ""))
  mapping_warning <- lower(record_value(validated_targets, gene, "mapping_warning", ""))
  protein_status <- lower(record_value(validated_targets, gene, "protein_coding_status", ""))
  requested_modality <- lower(record_value(validated_targets, gene, "requested_modality", "any"))

  integration_status <- lower(record_value(target_record, gene, "integration_quality_status", ""))
  integration_flags <- lower(record_value(target_record, gene, "quality_flags", ""))

  depmap_model_count <- feature_num(target_features, gene, "depmap_relevant_cell_line_count", default = NA_real_)
  depmap_global_dependent_fraction <- feature_num(target_features, gene, "depmap_global_dependent_fraction", default = NA_real_)
  depmap_common_status <- lower(feature_raw(target_features, gene, "depmap_common_essential_status", default = ""))

  critical_normal_p95 <- feature_num(
    target_features,
    gene,
    c("highest_critical_tissue_rna_p95_tpm", "gtex_highest_critical_normal_p95_tpm"),
    default = NA_real_
  )

  normal_safety_score <- feature_num(
    target_features,
    gene,
    "normal_tissue_safety_score_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "normal_tissue_safety_score_0_1", default = NA_real_)
  )

  protein_safety_score <- feature_num(
    target_features,
    gene,
    "protein_safety_subscore_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "protein_safety_subscore_0_1", default = NA_real_)
  )

  known_safety_penalty <- feature_num(
    target_features,
    gene,
    "known_tissue_safety_penalty_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "known_tissue_safety_penalty_0_1", default = 0)
  )

  open_targets_safety_penalty <- feature_num(
    target_features,
    gene,
    "open_targets_safety_penalty_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "open_targets_safety_penalty_0_1", default = 0)
  )

  tumour_to_critical_log2fc <- feature_num(
    target_features,
    gene,
    "tumour_to_highest_critical_normal_log2fc",
    default = NA_real_
  )

  clinical_phase <- max(
    feature_num(target_features, gene, "max_clinical_phase", default = 0),
    feature_num(target_features, gene, "open_targets_maximum_clinical_phase", default = 0),
    na.rm = TRUE
  )
  if (!is.finite(clinical_phase)) clinical_phase <- 0

  assigned_modality_score <- feature_num(
    target_features,
    gene,
    "assigned_best_modality_score_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "assigned_best_modality_score_0_1", default = 0)
  )

  tractability_score <- feature_num(
    target_features,
    gene,
    "chembl_tractability_score_0_1",
    value_column = "normalized_subscore",
    default = feature_num(target_features, gene, "chembl_tractability_score_0_1", default = 0)
  )

  literature_resistance_count <- feature_num(target_features, gene, "literature_theme_resistance_record_count", default = 0)
  literature_toxicity_count <- feature_num(target_features, gene, "literature_theme_toxicity_record_count", default = 0)

  target_role <- lower(record_value(mechanism_rules, gene, "target_role", ""))
  direct_inhibition_allowed <- lower(record_value(mechanism_rules, gene, "direct_inhibition_allowed", ""))
  incompatible_modalities <- lower(record_value(mechanism_rules, gene, "incompatible_modalities", ""))
  mechanism_notes <- lower(record_value(mechanism_rules, gene, "mechanism_notes", ""))

  assigned_modality <- lower(record_value(drug_record, gene, "assigned_best_modality", ""))
  drug_review_flags <- lower(record_value(drug_record, gene, "review_flags", ""))

  critical_protein_level <- lower(record_value(normal_safety_record, gene, "worst_critical_tissue_protein_detection_level", ""))
  critical_protein_tissue <- record_value(normal_safety_record, gene, "worst_critical_tissue_protein_detection_tissue", "")
  missing_protein_flag <- lower(record_value(normal_safety_record, gene, "missing_protein_data_flag", ""))
  safety_class <- lower(record_value(normal_safety_record, gene, "safety_class", ""))
  critical_tissue_flags <- lower(record_value(normal_safety_record, gene, "critical_tissue_flags", ""))
  discrepancy_type <- lower(record_value(rna_protein_discrepancies, gene, "discrepancy_type", ""))

  population_context <- lower(record_value(tcga_record, gene, "population_context", ""))
  mutation_classes <- record_value(tcga_record, gene, "mutation_classes", "")
  mechanism_compatible_classes <- record_value(tcga_record, gene, "mechanism_compatible_classes", "")

  accepted_labels <- accepted_literature_rows(literature_labels, gene)
  all_gene_labels <- all_literature_rows_for_gene(literature_labels, gene)

  accepted_literature_label_count <- nrow(accepted_labels)
  structured_label_count <- nrow(all_gene_labels)
  fallback_literature_count <- if (nrow(all_gene_labels) > 0 && "fallback_record" %in% colnames(all_gene_labels)) {
    sum(lower_vec(all_gene_labels$fallback_record) %in% c("true", "yes", "1"))
  } else {
    0
  }

  literature_file_available <- file.exists(literature_labels_path) && nrow(literature_labels) > 0
  literature_labels_available_for_gene <- structured_label_count > 0
  literature_extraction_incomplete <- !literature_file_available || !literature_labels_available_for_gene || fallback_literature_count > 0

  label_direction <- literature_text(all_gene_labels, "evidence_direction")
  label_model <- literature_text(all_gene_labels, "model")
  label_resistance <- literature_yes(all_gene_labels, "resistance_evidence")
  label_toxicity <- literature_yes(all_gene_labels, "toxicity_evidence")
  label_in_vivo <- literature_yes(all_gene_labels, "in_vivo_evidence")
  label_human <- literature_yes(all_gene_labels, "human_therapeutic_evidence")
  label_causal <- literature_yes(all_gene_labels, "causal_intervention")

  accepted_functional_literature <- accepted_literature_label_count > 0 &&
    any(literature_yes(accepted_labels, "causal_intervention") |
          literature_yes(accepted_labels, "in_vivo_evidence") |
          literature_yes(accepted_labels, "human_therapeutic_evidence"))

  contradictory_in_vivo_evidence <- structured_label_count > 0 &&
    any(label_in_vivo & label_direction %in% c("negative", "mixed"))

  clinical_failure_target_biology <- structured_label_count > 0 &&
    any(label_resistance & (label_human | grepl("clinical|human|patient|trial", label_model)))

  accepted_toxicity_evidence <- structured_label_count > 0 && any(label_toxicity)

  cell_surface_candidate <- lower(feature_raw(
    target_features,
    gene,
    "cell_surface_modality_candidate",
    default = record_value(target_record, gene, "cell_surface_modality_candidate", "no")
  )) == "yes"

  cell_surface_cell_killing_candidate <- lower(feature_raw(
    target_features,
    gene,
    "cell_surface_cell_killing_modality_candidate",
    default = "no"
  )) == "yes"

  cell_surface_hard_stop_flag <- lower(feature_raw(
    target_features,
    gene,
    "cell_surface_hard_stop_flag",
    default = record_value(target_record, gene, "cell_surface_hard_stop_flag", "no")
  )) == "yes"

  cell_surface_review_required_flag <- lower(feature_raw(
    target_features,
    gene,
    "cell_surface_review_required_flag",
    default = record_value(target_record, gene, "cell_surface_review_required_flag", "no")
  )) == "yes"

  cell_surface_accessibility_status <- feature_raw(
    target_features,
    gene,
    "cell_surface_accessibility_status",
    default = record_value(target_record, gene, "cell_surface_accessibility_status", "")
  )

  tumour_cell_surface_coverage_status <- feature_raw(
    target_features,
    gene,
    "tumour_cell_surface_coverage_status",
    default = record_value(target_record, gene, "tumour_cell_surface_coverage_status", "")
  )

  cell_surface_normal_cell_risk_status <- feature_raw(
    target_features,
    gene,
    "cell_surface_normal_cell_risk_status",
    default = record_value(target_record, gene, "cell_surface_normal_cell_risk_status", "")
  )

  requested_explicit_surface_modality <- grepl(surface_modality_pattern, requested_modality, ignore.case = TRUE, perl = TRUE)
  assigned_explicit_surface_modality <- grepl(surface_modality_pattern, assigned_modality, ignore.case = TRUE, perl = TRUE)
  explicitly_evaluating_surface_modality <- requested_explicit_surface_modality || assigned_explicit_surface_modality

  requested_cell_killing_surface_modality <- grepl(cell_killing_surface_pattern, requested_modality, ignore.case = TRUE, perl = TRUE)
  assigned_cell_killing_surface_modality <- grepl(cell_killing_surface_pattern, assigned_modality, ignore.case = TRUE, perl = TRUE)
  explicitly_evaluating_cell_killing_surface_modality <- requested_cell_killing_surface_modality || assigned_cell_killing_surface_modality

  cell_surface_modality_relevant <- cell_surface_candidate && explicitly_evaluating_surface_modality
  active_cell_surface_hard_stop <- cell_surface_modality_relevant && cell_surface_hard_stop_flag
  active_cell_surface_review <- cell_surface_modality_relevant && cell_surface_review_required_flag
  surface_safety_not_clear_for_alternative_modality <- cell_surface_candidate && cell_surface_hard_stop_flag && !cell_surface_modality_relevant

  invalid_identifier <- mapping_status %in% c("unknown", "invalid", "ambiguous", "ambiguous_alias") ||
    grepl("ambiguous|unknown|invalid", mapping_warning, ignore.case = TRUE)

  non_protein_coding <- protein_status != "" && protein_status != "protein_coding"

  unsupported_first_version_modality <- requested_modality != "" &&
    requested_modality != "any" &&
    grepl("tcr|neoantigen", requested_modality, ignore.case = TRUE, perl = TRUE)

  common_essential <- depmap_common_status %in% c("yes", "true", "common_essential") ||
    (!is.na(depmap_global_dependent_fraction) && depmap_global_dependent_fraction >= common_essential_global_dependent_fraction)

  insufficient_depmap_models <- is.na(depmap_model_count) || depmap_model_count < minimum_models_required
  low_depmap_confidence <- !is.na(depmap_model_count) &&
    depmap_model_count >= minimum_models_required &&
    depmap_model_count <= low_confidence_model_count_upper

  alternative_functional_evidence <- accepted_functional_literature ||
    (!is.na(feature_num(target_features, gene, "tcga_gdc_mechanism_compatible_alteration_frequency", default = NA_real_)) &&
       feature_num(target_features, gene, "tcga_gdc_mechanism_compatible_alteration_frequency", default = 0) > 0.05)

  no_models_and_no_alternative_functional_evidence <- insufficient_depmap_models && !alternative_functional_evidence

  broad_or_critical_normal_expression <- (!is.na(critical_normal_p95) && critical_normal_p95 >= critical_normal_rna_unsafe_tpm) ||
    (!is.na(normal_safety_score) && normal_safety_score < 0.6) ||
    grepl("broad|critical|unsafe|liability", safety_class, ignore.case = TRUE) ||
    signal_present(critical_tissue_flags)

  strong_critical_normal_expression_without_window <- (!is.na(critical_normal_p95) && critical_normal_p95 >= critical_normal_rna_unsafe_tpm) &&
    (!is.na(normal_safety_score) && normal_safety_score <= 0.25) &&
    clinical_phase < 2

  missing_or_weak_protein_safety <- missing_protein_flag %in% c("yes", "true", "1") ||
    is.na(protein_safety_score) ||
    protein_safety_score <= 0.25 ||
    critical_protein_level %in% c("high", "medium")

  known_safety_annotation <- known_safety_penalty > 0 ||
    open_targets_safety_penalty > 0 ||
    accepted_toxicity_evidence

  strong_rna_protein_disagreement <- grepl("strong|discordant|disagreement", discrepancy_type, ignore.case = TRUE)

  direct_inhibition_like <- requested_modality %in% c("any", "small_molecule", "small molecule", "small_molecule_inhibitor", "inhibitor", "degrader") ||
    grepl("inhibitor|degrader|small", assigned_modality, ignore.case = TRUE)

  tumour_suppressor_direct_inhibition <- grepl("tumou?r_suppressor|tumor suppressor|loss_of_function", target_role, ignore.case = TRUE) &&
    direct_inhibition_like &&
    direct_inhibition_allowed %in% c("no", "false", "0")

  mechanism_incompatible <- FALSE
  if (signal_present(incompatible_modalities)) {
    mechanism_incompatible <- grepl(requested_modality, incompatible_modalities, fixed = TRUE) ||
      grepl(assigned_modality, incompatible_modalities, fixed = TRUE)
  }

  if (tumour_suppressor_direct_inhibition) {
    mechanism_incompatible <- TRUE
  }

  intervention_may_promote_tumour_growth <- grepl("promote.*tumou?r|promote.*cancer|growth promoting", mechanism_notes, ignore.case = TRUE)

  target_requires_undefined_biomarker <- grepl("biomarker", population_context, ignore.case = TRUE) &&
    !signal_present(mutation_classes) &&
    !signal_present(mechanism_compatible_classes)

  critical_normal_protein_cell_killing <- explicitly_evaluating_cell_killing_surface_modality &&
    critical_protein_level %in% c("medium", "high")

  hard_reasons <- character()
  review_reasons <- character()
  info_flags <- character()

  if (invalid_identifier) {
    hard_reasons <- c(hard_reasons, "invalid_or_ambiguous_gene_identifier")
    add_gate(gene, cancer_type, "identifier", "hard_stop", "hard_exclude", "mapping_status", mapping_status, "Invalid or ambiguous identifier.")
  } else {
    add_gate(gene, cancer_type, "identifier", "pass", "pass", "mapping_status", mapping_status, "Identifier is usable.")
  }

  if (non_protein_coding) {
    hard_reasons <- c(hard_reasons, "non_protein_coding_target")
    add_gate(gene, cancer_type, "initial_scope", "hard_stop", "hard_exclude", "protein_coding_status", protein_status, "The first implementation supports protein-coding genes.")
  }

  if (unsupported_first_version_modality) {
    hard_reasons <- c(hard_reasons, "unsupported_first_version_modality")
    add_gate(gene, cancer_type, "modality_scope", "hard_stop", "hard_exclude", "requested_modality", requested_modality, "This modality should be handled by a separate branch.")
  }

  if (no_models_and_no_alternative_functional_evidence) {
    hard_reasons <- c(hard_reasons, "no_relevant_models_without_alternative_functional_evidence")
    add_gate(gene, cancer_type, "functional_evidence", "hard_stop", "hard_exclude", "depmap_relevant_cell_line_count", depmap_model_count, "No sufficient cancer models and no accepted alternative functional evidence.")
  } else if (insufficient_depmap_models) {
    review_reasons <- c(review_reasons, "insufficient_depmap_models")
    add_gate(gene, cancer_type, "functional_evidence", "review", "review_required", "depmap_relevant_cell_line_count", depmap_model_count, "Fewer than five relevant DepMap models.")
  } else if (low_depmap_confidence) {
    review_reasons <- c(review_reasons, "low_depmap_model_count")
    add_gate(gene, cancer_type, "functional_evidence", "review", "review_required", "depmap_relevant_cell_line_count", depmap_model_count, "Five to nine relevant DepMap models; confidence should be reduced.")
  }

  if (common_essential) {
    review_reasons <- c(review_reasons, "common_essential")
    add_gate(gene, cancer_type, "common_essentiality", "review", "review_required", "depmap_global_dependent_fraction", depmap_global_dependent_fraction, "Common-essential targets require review.")
  }

  if (strong_critical_normal_expression_without_window) {
    hard_reasons <- c(hard_reasons, "strong_critical_normal_expression_without_window")
    add_gate(gene, cancer_type, "normal_tissue_safety", "hard_stop", "hard_exclude", c("critical_normal_rna_p95_tpm", "normal_tissue_safety_score_0_1"), c(critical_normal_p95, normal_safety_score), "Strong critical-normal expression without credible therapeutic-window evidence.")
  } else if (broad_or_critical_normal_expression) {
    review_reasons <- c(review_reasons, "broad_or_critical_normal_tissue_expression")
    add_gate(gene, cancer_type, "normal_tissue_safety", "review", "review_required", c("critical_normal_rna_p95_tpm", "normal_tissue_safety_score_0_1"), c(critical_normal_p95, normal_safety_score), "Broad or critical normal-tissue expression requires review.")
  }

  if (missing_or_weak_protein_safety) {
    review_reasons <- c(review_reasons, "missing_or_weak_protein_safety_data")
    add_gate(gene, cancer_type, "protein_safety", "review", "review_required", c("protein_safety_subscore_0_1", "critical_protein_level"), c(protein_safety_score, critical_protein_level), "Protein safety data are missing, weak, or show critical-tissue protein detection.")
  }

  if (known_safety_annotation) {
    review_reasons <- c(review_reasons, "known_safety_annotation")
    add_gate(gene, cancer_type, "known_safety", "review", "review_required", c("known_tissue_safety_penalty_0_1", "open_targets_safety_penalty_0_1"), c(known_safety_penalty, open_targets_safety_penalty), "Known safety or toxicity evidence requires review.")
  }

  if (critical_normal_protein_cell_killing) {
    hard_reasons <- c(hard_reasons, "strong_protein_expression_in_critical_normal_cells_for_cell_killing_modality")
    add_gate(gene, cancer_type, "cell_killing_modality_safety", "hard_stop", "hard_exclude", c("critical_protein_level", "requested_modality", "assigned_best_modality"), c(critical_protein_level, requested_modality, assigned_modality), "Cell-killing surface modality conflicts with critical-normal protein expression.")
  }

  if (active_cell_surface_hard_stop) {
    hard_reasons <- c(hard_reasons, "cell_surface_normal_cell_hard_stop")
    add_gate(gene, cancer_type, "cell_surface_normal_cell_risk", "hard_stop", "hard_exclude", "cell_surface_normal_cell_risk_status", cell_surface_normal_cell_risk_status, "Cell-surface branch hard-stop is active for the evaluated modality.")
  } else if (surface_safety_not_clear_for_alternative_modality) {
    info_flags <- c(info_flags, "cell_surface_modality_safety_not_clear_for_alternative_modality")
    add_gate(gene, cancer_type, "cell_surface_normal_cell_risk", "informational", "not_active", "cell_surface_normal_cell_risk_status", cell_surface_normal_cell_risk_status, "Cell-surface risk is retained as context but is not active for the current non-surface modality.")
  }

  if (active_cell_surface_review) {
    review_reasons <- c(review_reasons, "cell_surface_modality_safety_review_required")
    add_gate(gene, cancer_type, "cell_surface_modality_safety", "review", "review_required", "cell_surface_review_required_flag", "yes", "Cell-surface branch review flag is active for the evaluated modality.")
  } else if (cell_surface_candidate && !cell_surface_modality_relevant) {
    info_flags <- c(info_flags, "cell_surface_modality_review_not_active_for_current_modality")
  }

  if (mechanism_incompatible) {
    hard_reasons <- c(hard_reasons, "mechanism_incompatible")
    add_gate(gene, cancer_type, "mechanism", "hard_stop", "hard_exclude", c("target_role", "requested_modality", "assigned_best_modality"), c(target_role, requested_modality, assigned_modality), "Mechanism is incompatible with the proposed or assigned modality.")
  }

  if (tumour_suppressor_direct_inhibition) {
    hard_reasons <- c(hard_reasons, "tumor_suppressor_proposed_for_direct_inhibition")
    add_gate(gene, cancer_type, "mechanism", "hard_stop", "hard_exclude", c("target_role", "direct_inhibition_allowed"), c(target_role, direct_inhibition_allowed), "Tumour-suppressor-like target is proposed for direct inhibition.")
  }

  if (intervention_may_promote_tumour_growth) {
    hard_reasons <- c(hard_reasons, "intervention_promotes_tumor_growth")
    add_gate(gene, cancer_type, "mechanism", "hard_stop", "hard_exclude", "mechanism_notes", mechanism_notes, "Evidence or reviewed mechanism rule indicates the intervention may promote tumour growth.")
  }

  if (contradictory_in_vivo_evidence) {
    review_reasons <- c(review_reasons, "contradictory_in_vivo_evidence")
    add_gate(gene, cancer_type, "literature", "review", "review_required", "validated_literature_labels", "mixed_or_negative_in_vivo", "Structured literature labels contain contradictory in-vivo evidence.")
  }

  if (clinical_failure_target_biology) {
    review_reasons <- c(review_reasons, "clinical_failure_attributed_to_target_biology")
    add_gate(gene, cancer_type, "literature", "review", "review_required", "validated_literature_labels", "resistance_or_failure_context", "Structured literature labels contain clinical resistance or failure context.")
  }

  if (strong_rna_protein_disagreement) {
    review_reasons <- c(review_reasons, "strong_rna_protein_disagreement")
    add_gate(gene, cancer_type, "rna_protein_disagreement", "review", "review_required", "discrepancy_type", discrepancy_type, "RNA and protein safety evidence disagree strongly.")
  }

  if (target_requires_undefined_biomarker) {
    review_reasons <- c(review_reasons, "target_requires_undefined_biomarker")
    add_gate(gene, cancer_type, "patient_population", "review", "review_required", "population_context", population_context, "Target appears biomarker-defined but no clear biomarker is defined.")
  }

  if (signal_present(drug_review_flags)) {
    info_flags <- c(info_flags, paste0("drug_modality_review_flags:", drug_review_flags))
  }

  if (literature_resistance_count > 0) {
    info_flags <- c(info_flags, "pubmed_resistance_query_records_present")
  }

  if (literature_toxicity_count > 0) {
    info_flags <- c(info_flags, "pubmed_toxicity_query_records_present")
  }

  if (!literature_file_available) {
    info_flags <- c(info_flags, "structured_literature_labels_not_available")
  } else if (!literature_labels_available_for_gene) {
    info_flags <- c(info_flags, "structured_literature_labels_missing_for_gene")
  } else if (fallback_literature_count > 0) {
    info_flags <- c(info_flags, "structured_literature_extraction_partially_fallback")
  } else if (accepted_literature_label_count == 0) {
    info_flags <- c(info_flags, "structured_literature_labels_available_but_none_accepted")
  } else {
    info_flags <- c(info_flags, "structured_literature_labels_available")
  }

  if (cell_surface_candidate) {
    info_flags <- c(
      info_flags,
      paste0("cell_surface_accessibility_status:", cell_surface_accessibility_status),
      paste0("tumour_cell_surface_coverage_status:", tumour_cell_surface_coverage_status),
      paste0("cell_surface_normal_cell_risk_status:", cell_surface_normal_cell_risk_status)
    )
  }

  if (nrow(integration_qc) > 0) {
    gene_qc <- integration_qc[
      clean_vec(integration_qc$approved_symbol) %in% c(gene, "all"),
      ,
      drop = FALSE
    ]

    if (nrow(gene_qc) > 0) {
      for (qc_i in seq_len(nrow(gene_qc))) {
        severity <- if ("severity" %in% colnames(gene_qc)) clean(gene_qc$severity[qc_i]) else "INFO"
        check_name <- if ("check_name" %in% colnames(gene_qc)) clean(gene_qc$check_name[qc_i]) else "feature_integration_qc"
        detail <- if ("detail" %in% colnames(gene_qc)) clean(gene_qc$detail[qc_i]) else ""

        is_surface_qc <- grepl("^cell_surface|surface", check_name, ignore.case = TRUE)
        is_global_info <- clean(gene_qc$approved_symbol[qc_i]) == "all"

        if (toupper(severity) == "ERROR") {
          review_reasons <- c(review_reasons, "feature_integration_error")
        } else if (toupper(severity) == "WARNING" && !is_global_info) {
          if (is_surface_qc && !cell_surface_modality_relevant) {
            info_flags <- c(info_flags, paste0("inactive_surface_integration_qc:", check_name))
          } else {
            review_reasons <- c(review_reasons, "feature_integration_review_flag")
          }
        } else {
          info_flags <- c(info_flags, paste0("integration_qc:", check_name))
        }

        add_issue(severity, paste(gene, check_name, sep = ":"), detail)
      }
    }
  }

  hard_reasons <- unique(hard_reasons)
  review_reasons <- unique(review_reasons)
  info_flags <- unique(info_flags)

  if (length(hard_reasons) == 0 && length(review_reasons) == 0) {
    eligibility_decision <- "eligible"
    score_inclusion <- "include"
    add_gate(gene, cancer_type, "all_required_gates", "pass", "eligible", "none", "none", "No hard-stop or review-required gate was triggered.")
  } else if (length(hard_reasons) > 0) {
    eligibility_decision <- "hard_exclude"
    score_inclusion <- "exclude_from_scoring"
  } else {
    eligibility_decision <- "review_required"
    score_inclusion <- "include_with_review"
  }

  target_flag_rows[[length(target_flag_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ensembl_gene_id,
    gene_name = gene_name,
    cancer_type = cancer_type,
    requested_modality = requested_modality,
    assigned_best_modality = assigned_modality,
    eligibility_decision = eligibility_decision,
    score_inclusion = score_inclusion,
    hard_exclude_reasons = paste_unique(hard_reasons),
    review_required_reasons = paste_unique(review_reasons),
    informational_flags = paste_unique(info_flags),
    invalid_identifier_flag = ifelse(invalid_identifier, "yes", "no"),
    non_protein_coding_flag = ifelse(non_protein_coding, "yes", "no"),
    unsupported_first_version_modality_flag = ifelse(unsupported_first_version_modality, "yes", "no"),
    no_relevant_models_without_alternative_functional_evidence_flag = ifelse(no_models_and_no_alternative_functional_evidence, "yes", "no"),
    critical_normal_protein_cell_killing_flag = ifelse(critical_normal_protein_cell_killing, "yes", "no"),
    cell_surface_modality_candidate_flag = ifelse(cell_surface_candidate, "yes", "no"),
    cell_surface_cell_killing_modality_candidate_flag = ifelse(cell_surface_cell_killing_candidate, "yes", "no"),
    requested_explicit_surface_modality_flag = ifelse(requested_explicit_surface_modality, "yes", "no"),
    assigned_explicit_surface_modality_flag = ifelse(assigned_explicit_surface_modality, "yes", "no"),
    explicitly_evaluating_surface_modality_flag = ifelse(explicitly_evaluating_surface_modality, "yes", "no"),
    explicitly_evaluating_cell_killing_surface_modality_flag = ifelse(explicitly_evaluating_cell_killing_surface_modality, "yes", "no"),
    cell_surface_modality_relevant_flag = ifelse(cell_surface_modality_relevant, "yes", "no"),
    cell_surface_hard_stop_flag = ifelse(cell_surface_hard_stop_flag, "yes", "no"),
    active_cell_surface_hard_stop_flag = ifelse(active_cell_surface_hard_stop, "yes", "no"),
    cell_surface_review_required_flag = ifelse(cell_surface_review_required_flag, "yes", "no"),
    active_cell_surface_review_required_flag = ifelse(active_cell_surface_review, "yes", "no"),
    cell_surface_safety_not_clear_for_alternative_modality_flag = ifelse(surface_safety_not_clear_for_alternative_modality, "yes", "no"),
    cell_surface_accessibility_status = cell_surface_accessibility_status,
    tumour_cell_surface_coverage_status = tumour_cell_surface_coverage_status,
    cell_surface_normal_cell_risk_status = cell_surface_normal_cell_risk_status,
    common_essential_flag = ifelse(common_essential, "yes", "no"),
    insufficient_depmap_models_flag = ifelse(insufficient_depmap_models, "yes", "no"),
    low_depmap_model_count_flag = ifelse(low_depmap_confidence, "yes", "no"),
    broad_or_critical_normal_expression_flag = ifelse(broad_or_critical_normal_expression, "yes", "no"),
    missing_or_weak_protein_safety_flag = ifelse(missing_or_weak_protein_safety, "yes", "no"),
    known_safety_annotation_flag = ifelse(known_safety_annotation, "yes", "no"),
    mechanism_incompatible_flag = ifelse(mechanism_incompatible, "yes", "no"),
    tumor_suppressor_direct_inhibition_flag = ifelse(tumour_suppressor_direct_inhibition, "yes", "no"),
    intervention_promotes_tumor_growth_flag = ifelse(intervention_may_promote_tumour_growth, "yes", "no"),
    contradictory_in_vivo_evidence_flag = ifelse(contradictory_in_vivo_evidence, "yes", "no"),
    strong_rna_protein_disagreement_flag = ifelse(strong_rna_protein_disagreement, "yes", "no"),
    clinical_failure_target_biology_flag = ifelse(clinical_failure_target_biology, "yes", "no"),
    target_requires_undefined_biomarker_flag = ifelse(target_requires_undefined_biomarker, "yes", "no"),
    pubmed_resistance_query_records_flag = ifelse(literature_resistance_count > 0, "yes", "no"),
    pubmed_toxicity_query_records_flag = ifelse(literature_toxicity_count > 0, "yes", "no"),
    literature_extraction_incomplete_flag = ifelse(literature_extraction_incomplete, "yes", "no"),
    depmap_relevant_cell_line_count = depmap_model_count,
    depmap_global_dependent_fraction = depmap_global_dependent_fraction,
    critical_normal_rna_p95_tpm = critical_normal_p95,
    tumour_to_highest_critical_normal_log2fc = tumour_to_critical_log2fc,
    normal_tissue_safety_score_0_1 = normal_safety_score,
    protein_safety_subscore_0_1 = protein_safety_score,
    critical_protein_level = critical_protein_level,
    critical_protein_tissue = critical_protein_tissue,
    open_targets_safety_penalty_0_1 = open_targets_safety_penalty,
    known_tissue_safety_penalty_0_1 = known_safety_penalty,
    max_clinical_phase = clinical_phase,
    assigned_best_modality_score_0_1 = assigned_modality_score,
    chembl_tractability_score_0_1 = tractability_score,
    structured_literature_label_count = structured_label_count,
    accepted_literature_label_count = accepted_literature_label_count,
    fallback_literature_label_count = fallback_literature_count,
    scoring_rule_version = rule_version,
    stringsAsFactors = FALSE
  )
}

target_flags <- do.call(rbind, target_flag_rows)
gate_results <- do.call(rbind, gate_rows)

if (length(issue_rows) == 0) {
  issues <- data.frame(
    severity = "INFO",
    item = "eligibility_gates",
    detail = "No additional eligibility gate issues were recorded.",
    stringsAsFactors = FALSE
  )
} else {
  issues <- do.call(rbind, issue_rows)
}

if (any(target_flags$eligibility_decision == "hard_exclude")) {
  add_issue(
    "WARNING",
    "hard_excluded_targets",
    paste(target_flags$approved_symbol[target_flags$eligibility_decision == "hard_exclude"], collapse = ";")
  )
}

if (any(target_flags$eligibility_decision == "review_required")) {
  add_issue(
    "WARNING",
    "review_required_targets",
    paste(target_flags$approved_symbol[target_flags$eligibility_decision == "review_required"], collapse = ";")
  )
}

issues <- if (length(issue_rows) > 0) {
  do.call(rbind, issue_rows)
} else {
  data.frame(
    severity = "INFO",
    item = "eligibility_gates",
    detail = "No additional eligibility gate issues were recorded.",
    stringsAsFactors = FALSE
  )
}

target_features_with_gates <- merge(
  target_features,
  target_flags[, c(
    "approved_symbol",
    "eligibility_decision",
    "score_inclusion",
    "hard_exclude_reasons",
    "review_required_reasons",
    "informational_flags"
  )],
  by = "approved_symbol",
  all.x = TRUE,
  sort = FALSE
)

scoring_features <- target_features_with_gates[
  target_features_with_gates$score_inclusion != "exclude_from_scoring",
  ,
  drop = FALSE
]

scoring_targets <- target_flags[
  target_flags$score_inclusion != "exclude_from_scoring",
  ,
  drop = FALSE
]

excluded_targets <- target_flags[
  target_flags$eligibility_decision == "hard_exclude",
  ,
  drop = FALSE
]

review_targets <- target_flags[
  target_flags$eligibility_decision == "review_required",
  ,
  drop = FALSE
]

critical_tissue_flags <- target_flags[
  target_flags$broad_or_critical_normal_expression_flag == "yes" |
    target_flags$missing_or_weak_protein_safety_flag == "yes" |
    target_flags$active_cell_surface_hard_stop_flag == "yes" |
    target_flags$active_cell_surface_review_required_flag == "yes",
  ,
  drop = FALSE
]

common_essential_flags <- target_flags[
  target_flags$common_essential_flag == "yes",
  ,
  drop = FALSE
]

open_targets_safety_flags <- target_flags[
  target_flags$known_safety_annotation_flag == "yes",
  ,
  drop = FALSE
]

if (nrow(scoring_targets) == 0) {
  add_issue("ERROR", "scoring_cohort", "All targets were hard-excluded; no targets remain for scoring.")
}

issues <- if (length(issue_rows) > 0) {
  do.call(rbind, issue_rows)
} else {
  data.frame(
    severity = "INFO",
    item = "eligibility_gates",
    detail = "No additional eligibility gate issues were recorded.",
    stringsAsFactors = FALSE
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (
  any(target_flags$eligibility_decision != "eligible") ||
    any(issues$severity == "WARNING")
) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "status",
    "total_targets",
    "targets_in_scoring_cohort",
    "eligible_targets",
    "review_required_targets",
    "hard_excluded_targets",
    "cell_surface_modality_candidates",
    "explicit_surface_modality_targets",
    "active_cell_surface_hard_stops",
    "active_cell_surface_review_required",
    "surface_safety_not_clear_for_alternative_modality",
    "targets_with_structured_literature_labels",
    "targets_with_accepted_literature_labels",
    "targets_with_incomplete_literature_extraction",
    "gate_result_rows",
    "gated_feature_rows",
    "scoring_feature_rows",
    "warning_count",
    "error_count",
    "scoring_rule_version"
  ),
  value = c(
    status,
    nrow(target_flags),
    nrow(scoring_targets),
    sum(target_flags$eligibility_decision == "eligible"),
    nrow(review_targets),
    nrow(excluded_targets),
    sum(target_flags$cell_surface_modality_candidate_flag == "yes"),
    sum(target_flags$explicitly_evaluating_surface_modality_flag == "yes"),
    sum(target_flags$active_cell_surface_hard_stop_flag == "yes"),
    sum(target_flags$active_cell_surface_review_required_flag == "yes"),
    sum(target_flags$cell_surface_safety_not_clear_for_alternative_modality_flag == "yes"),
    sum(as_num_vec(target_flags$structured_literature_label_count, 0) > 0),
    sum(as_num_vec(target_flags$accepted_literature_label_count, 0) > 0),
    sum(target_flags$literature_extraction_incomplete_flag == "yes"),
    nrow(gate_results),
    nrow(target_features_with_gates),
    nrow(scoring_features),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR"),
    rule_version
  ),
  stringsAsFactors = FALSE
)

provenance <- data.frame(
  source_file = c(
    target_features_path,
    target_record_path,
    integration_qc_path,
    validated_targets_path,
    normal_safety_record_path,
    rna_protein_discrepancies_path,
    drug_record_path,
    tcga_record_path,
    literature_labels_path,
    scoring_config_path,
    mechanism_rules_path
  ),
  role = c(
    "auditable feature table",
    "one-row integrated target record",
    "feature integration quality control",
    "validated gene and cancer input",
    "normal-tissue and protein safety record",
    "RNA/protein discrepancy table",
    "drug and modality record",
    "patient-genomics record",
    "accepted structured literature labels",
    "threshold and rule configuration",
    "reviewed mechanism compatibility rules"
  ),
  exists = file.exists(c(
    target_features_path,
    target_record_path,
    integration_qc_path,
    validated_targets_path,
    normal_safety_record_path,
    rna_protein_discrepancies_path,
    drug_record_path,
    tcga_record_path,
    literature_labels_path,
    scoring_config_path,
    mechanism_rules_path
  )),
  row_count = c(
    row_count(target_features_path),
    row_count(target_record_path),
    row_count(integration_qc_path),
    row_count(validated_targets_path),
    row_count(normal_safety_record_path),
    row_count(rna_protein_discrepancies_path),
    row_count(drug_record_path),
    row_count(tcga_record_path),
    row_count(literature_labels_path),
    NA_integer_,
    row_count(mechanism_rules_path)
  ),
  stringsAsFactors = FALSE
)

write_tsv(gate_results, gate_results_out)
write_tsv(target_flags, target_flags_out)
write.csv(target_flags, target_flags_csv_out, row.names = FALSE, quote = TRUE, na = "")
write.csv(target_flags, target_flags_outputs_csv, row.names = FALSE, quote = TRUE, na = "")
write_tsv(target_features_with_gates, gated_features_out)
write_tsv(scoring_features, scoring_features_out)
write_tsv(scoring_targets, scoring_targets_out)
write_tsv(excluded_targets, excluded_targets_out)
write_tsv(review_targets, review_targets_out)
write_tsv(critical_tissue_flags, critical_tissue_flags_out)
write_tsv(common_essential_flags, common_essential_flags_out)
write_tsv(open_targets_safety_flags, open_targets_safety_flags_out)
write_tsv(provenance, provenance_out)
write_tsv(summary, summary_tsv_out)
write_tsv(summary, summary_alias_tsv_out)

write.csv(
  issues,
  file = issues_out,
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

summary_list <- list(
  status = status,
  total_targets = nrow(target_flags),
  targets_in_scoring_cohort = nrow(scoring_targets),
  eligible_targets = sum(target_flags$eligibility_decision == "eligible"),
  review_required_targets = nrow(review_targets),
  hard_excluded_targets = nrow(excluded_targets),
  cell_surface_modality_candidates = sum(target_flags$cell_surface_modality_candidate_flag == "yes"),
  explicit_surface_modality_targets = sum(target_flags$explicitly_evaluating_surface_modality_flag == "yes"),
  active_cell_surface_hard_stops = sum(target_flags$active_cell_surface_hard_stop_flag == "yes"),
  active_cell_surface_review_required = sum(target_flags$active_cell_surface_review_required_flag == "yes"),
  surface_safety_not_clear_for_alternative_modality = sum(target_flags$cell_surface_safety_not_clear_for_alternative_modality_flag == "yes"),
  targets_with_structured_literature_labels = sum(as_num_vec(target_flags$structured_literature_label_count, 0) > 0),
  targets_with_accepted_literature_labels = sum(as_num_vec(target_flags$accepted_literature_label_count, 0) > 0),
  targets_with_incomplete_literature_extraction = sum(target_flags$literature_extraction_incomplete_flag == "yes"),
  gate_result_rows = nrow(gate_results),
  gated_feature_rows = nrow(target_features_with_gates),
  scoring_feature_rows = nrow(scoring_features),
  warning_count = sum(issues$severity == "WARNING"),
  error_count = sum(issues$severity == "ERROR"),
  scoring_rule_version = rule_version,
  outputs = list(
    eligibility_gate_results = gate_results_out,
    target_flags = target_flags_out,
    target_flags_csv = target_flags_csv_out,
    gated_target_features = gated_features_out,
    scoring_target_features = scoring_features_out,
    scoring_cohort_targets = scoring_targets_out,
    excluded_targets = excluded_targets_out,
    review_required_targets = review_targets_out,
    critical_tissue_safety_flags = critical_tissue_flags_out,
    depmap_common_essential_flags = common_essential_flags_out,
    open_targets_safety_flags = open_targets_safety_flags_out,
    provenance = provenance_out,
    issues = issues_out,
    summary_tsv = summary_tsv_out,
    report = report_out
  )
)

jsonlite::write_json(summary_list, summary_json_out, pretty = TRUE, auto_unbox = TRUE)
jsonlite::write_json(summary_list, summary_alias_json_out, pretty = TRUE, auto_unbox = TRUE)

display <- target_flags[
  order(
    factor(target_flags$eligibility_decision, levels = c("eligible", "review_required", "hard_exclude")),
    target_flags$approved_symbol
  ),
  ,
  drop = FALSE
]

table_rows <- character(nrow(display))
for (i in seq_len(nrow(display))) {
  table_rows[i] <- paste0(
    "<tr>",
    "<td>", html_escape(display$approved_symbol[i]), "</td>",
    "<td>", html_escape(display$gene_name[i]), "</td>",
    "<td>", html_escape(display$eligibility_decision[i]), "</td>",
    "<td>", html_escape(display$score_inclusion[i]), "</td>",
    "<td>", html_escape(display$hard_exclude_reasons[i]), "</td>",
    "<td>", html_escape(display$review_required_reasons[i]), "</td>",
    "<td>", html_escape(display$informational_flags[i]), "</td>",
    "<td>", html_escape(display$accepted_literature_label_count[i]), "</td>",
    "<td>", html_escape(display$literature_extraction_incomplete_flag[i]), "</td>",
    "<td>", html_escape(display$cell_surface_modality_candidate_flag[i]), "</td>",
    "<td>", html_escape(display$explicitly_evaluating_surface_modality_flag[i]), "</td>",
    "<td>", html_escape(display$active_cell_surface_hard_stop_flag[i]), "</td>",
    "<td>", html_escape(display$cell_surface_safety_not_clear_for_alternative_modality_flag[i]), "</td>",
    "</tr>"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Eligibility and Safety Gates</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;line-height:1.4}",
  "table{border-collapse:collapse;width:100%;font-size:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top}",
  "th{background:#f2f2f2}",
  "code{background:#f6f6f6;padding:2px 4px}",
  "</style></head><body>\n",
  "<h1>Eligibility and Safety Gates</h1>\n",
  "<p>This report applies hard-stop and review-required gates before deterministic scoring.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Status: <code>", html_escape(status), "</code></li>",
  "<li>Total targets: <code>", nrow(target_flags), "</code></li>",
  "<li>Targets in scoring cohort: <code>", nrow(scoring_targets), "</code></li>",
  "<li>Eligible targets: <code>", sum(target_flags$eligibility_decision == "eligible"), "</code></li>",
  "<li>Review-required targets: <code>", nrow(review_targets), "</code></li>",
  "<li>Hard-excluded targets: <code>", nrow(excluded_targets), "</code></li>",
  "<li>Targets with accepted literature labels: <code>", sum(as_num_vec(target_flags$accepted_literature_label_count, 0) > 0), "</code></li>",
  "<li>Targets with incomplete literature extraction: <code>", sum(target_flags$literature_extraction_incomplete_flag == "yes"), "</code></li>",
  "<li>Cell-surface modality candidates: <code>", sum(target_flags$cell_surface_modality_candidate_flag == "yes"), "</code></li>",
  "<li>Explicit surface-modality targets: <code>", sum(target_flags$explicitly_evaluating_surface_modality_flag == "yes"), "</code></li>",
  "<li>Active cell-surface hard-stops: <code>", sum(target_flags$active_cell_surface_hard_stop_flag == "yes"), "</code></li>",
  "<li>Surface safety not clear for alternative modality: <code>", sum(target_flags$cell_surface_safety_not_clear_for_alternative_modality_flag == "yes"), "</code></li>",
  "</ul>\n",
  "<h2>Target Gate Decisions</h2>\n",
  "<table>",
  "<tr>",
  "<th>Gene</th>",
  "<th>Name</th>",
  "<th>Eligibility</th>",
  "<th>Score inclusion</th>",
  "<th>Hard-stop reasons</th>",
  "<th>Review-required reasons</th>",
  "<th>Informational flags</th>",
  "<th>Accepted literature labels</th>",
  "<th>Literature incomplete</th>",
  "<th>Surface candidate</th>",
  "<th>Explicit surface modality</th>",
  "<th>Active surface hard-stop</th>",
  "<th>Surface risk retained as info</th>",
  "</tr>",
  paste(table_rows, collapse = "\n"),
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, con = report_out)

message("Applied eligibility and safety gates.")
message("Status: ", status)
message("Total targets: ", nrow(target_flags))
message("Targets in scoring cohort: ", nrow(scoring_targets))
message("Eligible targets: ", sum(target_flags$eligibility_decision == "eligible"))
message("Review-required targets: ", nrow(review_targets))
message("Hard-excluded targets: ", nrow(excluded_targets))
message("Targets with accepted literature labels: ", sum(as_num_vec(target_flags$accepted_literature_label_count, 0) > 0))
message("Targets with incomplete literature extraction: ", sum(target_flags$literature_extraction_incomplete_flag == "yes"))
message("Cell-surface modality candidates: ", sum(target_flags$cell_surface_modality_candidate_flag == "yes"))
message("Explicit surface-modality targets: ", sum(target_flags$explicitly_evaluating_surface_modality_flag == "yes"))
message("Active cell-surface hard-stops: ", sum(target_flags$active_cell_surface_hard_stop_flag == "yes"))
message("Surface safety not clear for alternative modality: ", sum(target_flags$cell_surface_safety_not_clear_for_alternative_modality_flag == "yes"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Eligibility and safety gates failed. See ", issues_out, call. = FALSE)
}