#!/usr/bin/env Rscript
# language: R

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame())
  }

  read.table(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fill = TRUE
  )
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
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

write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, path, row.names = FALSE, quote = TRUE)
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

lower <- function(x) {
  tolower(clean(x))
}

as_number <- function(x, default = NA_real_) {
  x <- clean(x)
  if (length(x) == 0 || x[1] == "") {
    return(default)
  }

  value <- suppressWarnings(as.numeric(x[1]))
  if (is.na(value)) {
    return(default)
  }

  value
}

first_value <- function(df, column, default = "") {
  if (nrow(df) == 0 || !column %in% colnames(df)) {
    return(default)
  }

  values <- clean(df[[column]])
  values <- values[values != ""]

  if (length(values) == 0) {
    return(default)
  }

  values[1]
}

first_number <- function(df, column, default = NA_real_) {
  as_number(first_value(df, column, ""), default = default)
}

bounded <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (is.na(x)) {
    return(0)
  }
  max(0, min(1, x))
}

scale_linear <- function(x, low, high) {
  x <- suppressWarnings(as.numeric(x))
  if (is.na(x)) {
    return(0)
  }
  bounded((x - low) / (high - low))
}

yes_no <- function(value) {
  if (isTRUE(value)) "yes" else "no"
}

safe_max <- function(x, default = 0) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(default)
  }

  max(x)
}

collapse_unique <- function(x) {
  x <- clean(x)
  x <- x[x != ""]
  x <- unique(x)

  if (length(x) == 0) {
    return("")
  }

  paste(x, collapse = ";")
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

protein_level_score <- function(level) {
  level <- lower(level)

  if (level %in% c("high", "strong")) {
    return(1)
  }

  if (level %in% c("medium", "moderate")) {
    return(0.7)
  }

  if (level %in% c("low", "weak")) {
    return(0.35)
  }

  if (level %in% c("not_detected", "none", "no", "")) {
    return(0)
  }

  0.5
}

make_feature <- function(
  approved_symbol,
  ensembl_gene_id,
  cancer_type,
  feature_name,
  raw_value,
  normalized_subscore,
  data_source,
  data_source_path,
  source_version,
  sample_count,
  quality_flag,
  scoring_use,
  feature_unit,
  notes
) {
  data.frame(
    approved_symbol = approved_symbol,
    ensembl_gene_id = ensembl_gene_id,
    cancer_type = cancer_type,
    evidence_domain = "cell_surface_normal_cell_risk",
    feature_name = feature_name,
    raw_value = as.character(raw_value),
    normalized_subscore = as.character(normalized_subscore),
    data_source = data_source,
    data_source_path = data_source_path,
    source_version = source_version,
    retrieval_date = as.character(Sys.Date()),
    sample_count = as.character(sample_count),
    scoring_rule_version = "cell_surface_normal_cell_risk_rules_v1.1",
    quality_flag = quality_flag,
    scoring_use = scoring_use,
    feature_unit = feature_unit,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

accessibility_path <- "data/processed/cell_surface_accessibility_record.tsv"
coverage_path <- "data/processed/tumour_cell_surface_coverage_record.tsv"
normal_safety_path <- "data/processed/normal_tissue_and_protein_safety_record.tsv"
normal_by_tissue_path <- "data/processed/normal_tissue_expression_and_protein_by_tissue.tsv"
modality_path <- "data/processed/modality_assignment.tsv"

accessibility <- read_tsv(accessibility_path)
coverage <- read_tsv(coverage_path)
normal_safety <- read_tsv(normal_safety_path)
normal_by_tissue <- read_tsv(normal_by_tissue_path)
modality <- read_tsv(modality_path)

issues <- list()

add_issue <- function(severity, item, issue) {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    item = item,
    issue = issue,
    stringsAsFactors = FALSE
  )
}

required_files <- c(
  accessibility_path,
  coverage_path,
  normal_safety_path,
  normal_by_tissue_path,
  modality_path
)

for (path in required_files) {
  if (!file.exists(path)) {
    add_issue("ERROR", path, "Required upstream file is missing.")
  }
}

required_columns <- list(
  cell_surface_accessibility_record = c("approved_symbol", "cell_surface_modality_candidate", "accessibility_status"),
  tumour_cell_surface_coverage_record = c("approved_symbol"),
  normal_tissue_and_protein_safety_record = c("approved_symbol"),
  normal_tissue_expression_and_protein_by_tissue = c("approved_symbol"),
  modality_assignment = c("approved_symbol", "modality")
)

if (nrow(accessibility) > 0) {
  missing <- setdiff(required_columns$cell_surface_accessibility_record, colnames(accessibility))
  if (length(missing) > 0) {
    add_issue("ERROR", accessibility_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(coverage) > 0) {
  missing <- setdiff(required_columns$tumour_cell_surface_coverage_record, colnames(coverage))
  if (length(missing) > 0) {
    add_issue("ERROR", coverage_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(normal_safety) > 0) {
  missing <- setdiff(required_columns$normal_tissue_and_protein_safety_record, colnames(normal_safety))
  if (length(missing) > 0) {
    add_issue("ERROR", normal_safety_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(normal_by_tissue) > 0) {
  missing <- setdiff(required_columns$normal_tissue_expression_and_protein_by_tissue, colnames(normal_by_tissue))
  if (length(missing) > 0) {
    add_issue("ERROR", normal_by_tissue_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(modality) > 0) {
  missing <- setdiff(required_columns$modality_assignment, colnames(modality))
  if (length(missing) > 0) {
    add_issue("ERROR", modality_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(accessibility) == 0) {
  add_issue("ERROR", accessibility_path, "No cell-surface accessibility records were available.")
}

if (length(issues) > 0 && any(vapply(issues, function(x) x$severity[1] == "ERROR", logical(1)))) {
  issue_df <- do.call(rbind, issues)
  write_csv(issue_df, file.path(processed_dir, "cell_surface_normal_cell_risk_issues.csv"))
  stop("Cell-surface normal-cell risk assessment failed. See data/processed/cell_surface_normal_cell_risk_issues.csv", call. = FALSE)
}

record_rows <- list()
feature_rows <- list()

for (i in seq_len(nrow(accessibility))) {
  gene <- clean(accessibility$approved_symbol[i])
  ensembl <- first_value(accessibility[i, , drop = FALSE], "ensembl_gene_id", "")
  cancer <- first_value(accessibility[i, , drop = FALSE], "cancer_type", "")
  assigned_best_modality <- first_value(accessibility[i, , drop = FALSE], "assigned_best_modality", "")
  requested_modality <- first_value(accessibility[i, , drop = FALSE], "requested_modality", "any")
  surface_candidate <- lower(first_value(accessibility[i, , drop = FALSE], "cell_surface_modality_candidate", "no")) == "yes"
  accessibility_status <- first_value(accessibility[i, , drop = FALSE], "accessibility_status", "")
  accessibility_score <- first_number(accessibility[i, , drop = FALSE], "cell_surface_accessibility_score_0_1", 0)

  coverage_row <- coverage[clean(coverage$approved_symbol) == gene, , drop = FALSE]
  safety_row <- normal_safety[clean(normal_safety$approved_symbol) == gene, , drop = FALSE]
  tissue_rows <- normal_by_tissue[clean(normal_by_tissue$approved_symbol) == gene, , drop = FALSE]
  modality_rows <- modality[clean(modality$approved_symbol) == gene, , drop = FALSE]

  if (cancer == "") {
    cancer <- first_value(coverage_row, "cancer_type", first_value(safety_row, "cancer_type", ""))
  }

  if (ensembl == "") {
    ensembl <- first_value(coverage_row, "ensembl_gene_id", "")
  }

  antibody_row <- modality_rows[clean(modality_rows$modality) == "antibody", , drop = FALSE]
  adc_row <- modality_rows[clean(modality_rows$modality) == "ADC", , drop = FALSE]
  bispecific_row <- modality_rows[clean(modality_rows$modality) == "bispecific", , drop = FALSE]
  cart_row <- modality_rows[clean(modality_rows$modality) == "CAR_T", , drop = FALSE]

  antibody_score <- first_number(antibody_row, "combined_modality_score_0_1", 0)
  adc_score <- first_number(adc_row, "combined_modality_score_0_1", 0)
  bispecific_score <- first_number(bispecific_row, "combined_modality_score_0_1", 0)
  cart_score <- first_number(cart_row, "combined_modality_score_0_1", 0)

  requested_lower <- lower(requested_modality)
  assigned_lower <- lower(assigned_best_modality)

  antibody_candidate <- surface_candidate && (
    antibody_score >= 0.65 ||
      requested_lower == "antibody" ||
      assigned_lower == "antibody"
  )

  adc_candidate <- surface_candidate && (
    adc_score >= 0.30 ||
      requested_lower == "adc" ||
      assigned_lower == "adc"
  )

  bispecific_candidate <- surface_candidate && (
    bispecific_score >= 0.30 ||
      requested_lower == "bispecific" ||
      assigned_lower == "bispecific"
  )

  cart_candidate <- surface_candidate && (
    cart_score >= 0.20 ||
      requested_lower %in% c("car-t", "car_t", "cart") ||
      assigned_lower %in% c("car-t", "car_t", "cart")
  )

  cell_killing_surface_candidate <- adc_candidate || bispecific_candidate || cart_candidate

  critical_rows <- if (nrow(tissue_rows) > 0 && "critical_tissue" %in% colnames(tissue_rows)) {
    tissue_rows[lower(tissue_rows$critical_tissue) == "yes", , drop = FALSE]
  } else {
    data.frame()
  }

  highest_critical_rna_p95 <- first_number(safety_row, "highest_critical_tissue_rna_p95_tpm", NA_real_)
  highest_critical_tissue <- first_value(safety_row, "highest_critical_tissue", "")
  worst_critical_protein_level <- first_value(safety_row, "worst_critical_tissue_protein_detection_level", "")
  worst_critical_protein_tissue <- first_value(safety_row, "worst_critical_tissue_protein_detection_tissue", "")

  if (nrow(critical_rows) > 0 && "rna_p95_tpm" %in% colnames(critical_rows)) {
    rna_values <- suppressWarnings(as.numeric(critical_rows$rna_p95_tpm))
    if (any(is.finite(rna_values))) {
      max_idx <- which.max(ifelse(is.finite(rna_values), rna_values, -Inf))
      highest_critical_rna_p95 <- rna_values[max_idx]
      highest_critical_tissue <- first_value(
        critical_rows[max_idx, , drop = FALSE],
        "normal_tissue_key",
        first_value(critical_rows[max_idx, , drop = FALSE], "normal_tissue", highest_critical_tissue)
      )
    }
  }

  critical_protein_scores <- numeric(0)
  detected_critical_protein_tissues <- character(0)
  high_or_medium_protein_tissues <- character(0)

  if (nrow(critical_rows) > 0 && "protein_detection_level" %in% colnames(critical_rows)) {
    for (j in seq_len(nrow(critical_rows))) {
      level <- first_value(critical_rows[j, , drop = FALSE], "protein_detection_level", "")
      score <- protein_level_score(level)
      tissue <- first_value(
        critical_rows[j, , drop = FALSE],
        "normal_tissue_key",
        first_value(critical_rows[j, , drop = FALSE], "normal_tissue", "")
      )

      critical_protein_scores <- c(critical_protein_scores, score)

      if (score > 0) {
        detected_critical_protein_tissues <- c(detected_critical_protein_tissues, tissue)
      }

      if (score >= 0.7) {
        high_or_medium_protein_tissues <- c(high_or_medium_protein_tissues, paste0(tissue, ":", level))
      }
    }
  } else {
    fallback_score <- protein_level_score(worst_critical_protein_level)
    critical_protein_scores <- c(critical_protein_scores, fallback_score)

    if (fallback_score > 0) {
      detected_critical_protein_tissues <- c(detected_critical_protein_tissues, worst_critical_protein_tissue)
    }

    if (fallback_score >= 0.7) {
      high_or_medium_protein_tissues <- c(high_or_medium_protein_tissues, paste0(worst_critical_protein_tissue, ":", worst_critical_protein_level))
    }
  }

  critical_protein_risk_score <- safe_max(critical_protein_scores, default = 0)
  critical_rna_risk_score <- scale_linear(highest_critical_rna_p95, 5, 20)

  normal_tissue_liability_score <- first_number(safety_row, "normal_tissue_liability_score_0_1", NA_real_)
  if (is.na(normal_tissue_liability_score)) {
    normal_tissue_liability_score <- max(critical_rna_risk_score, critical_protein_risk_score)
  }

  known_tissue_penalty <- first_number(safety_row, "known_tissue_safety_penalty_0_1", 0)
  open_targets_safety_penalty <- first_number(safety_row, "open_targets_safety_penalty_0_1", 0)

  missing_protein_data_flag <- lower(first_value(safety_row, "missing_protein_data_flag", "yes")) == "yes"
  missing_cell_type_data_flag <- lower(first_value(safety_row, "missing_cell_type_data_flag", "yes")) == "yes"
  missing_immune_cell_expression_data_flag <- lower(first_value(safety_row, "missing_immune_cell_expression_data_flag", "yes")) == "yes"

  safety_class <- first_value(safety_row, "safety_class", "")
  critical_tissue_flags <- first_value(safety_row, "critical_tissue_flags", "")

  broad_normal_expression_flag <- lower(safety_class) %in% c(
    "high_normal_tissue_risk",
    "moderate_or_review_required_normal_tissue_risk"
  )

  critical_rna_high <- !is.na(highest_critical_rna_p95) && highest_critical_rna_p95 >= 20
  critical_rna_review <- !is.na(highest_critical_rna_p95) && highest_critical_rna_p95 >= 5
  critical_protein_high <- critical_protein_risk_score >= 1
  critical_protein_medium_or_high <- critical_protein_risk_score >= 0.7
  critical_protein_detected <- critical_protein_risk_score > 0

  hard_stop_reasons <- character(0)
  review_reasons <- character(0)

  if (surface_candidate && accessibility_status != "confirmed") {
    review_reasons <- c(review_reasons, "surface_accessibility_not_confirmed")
  }

  if (cell_killing_surface_candidate && critical_protein_high) {
    hard_stop_reasons <- c(hard_stop_reasons, "high_protein_detection_in_critical_normal_tissue")
  }

  if (cell_killing_surface_candidate && critical_rna_high && critical_protein_medium_or_high) {
    hard_stop_reasons <- c(hard_stop_reasons, "high_critical_normal_rna_with_medium_or_high_protein_detection")
  }

  if (cart_candidate && critical_protein_detected) {
    hard_stop_reasons <- c(hard_stop_reasons, "car_t_candidate_with_detectable_critical_normal_protein")
  }

  if (bispecific_candidate && critical_protein_medium_or_high) {
    hard_stop_reasons <- c(hard_stop_reasons, "bispecific_candidate_with_medium_or_high_critical_normal_protein")
  }

  if (surface_candidate && critical_rna_review) {
    review_reasons <- c(review_reasons, "critical_normal_rna_expression_requires_review")
  }

  if (surface_candidate && critical_protein_detected) {
    review_reasons <- c(review_reasons, "critical_normal_protein_detection_requires_review")
  }

  if (surface_candidate && missing_protein_data_flag) {
    review_reasons <- c(review_reasons, "missing_protein_safety_data")
  }

  if (surface_candidate && missing_cell_type_data_flag) {
    review_reasons <- c(review_reasons, "missing_cell_type_safety_data")
  }

  if (surface_candidate && missing_immune_cell_expression_data_flag) {
    review_reasons <- c(review_reasons, "missing_immune_cell_expression_data")
  }

  if (surface_candidate && broad_normal_expression_flag) {
    review_reasons <- c(review_reasons, "broad_or_moderate_normal_tissue_expression")
  }

  if (surface_candidate && (known_tissue_penalty > 0 || open_targets_safety_penalty > 0)) {
    review_reasons <- c(review_reasons, "known_safety_or_toxicity_annotation")
  }

  hard_stop_reasons <- unique(clean(hard_stop_reasons))
  review_reasons <- unique(clean(review_reasons))

  hard_stop_flag <- length(hard_stop_reasons) > 0
  review_required_flag <- surface_candidate && (
    length(review_reasons) > 0 ||
      missing_cell_type_data_flag ||
      missing_immune_cell_expression_data_flag
  )

  normal_cell_risk_score <- bounded(
    0.35 * critical_protein_risk_score +
      0.30 * critical_rna_risk_score +
      0.15 * normal_tissue_liability_score +
      0.10 * known_tissue_penalty +
      0.10 * open_targets_safety_penalty
  )

  if (hard_stop_flag) {
    risk_status <- "hard_stop_normal_cell_risk"
    quality_flag <- "hard_stop"
  } else if (review_required_flag) {
    risk_status <- "review_required_normal_cell_risk"
    quality_flag <- "review_required"
  } else if (surface_candidate) {
    risk_status <- "acceptable_observed_normal_cell_risk"
    quality_flag <- "ok"
  } else {
    risk_status <- "not_applicable"
    quality_flag <- "not_applicable"
  }

  if (hard_stop_flag) {
    add_issue(
      "WARNING",
      gene,
      paste0("Cell-surface normal-cell hard-stop candidate: ", paste(hard_stop_reasons, collapse = ";"))
    )
  } else if (review_required_flag) {
    add_issue(
      "INFO",
      gene,
      paste0("Cell-surface normal-cell risk requires review: ", paste(review_reasons, collapse = ";"))
    )
  }

  if (surface_candidate && missing_cell_type_data_flag) {
    add_issue(
      "INFO",
      gene,
      "Cell-type evidence is missing; bulk tissue summaries cannot fully clear cell-surface modalities."
    )
  }

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    cancer_type = cancer,
    requested_modality = requested_modality,
    assigned_best_modality = assigned_best_modality,
    cell_surface_modality_candidate = yes_no(surface_candidate),
    antibody_candidate = yes_no(antibody_candidate),
    adc_candidate = yes_no(adc_candidate),
    bispecific_candidate = yes_no(bispecific_candidate),
    car_t_candidate = yes_no(cart_candidate),
    cell_killing_surface_candidate = yes_no(cell_killing_surface_candidate),
    cell_surface_accessibility_score_0_1 = round(accessibility_score, 4),
    tumour_cell_surface_coverage_score_0_1 = first_value(coverage_row, "tumour_cell_surface_coverage_score_0_1", ""),
    tumour_coverage_status = first_value(coverage_row, "coverage_status", ""),
    highest_critical_tissue = highest_critical_tissue,
    highest_critical_tissue_rna_p95_tpm = ifelse(is.na(highest_critical_rna_p95), "", round(highest_critical_rna_p95, 4)),
    critical_rna_risk_score_0_1 = round(critical_rna_risk_score, 4),
    worst_critical_tissue_protein_detection_level = worst_critical_protein_level,
    worst_critical_tissue_protein_detection_tissue = worst_critical_protein_tissue,
    detected_critical_protein_tissues = collapse_unique(detected_critical_protein_tissues),
    high_or_medium_critical_protein_tissues = collapse_unique(high_or_medium_protein_tissues),
    critical_protein_risk_score_0_1 = round(critical_protein_risk_score, 4),
    normal_tissue_liability_score_0_1 = round(normal_tissue_liability_score, 4),
    known_tissue_safety_penalty_0_1 = round(known_tissue_penalty, 4),
    open_targets_safety_penalty_0_1 = round(open_targets_safety_penalty, 4),
    missing_protein_data_flag = yes_no(missing_protein_data_flag),
    missing_cell_type_data_flag = yes_no(missing_cell_type_data_flag),
    missing_immune_cell_expression_data_flag = yes_no(missing_immune_cell_expression_data_flag),
    critical_tissue_flags = critical_tissue_flags,
    hard_stop_flag = yes_no(hard_stop_flag),
    hard_stop_reasons = collapse_unique(hard_stop_reasons),
    review_required_flag = yes_no(review_required_flag),
    review_reasons = collapse_unique(review_reasons),
    cell_surface_normal_cell_risk_score_0_1 = round(normal_cell_risk_score, 4),
    normal_cell_risk_status = risk_status,
    quality_flag = quality_flag,
    stringsAsFactors = FALSE
  )

  source_version <- paste(unique(clean(c(
    first_value(safety_row, "source_version", ""),
    "cell_surface_normal_cell_risk_rules_v1.1"
  ))), collapse = ";")
  source_version <- gsub("^;|;$", "", source_version)

  sample_count <- ifelse(nrow(critical_rows) > 0, nrow(critical_rows), 1)

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_cell_killing_modality_candidate",
    yes_no(cell_killing_surface_candidate),
    ifelse(cell_killing_surface_candidate, "1.0000", "0.0000"),
    "Drug and modality analysis",
    modality_path,
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "boolean",
    "Indicates whether ADC, bispecific, or CAR-T-like safety rules should be considered."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_highest_critical_normal_rna_p95_tpm",
    ifelse(is.na(highest_critical_rna_p95), "", sprintf("%.4f", highest_critical_rna_p95)),
    sprintf("%.4f", critical_rna_risk_score),
    "GTEx/HPA normal tissue safety",
    paste(c(normal_safety_path, normal_by_tissue_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "TPM",
    "Highest critical-normal RNA p95 value, converted to a strict cell-surface normal-cell risk score."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_critical_protein_risk_score_0_1",
    collapse_unique(high_or_medium_protein_tissues),
    sprintf("%.4f", critical_protein_risk_score),
    "HPA normal tissue protein evidence",
    paste(c(normal_safety_path, normal_by_tissue_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Protein detection in critical normal tissues, interpreted strictly for cell-surface-directed modalities."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_missing_cell_type_data_flag",
    yes_no(missing_cell_type_data_flag),
    ifelse(missing_cell_type_data_flag, "1.0000", "0.0000"),
    "Normal tissue and protein safety",
    normal_safety_path,
    source_version,
    sample_count,
    ifelse(missing_cell_type_data_flag && surface_candidate, "review_required", quality_flag),
    "cell_surface_modality_branch",
    "boolean",
    "Cell-type safety evidence is required before clearing cell-surface modalities."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_missing_immune_cell_expression_data_flag",
    yes_no(missing_immune_cell_expression_data_flag),
    ifelse(missing_immune_cell_expression_data_flag, "1.0000", "0.0000"),
    "Normal tissue and protein safety",
    normal_safety_path,
    source_version,
    sample_count,
    ifelse(missing_immune_cell_expression_data_flag && surface_candidate, "review_required", quality_flag),
    "cell_surface_modality_branch",
    "boolean",
    "Immune-cell expression evidence is required for strict cell-surface normal-cell risk assessment."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_normal_cell_risk_score_0_1",
    risk_status,
    sprintf("%.4f", normal_cell_risk_score),
    "GTEx/HPA normal tissue safety;Open Targets safety annotations",
    paste(c(normal_safety_path, normal_by_tissue_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Composite strict normal-cell risk score for cell-surface-directed modalities."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_hard_stop_flag",
    yes_no(hard_stop_flag),
    ifelse(hard_stop_flag, "1.0000", "0.0000"),
    "Cell-surface normal-cell risk rules",
    paste(c(accessibility_path, coverage_path, normal_safety_path, normal_by_tissue_path, modality_path), collapse = ";"),
    source_version,
    sample_count,
    ifelse(hard_stop_flag, "hard_stop", quality_flag),
    "eligibility_gate",
    "boolean",
    "Hard-stop candidate for cell-surface-directed modalities due to critical normal-cell expression."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_review_required_flag",
    yes_no(review_required_flag),
    ifelse(review_required_flag, "1.0000", "0.0000"),
    "Cell-surface normal-cell risk rules",
    paste(c(accessibility_path, coverage_path, normal_safety_path, normal_by_tissue_path, modality_path), collapse = ";"),
    source_version,
    sample_count,
    ifelse(review_required_flag, "review_required", quality_flag),
    "eligibility_gate",
    "boolean",
    "Review flag for unresolved cell-surface modality safety concerns."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_normal_cell_risk_status",
    risk_status,
    "",
    "Cell-surface normal-cell risk rules",
    paste(c(accessibility_path, coverage_path, normal_safety_path, normal_by_tissue_path, modality_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "category",
    "Categorical cell-surface normal-cell risk interpretation."
  )
}

record <- do.call(rbind, record_rows)
features <- do.call(rbind, feature_rows)

if (length(issues) == 0) {
  issue_df <- data.frame(
    severity = character(0),
    item = character(0),
    issue = character(0),
    stringsAsFactors = FALSE
  )
} else {
  issue_df <- do.call(rbind, issues)
}

write_tsv(record, file.path(processed_dir, "cell_surface_normal_cell_risk_record.tsv"))
write_tsv(features, file.path(processed_dir, "cell_surface_normal_cell_risk_feature_values.tsv"))
write_csv(issue_df, file.path(processed_dir, "cell_surface_normal_cell_risk_issues.csv"))

provenance <- data.frame(
  source = c(
    "cell_surface_accessibility_record",
    "tumour_cell_surface_coverage_record",
    "normal_tissue_and_protein_safety_record",
    "normal_tissue_expression_and_protein_by_tissue",
    "modality_assignment"
  ),
  path = c(
    accessibility_path,
    coverage_path,
    normal_safety_path,
    normal_by_tissue_path,
    modality_path
  ),
  exists = file.exists(c(
    accessibility_path,
    coverage_path,
    normal_safety_path,
    normal_by_tissue_path,
    modality_path
  )),
  rule_version = "cell_surface_normal_cell_risk_rules_v1.1",
  retrieval_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)

write_tsv(provenance, file.path(processed_dir, "cell_surface_normal_cell_risk_provenance.tsv"))

status <- if (any(issue_df$severity == "ERROR")) {
  "FAIL"
} else if (any(issue_df$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "status",
    "targets",
    "cell_surface_modality_candidates",
    "cell_killing_surface_candidates",
    "hard_stop_flags",
    "review_required_flags",
    "acceptable_observed_normal_cell_risk",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    nrow(record),
    sum(record$cell_surface_modality_candidate == "yes"),
    sum(record$cell_killing_surface_candidate == "yes"),
    sum(record$hard_stop_flag == "yes"),
    sum(record$review_required_flag == "yes"),
    sum(record$normal_cell_risk_status == "acceptable_observed_normal_cell_risk"),
    sum(issue_df$severity == "WARNING"),
    sum(issue_df$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "cell_surface_normal_cell_risk_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      status = status,
      targets = nrow(record),
      cell_surface_modality_candidates = sum(record$cell_surface_modality_candidate == "yes"),
      cell_killing_surface_candidates = sum(record$cell_killing_surface_candidate == "yes"),
      hard_stop_flags = sum(record$hard_stop_flag == "yes"),
      review_required_flags = sum(record$review_required_flag == "yes"),
      acceptable_observed_normal_cell_risk = sum(record$normal_cell_risk_status == "acceptable_observed_normal_cell_risk"),
      warnings = sum(issue_df$severity == "WARNING"),
      errors = sum(issue_df$severity == "ERROR"),
      outputs = list(
        record = file.path(processed_dir, "cell_surface_normal_cell_risk_record.tsv"),
        features = file.path(processed_dir, "cell_surface_normal_cell_risk_feature_values.tsv"),
        issues = file.path(processed_dir, "cell_surface_normal_cell_risk_issues.csv")
      )
    ),
    path = file.path(processed_dir, "cell_surface_normal_cell_risk_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

display <- record[
  ,
  c(
    "approved_symbol",
    "cell_surface_modality_candidate",
    "cell_killing_surface_candidate",
    "highest_critical_tissue",
    "highest_critical_tissue_rna_p95_tpm",
    "high_or_medium_critical_protein_tissues",
    "hard_stop_flag",
    "review_required_flag",
    "normal_cell_risk_status"
  ),
  drop = FALSE
]

html_rows <- apply(display, 1, function(row) {
  paste0(
    "<tr>",
    "<td>", html_escape(row[["approved_symbol"]]), "</td>",
    "<td>", html_escape(row[["cell_surface_modality_candidate"]]), "</td>",
    "<td>", html_escape(row[["cell_killing_surface_candidate"]]), "</td>",
    "<td>", html_escape(row[["highest_critical_tissue"]]), "</td>",
    "<td>", html_escape(row[["highest_critical_tissue_rna_p95_tpm"]]), "</td>",
    "<td>", html_escape(row[["high_or_medium_critical_protein_tissues"]]), "</td>",
    "<td>", html_escape(row[["hard_stop_flag"]]), "</td>",
    "<td>", html_escape(row[["review_required_flag"]]), "</td>",
    "<td>", html_escape(row[["normal_cell_risk_status"]]), "</td>",
    "</tr>"
  )
})

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Cell-surface normal-cell risk</title></head><body>\n",
  "<h1>Cell-surface normal-cell risk</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Targets evaluated: <code>", nrow(record), "</code></li>\n",
  "<li>Cell-surface modality candidates: <code>", sum(record$cell_surface_modality_candidate == "yes"), "</code></li>\n",
  "<li>Cell-killing surface candidates: <code>", sum(record$cell_killing_surface_candidate == "yes"), "</code></li>\n",
  "<li>Hard-stop flags: <code>", sum(record$hard_stop_flag == "yes"), "</code></li>\n",
  "<li>Review-required flags: <code>", sum(record$review_required_flag == "yes"), "</code></li>\n",
  "</ul>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th>",
  "<th>Surface candidate</th>",
  "<th>Cell-killing candidate</th>",
  "<th>Highest critical tissue</th>",
  "<th>Critical RNA p95 TPM</th>",
  "<th>Medium/high critical protein tissues</th>",
  "<th>Hard-stop</th>",
  "<th>Review</th>",
  "<th>Status</th>",
  "</tr>\n",
  paste(html_rows, collapse = "\n"),
  "\n</table>\n",
  "<p>Detailed outputs: ",
  "<a href=\"../data/processed/cell_surface_normal_cell_risk_record.tsv\">record</a>, ",
  "<a href=\"../data/processed/cell_surface_normal_cell_risk_feature_values.tsv\">features</a>, ",
  "<a href=\"../data/processed/cell_surface_normal_cell_risk_issues.csv\">issues</a>",
  ".</p>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "cell_surface_normal_cell_risk_report.html"))

message("Cell-surface normal-cell risk assessment complete.")
message("Status: ", status)
message("Targets: ", nrow(record))
message("Cell-surface modality candidates: ", sum(record$cell_surface_modality_candidate == "yes"))
message("Cell-killing surface candidates: ", sum(record$cell_killing_surface_candidate == "yes"))
message("Hard-stop flags: ", sum(record$hard_stop_flag == "yes"))
message("Review-required flags: ", sum(record$review_required_flag == "yes"))
message("Warnings: ", sum(issue_df$severity == "WARNING"))
message("Errors: ", sum(issue_df$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Cell-surface normal-cell risk assessment failed. See data/processed/cell_surface_normal_cell_risk_issues.csv", call. = FALSE)
}