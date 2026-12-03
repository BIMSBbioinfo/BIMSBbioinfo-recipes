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

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

safe_mean <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  mean(x)
}

safe_sd <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(NA_real_)
  }

  stats::sd(x)
}

safe_quantile <- function(x, prob) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.numeric(stats::quantile(x, probs = prob, names = FALSE, type = 7))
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
    evidence_domain = "tumour_cell_surface_coverage",
    feature_name = feature_name,
    raw_value = as.character(raw_value),
    normalized_subscore = as.character(normalized_subscore),
    data_source = data_source,
    data_source_path = data_source_path,
    source_version = source_version,
    retrieval_date = as.character(Sys.Date()),
    sample_count = as.character(sample_count),
    scoring_rule_version = "tumour_cell_surface_coverage_rules_v1.1",
    quality_flag = quality_flag,
    scoring_use = scoring_use,
    feature_unit = feature_unit,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

accessibility_path <- "data/processed/cell_surface_accessibility_record.tsv"
tumour_rna_path <- "data/processed/tumour_vs_normal_rna_record.tsv"
patient_genomics_path <- "data/processed/tcga_gdc_patient_genomics_record.tsv"
per_patient_path <- "data/processed/tcga_gdc_per_patient_target_table.tsv"

accessibility <- read_tsv(accessibility_path)
tumour_rna <- read_tsv(tumour_rna_path)
patient_genomics <- read_tsv(patient_genomics_path)
per_patient <- read_tsv(per_patient_path)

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
  tumour_rna_path,
  patient_genomics_path
)

for (path in required_files) {
  if (!file.exists(path)) {
    add_issue("ERROR", path, "Required upstream file is missing.")
  }
}

required_columns <- list(
  cell_surface_accessibility_record = c("approved_symbol", "cell_surface_modality_candidate", "accessibility_status"),
  tumour_vs_normal_rna_record = c("approved_symbol"),
  tcga_gdc_patient_genomics_record = c("approved_symbol")
)

if (nrow(accessibility) > 0) {
  missing <- setdiff(required_columns$cell_surface_accessibility_record, colnames(accessibility))
  if (length(missing) > 0) {
    add_issue("ERROR", accessibility_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(tumour_rna) > 0) {
  missing <- setdiff(required_columns$tumour_vs_normal_rna_record, colnames(tumour_rna))
  if (length(missing) > 0) {
    add_issue("ERROR", tumour_rna_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (nrow(patient_genomics) > 0) {
  missing <- setdiff(required_columns$tcga_gdc_patient_genomics_record, colnames(patient_genomics))
  if (length(missing) > 0) {
    add_issue("ERROR", patient_genomics_path, paste("Missing columns:", paste(missing, collapse = ", ")))
  }
}

if (!file.exists(per_patient_path)) {
  add_issue(
    "WARNING",
    per_patient_path,
    "Per-patient tumour table is missing; tumour-cell homogeneity estimates will use aggregate records only."
  )
}

if (nrow(accessibility) == 0) {
  add_issue("ERROR", accessibility_path, "No cell-surface accessibility records were available.")
}

if (length(issues) > 0 && any(vapply(issues, function(x) x$severity[1] == "ERROR", logical(1)))) {
  issue_df <- do.call(rbind, issues)
  write_csv(issue_df, file.path(processed_dir, "tumour_cell_surface_coverage_issues.csv"))
  stop("Tumour cell-surface coverage assessment failed. See data/processed/tumour_cell_surface_coverage_issues.csv", call. = FALSE)
}

record_rows <- list()
feature_rows <- list()

for (i in seq_len(nrow(accessibility))) {
  gene <- clean(accessibility$approved_symbol[i])
  ensembl <- first_value(accessibility[i, , drop = FALSE], "ensembl_gene_id", "")
  cancer <- first_value(accessibility[i, , drop = FALSE], "cancer_type", "")
  accessibility_status <- first_value(accessibility[i, , drop = FALSE], "accessibility_status", "")
  cell_surface_candidate <- lower(first_value(accessibility[i, , drop = FALSE], "cell_surface_modality_candidate", "no")) == "yes"
  accessibility_score <- first_number(accessibility[i, , drop = FALSE], "cell_surface_accessibility_score_0_1", 0)
  assigned_best_modality <- first_value(accessibility[i, , drop = FALSE], "assigned_best_modality", "")

  rna_row <- tumour_rna[clean(tumour_rna$approved_symbol) == gene, , drop = FALSE]
  genomics_row <- patient_genomics[clean(patient_genomics$approved_symbol) == gene, , drop = FALSE]

  patient_rows <- if (nrow(per_patient) > 0 && "approved_symbol" %in% colnames(per_patient)) {
    per_patient[clean(per_patient$approved_symbol) == gene, , drop = FALSE]
  } else {
    data.frame()
  }

  if (ensembl == "") {
    ensembl <- first_value(genomics_row, "ensembl_gene_id", "")
  }

  if (cancer == "") {
    cancer <- first_value(rna_row, "cancer_type", first_value(genomics_row, "cancer_type", ""))
  }

  evaluable_patient_count <- first_number(genomics_row, "evaluable_patient_count", NA_real_)
  tumour_median_tpm <- first_number(rna_row, "tumour_median_tpm", first_number(genomics_row, "median_tumour_expression_tpm", NA_real_))
  tumour_lowest_quartile_tpm <- first_number(rna_row, "tumour_lowest_quartile_tpm", first_number(genomics_row, "q25_tumour_expression_tpm", NA_real_))
  tumour_expression_fraction_ge_1 <- first_number(rna_row, "tumour_expression_fraction_tpm_ge_1", first_number(genomics_row, "fraction_tumours_above_expression_threshold", NA_real_))
  percent_tumours_exceeding_critical_normal_p95 <- first_number(rna_row, "percent_tumours_exceeding_critical_normal_p95", NA_real_)
  tumour_to_critical_log2fc <- first_number(rna_row, "tumour_to_highest_critical_normal_log2fc", NA_real_)
  lowest_quartile_to_critical_log2fc <- first_number(rna_row, "tumour_lowest_quartile_to_highest_critical_normal_log2fc", NA_real_)
  mechanism_compatible_frequency <- first_number(genomics_row, "mechanism_compatible_alteration_frequency", NA_real_)
  population_context <- first_value(genomics_row, "population_context", "")

  tumour_tpm_values <- if (nrow(patient_rows) > 0 && "tumor_tpm" %in% colnames(patient_rows)) {
    suppressWarnings(as.numeric(patient_rows$tumor_tpm))
  } else {
    numeric(0)
  }

  patient_count_from_table <- length(tumour_tpm_values[is.finite(tumour_tpm_values)])

  if (is.na(evaluable_patient_count)) {
    evaluable_patient_count <- patient_count_from_table
  }

  fraction_tumours_tpm_ge_1 <- if (!is.na(tumour_expression_fraction_ge_1)) {
    tumour_expression_fraction_ge_1
  } else if (patient_count_from_table > 0) {
    mean(tumour_tpm_values >= 1, na.rm = TRUE)
  } else {
    NA_real_
  }

  fraction_tumours_tpm_ge_5 <- if (patient_count_from_table > 0) {
    mean(tumour_tpm_values >= 5, na.rm = TRUE)
  } else if (!is.na(tumour_lowest_quartile_tpm) && tumour_lowest_quartile_tpm >= 5) {
    0.75
  } else if (!is.na(tumour_median_tpm) && tumour_median_tpm >= 5) {
    0.5
  } else {
    NA_real_
  }

  fraction_tumours_tpm_ge_10 <- if (patient_count_from_table > 0) {
    mean(tumour_tpm_values >= 10, na.rm = TRUE)
  } else if (!is.na(tumour_lowest_quartile_tpm) && tumour_lowest_quartile_tpm >= 10) {
    0.75
  } else if (!is.na(tumour_median_tpm) && tumour_median_tpm >= 10) {
    0.5
  } else {
    NA_real_
  }

  expression_cv <- if (patient_count_from_table >= 3) {
    mean_value <- safe_mean(tumour_tpm_values)
    sd_value <- safe_sd(tumour_tpm_values)

    if (!is.na(mean_value) && mean_value > 0 && !is.na(sd_value)) {
      sd_value / mean_value
    } else {
      NA_real_
    }
  } else {
    NA_real_
  }

  expression_q25_q75_ratio <- if (patient_count_from_table >= 3) {
    q25 <- safe_quantile(tumour_tpm_values, 0.25)
    q75 <- safe_quantile(tumour_tpm_values, 0.75)

    if (!is.na(q75) && q75 > 0 && !is.na(q25)) {
      q25 / q75
    } else {
      NA_real_
    }
  } else if (!is.na(tumour_lowest_quartile_tpm) && !is.na(tumour_median_tpm) && tumour_median_tpm > 0) {
    tumour_lowest_quartile_tpm / tumour_median_tpm
  } else {
    NA_real_
  }

  expression_coverage_score <- if (is.na(fraction_tumours_tpm_ge_1)) {
    0
  } else {
    bounded((fraction_tumours_tpm_ge_1 - 0.20) / 0.60)
  }

  intensity_score <- scale_linear(tumour_median_tpm, 1, 20)

  homogeneity_score <- if (!is.na(expression_q25_q75_ratio)) {
    bounded(expression_q25_q75_ratio / 0.50)
  } else if (!is.na(tumour_lowest_quartile_tpm)) {
    scale_linear(tumour_lowest_quartile_tpm, 0.5, 5)
  } else {
    0
  }

  tumour_normal_window_score <- if (!is.na(percent_tumours_exceeding_critical_normal_p95)) {
    bounded((percent_tumours_exceeding_critical_normal_p95 / 100 - 0.20) / 0.60)
  } else if (!is.na(tumour_to_critical_log2fc)) {
    scale_linear(tumour_to_critical_log2fc, 0, 2)
  } else {
    0
  }

  mechanism_population_score <- if (!is.na(mechanism_compatible_frequency)) {
    bounded((mechanism_compatible_frequency - 0.05) / 0.45)
  } else {
    0
  }

  tumour_cell_surface_coverage_score <- bounded(
    0.35 * expression_coverage_score +
      0.25 * intensity_score +
      0.20 * homogeneity_score +
      0.15 * tumour_normal_window_score +
      0.05 * mechanism_population_score
  )

  coverage_status <- if (!cell_surface_candidate) {
    "not_applicable"
  } else if (accessibility_status != "confirmed") {
    "accessibility_not_confirmed"
  } else if (tumour_cell_surface_coverage_score >= 0.70 && expression_coverage_score >= 0.60) {
    "broad_tumour_coverage"
  } else if (tumour_cell_surface_coverage_score >= 0.45) {
    "biomarker_or_subset_coverage"
  } else {
    "insufficient_tumour_coverage"
  }

  quality_flag <- if (coverage_status == "broad_tumour_coverage") {
    "ok"
  } else if (coverage_status %in% c("biomarker_or_subset_coverage", "accessibility_not_confirmed")) {
    "review_required"
  } else if (coverage_status == "insufficient_tumour_coverage") {
    "low_tumour_coverage"
  } else {
    "not_applicable"
  }

  if (cell_surface_candidate && is.na(fraction_tumours_tpm_ge_1)) {
    add_issue(
      "WARNING",
      gene,
      "Tumour expression coverage fraction is missing for a cell-surface modality candidate."
    )
  }

  if (cell_surface_candidate && !is.na(evaluable_patient_count) && evaluable_patient_count < 20) {
    add_issue(
      "WARNING",
      gene,
      paste0("Tumour coverage estimate is based on limited patient count: ", evaluable_patient_count)
    )
  }

  if (cell_surface_candidate && coverage_status == "insufficient_tumour_coverage") {
    add_issue(
      "WARNING",
      gene,
      "Cell-surface accessibility is present but tumour coverage is insufficient."
    )
  }

  if (cell_surface_candidate && quality_flag == "review_required") {
    add_issue(
      "INFO",
      gene,
      "Cell-surface tumour coverage is subset- or biomarker-compatible and should be reviewed."
    )
  }

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    cancer_type = cancer,
    assigned_best_modality = assigned_best_modality,
    cell_surface_modality_candidate = yes_no(cell_surface_candidate),
    accessibility_status = accessibility_status,
    cell_surface_accessibility_score_0_1 = round(accessibility_score, 4),
    evaluable_patient_count = ifelse(is.na(evaluable_patient_count), "", evaluable_patient_count),
    tumour_median_tpm = ifelse(is.na(tumour_median_tpm), "", round(tumour_median_tpm, 4)),
    tumour_lowest_quartile_tpm = ifelse(is.na(tumour_lowest_quartile_tpm), "", round(tumour_lowest_quartile_tpm, 4)),
    fraction_tumours_tpm_ge_1 = ifelse(is.na(fraction_tumours_tpm_ge_1), "", round(fraction_tumours_tpm_ge_1, 4)),
    fraction_tumours_tpm_ge_5 = ifelse(is.na(fraction_tumours_tpm_ge_5), "", round(fraction_tumours_tpm_ge_5, 4)),
    fraction_tumours_tpm_ge_10 = ifelse(is.na(fraction_tumours_tpm_ge_10), "", round(fraction_tumours_tpm_ge_10, 4)),
    percent_tumours_exceeding_critical_normal_p95 = ifelse(is.na(percent_tumours_exceeding_critical_normal_p95), "", round(percent_tumours_exceeding_critical_normal_p95, 4)),
    tumour_to_highest_critical_normal_log2fc = ifelse(is.na(tumour_to_critical_log2fc), "", round(tumour_to_critical_log2fc, 4)),
    tumour_lowest_quartile_to_highest_critical_normal_log2fc = ifelse(is.na(lowest_quartile_to_critical_log2fc), "", round(lowest_quartile_to_critical_log2fc, 4)),
    expression_cv = ifelse(is.na(expression_cv), "", round(expression_cv, 4)),
    expression_q25_q75_ratio = ifelse(is.na(expression_q25_q75_ratio), "", round(expression_q25_q75_ratio, 4)),
    mechanism_compatible_alteration_frequency = ifelse(is.na(mechanism_compatible_frequency), "", round(mechanism_compatible_frequency, 4)),
    population_context = population_context,
    expression_coverage_score_0_1 = round(expression_coverage_score, 4),
    tumour_intensity_score_0_1 = round(intensity_score, 4),
    tumour_homogeneity_score_0_1 = round(homogeneity_score, 4),
    tumour_normal_window_score_0_1 = round(tumour_normal_window_score, 4),
    mechanism_population_score_0_1 = round(mechanism_population_score, 4),
    tumour_cell_surface_coverage_score_0_1 = round(tumour_cell_surface_coverage_score, 4),
    coverage_status = coverage_status,
    quality_flag = quality_flag,
    stringsAsFactors = FALSE
  )

  source_version <- paste(unique(clean(c(
    first_value(rna_row, "harmonized_compendium", ""),
    first_value(genomics_row, "source_version", ""),
    "tumour_cell_surface_coverage_rules_v1.1"
  ))), collapse = ";")
  source_version <- gsub("^;|;$", "", source_version)

  sample_count <- ifelse(is.na(evaluable_patient_count), "", evaluable_patient_count)

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_expression_coverage_fraction",
    ifelse(is.na(fraction_tumours_tpm_ge_1), "", sprintf("%.4f", fraction_tumours_tpm_ge_1)),
    sprintf("%.4f", expression_coverage_score),
    "TCGA/GDC patient genomics;harmonized tumour-normal RNA",
    paste(c(patient_genomics_path, per_patient_path, tumour_rna_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "fraction",
    "Fraction of tumour samples with expression above the baseline expression threshold, transformed into a coverage subscore."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_expression_intensity_score_0_1",
    ifelse(is.na(tumour_median_tpm), "", sprintf("%.4f", tumour_median_tpm)),
    sprintf("%.4f", intensity_score),
    "TCGA/GDC patient genomics;harmonized tumour-normal RNA",
    paste(c(patient_genomics_path, tumour_rna_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Tumour median RNA expression intensity mapped to a 0-1 score."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_homogeneity_score_0_1",
    ifelse(is.na(expression_q25_q75_ratio), "", sprintf("%.4f", expression_q25_q75_ratio)),
    sprintf("%.4f", homogeneity_score),
    "TCGA/GDC per-patient tumour expression",
    per_patient_path,
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Approximate expression homogeneity across tumour samples using q25/q75 or lowest-quartile expression."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_tumour_normal_window_score_0_1",
    ifelse(is.na(percent_tumours_exceeding_critical_normal_p95), "", sprintf("%.4f", percent_tumours_exceeding_critical_normal_p95)),
    sprintf("%.4f", tumour_normal_window_score),
    "Harmonized tumour-normal RNA;GTEx critical-normal distribution",
    tumour_rna_path,
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Scores whether tumour expression exceeds the highest critical-normal expression background."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_mechanism_population_score_0_1",
    ifelse(is.na(mechanism_compatible_frequency), "", sprintf("%.4f", mechanism_compatible_frequency)),
    sprintf("%.4f", mechanism_population_score),
    "TCGA/GDC patient genomics",
    patient_genomics_path,
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Mechanism-compatible alteration frequency contributes weakly to cell-surface tumour population context."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_coverage_score_0_1",
    coverage_status,
    sprintf("%.4f", tumour_cell_surface_coverage_score),
    "Cell-surface accessibility;TCGA/GDC patient genomics;harmonized tumour-normal RNA",
    paste(c(accessibility_path, patient_genomics_path, per_patient_path, tumour_rna_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Composite tumour coverage score for cell-surface-directed therapeutic modalities."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    cancer,
    "tumour_cell_surface_coverage_status",
    coverage_status,
    "",
    "Cell-surface accessibility;TCGA/GDC patient genomics;harmonized tumour-normal RNA",
    paste(c(accessibility_path, patient_genomics_path, per_patient_path, tumour_rna_path), collapse = ";"),
    source_version,
    sample_count,
    quality_flag,
    "cell_surface_modality_branch",
    "category",
    "Categorical tumour-coverage interpretation for cell-surface-directed modalities."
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

write_tsv(record, file.path(processed_dir, "tumour_cell_surface_coverage_record.tsv"))
write_tsv(features, file.path(processed_dir, "tumour_cell_surface_coverage_feature_values.tsv"))
write_csv(issue_df, file.path(processed_dir, "tumour_cell_surface_coverage_issues.csv"))

provenance <- data.frame(
  source = c(
    "cell_surface_accessibility_record",
    "tumour_vs_normal_rna_record",
    "tcga_gdc_patient_genomics_record",
    "tcga_gdc_per_patient_target_table"
  ),
  path = c(
    accessibility_path,
    tumour_rna_path,
    patient_genomics_path,
    per_patient_path
  ),
  exists = file.exists(c(
    accessibility_path,
    tumour_rna_path,
    patient_genomics_path,
    per_patient_path
  )),
  rule_version = "tumour_cell_surface_coverage_rules_v1.1",
  retrieval_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)

write_tsv(provenance, file.path(processed_dir, "tumour_cell_surface_coverage_provenance.tsv"))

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
    "broad_tumour_coverage",
    "biomarker_or_subset_coverage",
    "insufficient_tumour_coverage",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    nrow(record),
    sum(record$cell_surface_modality_candidate == "yes"),
    sum(record$coverage_status == "broad_tumour_coverage"),
    sum(record$coverage_status == "biomarker_or_subset_coverage"),
    sum(record$coverage_status == "insufficient_tumour_coverage"),
    sum(issue_df$severity == "WARNING"),
    sum(issue_df$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "tumour_cell_surface_coverage_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      status = status,
      targets = nrow(record),
      cell_surface_modality_candidates = sum(record$cell_surface_modality_candidate == "yes"),
      broad_tumour_coverage = sum(record$coverage_status == "broad_tumour_coverage"),
      biomarker_or_subset_coverage = sum(record$coverage_status == "biomarker_or_subset_coverage"),
      insufficient_tumour_coverage = sum(record$coverage_status == "insufficient_tumour_coverage"),
      warnings = sum(issue_df$severity == "WARNING"),
      errors = sum(issue_df$severity == "ERROR"),
      outputs = list(
        record = file.path(processed_dir, "tumour_cell_surface_coverage_record.tsv"),
        features = file.path(processed_dir, "tumour_cell_surface_coverage_feature_values.tsv"),
        issues = file.path(processed_dir, "tumour_cell_surface_coverage_issues.csv")
      )
    ),
    path = file.path(processed_dir, "tumour_cell_surface_coverage_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

display <- record[
  ,
  c(
    "approved_symbol",
    "cell_surface_modality_candidate",
    "tumour_median_tpm",
    "fraction_tumours_tpm_ge_1",
    "percent_tumours_exceeding_critical_normal_p95",
    "tumour_cell_surface_coverage_score_0_1",
    "coverage_status",
    "quality_flag"
  ),
  drop = FALSE
]

html_rows <- apply(display, 1, function(row) {
  paste0(
    "<tr>",
    "<td>", html_escape(row[["approved_symbol"]]), "</td>",
    "<td>", html_escape(row[["cell_surface_modality_candidate"]]), "</td>",
    "<td>", html_escape(row[["tumour_median_tpm"]]), "</td>",
    "<td>", html_escape(row[["fraction_tumours_tpm_ge_1"]]), "</td>",
    "<td>", html_escape(row[["percent_tumours_exceeding_critical_normal_p95"]]), "</td>",
    "<td>", html_escape(row[["tumour_cell_surface_coverage_score_0_1"]]), "</td>",
    "<td>", html_escape(row[["coverage_status"]]), "</td>",
    "<td>", html_escape(row[["quality_flag"]]), "</td>",
    "</tr>"
  )
})

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Tumour cell-surface coverage</title></head><body>\n",
  "<h1>Tumour cell-surface coverage</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Targets evaluated: <code>", nrow(record), "</code></li>\n",
  "<li>Cell-surface modality candidates: <code>", sum(record$cell_surface_modality_candidate == "yes"), "</code></li>\n",
  "<li>Broad tumour coverage: <code>", sum(record$coverage_status == "broad_tumour_coverage"), "</code></li>\n",
  "<li>Biomarker/subset coverage: <code>", sum(record$coverage_status == "biomarker_or_subset_coverage"), "</code></li>\n",
  "<li>Warnings: <code>", sum(issue_df$severity == "WARNING"), "</code></li>\n",
  "</ul>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th>",
  "<th>Surface candidate</th>",
  "<th>Tumour median TPM</th>",
  "<th>Fraction TPM >= 1</th>",
  "<th>% tumours above critical-normal p95</th>",
  "<th>Coverage score</th>",
  "<th>Status</th>",
  "<th>Quality flag</th>",
  "</tr>\n",
  paste(html_rows, collapse = "\n"),
  "\n</table>\n",
  "<p>Detailed outputs: ",
  "<a href=\"../data/processed/tumour_cell_surface_coverage_record.tsv\">record</a>, ",
  "<a href=\"../data/processed/tumour_cell_surface_coverage_feature_values.tsv\">features</a>, ",
  "<a href=\"../data/processed/tumour_cell_surface_coverage_issues.csv\">issues</a>",
  ".</p>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "tumour_cell_surface_coverage_report.html"))

message("Tumour cell-surface coverage assessment complete.")
message("Status: ", status)
message("Targets: ", nrow(record))
message("Cell-surface modality candidates: ", sum(record$cell_surface_modality_candidate == "yes"))
message("Broad tumour coverage: ", sum(record$coverage_status == "broad_tumour_coverage"))
message("Biomarker/subset coverage: ", sum(record$coverage_status == "biomarker_or_subset_coverage"))
message("Warnings: ", sum(issue_df$severity == "WARNING"))
message("Errors: ", sum(issue_df$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Tumour cell-surface coverage assessment failed. See data/processed/tumour_cell_surface_coverage_issues.csv", call. = FALSE)
}