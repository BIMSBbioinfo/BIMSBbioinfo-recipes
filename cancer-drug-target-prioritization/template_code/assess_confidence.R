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

scores_path <- file.path(processed_dir, "deterministic_target_scores.tsv")
ranked_scores_path <- file.path(processed_dir, "ranked_target_scores.tsv")
components_path <- file.path(processed_dir, "target_score_components.tsv")
bucket_path <- file.path(processed_dir, "bucket_scorability.tsv")
target_flags_path <- file.path(processed_dir, "target_flags.tsv")
scoring_targets_path <- file.path(processed_dir, "scoring_cohort_targets.tsv")
literature_labels_path <- file.path(processed_dir, "literature_evidence_extracted_labels.tsv")
config_path <- file.path(config_dir, "scoring_config.yaml")

confidence_scores_out <- file.path(processed_dir, "confidence_assessed_target_scores.tsv")
ranked_confidence_out <- file.path(processed_dir, "ranked_confidence_assessed_targets.tsv")
final_ranked_out <- file.path(processed_dir, "final_ranked_target_scores.tsv")
normal_final_ranked_out <- file.path(processed_dir, "normal_final_ranked_target_scores.tsv")
target_scores_csv_out <- file.path(processed_dir, "target_scores.csv")
confidence_components_out <- file.path(processed_dir, "confidence_components.tsv")
confidence_flags_out <- file.path(processed_dir, "confidence_flags.tsv")
provenance_out <- file.path(processed_dir, "assess_confidence_provenance.tsv")
issues_out <- file.path(processed_dir, "assess_confidence_issues.csv")
summary_tsv_out <- file.path(processed_dir, "confidence_summary.tsv")
summary_json_out <- file.path(processed_dir, "confidence_summary.json")
report_out <- file.path(outputs_dir, "assess_confidence_report.html")

node_version <- "assess_confidence_v2.0"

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

num <- function(x, default = NA_real_) {
  value <- clean(x, "")
  if (value == "") {
    return(default)
  }

  parsed <- suppressWarnings(as.numeric(value))
  if (length(parsed) == 0 || is.na(parsed)) {
    default
  } else {
    parsed
  }
}

num_vec <- function(x, default = 0) {
  y <- suppressWarnings(as.numeric(x))
  y[is.na(y)] <- default
  y
}

clip01 <- function(x) {
  if (is.na(x) || !is.finite(x)) {
    return(NA_real_)
  }
  max(0, min(1, x))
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

collapse_unique <- function(x, empty = "none") {
  x <- unique(clean_vec(x))
  x <- x[x != "" & !tolower(x) %in% c("none", "na", "not_available", "not available")]
  if (length(x) == 0) {
    empty
  } else {
    paste(x, collapse = ";")
  }
}

contains <- function(x, pattern) {
  grepl(pattern, clean(x, ""), ignore.case = TRUE, perl = TRUE)
}

yaml_lines <- if (file.exists(config_path)) readLines(config_path, warn = FALSE) else character()

yaml_section_value <- function(section, key, default = NA_character_) {
  section_pattern <- paste0("^", section, ":\\s*$")
  section_start <- grep(section_pattern, yaml_lines, perl = TRUE)

  if (length(section_start) == 0) {
    return(default)
  }

  start <- section_start[1] + 1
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

confidence_label <- function(score, high_threshold, medium_threshold) {
  if (is.na(score)) {
    return("low")
  }
  if (score >= high_threshold) {
    "high"
  } else if (score >= medium_threshold) {
    "medium"
  } else {
    "low"
  }
}

bucket_completeness_score <- function(status, bucket) {
  status <- tolower(clean(status, ""))

  if (status == "") {
    return(0)
  }

  if (contains(status, "not_scorable_missing_required_data")) {
    return(0)
  }

  if (contains(status, "missing_optional_positive_evidence") && bucket == "experimental_literature") {
    return(0.35)
  }

  if (contains(status, "conservative_missing_safety")) {
    return(0.75)
  }

  if (contains(status, "insufficient_sample_size")) {
    return(0.75)
  }

  if (contains(status, "low_confidence_sample_size")) {
    return(0.85)
  }

  if (contains(status, "scorable")) {
    return(1)
  }

  0.5
}

row_value <- function(df, gene, col, default = "") {
  if (nrow(df) == 0 || !"approved_symbol" %in% colnames(df) || !col %in% colnames(df)) {
    return(default)
  }

  rows <- df[clean_vec(df$approved_symbol) == gene, , drop = FALSE]
  if (nrow(rows) == 0) {
    return(default)
  }

  clean(rows[[col]][1], default)
}

row_num <- function(df, gene, col, default = NA_real_) {
  num(row_value(df, gene, col, ""), default)
}

flag_yes <- function(row, col) {
  if (!col %in% colnames(row)) {
    return(FALSE)
  }
  tolower(clean(row[[col]][1], "")) %in% c("yes", "true", "1")
}

bucket_rows_for_gene <- function(gene) {
  bucket_data[bucket_data$approved_symbol == gene, , drop = FALSE]
}

bucket_status <- function(gene, bucket_name) {
  rows <- bucket_data[
    bucket_data$approved_symbol == gene &
      bucket_data$score_bucket == bucket_name,
    ,
    drop = FALSE
  ]

  if (nrow(rows) == 0 || !"scorability_status" %in% colnames(rows)) {
    return("")
  }

  clean(rows$scorability_status[1], "")
}

bucket_final_blocking <- function(gene) {
  rows <- bucket_rows_for_gene(gene)
  if (nrow(rows) == 0 || !"final_rank_blocking" %in% colnames(rows)) {
    return(FALSE)
  }
  any(tolower(clean_vec(rows$final_rank_blocking)) %in% c("yes", "true", "1"))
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

scores <- read_tsv(scores_path, required = TRUE)
components <- read_tsv(components_path, required = TRUE)
bucket_data <- read_tsv(bucket_path, required = TRUE)
target_flags <- read_tsv(target_flags_path, required = FALSE)
scoring_targets <- read_tsv(scoring_targets_path, required = FALSE)
literature_labels <- read_tsv(literature_labels_path, required = FALSE)

required_score_cols <- c(
  "approved_symbol",
  "gene_name",
  "cancer_type",
  "eligibility_decision",
  "total_score_0_100",
  "patient_coverage_score_0_1",
  "normal_ranking_eligible",
  "rank_release_status",
  "rank_withheld_reason"
)

missing_score_cols <- setdiff(required_score_cols, colnames(scores))
if (length(missing_score_cols) > 0) {
  stop(
    "deterministic_target_scores.tsv missing required columns: ",
    paste(missing_score_cols, collapse = ", "),
    call. = FALSE
  )
}

scores$approved_symbol <- clean_vec(scores$approved_symbol)
bucket_data$approved_symbol <- clean_vec(bucket_data$approved_symbol)
bucket_data$score_bucket <- clean_vec(bucket_data$score_bucket)

if (nrow(target_flags) > 0 && "approved_symbol" %in% colnames(target_flags)) {
  target_flags$approved_symbol <- clean_vec(target_flags$approved_symbol)
}

if (nrow(scoring_targets) > 0 && "approved_symbol" %in% colnames(scoring_targets)) {
  scoring_targets$approved_symbol <- clean_vec(scoring_targets$approved_symbol)
}

data_completeness_weight <- yaml_number("confidence", "data_completeness_weight", 0.30)
sample_adequacy_weight <- yaml_number("confidence", "sample_adequacy_weight", 0.25)
dataset_agreement_weight <- yaml_number("confidence", "dataset_agreement_weight", 0.25)
literature_reproducibility_weight <- yaml_number("confidence", "literature_reproducibility_weight", 0.20)
high_confidence_threshold <- yaml_number("confidence", "high_confidence_threshold", 0.75)
medium_confidence_threshold <- yaml_number("confidence", "medium_confidence_threshold", 0.50)
minimum_models_required <- yaml_number("dependency", "minimum_models_required", 5)
low_confidence_model_count_upper <- yaml_number("dependency", "low_confidence_model_count_upper", 9)

confidence_weight_sum <- data_completeness_weight +
  sample_adequacy_weight +
  dataset_agreement_weight +
  literature_reproducibility_weight

if (confidence_weight_sum <= 0) {
  stop("Confidence weights sum to zero.", call. = FALSE)
}

bucket_names <- c(
  "dependency",
  "tumor_selectivity_and_normal_safety",
  "patient_prevalence_and_genomics",
  "tractability_and_clinical_precedent",
  "experimental_literature"
)

component_rows <- list()
flag_rows <- list()
issue_rows <- list()

add_component <- function(gene, component, score, weight, evidence, rule) {
  component_rows[[length(component_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    confidence_component = component,
    component_score_0_1 = sprintf("%.4f", ifelse(is.na(score), 0, score)),
    component_weight = sprintf("%.4f", weight),
    weighted_contribution = sprintf("%.4f", ifelse(is.na(score), 0, score * weight)),
    evidence = clean(evidence, ""),
    rule = clean(rule, ""),
    node_version = node_version,
    stringsAsFactors = FALSE
  )
}

add_flag <- function(gene, severity, flag, rationale) {
  flag_rows[[length(flag_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    severity = severity,
    confidence_flag = flag,
    rationale = rationale,
    stringsAsFactors = FALSE
  )
}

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

assessed <- scores

new_cols <- c(
  "data_completeness_score_0_1",
  "sample_adequacy_score_0_1",
  "dataset_agreement_score_0_1",
  "literature_reproducibility_score_0_1",
  "raw_confidence_score_0_1",
  "confidence_penalty_0_1",
  "final_confidence_score_0_1",
  "confidence_level",
  "confidence_interpretation",
  "confidence_flags",
  "final_ranking_rule",
  "final_rank_release_status"
)

for (col in new_cols) {
  assessed[[col]] <- ""
}

for (i in seq_len(nrow(assessed))) {
  gene <- clean(assessed$approved_symbol[i], paste0("row_", i))

  target_row <- assessed[i, , drop = FALSE]
  flag_row <- if (nrow(target_flags) > 0 && "approved_symbol" %in% colnames(target_flags)) {
    target_flags[target_flags$approved_symbol == gene, , drop = FALSE]
  } else {
    data.frame(stringsAsFactors = FALSE)
  }

  if (nrow(flag_row) == 0) {
    flag_row <- target_row
  } else {
    flag_row <- flag_row[1, , drop = FALSE]
  }

  bucket_scores <- numeric(length(bucket_names))
  names(bucket_scores) <- bucket_names

  for (bucket_name in bucket_names) {
    bucket_scores[[bucket_name]] <- bucket_completeness_score(
      bucket_status(gene, bucket_name),
      bucket_name
    )
  }

  data_completeness <- mean(bucket_scores, na.rm = TRUE)
  data_completeness <- clip01(data_completeness)

  depmap_models <- num(target_row$depmap_relevant_cell_line_count[1], NA_real_)
  tcga_samples <- num(target_row$tcga_gdc_evaluable_patient_count[1], NA_real_)
  accepted_label_count <- num(target_row$accepted_literature_label_count[1], 0)

  depmap_adequacy <- if (is.na(depmap_models)) {
    0
  } else if (depmap_models < minimum_models_required) {
    clip01(0.40 * depmap_models / minimum_models_required)
  } else if (depmap_models <= low_confidence_model_count_upper) {
    clip01(0.60 + 0.30 * ((depmap_models - minimum_models_required) /
      max(1, low_confidence_model_count_upper - minimum_models_required)))
  } else {
    1
  }

  patient_adequacy <- if (is.na(tcga_samples)) {
    0
  } else {
    clip01(tcga_samples / 50)
  }

  safety_status <- bucket_status(gene, "tumor_selectivity_and_normal_safety")
  safety_adequacy <- if (contains(safety_status, "not_scorable")) {
    0
  } else if (contains(safety_status, "conservative_missing_safety")) {
    0.50
  } else if (safety_status != "") {
    1
  } else {
    0
  }

  literature_adequacy <- if (accepted_label_count > 0) {
    clip01(accepted_label_count / 8)
  } else {
    0
  }

  sample_adequacy <- clip01(
    0.40 * depmap_adequacy +
      0.35 * patient_adequacy +
      0.15 * safety_adequacy +
      0.10 * literature_adequacy
  )

  score_values <- c(
    dependency = num(target_row$dependency_score_0_1[1], NA_real_),
    safety = num(target_row$tumor_normal_safety_score_0_1[1], NA_real_),
    patient = num(target_row$patient_genomic_score_0_1[1], NA_real_),
    tractability = num(target_row$tractability_score_0_1[1], NA_real_)
  )

  if (accepted_label_count > 0) {
    score_values <- c(score_values, literature = num(target_row$literature_score_0_1[1], NA_real_))
  }

  score_values <- score_values[!is.na(score_values)]

  spread_penalty <- if (length(score_values) >= 2) {
    min(0.35, stats::sd(score_values) / 0.50 * 0.35)
  } else {
    0.25
  }

  disagreement_penalty <- 0

  disagreement_flags <- c(
    strong_rna_protein_disagreement_flag = "strong RNA/protein disagreement",
    mechanism_incompatible_flag = "mechanism incompatibility",
    target_requires_undefined_biomarker_flag = "undefined biomarker requirement",
    contradictory_in_vivo_evidence_flag = "contradictory in-vivo evidence",
    clinical_failure_target_biology_flag = "clinical failure attributed to target biology"
  )

  for (flag_name in names(disagreement_flags)) {
    if (flag_yes(flag_row, flag_name)) {
      disagreement_penalty <- disagreement_penalty + 0.15
      add_flag(gene, "REVIEW", flag_name, disagreement_flags[[flag_name]])
    }
  }

  if (bucket_final_blocking(gene)) {
    disagreement_penalty <- disagreement_penalty + 0.10
    add_flag(
      gene,
      "REVIEW",
      "bucket_blocks_final_rank",
      "At least one required bucket blocks ordinary final ranking before review."
    )
  }

  dataset_agreement <- clip01(1 - spread_penalty - min(0.50, disagreement_penalty))

  labels <- accepted_literature_rows(gene)

  if (nrow(labels) == 0) {
    literature_reproducibility <- 0
    add_flag(
      gene,
      "WARNING",
      "structured_literature_labels_not_available",
      "Accepted paper-level literature labels are unavailable; literature reproducibility confidence is zero."
    )
  } else {
    pmids <- lit_col(labels, c("pmid", "PMID"))
    models <- tolower(lit_col(labels, c("model", "model_system")))
    directions <- tolower(lit_col(labels, c("evidence_direction", "direction")))

    unique_pmids <- length(unique(pmids[pmids != ""]))
    unique_models <- length(unique(models[models != ""]))

    record_score <- clip01(unique_pmids / 8)
    model_diversity_score <- clip01(unique_models / 4)

    human_or_clinical <- any(lit_yes(labels, c("human_therapeutic_evidence"))) ||
      any(grepl("clinical|patient|trial", models, ignore.case = TRUE))
    in_vivo <- any(lit_yes(labels, c("in_vivo_evidence")))
    causal <- any(lit_yes(labels, c("causal_intervention")))

    evidence_maturity_score <- if (human_or_clinical) {
      1
    } else if (in_vivo) {
      0.80
    } else if (causal) {
      0.60
    } else {
      0.30
    }

    supportive <- sum(directions %in% c("supportive", "positive"), na.rm = TRUE)
    negative <- sum(directions %in% c("negative", "contradictory"), na.rm = TRUE)

    consistency_score <- if (supportive > 0 && negative > 0) {
      0.50
    } else if (supportive > 0 || negative > 0) {
      0.85
    } else {
      0.60
    }

    literature_reproducibility <- clip01(
      0.35 * record_score +
        0.25 * model_diversity_score +
        0.25 * evidence_maturity_score +
        0.15 * consistency_score
    )
  }

  confidence_penalty <- 0

  if (tolower(clean(target_row$normal_ranking_eligible[1], "")) != "yes") {
    confidence_penalty <- confidence_penalty + 0.05
  }

  if (tolower(clean(target_row$conservative_missing_safety_default_applied[1], "")) == "yes") {
    confidence_penalty <- confidence_penalty + 0.05
    add_flag(
      gene,
      "WARNING",
      "conservative_missing_safety_default_applied",
      "Missing safety evidence was handled with a conservative default."
    )
  }

  if (tolower(clean(target_row$insufficient_sample_size_flag[1], "")) == "yes") {
    confidence_penalty <- confidence_penalty + 0.10
    add_flag(
      gene,
      "WARNING",
      "insufficient_sample_size_reduces_confidence",
      "Insufficient sample size retains the deterministic score but reduces confidence."
    )
  }

  if (clean(target_row$missing_required_buckets[1], "none") != "none") {
    confidence_penalty <- confidence_penalty + 0.15
    add_flag(
      gene,
      "ERROR",
      "missing_required_bucket",
      paste0("Missing required bucket(s): ", clean(target_row$missing_required_buckets[1], "none"))
    )
  }

  raw_confidence <- (
    data_completeness_weight * data_completeness +
      sample_adequacy_weight * sample_adequacy +
      dataset_agreement_weight * dataset_agreement +
      literature_reproducibility_weight * literature_reproducibility
  ) / confidence_weight_sum

  final_confidence <- clip01(raw_confidence - min(0.30, confidence_penalty))
  level <- confidence_label(
    final_confidence,
    high_confidence_threshold,
    medium_confidence_threshold
  )

  total_score <- num(target_row$total_score_0_100[1], 0)

  interpretation <- if (total_score >= 50 && level == "low") {
    "interesting_but_poorly_supported"
  } else if (level == "high") {
    "score_is_well_supported"
  } else if (level == "medium") {
    "score_is_interpretable_with_review"
  } else {
    "score_requires_additional_evidence"
  }

  local_flags <- if (length(flag_rows) == 0) {
    character()
  } else {
    recent <- do.call(rbind, flag_rows)
    recent <- recent[recent$approved_symbol == gene, , drop = FALSE]
    unique(recent$confidence_flag)
  }

  if (length(local_flags) == 0) {
    local_flags <- "none"
    add_flag(gene, "INFO", "none", "No confidence-specific flags were triggered.")
  }

  assessed$data_completeness_score_0_1[i] <- sprintf("%.4f", data_completeness)
  assessed$sample_adequacy_score_0_1[i] <- sprintf("%.4f", sample_adequacy)
  assessed$dataset_agreement_score_0_1[i] <- sprintf("%.4f", dataset_agreement)
  assessed$literature_reproducibility_score_0_1[i] <- sprintf("%.4f", literature_reproducibility)
  assessed$raw_confidence_score_0_1[i] <- sprintf("%.4f", raw_confidence)
  assessed$confidence_penalty_0_1[i] <- sprintf("%.4f", min(0.30, confidence_penalty))
  assessed$final_confidence_score_0_1[i] <- sprintf("%.4f", final_confidence)
  assessed$confidence_score_0_1[i] <- sprintf("%.4f", final_confidence)
  assessed$confidence_level[i] <- level
  assessed$confidence_category[i] <- level
  assessed$confidence_interpretation[i] <- interpretation
  assessed$confidence_flags[i] <- collapse_unique(local_flags)
  assessed$final_ranking_rule[i] <- "eligibility category, total score, confidence, patient coverage"
  assessed$final_rank_release_status[i] <- clean(target_row$rank_release_status[1], "unknown")

  add_component(
    gene,
    "data_completeness",
    data_completeness,
    data_completeness_weight,
    paste(
      paste(names(bucket_scores), sprintf("%.4f", bucket_scores), sep = "="),
      collapse = ";"
    ),
    "Completeness is based on bucket scorability and missing-data status."
  )

  add_component(
    gene,
    "sample_adequacy",
    sample_adequacy,
    sample_adequacy_weight,
    paste0(
      "depmap_models=", ifelse(is.na(depmap_models), "", depmap_models),
      ";tcga_samples=", ifelse(is.na(tcga_samples), "", tcga_samples),
      ";accepted_literature_labels=", accepted_label_count,
      ";safety_status=", safety_status
    ),
    "Insufficient sample size retains the score but reduces confidence."
  )

  add_component(
    gene,
    "dataset_agreement",
    dataset_agreement,
    dataset_agreement_weight,
    paste0(
      "score_spread_penalty=", round(spread_penalty, 4),
      ";disagreement_penalty=", round(min(0.50, disagreement_penalty), 4)
    ),
    "Agreement is reduced by cross-dataset disagreement flags and large component-score spread."
  )

  add_component(
    gene,
    "literature_reproducibility",
    literature_reproducibility,
    literature_reproducibility_weight,
    paste0("accepted_literature_labels=", nrow(labels)),
    "Literature reproducibility uses accepted structured labels; raw PubMed count alone does not increase confidence."
  )
}

confidence_components <- if (length(component_rows) == 0) {
  data.frame(stringsAsFactors = FALSE)
} else {
  do.call(rbind, component_rows)
}

confidence_flags <- if (length(flag_rows) == 0) {
  data.frame(
    approved_symbol = character(),
    severity = character(),
    confidence_flag = character(),
    rationale = character(),
    stringsAsFactors = FALSE
  )
} else {
  do.call(rbind, flag_rows)
}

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

assessed$total_score_0_100_numeric <- num_vec(assessed$total_score_0_100, 0)
assessed$confidence_numeric <- num_vec(assessed$final_confidence_score_0_1, 0)
assessed$patient_coverage_numeric <- num_vec(assessed$patient_coverage_score_0_1, 0)
assessed$rank_order_numeric <- num_vec(assessed$rank_order_category, 99)

ranked <- assessed[
  order(
    assessed$rank_order_numeric,
    -assessed$total_score_0_100_numeric,
    -assessed$confidence_numeric,
    -assessed$patient_coverage_numeric,
    assessed$approved_symbol
  ),
  ,
  drop = FALSE
]

ranked$final_rank <- seq_len(nrow(ranked))
ranked$rank <- ranked$final_rank

drop_sort_cols <- c(
  "total_score_0_100_numeric",
  "confidence_numeric",
  "patient_coverage_numeric",
  "rank_order_numeric"
)

ranked <- ranked[, setdiff(colnames(ranked), drop_sort_cols), drop = FALSE]
assessed <- assessed[, setdiff(colnames(assessed), drop_sort_cols), drop = FALSE]

normal_ranked <- ranked[ranked$normal_ranking_eligible == "yes", , drop = FALSE]
if (nrow(normal_ranked) > 0) {
  normal_ranked$normal_final_rank <- seq_len(nrow(normal_ranked))
}

target_scores_csv <- ranked[, intersect(c(
  "final_rank",
  "approved_symbol",
  "gene_name",
  "cancer_type",
  "eligibility_decision",
  "normal_ranking_eligible",
  "rank_release_status",
  "rank_withheld_reason",
  "assigned_best_modality",
  "total_score_0_100",
  "dependency_score_points",
  "tumor_selectivity_and_normal_safety_points",
  "patient_prevalence_and_genomics_points",
  "tractability_and_clinical_precedent_points",
  "experimental_literature_points",
  "final_confidence_score_0_1",
  "confidence_level",
  "confidence_interpretation",
  "patient_coverage_score_0_1",
  "confidence_flags"
), colnames(ranked)), drop = FALSE]

provenance <- data.frame(
  input_name = c(
    "deterministic_scores",
    "provisional_ranked_scores",
    "score_components",
    "bucket_scorability",
    "target_flags",
    "scoring_cohort_targets",
    "accepted_literature_labels",
    "scoring_config"
  ),
  path = c(
    scores_path,
    ranked_scores_path,
    components_path,
    bucket_path,
    target_flags_path,
    scoring_targets_path,
    literature_labels_path,
    config_path
  ),
  required = c("yes", "no", "yes", "yes", "no", "no", "no", "yes"),
  exists = c(
    file.exists(scores_path),
    file.exists(ranked_scores_path),
    file.exists(components_path),
    file.exists(bucket_path),
    file.exists(target_flags_path),
    file.exists(scoring_targets_path),
    file.exists(literature_labels_path),
    file.exists(config_path)
  ),
  role = c(
    "Deterministic target scores from the scoring node.",
    "Pre-confidence ranking, retained for audit.",
    "Component scores used to assess completeness and agreement.",
    "Bucket scorability and missing-data status.",
    "Eligibility and safety flags used to assess dataset agreement and confidence penalties.",
    "Post-gate target cohort.",
    "Accepted structured literature labels; optional until extraction is available.",
    "Confidence weights and thresholds."
  ),
  node_version = node_version,
  run_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)

status <- if (any(confidence_flags$severity == "ERROR") || nrow(issues) > 0) {
  "WARNING"
} else if (any(confidence_flags$severity == "WARNING") || any(assessed$confidence_level == "low")) {
  "WARNING"
} else {
  "PASS"
}

summary <- list(
  status = status,
  targets_assessed = nrow(assessed),
  high_confidence_targets = sum(assessed$confidence_level == "high"),
  medium_confidence_targets = sum(assessed$confidence_level == "medium"),
  low_confidence_targets = sum(assessed$confidence_level == "low"),
  normal_ranking_eligible_targets = sum(assessed$normal_ranking_eligible == "yes"),
  rank_withheld_targets = sum(assessed$rank_release_status != "rank_releasable"),
  median_confidence_score = round(median(num_vec(assessed$final_confidence_score_0_1, 0)), 4),
  final_ranking_rule = "eligibility category, total score, confidence, patient coverage",
  node_version = node_version,
  outputs = list(
    confidence_assessed_target_scores = confidence_scores_out,
    ranked_confidence_assessed_targets = ranked_confidence_out,
    final_ranked_target_scores = final_ranked_out,
    normal_final_ranked_target_scores = normal_final_ranked_out,
    target_scores_csv = target_scores_csv_out,
    confidence_components = confidence_components_out,
    confidence_flags = confidence_flags_out,
    provenance = provenance_out,
    report = report_out
  )
)

summary_tsv <- data.frame(
  metric = names(summary)[names(summary) != "outputs"],
  value = vapply(summary[names(summary) != "outputs"], function(x) paste(x, collapse = ";"), character(1)),
  stringsAsFactors = FALSE
)

write_tsv(assessed, confidence_scores_out)
write_tsv(ranked, ranked_confidence_out)
write_tsv(ranked, final_ranked_out)
write_tsv(normal_ranked, normal_final_ranked_out)
write_tsv(confidence_components, confidence_components_out)
write_tsv(confidence_flags, confidence_flags_out)
write_tsv(provenance, provenance_out)
write_tsv(summary_tsv, summary_tsv_out)
write.csv(target_scores_csv, target_scores_csv_out, row.names = FALSE, quote = TRUE, na = "")
write.csv(issues, issues_out, row.names = FALSE, quote = TRUE, na = "")
write_json(summary, summary_json_out)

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

ranked_html <- render_table(
  ranked,
  c(
    "final_rank",
    "approved_symbol",
    "gene_name",
    "eligibility_decision",
    "total_score_0_100",
    "final_confidence_score_0_1",
    "confidence_level",
    "patient_coverage_score_0_1",
    "normal_ranking_eligible",
    "rank_release_status",
    "assigned_best_modality"
  ),
  30
)

flag_html <- render_table(
  confidence_flags,
  c("approved_symbol", "severity", "confidence_flag", "rationale"),
  60
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Target Score Confidence Assessment</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;line-height:1.4}",
  "table{border-collapse:collapse;margin:12px 0;width:100%;font-size:12px}",
  "th,td{border:1px solid #ccc;padding:6px;text-align:left;vertical-align:top}",
  "th{background:#f2f2f2}",
  "code{background:#f7f7f7;padding:2px 4px}",
  "</style></head><body>\n",
  "<h1>Target score confidence assessment</h1>\n",
  "<p>This node assesses confidence separately from biological attractiveness. Final ordering uses eligibility category, total score, confidence, and patient coverage.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Status: <code>", html_escape(status), "</code></li>",
  "<li>Targets assessed: <code>", summary$targets_assessed, "</code></li>",
  "<li>High confidence: <code>", summary$high_confidence_targets, "</code></li>",
  "<li>Medium confidence: <code>", summary$medium_confidence_targets, "</code></li>",
  "<li>Low confidence: <code>", summary$low_confidence_targets, "</code></li>",
  "<li>Normal-ranking eligible targets: <code>", summary$normal_ranking_eligible_targets, "</code></li>",
  "<li>Rank-withheld targets: <code>", summary$rank_withheld_targets, "</code></li>",
  "</ul>\n",
  "<h2>Final confidence-aware ranking</h2>\n",
  ranked_html,
  "<h2>Confidence flags</h2>\n",
  flag_html,
  "<h2>Output files</h2>\n",
  "<ul>",
  "<li><code>", html_escape(confidence_scores_out), "</code></li>",
  "<li><code>", html_escape(ranked_confidence_out), "</code></li>",
  "<li><code>", html_escape(final_ranked_out), "</code></li>",
  "<li><code>", html_escape(normal_final_ranked_out), "</code></li>",
  "<li><code>", html_escape(target_scores_csv_out), "</code></li>",
  "<li><code>", html_escape(confidence_components_out), "</code></li>",
  "<li><code>", html_escape(confidence_flags_out), "</code></li>",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = report_out)

message("Assessed deterministic target-score confidence.")
message("Status: ", status)
message("Targets assessed: ", nrow(assessed))
message("High confidence targets: ", summary$high_confidence_targets)
message("Medium confidence targets: ", summary$medium_confidence_targets)
message("Low confidence targets: ", summary$low_confidence_targets)
message("Final ranked output: ", final_ranked_out)
message("Outputs written to data/processed/ and outputs/.")