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
    row.names = FALSE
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

label_score <- function(label) {
  label <- lower(label)

  if (label %in% c("strong", "high", "yes", "available", "approved")) {
    return(1)
  }

  if (label %in% c("predicted", "medium", "moderate", "moderate_to_high")) {
    return(0.65)
  }

  if (label %in% c("weak", "low", "possible")) {
    return(0.25)
  }

  if (label %in% c("none", "no", "not_detected", "unavailable", "unknown", "")) {
    return(0)
  }

  0.5
}

safe_max <- function(values, default = 0) {
  values <- suppressWarnings(as.numeric(values))
  values <- values[is.finite(values)]

  if (length(values) == 0) {
    return(default)
  }

  max(values)
}

bounded <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (is.na(x)) {
    return(0)
  }
  max(0, min(1, x))
}

yes_no <- function(value) {
  if (isTRUE(value)) "yes" else "no"
}

contains_any <- function(text, pattern) {
  grepl(pattern, lower(text))
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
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
    evidence_domain = "cell_surface_accessibility",
    feature_name = feature_name,
    raw_value = as.character(raw_value),
    normalized_subscore = as.character(normalized_subscore),
    data_source = data_source,
    data_source_path = data_source_path,
    source_version = source_version,
    retrieval_date = as.character(Sys.Date()),
    sample_count = as.character(sample_count),
    scoring_rule_version = "cell_surface_accessibility_rules_v1.1",
    quality_flag = quality_flag,
    scoring_use = scoring_use,
    feature_unit = feature_unit,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

validated_path <- "data/processed/validated_targets.tsv"
open_targets_path <- "data/processed/open_targets_annotation.tsv"
open_targets_tractability_path <- "data/processed/open_targets_modality_tractability.tsv"
modality_path <- "data/processed/modality_assignment.tsv"
drug_record_path <- "data/processed/drug_and_modality_record.tsv"
normal_safety_path <- "data/processed/normal_tissue_and_protein_safety_record.tsv"

validated <- read_tsv(validated_path)
open_targets <- read_tsv(open_targets_path)
open_targets_tractability <- read_tsv(open_targets_tractability_path)
modality <- read_tsv(modality_path)
drug_record <- read_tsv(drug_record_path)
normal_safety <- read_tsv(normal_safety_path)

issues <- list()

add_issue <- function(severity, item, issue) {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    item = item,
    issue = issue,
    stringsAsFactors = FALSE
  )
}

required_upstream <- c(
  validated_path,
  open_targets_path,
  modality_path,
  drug_record_path
)

for (path in required_upstream) {
  if (!file.exists(path)) {
    add_issue("ERROR", path, "Required upstream file is missing.")
  }
}

optional_upstream <- c(
  open_targets_tractability_path,
  normal_safety_path
)

for (path in optional_upstream) {
  if (!file.exists(path)) {
    add_issue("WARNING", path, "Optional upstream file is missing; related evidence will be marked unavailable.")
  }
}

if (nrow(validated) == 0) {
  add_issue("ERROR", validated_path, "No validated targets were available.")
}

if (length(issues) > 0 && any(vapply(issues, function(x) x$severity[1] == "ERROR", logical(1)))) {
  issue_df <- do.call(rbind, issues)
  write_csv(issue_df, file.path(processed_dir, "cell_surface_accessibility_issues.csv"))
  stop("Cell-surface accessibility confirmation failed. See data/processed/cell_surface_accessibility_issues.csv", call. = FALSE)
}

symbol_col <- if ("approved_hgnc_symbol" %in% colnames(validated)) {
  "approved_hgnc_symbol"
} else if ("approved_symbol" %in% colnames(validated)) {
  "approved_symbol"
} else {
  colnames(validated)[1]
}

ensembl_col <- if ("ensembl_gene_id" %in% colnames(validated)) {
  "ensembl_gene_id"
} else {
  NA_character_
}

cancer_col <- if ("cancer_type" %in% colnames(validated)) {
  "cancer_type"
} else {
  NA_character_
}

requested_modality_col <- if ("requested_modality" %in% colnames(validated)) {
  "requested_modality"
} else {
  NA_character_
}

target_rows <- data.frame(
  approved_symbol = clean(validated[[symbol_col]]),
  ensembl_gene_id = if (!is.na(ensembl_col)) clean(validated[[ensembl_col]]) else "",
  cancer_type = if (!is.na(cancer_col)) clean(validated[[cancer_col]]) else "",
  requested_modality = if (!is.na(requested_modality_col)) clean(validated[[requested_modality_col]]) else "any",
  stringsAsFactors = FALSE
)

target_rows <- target_rows[target_rows$approved_symbol != "", , drop = FALSE]
target_rows <- target_rows[!duplicated(target_rows$approved_symbol), , drop = FALSE]

record_rows <- list()
feature_rows <- list()

surface_modalities <- c("antibody", "ADC", "bispecific", "CAR_T")

for (i in seq_len(nrow(target_rows))) {
  gene <- target_rows$approved_symbol[i]
  ensembl <- target_rows$ensembl_gene_id[i]
  cancer <- target_rows$cancer_type[i]
  requested_modality <- target_rows$requested_modality[i]

  ot_row <- open_targets[clean(open_targets$approved_symbol) == gene, , drop = FALSE]

  tract_rows <- if (nrow(open_targets_tractability) > 0 && "approved_symbol" %in% colnames(open_targets_tractability)) {
    open_targets_tractability[clean(open_targets_tractability$approved_symbol) == gene, , drop = FALSE]
  } else {
    data.frame()
  }

  modality_rows <- if (nrow(modality) > 0 && "approved_symbol" %in% colnames(modality)) {
    modality[clean(modality$approved_symbol) == gene, , drop = FALSE]
  } else {
    data.frame()
  }

  drug_row <- if (nrow(drug_record) > 0 && "approved_symbol" %in% colnames(drug_record)) {
    drug_record[clean(drug_record$approved_symbol) == gene, , drop = FALSE]
  } else {
    data.frame()
  }

  safety_row <- if (nrow(normal_safety) > 0 && "approved_symbol" %in% colnames(normal_safety)) {
    normal_safety[clean(normal_safety$approved_symbol) == gene, , drop = FALSE]
  } else {
    data.frame()
  }

  if (ensembl == "") {
    ensembl <- first_value(ot_row, "ensembl_gene_id", "")
  }

  if (cancer == "") {
    cancer <- first_value(drug_row, "cancer_type", first_value(modality_rows, "cancer_type", ""))
  }

  subcellular_location <- first_value(
    drug_row,
    "subcellular_location",
    first_value(ot_row, "subcellular_location", "")
  )

  subcellular_location_class <- first_value(
    drug_row,
    "subcellular_location_class",
    first_value(ot_row, "subcellular_location_class", "")
  )

  assigned_best_modality <- first_value(drug_row, "assigned_best_modality", "")
  protein_class <- first_value(drug_row, "protein_class", "")
  structural_annotation <- first_value(drug_row, "structural_annotation", "")
  binding_site_evidence <- first_value(drug_row, "binding_site_evidence", "")

  antibody_row <- modality_rows[clean(modality_rows$modality) == "antibody", , drop = FALSE]
  adc_row <- modality_rows[clean(modality_rows$modality) == "ADC", , drop = FALSE]
  bispecific_row <- modality_rows[clean(modality_rows$modality) == "bispecific", , drop = FALSE]
  cart_row <- modality_rows[clean(modality_rows$modality) == "CAR_T", , drop = FALSE]

  open_targets_antibody_label <- first_value(
    antibody_row,
    "open_targets_tractability_label",
    first_value(ot_row, "tractability_antibody", "")
  )

  open_targets_antibody_score <- safe_max(c(
    first_number(antibody_row, "open_targets_tractability_score_0_1", NA_real_),
    label_score(open_targets_antibody_label)
  ))

  chembl_antibody_score <- first_number(antibody_row, "chembl_modality_support_score_0_1", 0)
  combined_antibody_score <- first_number(antibody_row, "combined_modality_score_0_1", 0)
  adc_score <- first_number(adc_row, "combined_modality_score_0_1", 0)
  bispecific_score <- first_number(bispecific_row, "combined_modality_score_0_1", 0)
  cart_score <- first_number(cart_row, "combined_modality_score_0_1", 0)

  surface_modality_score <- safe_max(c(
    combined_antibody_score,
    adc_score,
    bispecific_score,
    cart_score
  ))

  requested_surface_modality <- lower(requested_modality) %in% lower(surface_modalities)
  assigned_surface_modality <- lower(assigned_best_modality) %in% lower(surface_modalities)
  has_surface_modality_support <- surface_modality_score >= 0.5

  cell_surface_modality_candidate <- requested_surface_modality ||
    assigned_surface_modality ||
    has_surface_modality_support

  location_text <- paste(subcellular_location, subcellular_location_class, sep = " ")

  surface_localization_score <- if (contains_any(subcellular_location_class, "surface_or_extracellular")) {
    1
  } else if (contains_any(location_text, "plasma membrane|cell surface|extracellular|secreted|membrane")) {
    0.75
  } else if (clean(location_text) == "") {
    0.25
  } else {
    0
  }

  plasma_membrane_evidence <- surface_localization_score >= 0.75

  antibody_accessibility_score <- safe_max(c(
    open_targets_antibody_score,
    chembl_antibody_score,
    combined_antibody_score
  ))

  extracellular_accessibility_score <- if (surface_localization_score >= 0.75 && antibody_accessibility_score >= 0.65) {
    1
  } else if (surface_localization_score >= 0.75) {
    0.5
  } else if (surface_localization_score > 0) {
    0.25
  } else {
    0
  }

  missing_protein_data_flag <- first_value(safety_row, "missing_protein_data_flag", "yes")
  worst_critical_protein <- first_value(safety_row, "worst_critical_tissue_protein_detection_level", "")

  protein_level_evidence_available <- lower(missing_protein_data_flag) == "no"

  protein_level_evidence_score <- if (protein_level_evidence_available) {
    if (lower(worst_critical_protein) %in% c("medium", "high", "low", "not_detected")) {
      1
    } else {
      0.75
    }
  } else {
    0
  }

  internalization_text <- paste(
    first_value(drug_row, "mechanism_of_action", ""),
    first_value(drug_row, "review_flags", ""),
    first_value(drug_row, "chemical_probe_evidence", ""),
    first_value(drug_row, "drug_modalities_from_open_targets", ""),
    sep = " "
  )

  adc_internalization_evidence <- if (contains_any(internalization_text, "internalization|internalizing|endocytosis|adc")) {
    "reported_or_inferred"
  } else {
    "not_available"
  }

  adc_internalization_score <- if (adc_internalization_evidence == "reported_or_inferred") {
    1
  } else {
    0
  }

  cell_surface_accessibility_score <- bounded(
    0.35 * surface_localization_score +
      0.30 * extracellular_accessibility_score +
      0.25 * antibody_accessibility_score +
      0.10 * protein_level_evidence_score
  )

  accessibility_status <- if (
    cell_surface_accessibility_score >= 0.70 &&
      surface_localization_score >= 0.75 &&
      antibody_accessibility_score >= 0.65
  ) {
    "confirmed"
  } else if (
    cell_surface_modality_candidate &&
      cell_surface_accessibility_score >= 0.45
  ) {
    "plausible_requires_review"
  } else if (cell_surface_modality_candidate) {
    "not_supported_for_surface_modality"
  } else {
    "not_surface_modality_priority"
  }

  quality_flag <- if (accessibility_status == "confirmed") {
    "ok"
  } else if (accessibility_status == "plausible_requires_review") {
    "review_required"
  } else if (accessibility_status == "not_supported_for_surface_modality") {
    "surface_accessibility_not_supported"
  } else {
    "not_applicable"
  }

  if (cell_surface_modality_candidate && accessibility_status != "confirmed") {
    add_issue(
      "WARNING",
      gene,
      paste0("Cell-surface modality evidence exists but accessibility status is ", accessibility_status, ".")
    )
  }

  if (adc_score > 0 && adc_internalization_evidence == "not_available") {
    add_issue(
      "WARNING",
      gene,
      "ADC support exists but no internalization evidence was available; ADC suitability should require review."
    )
  }

  if ((cart_score > 0 || bispecific_score > 0) && accessibility_status == "confirmed") {
    add_issue(
      "INFO",
      gene,
      "CAR-T or bispecific-style support requires stricter normal-cell risk assessment downstream."
    )
  }

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    cancer_type = cancer,
    requested_modality = requested_modality,
    assigned_best_modality = assigned_best_modality,
    cell_surface_modality_candidate = yes_no(cell_surface_modality_candidate),
    surface_modality_support_score_0_1 = round(surface_modality_score, 4),
    subcellular_location = subcellular_location,
    subcellular_location_class = subcellular_location_class,
    plasma_membrane_or_extracellular_evidence = yes_no(plasma_membrane_evidence),
    surface_localization_score_0_1 = round(surface_localization_score, 4),
    open_targets_antibody_tractability_label = open_targets_antibody_label,
    open_targets_antibody_tractability_score_0_1 = round(open_targets_antibody_score, 4),
    chembl_antibody_support_score_0_1 = round(chembl_antibody_score, 4),
    antibody_accessibility_score_0_1 = round(antibody_accessibility_score, 4),
    extracellular_accessibility_score_0_1 = round(extracellular_accessibility_score, 4),
    protein_level_evidence_available = yes_no(protein_level_evidence_available),
    protein_level_evidence_score_0_1 = round(protein_level_evidence_score, 4),
    adc_internalization_evidence = adc_internalization_evidence,
    adc_internalization_score_0_1 = round(adc_internalization_score, 4),
    cell_surface_accessibility_score_0_1 = round(cell_surface_accessibility_score, 4),
    accessibility_status = accessibility_status,
    quality_flag = quality_flag,
    protein_class = protein_class,
    structural_annotation = structural_annotation,
    binding_site_evidence = binding_site_evidence,
    stringsAsFactors = FALSE
  )

  source_version <- paste(unique(clean(c(
    first_value(ot_row, "source_version", ""),
    first_value(drug_row, "source_version", ""),
    "cell_surface_accessibility_rules_v1.1"
  ))), collapse = ";")
  source_version <- gsub("^;|;$", "", source_version)

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_modality_candidate",
    yes_no(cell_surface_modality_candidate),
    ifelse(cell_surface_modality_candidate, "1.0000", "0.0000"),
    "Open Targets;ChEMBL/drug-modality annotations",
    paste(c(open_targets_path, modality_path, drug_record_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "boolean",
    "Indicates whether the target has requested, assigned, or inferred support for a cell-surface-directed modality."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_localization_score_0_1",
    subcellular_location_class,
    sprintf("%.4f", surface_localization_score),
    "Open Targets;drug-modality annotations",
    paste(c(open_targets_path, drug_record_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Scores whether subcellular localization supports plasma-membrane or extracellular accessibility."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "extracellular_accessibility_score_0_1",
    paste(subcellular_location, open_targets_antibody_label, sep = ";"),
    sprintf("%.4f", extracellular_accessibility_score),
    "Open Targets;drug-modality annotations",
    paste(c(open_targets_path, modality_path, drug_record_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Scores whether localization plus antibody tractability support extracellular accessibility."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "antibody_accessibility_score_0_1",
    open_targets_antibody_label,
    sprintf("%.4f", antibody_accessibility_score),
    "Open Targets;ChEMBL/drug-modality annotations",
    paste(c(open_targets_path, modality_path, drug_record_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Combines antibody tractability and antibody/drug-modality support."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "adc_internalization_evidence_score_0_1",
    adc_internalization_evidence,
    sprintf("%.4f", adc_internalization_score),
    "ChEMBL/drug-modality annotations",
    drug_record_path,
    source_version,
    1,
    ifelse(adc_internalization_evidence == "not_available" && adc_score > 0, "missing_required_adc_evidence", quality_flag),
    "cell_surface_modality_branch",
    "score",
    "ADC internalization evidence is required for ADC suitability and is not inferred when absent."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_accessibility_score_0_1",
    accessibility_status,
    sprintf("%.4f", cell_surface_accessibility_score),
    "Open Targets;ChEMBL/drug-modality annotations;normal protein evidence availability",
    paste(c(open_targets_path, modality_path, drug_record_path, normal_safety_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "score",
    "Composite evidence score for cell-surface-directed target accessibility."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene, ensembl, cancer,
    "cell_surface_accessibility_status",
    accessibility_status,
    "",
    "Open Targets;ChEMBL/drug-modality annotations;normal protein evidence availability",
    paste(c(open_targets_path, modality_path, drug_record_path, normal_safety_path), collapse = ";"),
    source_version,
    1,
    quality_flag,
    "cell_surface_modality_branch",
    "category",
    "Categorical result of cell-surface accessibility confirmation."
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

write_tsv(record, file.path(processed_dir, "cell_surface_accessibility_record.tsv"))
write_tsv(features, file.path(processed_dir, "cell_surface_accessibility_feature_values.tsv"))
write_csv(issue_df, file.path(processed_dir, "cell_surface_accessibility_issues.csv"))

provenance <- data.frame(
  source = c(
    "validated_targets",
    "open_targets_annotation",
    "open_targets_modality_tractability",
    "modality_assignment",
    "drug_and_modality_record",
    "normal_tissue_and_protein_safety_record"
  ),
  path = c(
    validated_path,
    open_targets_path,
    open_targets_tractability_path,
    modality_path,
    drug_record_path,
    normal_safety_path
  ),
  exists = file.exists(c(
    validated_path,
    open_targets_path,
    open_targets_tractability_path,
    modality_path,
    drug_record_path,
    normal_safety_path
  )),
  rule_version = "cell_surface_accessibility_rules_v1.1",
  retrieval_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)

write_tsv(provenance, file.path(processed_dir, "cell_surface_accessibility_provenance.tsv"))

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
    "accessibility_confirmed",
    "plausible_requires_review",
    "not_supported_for_surface_modality",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    nrow(record),
    sum(record$cell_surface_modality_candidate == "yes"),
    sum(record$accessibility_status == "confirmed"),
    sum(record$accessibility_status == "plausible_requires_review"),
    sum(record$accessibility_status == "not_supported_for_surface_modality"),
    sum(issue_df$severity == "WARNING"),
    sum(issue_df$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "cell_surface_accessibility_summary.tsv"))

jsonlite::write_json(
  list(
    status = status,
    targets = nrow(record),
    cell_surface_modality_candidates = sum(record$cell_surface_modality_candidate == "yes"),
    accessibility_confirmed = sum(record$accessibility_status == "confirmed"),
    plausible_requires_review = sum(record$accessibility_status == "plausible_requires_review"),
    not_supported_for_surface_modality = sum(record$accessibility_status == "not_supported_for_surface_modality"),
    warnings = sum(issue_df$severity == "WARNING"),
    errors = sum(issue_df$severity == "ERROR"),
    outputs = list(
      record = file.path(processed_dir, "cell_surface_accessibility_record.tsv"),
      features = file.path(processed_dir, "cell_surface_accessibility_feature_values.tsv"),
      issues = file.path(processed_dir, "cell_surface_accessibility_issues.csv")
    )
  ),
  path = file.path(processed_dir, "cell_surface_accessibility_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

display <- record[
  ,
  c(
    "approved_symbol",
    "assigned_best_modality",
    "cell_surface_modality_candidate",
    "subcellular_location_class",
    "open_targets_antibody_tractability_label",
    "cell_surface_accessibility_score_0_1",
    "accessibility_status",
    "quality_flag"
  ),
  drop = FALSE
]

html_rows <- apply(display, 1, function(row) {
  paste0(
    "<tr>",
    "<td>", html_escape(row[["approved_symbol"]]), "</td>",
    "<td>", html_escape(row[["assigned_best_modality"]]), "</td>",
    "<td>", html_escape(row[["cell_surface_modality_candidate"]]), "</td>",
    "<td>", html_escape(row[["subcellular_location_class"]]), "</td>",
    "<td>", html_escape(row[["open_targets_antibody_tractability_label"]]), "</td>",
    "<td>", html_escape(row[["cell_surface_accessibility_score_0_1"]]), "</td>",
    "<td>", html_escape(row[["accessibility_status"]]), "</td>",
    "<td>", html_escape(row[["quality_flag"]]), "</td>",
    "</tr>"
  )
})

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Cell-surface accessibility</title></head><body>\n",
  "<h1>Cell-surface accessibility</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Targets evaluated: <code>", nrow(record), "</code></li>\n",
  "<li>Cell-surface modality candidates: <code>", sum(record$cell_surface_modality_candidate == "yes"), "</code></li>\n",
  "<li>Accessibility confirmed: <code>", sum(record$accessibility_status == "confirmed"), "</code></li>\n",
  "<li>Warnings: <code>", sum(issue_df$severity == "WARNING"), "</code></li>\n",
  "</ul>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th>",
  "<th>Assigned modality</th>",
  "<th>Surface candidate</th>",
  "<th>Location class</th>",
  "<th>Antibody tractability</th>",
  "<th>Accessibility score</th>",
  "<th>Status</th>",
  "<th>Quality flag</th>",
  "</tr>\n",
  paste(html_rows, collapse = "\n"),
  "\n</table>\n",
  "<p>Detailed outputs: ",
  "<a href=\"../data/processed/cell_surface_accessibility_record.tsv\">record</a>, ",
  "<a href=\"../data/processed/cell_surface_accessibility_feature_values.tsv\">features</a>, ",
  "<a href=\"../data/processed/cell_surface_accessibility_issues.csv\">issues</a>",
  ".</p>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "cell_surface_accessibility_report.html"))

message("Cell-surface accessibility confirmation complete.")
message("Status: ", status)
message("Targets: ", nrow(record))
message("Cell-surface modality candidates: ", sum(record$cell_surface_modality_candidate == "yes"))
message("Accessibility confirmed: ", sum(record$accessibility_status == "confirmed"))
message("Warnings: ", sum(issue_df$severity == "WARNING"))
message("Errors: ", sum(issue_df$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Cell-surface accessibility confirmation failed. See data/processed/cell_surface_accessibility_issues.csv", call. = FALSE)
}