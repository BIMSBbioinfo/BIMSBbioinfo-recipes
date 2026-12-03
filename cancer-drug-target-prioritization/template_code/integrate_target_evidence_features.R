#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("src/scoring", recursive = TRUE, showWarnings = FALSE)

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_TARGET_FEATURES <- "data/processed/target_features.tsv"
OUT_INTEGRATED_FEATURES <- "data/processed/integrated_target_features.tsv"
OUT_TARGET_RECORD <- "data/processed/integrated_target_feature_record.tsv"
OUT_FEATURE_MATRIX <- "data/processed/target_feature_matrix.tsv"
OUT_COVERAGE <- "data/processed/feature_source_coverage.tsv"
OUT_SOURCE_MANIFEST <- "data/processed/source_feature_manifest.tsv"
OUT_SCHEMA <- "data/processed/target_features_schema.tsv"
OUT_QC <- "data/processed/feature_integration_quality_control.tsv"
OUT_ISSUES <- "data/processed/integrate_target_evidence_features_issues.csv"
OUT_SUMMARY <- "data/processed/integrate_target_evidence_features_summary.json"
OUT_REPORT <- "outputs/integrate_target_evidence_features_report.html"
OUT_ADAPTER_NOTES <- "src/scoring/target_feature_integration_adapter_notes.md"

issues <- data.frame(
  severity = character(),
  source = character(),
  item = character(),
  issue = character(),
  recommendation = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, source, item, issue, recommendation = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      source = source,
      item = item,
      issue = issue,
      recommendation = recommendation,
      stringsAsFactors = FALSE
    )
  )
}

status_from_issues <- function() {
  if (nrow(issues) > 0 && any(issues$severity == "ERROR")) {
    return("FAIL")
  }

  if (nrow(issues) > 0 && any(issues$severity == "WARNING")) {
    return("WARNING")
  }

  "PASS"
}

html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

read_table_file <- function(path, required = TRUE, source = "TABLE", warn_optional_missing = FALSE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", source, path, "Required input table was not found.")
    } else if (warn_optional_missing) {
      add_issue("WARNING", source, path, "Optional input table was not found.")
    }

    return(data.frame(stringsAsFactors = FALSE))
  }

  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"

  tryCatch(
    read.table(
      path,
      sep = sep,
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = "",
      fill = TRUE,
      colClasses = "character"
    ),
    error = function(e) {
      add_issue("ERROR", source, path, paste("Could not read table:", conditionMessage(e)))
      data.frame(stringsAsFactors = FALSE)
    }
  )
}

write_tsv <- function(df, path) {
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

pick_col <- function(df, candidates) {
  if (ncol(df) == 0) {
    return(NA_character_)
  }

  lower_names <- tolower(names(df))

  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_names)
    if (!is.na(idx)) {
      return(names(df)[idx])
    }
  }

  NA_character_
}

pick_value <- function(row, candidates, default = "") {
  if (length(row) == 0 || ncol(row) == 0) {
    return(default)
  }

  lower_names <- tolower(names(row))

  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_names)
    if (!is.na(idx)) {
      value <- row[[idx]][1]
      if (length(value) == 0 || is.na(value) || trimws(as.character(value)) == "") {
        return(default)
      }
      return(as.character(value))
    }
  }

  default
}

as_number <- function(x, default = NA_real_) {
  if (length(x) == 0) {
    return(default)
  }

  x_chr <- trimws(as.character(x))
  x_chr[is.na(x_chr) | x_chr == ""] <- NA_character_

  value <- suppressWarnings(as.numeric(x_chr))
  value[is.nan(value)] <- NA_real_

  if (!is.na(default)) {
    value[is.na(value)] <- default
  }

  if (length(value) == 1) {
    return(value[[1]])
  }

  value
}

collapse_unique <- function(x) {
  x <- trimws(as.character(x))
  x <- x[!is.na(x) & x != ""]
  x <- unique(x)

  if (length(x) == 0) {
    return("")
  }

  paste(x, collapse = ";")
}

source_version_lookup <- function(source_releases, patterns, field) {
  if (nrow(source_releases) == 0) {
    return("not_recorded")
  }

  source_col <- pick_col(source_releases, c("source_name", "source"))
  target_col <- pick_col(source_releases, field)

  if (is.na(source_col) || is.na(target_col)) {
    return("not_recorded")
  }

  hits <- rep(FALSE, nrow(source_releases))

  for (pattern in patterns) {
    hits <- hits | grepl(pattern, source_releases[[source_col]], ignore.case = TRUE)
  }

  if (!any(hits)) {
    return("not_recorded")
  }

  value <- source_releases[[target_col]][which(hits)[1]]

  if (is.na(value) || trimws(value) == "") {
    return("not_recorded")
  }

  as.character(value)
}

empty_feature_table <- function() {
  data.frame(
    approved_symbol = character(),
    ensembl_gene_id = character(),
    cancer_type = character(),
    evidence_domain = character(),
    feature_name = character(),
    raw_value = character(),
    normalized_subscore = character(),
    data_source = character(),
    data_source_path = character(),
    source_version = character(),
    retrieval_date = character(),
    sample_count = character(),
    scoring_rule_version = character(),
    quality_flag = character(),
    scoring_use = character(),
    feature_unit = character(),
    notes = character(),
    stringsAsFactors = FALSE
  )
}

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE, source = "VALIDATED_TARGETS")
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE, source = "CANCER_MAPPING")
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE, source = "SOURCE_RELEASES")

target_col <- pick_col(validated_targets, c("approved_symbol", "approved_hgnc_symbol", "hgnc_symbol", "gene", "gene_symbol"))
ensembl_col <- pick_col(validated_targets, c("ensembl_gene_id"))
cancer_col <- pick_col(validated_targets, c("cancer_type"))

if (is.na(target_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated targets must contain approved_symbol or approved_hgnc_symbol.")
  target_genes <- character()
} else {
  target_genes <- unique(trimws(validated_targets[[target_col]]))
  target_genes <- target_genes[target_genes != ""]
}

target_ensembl <- setNames(rep("", length(target_genes)), target_genes)

if (!is.na(ensembl_col)) {
  for (gene in target_genes) {
    hit <- validated_targets[trimws(validated_targets[[target_col]]) == gene, , drop = FALSE]
    target_ensembl[[gene]] <- pick_value(hit, c("ensembl_gene_id"), "")
  }
}

mapped_cancer <- ""
requested_modality <- "any"
mapping_status <- ""

if (nrow(cancer_mapping) > 0) {
  mapping <- cancer_mapping[1, , drop = FALSE]
  mapped_cancer <- pick_value(mapping, c("normalized_cancer_name", "requested_cancer_type", "cancer_type"), "")
  requested_modality <- pick_value(mapping, c("requested_modality"), "any")
  mapping_status <- pick_value(mapping, c("mapping_status"), "")
}

if (length(target_genes) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated target genes were available.")
}

if (mapped_cancer == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "No mapped cancer context was available.")
}

source_specs <- list(
  list(
    source_key = "open_targets",
    source_label = "Open Targets",
    evidence_domain = "open_targets",
    path = "data/processed/open_targets_feature_values.tsv",
    patterns = c("Open Targets"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "open_targets_annotation_rules_v1.0"
  ),
  list(
    source_key = "depmap",
    source_label = "DepMap",
    evidence_domain = "depmap_dependency",
    path = "data/processed/depmap_dependency_feature_values.tsv",
    patterns = c("DepMap"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "depmap_dependency_rules_v1.0"
  ),
  list(
    source_key = "tcga_gdc",
    source_label = "TCGA/GDC",
    evidence_domain = "tcga_gdc_patient_genomics",
    path = "data/processed/tcga_gdc_patient_genomics_feature_values.tsv",
    patterns = c("TCGA", "GDC"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "tcga_gdc_patient_genomics_rules_v1.0"
  ),
  list(
    source_key = "tumour_vs_normal_rna",
    source_label = "Tumour-vs-normal RNA",
    evidence_domain = "tumour_vs_normal_rna",
    path = "data/processed/tumour_vs_normal_rna_feature_values.tsv",
    patterns = c("UCSC", "GTEx", "TCGA", "Expression"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "tumour_vs_normal_rna_rules_v1.0"
  ),
  list(
    source_key = "normal_tissue_and_protein_safety",
    source_label = "Normal tissue and protein safety",
    evidence_domain = "normal_tissue_and_protein_safety",
    path = "data/processed/normal_tissue_and_protein_safety_feature_values.tsv",
    patterns = c("GTEx", "Human Protein Atlas", "HPA", "Open Targets"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "normal_tissue_and_protein_safety_rules_v1.0"
  ),
  list(
    source_key = "drug_and_modality",
    source_label = "ChEMBL and modality",
    evidence_domain = "drug_and_modality",
    path = "data/processed/drug_and_modality_feature_values.tsv",
    patterns = c("ChEMBL", "Open Targets"),
    required = TRUE,
    required_for_first_version = "yes",
    scoring_rule_version = "drug_and_modality_rules_v1.0"
  ),
  list(
    source_key = "literature",
    source_label = "Literature",
    evidence_domain = "literature",
    path = "data/processed/literature_evidence_feature_values.tsv",
    patterns = c("PubMed", "NCBI"),
    required = FALSE,
    required_for_first_version = "optional_until_validated_extraction_available",
    scoring_rule_version = "literature_evidence_rules_v1.0"
  ),
  list(
    source_key = "cell_surface_accessibility",
    source_label = "Cell-surface accessibility",
    evidence_domain = "cell_surface_accessibility",
    path = "data/processed/cell_surface_accessibility_feature_values.tsv",
    patterns = c("Open Targets", "ChEMBL", "Human Protein Atlas", "HPA"),
    required = FALSE,
    required_for_first_version = "cell_surface_branch",
    scoring_rule_version = "cell_surface_accessibility_rules_v1.0"
  ),
  list(
    source_key = "tumour_cell_surface_coverage",
    source_label = "Tumour cell-surface coverage",
    evidence_domain = "tumour_cell_surface_coverage",
    path = "data/processed/tumour_cell_surface_coverage_feature_values.tsv",
    patterns = c("TCGA", "GDC", "UCSC", "Expression"),
    required = FALSE,
    required_for_first_version = "cell_surface_branch",
    scoring_rule_version = "tumour_cell_surface_coverage_rules_v1.0"
  ),
  list(
    source_key = "cell_surface_normal_cell_risk",
    source_label = "Cell-surface normal-cell risk",
    evidence_domain = "cell_surface_normal_cell_risk",
    path = "data/processed/cell_surface_normal_cell_risk_feature_values.tsv",
    patterns = c("GTEx", "Human Protein Atlas", "HPA", "Open Targets"),
    required = FALSE,
    required_for_first_version = "cell_surface_branch",
    scoring_rule_version = "cell_surface_normal_cell_risk_rules_v1.0"
  )
)

normalise_feature_table <- function(spec) {
  df <- read_table_file(
    spec$path,
    required = spec$required,
    source = toupper(spec$source_key),
    warn_optional_missing = FALSE
  )

  if (nrow(df) == 0) {
    return(empty_feature_table())
  }

  gene_col <- pick_col(df, c("approved_symbol", "approved_hgnc_symbol", "gene", "target_gene", "hgnc_symbol"))

  if (is.na(gene_col)) {
    add_issue("ERROR", toupper(spec$source_key), spec$path, "Feature table does not contain a gene symbol column.")
    return(empty_feature_table())
  }

  feature_col <- pick_col(df, c("feature_name", "feature"))
  raw_col <- pick_col(df, c("raw_value", "feature_value", "value"))
  normalized_col <- pick_col(df, c("normalized_subscore", "subscore", "normalized_value"))
  data_source_col <- pick_col(df, c("data_source", "source_type", "source"))
  source_path_col <- pick_col(df, c("source_table", "data_source_path", "source_file"))
  version_col <- pick_col(df, c("source_version", "version"))
  retrieval_col <- pick_col(df, c("retrieval_date", "access_date"))
  sample_count_col <- pick_col(df, c("sample_count", "n", "sample_n"))
  rule_col <- pick_col(df, c("scoring_rule_version", "rule_version"))
  quality_col <- pick_col(df, c("quality_flag", "quality", "evidence_quality"))
  scoring_use_col <- pick_col(df, c("scoring_use", "destination_bucket"))
  unit_col <- pick_col(df, c("feature_unit", "unit"))
  notes_col <- pick_col(df, c("notes", "processing_note"))

  if (is.na(feature_col) || is.na(raw_col)) {
    add_issue("ERROR", toupper(spec$source_key), spec$path, "Feature table must contain feature_name and raw_value or feature_value.")
    return(empty_feature_table())
  }

  n <- nrow(df)

  genes <- trimws(df[[gene_col]])

  ensembl <- rep("", n)
  ensembl_source_col <- pick_col(df, c("ensembl_gene_id"))
  if (!is.na(ensembl_source_col)) {
    ensembl <- df[[ensembl_source_col]]
  } else {
    ensembl <- unname(target_ensembl[genes])
    ensembl[is.na(ensembl)] <- ""
  }

  cancer_type <- rep(mapped_cancer, n)
  cancer_source_col <- pick_col(df, c("cancer_type"))
  if (!is.na(cancer_source_col)) {
    cancer_type <- df[[cancer_source_col]]
    cancer_type[is.na(cancer_type) | trimws(cancer_type) == ""] <- mapped_cancer
  }

  raw_value <- df[[raw_col]]
  raw_value[is.na(raw_value)] <- ""

  units <- if (!is.na(unit_col)) df[[unit_col]] else rep("", n)
  units[is.na(units)] <- ""

  normalized_subscore <- rep("", n)
  if (!is.na(normalized_col)) {
    normalized_subscore <- df[[normalized_col]]
    normalized_subscore[is.na(normalized_subscore)] <- ""
  } else {
    score_like <- grepl("score_0_1|subscore_0_1", df[[feature_col]], ignore.case = TRUE) |
      tolower(units) == "score"
    normalized_subscore[score_like] <- raw_value[score_like]
  }

  data_source <- if (!is.na(data_source_col)) df[[data_source_col]] else rep(spec$source_label, n)
  data_source[data_source == "" | is.na(data_source)] <- spec$source_label

  source_path <- if (!is.na(source_path_col)) df[[source_path_col]] else rep(spec$path, n)
  source_path[source_path == "" | is.na(source_path)] <- spec$path

  source_version_default <- source_version_lookup(source_releases, spec$patterns, c("source_version", "version", "release"))
  source_version <- if (!is.na(version_col)) df[[version_col]] else rep(source_version_default, n)
  source_version[source_version == "" | is.na(source_version)] <- source_version_default

  retrieval_default <- source_version_lookup(source_releases, spec$patterns, c("access_date", "retrieval_date", "date"))
  retrieval_date <- if (!is.na(retrieval_col)) df[[retrieval_col]] else rep(retrieval_default, n)
  retrieval_date[retrieval_date == "" | is.na(retrieval_date)] <- retrieval_default

  sample_count <- if (!is.na(sample_count_col)) df[[sample_count_col]] else rep("", n)
  sample_count[is.na(sample_count)] <- ""

  scoring_rule_version <- if (!is.na(rule_col)) df[[rule_col]] else rep(spec$scoring_rule_version, n)
  scoring_rule_version[scoring_rule_version == "" | is.na(scoring_rule_version)] <- spec$scoring_rule_version

  quality_flag <- if (!is.na(quality_col)) df[[quality_col]] else rep("ok", n)
  quality_flag[is.na(quality_flag) | quality_flag == ""] <- "ok"

  quality_flag[raw_value == ""] <- ifelse(
    quality_flag[raw_value == ""] == "ok",
    "missing_raw_value",
    paste(quality_flag[raw_value == ""], "missing_raw_value", sep = ";")
  )

  scoring_use <- if (!is.na(scoring_use_col)) df[[scoring_use_col]] else rep("", n)
  scoring_use[is.na(scoring_use)] <- ""

  notes <- if (!is.na(notes_col)) df[[notes_col]] else rep("", n)
  notes[is.na(notes)] <- ""

  data.frame(
    approved_symbol = genes,
    ensembl_gene_id = ensembl,
    cancer_type = cancer_type,
    evidence_domain = spec$evidence_domain,
    feature_name = df[[feature_col]],
    raw_value = raw_value,
    normalized_subscore = normalized_subscore,
    data_source = data_source,
    data_source_path = source_path,
    source_version = source_version,
    retrieval_date = retrieval_date,
    sample_count = sample_count,
    scoring_rule_version = scoring_rule_version,
    quality_flag = quality_flag,
    scoring_use = scoring_use,
    feature_unit = units,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

feature_tables <- lapply(source_specs, normalise_feature_table)
target_features <- do.call(rbind, feature_tables)

if (nrow(target_features) > 0) {
  target_features <- target_features[target_features$approved_symbol != "", , drop = FALSE]
  target_features$approved_symbol <- trimws(target_features$approved_symbol)
  target_features$feature_name <- trimws(target_features$feature_name)
  target_features$raw_value <- trimws(as.character(target_features$raw_value))

  ot_assoc <- target_features$evidence_domain == "open_targets" &
    target_features$feature_name == "open_targets_overall_association_score"

  target_features$quality_flag[ot_assoc] <- ifelse(
    target_features$quality_flag[ot_assoc] == "ok",
    "display_only_do_not_score",
    paste(target_features$quality_flag[ot_assoc], "display_only_do_not_score", sep = ";")
  )

  target_features$scoring_use[ot_assoc] <- "display_only"
}

qc_rows <- list()

add_qc <- function(severity, check_name, gene, item, status, detail) {
  qc_rows[[length(qc_rows) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    approved_symbol = gene,
    item = item,
    status = status,
    detail = detail,
    stringsAsFactors = FALSE
  )
}

if (nrow(target_features) > 0) {
  unknown_genes <- setdiff(unique(target_features$approved_symbol), target_genes)

  for (gene in unknown_genes) {
    add_qc("ERROR", "identifier_agreement", gene, "feature_gene", "fail", "Feature table contains a gene not present in validated targets.")
  }

  for (gene in target_genes) {
    expected_ensembl <- target_ensembl[[gene]]
    observed_ensembl <- unique(target_features$ensembl_gene_id[target_features$approved_symbol == gene])
    observed_ensembl <- observed_ensembl[!is.na(observed_ensembl) & observed_ensembl != ""]

    if (expected_ensembl != "" && length(observed_ensembl) > 0 && any(observed_ensembl != expected_ensembl)) {
      add_qc(
        "ERROR",
        "identifier_agreement",
        gene,
        "ensembl_gene_id",
        "fail",
        paste("Expected", expected_ensembl, "but observed", paste(observed_ensembl, collapse = ";"))
      )
    }
  }

  cancer_mismatch <- target_features[
    target_features$cancer_type != "" &
      mapped_cancer != "" &
      tolower(target_features$cancer_type) != tolower(mapped_cancer),
    ,
    drop = FALSE
  ]

  if (nrow(cancer_mismatch) > 0) {
    for (i in seq_len(nrow(cancer_mismatch))) {
      add_qc(
        "ERROR",
        "cancer_mapping",
        cancer_mismatch$approved_symbol[i],
        cancer_mismatch$feature_name[i],
        "fail",
        paste("Feature cancer context is", cancer_mismatch$cancer_type[i], "but mapped cancer is", mapped_cancer)
      )
    }
  }

  duplicate_key <- paste(
    target_features$approved_symbol,
    target_features$evidence_domain,
    target_features$feature_name,
    target_features$data_source,
    target_features$raw_value,
    sep = "||"
  )

  duplicate_keys <- unique(duplicate_key[duplicated(duplicate_key)])
  for (key in duplicate_keys) {
    parts <- strsplit(key, "\\|\\|", fixed = FALSE)[[1]]
    add_qc("WARNING", "duplicate_evidence", parts[1], parts[3], "review", "Duplicate feature evidence rows were found with the same raw value and source.")
  }

  missing_version <- target_features$source_version == "" | target_features$source_version == "not_recorded"
  if (any(missing_version)) {
    affected <- unique(target_features$evidence_domain[missing_version])
    for (domain in affected) {
      add_qc("WARNING", "data_version_compatibility", "all", domain, "review", "Some features from this domain do not have an explicit source version.")
    }
  }

  missing_date <- target_features$retrieval_date == "" | target_features$retrieval_date == "not_recorded"
  if (any(missing_date)) {
    affected <- unique(target_features$evidence_domain[missing_date])
    for (domain in affected) {
      add_qc("WARNING", "data_version_compatibility", "all", domain, "review", "Some features from this domain do not have an explicit retrieval or access date.")
    }
  }

  open_targets_overlap <- target_features[
    target_features$evidence_domain == "open_targets" &
      target_features$feature_name %in% c(
        "open_targets_overall_association_score",
        "open_targets_target_disease_evidence_sources",
        "open_targets_publications"
      ),
    ,
    drop = FALSE
  ]

  if (nrow(open_targets_overlap) > 0) {
    add_qc(
      "INFO",
      "open_targets_overlap_control",
      "all",
      "open_targets_integrated_evidence",
      "ok",
      "Open Targets integrated association, publications and evidence-source summaries are retained for display and contradiction checks, not direct final scoring."
    )
  }
}

required_domains <- c(
  "open_targets",
  "depmap_dependency",
  "tcga_gdc_patient_genomics",
  "tumour_vs_normal_rna",
  "normal_tissue_and_protein_safety",
  "drug_and_modality"
)

branch_domains <- c(
  "cell_surface_accessibility",
  "tumour_cell_surface_coverage",
  "cell_surface_normal_cell_risk"
)

coverage_rows <- list()

for (gene in target_genes) {
  gene_features <- target_features[target_features$approved_symbol == gene, , drop = FALSE]

  for (domain in required_domains) {
    rows <- gene_features[gene_features$evidence_domain == domain, , drop = FALSE]
    present <- nrow(rows) > 0

    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      evidence_domain = domain,
      required_for_first_version = "yes",
      feature_count = nrow(rows),
      coverage_status = ifelse(present, "present", "missing"),
      stringsAsFactors = FALSE
    )

    if (!present) {
      add_qc("ERROR", "missing_required_features", gene, domain, "fail", "Required evidence domain has no integrated feature rows for this target.")
    }
  }

  literature_rows <- gene_features[gene_features$evidence_domain == "literature", , drop = FALSE]
  coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    evidence_domain = "literature",
    required_for_first_version = "optional_until_validated_extraction_available",
    feature_count = nrow(literature_rows),
    coverage_status = ifelse(nrow(literature_rows) > 0, "present", "not_available"),
    stringsAsFactors = FALSE
  )

  for (domain in branch_domains) {
    rows <- gene_features[gene_features$evidence_domain == domain, , drop = FALSE]
    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      evidence_domain = domain,
      required_for_first_version = "cell_surface_branch",
      feature_count = nrow(rows),
      coverage_status = ifelse(nrow(rows) > 0, "present", "not_available"),
      stringsAsFactors = FALSE
    )
  }
}

coverage_df <- if (length(coverage_rows) > 0) do.call(rbind, coverage_rows) else data.frame()

depmap_record <- read_table_file("data/processed/depmap_dependency_record.tsv", required = FALSE, source = "DEPMAP_RECORD")
tcga_record <- read_table_file("data/processed/tcga_gdc_patient_genomics_record.tsv", required = FALSE, source = "TCGA_GDC_RECORD")
safety_record <- read_table_file("data/processed/normal_tissue_and_protein_safety_record.tsv", required = FALSE, source = "SAFETY_RECORD")
drug_record <- read_table_file("data/processed/drug_and_modality_record.tsv", required = FALSE, source = "DRUG_RECORD")
cell_surface_accessibility_record <- read_table_file("data/processed/cell_surface_accessibility_record.tsv", required = FALSE, source = "CELL_SURFACE_ACCESSIBILITY")
tumour_cell_surface_coverage_record <- read_table_file("data/processed/tumour_cell_surface_coverage_record.tsv", required = FALSE, source = "TUMOUR_CELL_SURFACE_COVERAGE")
cell_surface_normal_risk_record <- read_table_file("data/processed/cell_surface_normal_cell_risk_record.tsv", required = FALSE, source = "CELL_SURFACE_NORMAL_CELL_RISK")

for (gene in target_genes) {
  depmap_row <- depmap_record[depmap_record$approved_symbol == gene, , drop = FALSE]
  if (nrow(depmap_row) > 0) {
    n_lines <- as_number(depmap_row$relevant_cell_line_count[1], default = NA_real_)
    if (!is.na(n_lines) && n_lines < 5) {
      add_qc("ERROR", "sample_counts", gene, "DepMap relevant cell lines", "fail", "Fewer than five relevant cell lines; dependency score should not be calculated.")
    } else if (!is.na(n_lines) && n_lines < 10) {
      add_qc("WARNING", "sample_counts", gene, "DepMap relevant cell lines", "low_confidence", "Five to nine relevant cell lines; dependency evidence should be low confidence.")
    }
  }

  tcga_row <- tcga_record[tcga_record$approved_symbol == gene, , drop = FALSE]
  drug_row <- drug_record[drug_record$approved_symbol == gene, , drop = FALSE]
  safety_row <- safety_record[safety_record$approved_symbol == gene, , drop = FALSE]

  if (nrow(tcga_row) > 0 && nrow(drug_row) > 0) {
    target_role <- tolower(pick_value(tcga_row[1, , drop = FALSE], c("mechanism_rule_target_role"), ""))
    intervention <- tolower(pick_value(tcga_row[1, , drop = FALSE], c("mechanism_rule_intervention"), ""))
    action_type <- tolower(pick_value(drug_row[1, , drop = FALSE], c("action_type"), ""))
    best_modality <- tolower(pick_value(drug_row[1, , drop = FALSE], c("assigned_best_modality"), ""))

    if (target_role %in% c("tumour_suppressor", "tumor_suppressor") && grepl("inhibitor|inhibition", paste(action_type, best_modality))) {
      add_qc("WARNING", "mechanism_mismatch", gene, "tumour_suppressor_inhibition", "review", "Target is classified as tumour suppressor-like but modality/action suggests direct inhibition.")
    }

    if (intervention != "" && action_type != "" && intervention == "activation" && grepl("inhibitor|inhibition", action_type)) {
      add_qc("WARNING", "mechanism_mismatch", gene, "activation_vs_inhibition", "review", "Mechanism rule expects activation but drug action suggests inhibition.")
    }
  }

  if (nrow(drug_row) > 0 && requested_modality != "" && requested_modality != "any") {
    assigned <- pick_value(drug_row[1, , drop = FALSE], c("assigned_best_modality"), "")
    if (assigned != "" && assigned != requested_modality) {
      add_qc("WARNING", "modality_mismatch", gene, "requested_modality", "review", paste("Requested modality is", requested_modality, "but assigned best modality is", assigned))
    }
  }

  if (nrow(safety_row) > 0) {
    rna_safety <- as_number(pick_value(safety_row[1, , drop = FALSE], c("rna_safety_subscore_0_1"), ""), default = NA_real_)
    protein_safety <- as_number(pick_value(safety_row[1, , drop = FALSE], c("protein_safety_subscore_0_1"), ""), default = NA_real_)
    missing_protein <- pick_value(safety_row[1, , drop = FALSE], c("missing_protein_data_flag"), "no")

    if (missing_protein == "yes") {
      add_qc("WARNING", "rna_protein_disagreement", gene, "protein_data", "review", "Protein safety data are missing for this target.")
    } else if (!is.na(rna_safety) && !is.na(protein_safety) && abs(rna_safety - protein_safety) >= 0.4) {
      add_qc("WARNING", "rna_protein_disagreement", gene, "rna_vs_protein_safety_subscore", "review", "RNA and protein safety subscores differ by at least 0.4.")
    }
  }

  cs_access <- cell_surface_accessibility_record[cell_surface_accessibility_record$approved_symbol == gene, , drop = FALSE]
  cs_coverage <- tumour_cell_surface_coverage_record[tumour_cell_surface_coverage_record$approved_symbol == gene, , drop = FALSE]
  cs_risk <- cell_surface_normal_risk_record[cell_surface_normal_risk_record$approved_symbol == gene, , drop = FALSE]

  if (nrow(cs_access) > 0) {
    candidate <- pick_value(cs_access[1, , drop = FALSE], c("cell_surface_modality_candidate"), "no")
    access_status <- pick_value(cs_access[1, , drop = FALSE], c("accessibility_status"), "")

    if (candidate == "yes" && access_status != "confirmed") {
      add_qc("WARNING", "cell_surface_accessibility", gene, "accessibility_status", "review", paste("Cell-surface modality candidate has accessibility status:", access_status))
    }
  }

  if (nrow(cs_coverage) > 0) {
    candidate <- pick_value(cs_coverage[1, , drop = FALSE], c("cell_surface_modality_candidate"), "no")
    coverage_status <- pick_value(cs_coverage[1, , drop = FALSE], c("coverage_status"), "")

    if (candidate == "yes" && coverage_status == "insufficient_tumour_coverage") {
      add_qc("WARNING", "cell_surface_tumour_coverage", gene, "coverage_status", "review", "Cell-surface accessibility exists but tumour coverage is insufficient.")
    } else if (candidate == "yes" && coverage_status == "biomarker_or_subset_coverage") {
      add_qc("INFO", "cell_surface_tumour_coverage", gene, "coverage_status", "review", "Cell-surface tumour coverage appears biomarker- or subset-specific.")
    }
  }

  if (nrow(cs_risk) > 0) {
    hard_stop <- pick_value(cs_risk[1, , drop = FALSE], c("hard_stop_flag"), "no")
    review_required <- pick_value(cs_risk[1, , drop = FALSE], c("review_required_flag"), "no")
    hard_stop_reasons <- pick_value(cs_risk[1, , drop = FALSE], c("hard_stop_reasons"), "")
    review_reasons <- pick_value(cs_risk[1, , drop = FALSE], c("review_reasons"), "")

    if (hard_stop == "yes") {
      add_qc("WARNING", "cell_surface_normal_cell_risk", gene, "hard_stop_flag", "review", paste("Cell-surface hard-stop candidate:", hard_stop_reasons))
    } else if (review_required == "yes") {
      add_qc("WARNING", "cell_surface_normal_cell_risk", gene, "review_required_flag", "review", paste("Cell-surface normal-cell risk requires review:", review_reasons))
    }
  }
}

qc_df <- if (length(qc_rows) > 0) do.call(rbind, qc_rows) else data.frame(
  severity = character(),
  check_name = character(),
  approved_symbol = character(),
  item = character(),
  status = character(),
  detail = character(),
  stringsAsFactors = FALSE
)

if (nrow(qc_df) > 0) {
  for (i in seq_len(nrow(qc_df))) {
    if (qc_df$severity[i] %in% c("ERROR", "WARNING")) {
      add_issue(
        qc_df$severity[i],
        qc_df$check_name[i],
        qc_df$approved_symbol[i],
        paste(qc_df$item[i], qc_df$detail[i], sep = ": ")
      )
    }
  }
}

source_manifest_rows <- lapply(
  source_specs,
  function(spec) {
    exists <- file.exists(spec$path)
    data.frame(
      source_key = spec$source_key,
      evidence_domain = spec$evidence_domain,
      source_label = spec$source_label,
      path = spec$path,
      required = ifelse(spec$required, "yes", "no"),
      required_for_first_version = spec$required_for_first_version,
      exists = ifelse(exists, "yes", "no"),
      row_count = ifelse(exists, nrow(read_table_file(spec$path, required = FALSE, source = spec$source_key)), 0),
      source_version = source_version_lookup(source_releases, spec$patterns, c("source_version", "version", "release")),
      retrieval_date = source_version_lookup(source_releases, spec$patterns, c("access_date", "retrieval_date", "date")),
      scoring_rule_version = spec$scoring_rule_version,
      stringsAsFactors = FALSE
    )
  }
)

source_manifest <- do.call(rbind, source_manifest_rows)

schema <- data.frame(
  column = c(
    "approved_symbol",
    "ensembl_gene_id",
    "cancer_type",
    "evidence_domain",
    "feature_name",
    "raw_value",
    "normalized_subscore",
    "data_source",
    "data_source_path",
    "source_version",
    "retrieval_date",
    "sample_count",
    "scoring_rule_version",
    "quality_flag",
    "scoring_use",
    "feature_unit",
    "notes"
  ),
  meaning = c(
    "Approved HGNC gene symbol.",
    "Ensembl gene identifier from input validation or source table.",
    "Mapped cancer context.",
    "Evidence domain that produced the feature.",
    "Machine-readable feature name.",
    "Unmodified raw value used as the basis for any score.",
    "Normalized subscore, if the upstream source calculated one.",
    "Human-readable data source label.",
    "Input table or adapter source for the value.",
    "Version or release of the data source.",
    "Retrieval, access or cache date.",
    "Sample count supporting the value, where applicable.",
    "Rule version used to process or normalize the feature.",
    "Quality or scoring-eligibility flag.",
    "Intended downstream use.",
    "Measurement unit, where applicable.",
    "Processing note or caveat."
  ),
  required = c(rep("yes", 14), "no", "no", "no"),
  stringsAsFactors = FALSE
)

feature_value <- function(gene, feature_name, field = "raw_value") {
  rows <- target_features[
    target_features$approved_symbol == gene &
      target_features$feature_name == feature_name,
    ,
    drop = FALSE
  ]

  if (nrow(rows) == 0 || !field %in% colnames(rows)) {
    return("")
  }

  rows[[field]][1]
}

record_rows <- list()

for (gene in target_genes) {
  gene_features <- target_features[target_features$approved_symbol == gene, , drop = FALSE]
  gene_coverage <- coverage_df[coverage_df$approved_symbol == gene, , drop = FALSE]

  missing_required <- gene_coverage$evidence_domain[
    gene_coverage$required_for_first_version == "yes" &
      gene_coverage$coverage_status == "missing"
  ]

  gene_qc <- qc_df[qc_df$approved_symbol %in% c(gene, "all"), , drop = FALSE]
  gene_flags <- gene_qc$check_name[gene_qc$severity %in% c("ERROR", "WARNING")]
  gene_flags <- unique(gene_flags)

  integration_status <- if (length(missing_required) > 0 || any(gene_qc$severity == "ERROR")) {
    "fail"
  } else if (any(gene_qc$severity == "WARNING")) {
    "review"
  } else {
    "pass"
  }

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = target_ensembl[[gene]],
    cancer_type = mapped_cancer,
    mapping_status = mapping_status,
    evidence_source_count = length(unique(gene_features$evidence_domain)),
    feature_count = nrow(gene_features),
    missing_required_sources = paste(missing_required, collapse = ";"),
    integration_quality_status = integration_status,
    quality_flags = ifelse(length(gene_flags) == 0, "none", paste(gene_flags, collapse = ";")),
    depmap_dependency_score_0_1 = feature_value(gene, "depmap_median_chronos_gene_effect", "normalized_subscore"),
    tcga_mechanism_compatible_alteration_frequency = feature_value(gene, "tcga_gdc_mechanism_compatible_alteration_frequency", "raw_value"),
    tumour_to_highest_critical_normal_log2fc = feature_value(gene, "tumour_to_highest_critical_normal_log2fc", "raw_value"),
    normal_tissue_safety_score_0_1 = feature_value(gene, "normal_tissue_safety_score_0_1", "raw_value"),
    chembl_tractability_score_0_1 = feature_value(gene, "chembl_tractability_score_0_1", "raw_value"),
    assigned_best_modality_score_0_1 = feature_value(gene, "assigned_best_modality_score_0_1", "raw_value"),
    literature_feature_status = ifelse(any(gene_features$evidence_domain == "literature"), "present", "not_available"),
    cell_surface_accessibility_status = feature_value(gene, "cell_surface_accessibility_status", "raw_value"),
    cell_surface_accessibility_score_0_1 = feature_value(gene, "cell_surface_accessibility_score_0_1", "normalized_subscore"),
    tumour_cell_surface_coverage_status = feature_value(gene, "tumour_cell_surface_coverage_status", "raw_value"),
    tumour_cell_surface_coverage_score_0_1 = feature_value(gene, "tumour_cell_surface_coverage_score_0_1", "normalized_subscore"),
    cell_surface_normal_cell_risk_status = feature_value(gene, "cell_surface_normal_cell_risk_status", "raw_value"),
    cell_surface_normal_cell_risk_score_0_1 = feature_value(gene, "cell_surface_normal_cell_risk_score_0_1", "normalized_subscore"),
    cell_surface_hard_stop_flag = feature_value(gene, "cell_surface_hard_stop_flag", "raw_value"),
    cell_surface_review_required_flag = feature_value(gene, "cell_surface_review_required_flag", "raw_value"),
    stringsAsFactors = FALSE
  )
}

record_df <- if (length(record_rows) > 0) do.call(rbind, record_rows) else data.frame()

make_feature_matrix <- function(features, genes) {
  if (nrow(features) == 0) {
    return(data.frame(approved_symbol = genes, stringsAsFactors = FALSE))
  }

  features$matrix_column <- make.names(
    paste(features$evidence_domain, features$feature_name, sep = "__"),
    unique = FALSE
  )

  matrix_cols <- unique(features$matrix_column)
  rows <- list()

  for (gene in genes) {
    out <- as.list(setNames(rep("", length(matrix_cols)), matrix_cols))
    out <- c(
      list(
        approved_symbol = gene,
        ensembl_gene_id = target_ensembl[[gene]],
        cancer_type = mapped_cancer
      ),
      out
    )

    gene_features <- features[features$approved_symbol == gene, , drop = FALSE]

    if (nrow(gene_features) > 0) {
      for (i in seq_len(nrow(gene_features))) {
        col <- gene_features$matrix_column[i]
        if (out[[col]] == "") {
          out[[col]] <- gene_features$raw_value[i]
        } else {
          out[[col]] <- paste(out[[col]], gene_features$raw_value[i], sep = ";")
        }
      }
    }

    rows[[length(rows) + 1]] <- as.data.frame(out, stringsAsFactors = FALSE)
  }

  do.call(rbind, rows)
}

feature_matrix <- make_feature_matrix(target_features, target_genes)

write_tsv(target_features, OUT_TARGET_FEATURES)
write_tsv(target_features, OUT_INTEGRATED_FEATURES)
write_tsv(record_df, OUT_TARGET_RECORD)
write_tsv(feature_matrix, OUT_FEATURE_MATRIX)
write_tsv(coverage_df, OUT_COVERAGE)
write_tsv(source_manifest, OUT_SOURCE_MANIFEST)
write_tsv(schema, OUT_SCHEMA)
write_tsv(qc_df, OUT_QC)
write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

status <- status_from_issues()

summary <- list(
  status = status,
  target_count = length(target_genes),
  cancer_type = mapped_cancer,
  requested_modality = requested_modality,
  integrated_feature_rows = nrow(target_features),
  integrated_target_records = nrow(record_df),
  evidence_domains = unique(target_features$evidence_domain),
  required_evidence_domains = required_domains,
  cell_surface_branch_domains = branch_domains,
  cell_surface_branch_available = all(branch_domains %in% unique(target_features$evidence_domain)),
  cell_surface_hard_stop_flags = if ("cell_surface_hard_stop_flag" %in% names(record_df)) sum(record_df$cell_surface_hard_stop_flag == "yes") else 0,
  cell_surface_review_required_flags = if ("cell_surface_review_required_flag" %in% names(record_df)) sum(record_df$cell_surface_review_required_flag == "yes") else 0,
  missing_required_feature_cells = if (nrow(coverage_df) > 0) sum(coverage_df$required_for_first_version == "yes" & coverage_df$coverage_status == "missing") else 0,
  literature_features_available = any(target_features$evidence_domain == "literature"),
  qc_error_count = if (nrow(qc_df) > 0) sum(qc_df$severity == "ERROR") else 0,
  qc_warning_count = if (nrow(qc_df) > 0) sum(qc_df$severity == "WARNING") else 0,
  issue_warning_count = if (nrow(issues) > 0) sum(issues$severity == "WARNING") else 0,
  issue_error_count = if (nrow(issues) > 0) sum(issues$severity == "ERROR") else 0,
  outputs = list(
    target_features = OUT_TARGET_FEATURES,
    integrated_target_features = OUT_INTEGRATED_FEATURES,
    integrated_target_feature_record = OUT_TARGET_RECORD,
    target_feature_matrix = OUT_FEATURE_MATRIX,
    feature_source_coverage = OUT_COVERAGE,
    feature_integration_quality_control = OUT_QC,
    source_feature_manifest = OUT_SOURCE_MANIFEST,
    target_features_schema = OUT_SCHEMA,
    report = OUT_REPORT
  )
)

jsonlite::write_json(summary, OUT_SUMMARY, pretty = TRUE, auto_unbox = TRUE)

adapter_notes <- paste0(
  "# Target feature integration adapter\n\n",
  "This node merges all upstream evidence features into one traceable long-format feature table and one target-level integration record.\n\n",
  "No final ranking score is calculated here. Each feature row keeps a raw value, optional normalized subscore, data source, source version, retrieval date, sample count, scoring rule version and quality flag.\n\n",
  "Literature-derived features are optional at this stage. If a validated literature feature table is not available, the integration proceeds with the programmatic evidence sources and records literature as unavailable in the coverage table.\n\n",
  "The cell-surface branch is integrated as optional modality-specific evidence. Its hard-stop and review flags are carried forward for eligibility gates rather than being directly converted into positive score points.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

coverage_preview <- ""
if (nrow(coverage_df) > 0) {
  preview <- coverage_df[seq_len(min(80, nrow(coverage_df))), , drop = FALSE]
  coverage_preview <- paste(
    apply(preview, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["approved_symbol"]]), "</td>",
        "<td>", html_escape(row[["evidence_domain"]]), "</td>",
        "<td>", html_escape(row[["required_for_first_version"]]), "</td>",
        "<td>", html_escape(row[["feature_count"]]), "</td>",
        "<td>", html_escape(row[["coverage_status"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

record_preview <- ""
if (nrow(record_df) > 0) {
  preview <- record_df[seq_len(min(20, nrow(record_df))), , drop = FALSE]
  record_preview <- paste(
    apply(preview, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["approved_symbol"]]), "</td>",
        "<td>", html_escape(row[["evidence_source_count"]]), "</td>",
        "<td>", html_escape(row[["feature_count"]]), "</td>",
        "<td>", html_escape(row[["integration_quality_status"]]), "</td>",
        "<td>", html_escape(row[["quality_flags"]]), "</td>",
        "<td>", html_escape(row[["cell_surface_hard_stop_flag"]]), "</td>",
        "<td>", html_escape(row[["cell_surface_review_required_flag"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

qc_preview <- ""
if (nrow(qc_df) > 0) {
  preview <- qc_df[seq_len(min(100, nrow(qc_df))), , drop = FALSE]
  qc_preview <- paste(
    apply(preview, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["check_name"]]), "</td>",
        "<td>", html_escape(row[["approved_symbol"]]), "</td>",
        "<td>", html_escape(row[["item"]]), "</td>",
        "<td>", html_escape(row[["status"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  qc_preview <- "<tr><td colspan=\"6\">No integration QC issues found.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Integrated target evidence features</title></head><body>\n",
  "<h1>Integrated target evidence features</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Cancer context: <code>", html_escape(mapped_cancer), "</code></p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Targets: <code>", length(target_genes), "</code></li>",
  "<li>Integrated feature rows: <code>", nrow(target_features), "</code></li>",
  "<li>Evidence domains: <code>", html_escape(paste(unique(target_features$evidence_domain), collapse = ";")), "</code></li>",
  "<li>Missing required feature cells: <code>", summary$missing_required_feature_cells, "</code></li>",
  "<li>Literature features available: <code>", summary$literature_features_available, "</code></li>",
  "<li>Cell-surface branch available: <code>", summary$cell_surface_branch_available, "</code></li>",
  "<li>Cell-surface hard-stop flags: <code>", summary$cell_surface_hard_stop_flags, "</code></li>",
  "<li>Cell-surface review-required flags: <code>", summary$cell_surface_review_required_flags, "</code></li>",
  "<li>QC warnings: <code>", summary$qc_warning_count, "</code></li>",
  "<li>QC errors: <code>", summary$qc_error_count, "</code></li>",
  "</ul>\n",
  "<h2>Target Records</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Gene</th><th>Sources</th><th>Features</th><th>Status</th><th>Flags</th><th>Surface hard-stop</th><th>Surface review</th></tr>\n",
  record_preview,
  "\n</table>\n",
  "<h2>Coverage Preview</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Gene</th><th>Domain</th><th>Required</th><th>Feature count</th><th>Status</th></tr>\n",
  coverage_preview,
  "\n</table>\n",
  "<h2>Quality Control</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Severity</th><th>Check</th><th>Gene</th><th>Item</th><th>Status</th><th>Detail</th></tr>\n",
  qc_preview,
  "\n</table>\n",
  "<h2>Output Files</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/target_features.tsv\">target_features.tsv</a></li>\n",
  "<li><a href=\"../data/processed/integrated_target_features.tsv\">integrated_target_features.tsv</a></li>\n",
  "<li><a href=\"../data/processed/integrated_target_feature_record.tsv\">integrated_target_feature_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/target_feature_matrix.tsv\">target_feature_matrix.tsv</a></li>\n",
  "<li><a href=\"../data/processed/feature_source_coverage.tsv\">feature_source_coverage.tsv</a></li>\n",
  "<li><a href=\"../data/processed/feature_integration_quality_control.tsv\">feature_integration_quality_control.tsv</a></li>\n",
  "<li><a href=\"../data/processed/source_feature_manifest.tsv\">source_feature_manifest.tsv</a></li>\n",
  "<li><a href=\"../data/processed/target_features_schema.tsv\">target_features_schema.tsv</a></li>\n",
  "<li><a href=\"../data/processed/integrate_target_evidence_features_summary.json\">integrate_target_evidence_features_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("Integrated target evidence features.")
message("Status: ", status)
message("Targets: ", length(target_genes))
message("Integrated feature rows: ", nrow(target_features))
message("Missing required feature cells: ", summary$missing_required_feature_cells)
message("Cell-surface branch available: ", summary$cell_surface_branch_available)
message("Cell-surface hard-stop flags: ", summary$cell_surface_hard_stop_flags)
message("Cell-surface review-required flags: ", summary$cell_surface_review_required_flags)
message("QC warnings: ", summary$qc_warning_count)
message("QC errors: ", summary$qc_error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Feature integration failed. See ", OUT_ISSUES, call. = FALSE)
}