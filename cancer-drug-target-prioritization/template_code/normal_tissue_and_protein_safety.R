#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("src/expression", recursive = TRUE, showWarnings = FALSE)

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
NORMAL_TISSUE_PROTEIN_SAFETY <- "data/cached/expression/normal_tissue_protein_safety.tsv"
OPEN_TARGETS_SAFETY <- "data/processed/open_targets_safety_flags.tsv"
OPEN_TARGETS_ANNOTATION <- "data/processed/open_targets_annotation.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_RECORD <- "data/processed/normal_tissue_and_protein_safety_record.tsv"
OUT_FEATURE_VALUES <- "data/processed/normal_tissue_and_protein_safety_feature_values.tsv"
OUT_TISSUE_VALUES <- "data/processed/normal_tissue_expression_and_protein_by_tissue.tsv"
OUT_CRITICAL_FLAGS <- "data/processed/critical_tissue_safety_flags.tsv"
OUT_RNA_PROTEIN_DISCREPANCIES <- "data/processed/rna_protein_discrepancies.tsv"
OUT_CELL_TYPE_CONTEXT <- "data/processed/hpa_cell_type_context.tsv"
OUT_IMMUNE_CONTEXT <- "data/processed/hpa_immune_cell_expression_context.tsv"
OUT_OPEN_TARGETS_SAFETY <- "data/processed/open_targets_safety_warning_context.tsv"
OUT_PROVENANCE <- "data/processed/normal_tissue_and_protein_safety_provenance.tsv"
OUT_ISSUES <- "data/processed/normal_tissue_and_protein_safety_issues.csv"
OUT_SUMMARY <- "data/processed/normal_tissue_and_protein_safety_summary.json"
OUT_REPORT <- "outputs/normal_tissue_and_protein_safety_report.html"
OUT_ADAPTER_NOTES <- "src/expression/normal_tissue_and_protein_safety_adapter_notes.md"

RNA_SAFE_P95_TPM <- 1
RNA_REVIEW_P95_TPM <- 10
RNA_HIGH_RISK_P95_TPM <- 30

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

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
  if (nrow(issues) > 0 && any(issues$severity == "ERROR")) return("FAIL")
  if (nrow(issues) > 0 && any(issues$severity == "WARNING")) return("WARNING")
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

read_table_file <- function(path, required = TRUE, source = "TABLE") {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", source, path, "Required input table was not found.")
    } else {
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
      fill = TRUE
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
  if (ncol(df) == 0) return(NA_character_)

  lower_names <- tolower(names(df))
  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_names)
    if (!is.na(idx)) return(names(df)[idx])
  }

  NA_character_
}

pick_value <- function(row, candidates, default = "") {
  if (length(row) == 0 || ncol(row) == 0) return(default)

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
  if (length(x) == 0 || is.na(x) || trimws(as.character(x)) == "") return(default)
  value <- suppressWarnings(as.numeric(x))
  if (is.nan(value)) return(default)
  value
}

fmt <- function(x, digits = 5) {
  if (length(x) == 0 || is.na(x) || is.infinite(x)) return("")
  as.character(round(as.numeric(x), digits))
}

split_terms <- function(x) {
  if (length(x) == 0 || is.na(x) || trimws(as.character(x)) == "") return(character())
  parts <- unlist(strsplit(as.character(x), "[;,|]"))
  parts <- trimws(parts)
  parts[parts != ""]
}

norm_key <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

clamp <- function(x, lower = 0, upper = 1) {
  if (is.na(x)) return(NA_real_)
  max(lower, min(upper, x))
}

rna_safety_score <- function(p95_tpm) {
  if (is.na(p95_tpm)) return(NA_real_)
  if (p95_tpm <= RNA_SAFE_P95_TPM) return(1)
  if (p95_tpm >= RNA_HIGH_RISK_P95_TPM) return(0)
  1 - ((p95_tpm - RNA_SAFE_P95_TPM) / (RNA_HIGH_RISK_P95_TPM - RNA_SAFE_P95_TPM))
}

protein_level_score <- function(level) {
  level <- tolower(trimws(as.character(level)))

  if (level %in% c("", "missing", "unknown", "not_available", "na", "n/a")) return(NA_real_)
  if (level %in% c("not_detected", "none", "negative", "no")) return(1)
  if (level %in% c("low", "weak")) return(0.75)
  if (level %in% c("medium", "moderate")) return(0.4)
  if (level %in% c("high", "strong")) return(0)

  NA_real_
}

protein_level_rank <- function(level) {
  level <- tolower(trimws(as.character(level)))

  if (level %in% c("high", "strong")) return(4)
  if (level %in% c("medium", "moderate")) return(3)
  if (level %in% c("low", "weak")) return(2)
  if (level %in% c("not_detected", "none", "negative", "no")) return(1)
  0
}

protein_rank_label <- function(rank) {
  if (is.na(rank) || rank <= 0) return("missing")
  if (rank == 1) return("not_detected")
  if (rank == 2) return("low")
  if (rank == 3) return("medium")
  "high"
}

toxicity_penalty_score <- function(x) {
  x <- as_number(x, default = 0)
  clamp(x, 0, 1)
}

source_version_lookup <- function(source_releases, patterns) {
  if (nrow(source_releases) == 0) return("")

  source_col <- pick_col(source_releases, c("source_name", "source"))
  version_col <- pick_col(source_releases, c("source_version", "version", "release"))
  access_col <- pick_col(source_releases, c("access_date", "date"))

  if (is.na(source_col)) return("")

  hits <- rep(FALSE, nrow(source_releases))
  for (pattern in patterns) {
    hits <- hits | grepl(pattern, source_releases[[source_col]], ignore.case = TRUE)
  }

  if (!any(hits)) return("")

  row <- source_releases[which(hits)[1], , drop = FALSE]
  version <- if (!is.na(version_col)) pick_value(row, version_col, "") else ""
  access <- if (!is.na(access_col)) pick_value(row, access_col, "") else ""
  paste(c(version, access), collapse = " | ")
}

# ---------------------------------------------------------------------
# Read inputs
# ---------------------------------------------------------------------

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE, source = "VALIDATED_TARGETS")
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE, source = "CANCER_MAPPING")
safety_table <- read_table_file(NORMAL_TISSUE_PROTEIN_SAFETY, required = TRUE, source = "NORMAL_TISSUE_PROTEIN_SAFETY")
ot_safety <- read_table_file(OPEN_TARGETS_SAFETY, required = FALSE, source = "OPEN_TARGETS_SAFETY")
ot_annotation <- read_table_file(OPEN_TARGETS_ANNOTATION, required = FALSE, source = "OPEN_TARGETS_ANNOTATION")
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE, source = "SOURCE_RELEASES")

target_col <- pick_col(
  validated_targets,
  c("approved_symbol", "approved_hgnc_symbol", "hgnc_symbol", "gene", "gene_symbol")
)

if (is.na(target_col)) {
  add_issue(
    "ERROR",
    "VALIDATED_TARGETS",
    VALIDATED_TARGETS,
    "Validated targets must contain approved_symbol or approved_hgnc_symbol."
  )
  target_genes <- character()
} else {
  target_genes <- unique(trimws(validated_targets[[target_col]]))
  target_genes <- target_genes[target_genes != ""]
}

if (length(target_genes) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated target genes were available.")
}

mapping <- if (nrow(cancer_mapping) > 0) cancer_mapping[1, , drop = FALSE] else data.frame()
mapped_cancer <- pick_value(mapping, c("normalized_cancer_name", "requested_cancer_type", "cancer_type"), "")
critical_tissues <- split_terms(pick_value(mapping, c("critical_tissues"), ""))

default_critical_tissues <- c(
  "heart",
  "brain",
  "spinal_cord",
  "liver",
  "kidney",
  "lung",
  "gastrointestinal_epithelium",
  "bone_marrow",
  "hematopoietic_cells",
  "skeletal_muscle",
  "skin"
)

if (length(critical_tissues) == 0) {
  critical_tissues <- default_critical_tissues
  add_issue(
    "WARNING",
    "CANCER_MAPPING",
    CANCER_MAPPING,
    "No critical tissues were provided by the cancer mapping. Default critical tissues were used."
  )
}

# ---------------------------------------------------------------------
# Validate source schemas
# ---------------------------------------------------------------------

safety_gene_col <- pick_col(safety_table, c("gene", "approved_symbol", "approved_hgnc_symbol", "gene_symbol"))
tissue_col <- pick_col(safety_table, c("normal_tissue", "tissue", "hpa_tissue", "gtex_tissue"))
rna_median_col <- pick_col(safety_table, c("rna_median_tpm", "gtex_median_tpm", "hpa_rna_median_tpm"))
rna_p95_col <- pick_col(safety_table, c("rna_p95_tpm", "gtex_p95_tpm", "hpa_rna_p95_tpm"))
protein_col <- pick_col(safety_table, c("protein_detection_level", "hpa_ihc_level", "protein_level"))
critical_col <- pick_col(safety_table, c("critical_tissue", "is_critical_tissue"))
known_signal_col <- pick_col(safety_table, c("known_safety_signal", "known_toxicity_signal", "toxicity_signal"))
known_penalty_col <- pick_col(safety_table, c("known_safety_penalty", "known_toxicity_penalty", "safety_penalty"))
cell_notes_col <- pick_col(safety_table, c("cell_type_notes", "hpa_cell_type_notes", "cell_type_information"))

missing_safety_cols <- c()
if (is.na(safety_gene_col)) missing_safety_cols <- c(missing_safety_cols, "gene")
if (is.na(tissue_col)) missing_safety_cols <- c(missing_safety_cols, "normal_tissue")
if (is.na(rna_median_col)) missing_safety_cols <- c(missing_safety_cols, "rna_median_tpm")
if (is.na(rna_p95_col)) missing_safety_cols <- c(missing_safety_cols, "rna_p95_tpm")
if (is.na(protein_col)) missing_safety_cols <- c(missing_safety_cols, "protein_detection_level")

if (length(missing_safety_cols) > 0) {
  add_issue(
    "ERROR",
    "NORMAL_TISSUE_PROTEIN_SAFETY",
    NORMAL_TISSUE_PROTEIN_SAFETY,
    paste("Safety table missing required columns:", paste(missing_safety_cols, collapse = ", "))
  )
}

ot_gene_col <- pick_col(ot_safety, c("approved_symbol", "approved_hgnc_symbol", "gene"))
ot_annotation_col <- pick_col(ot_safety, c("target_safety_annotation", "safety_annotation"))
ot_penalty_col <- pick_col(ot_safety, c("safety_penalty", "open_targets_safety_penalty"))
ot_flag_col <- pick_col(ot_safety, c("safety_flag", "known_toxicity_flag"))

if (nrow(ot_safety) > 0 && is.na(ot_gene_col)) {
  add_issue("WARNING", "OPEN_TARGETS_SAFETY", OPEN_TARGETS_SAFETY, "Open Targets safety table has no target symbol column.")
}

# ---------------------------------------------------------------------
# Build tissue-level table
# ---------------------------------------------------------------------

tissue_rows <- list()

if (length(missing_safety_cols) == 0 && nrow(safety_table) > 0) {
  for (i in seq_len(nrow(safety_table))) {
    gene <- trimws(as.character(safety_table[[safety_gene_col]][i]))
    tissue <- trimws(as.character(safety_table[[tissue_col]][i]))

    if (!gene %in% target_genes) next

    tissue_key <- norm_key(tissue)
    critical_by_mapping <- tissue_key %in% norm_key(critical_tissues)

    critical_by_table <- FALSE
    if (!is.na(critical_col)) {
      critical_by_table <- tolower(trimws(as.character(safety_table[[critical_col]][i]))) %in% c("yes", "true", "1")
    }

    signal <- if (!is.na(known_signal_col)) as.character(safety_table[[known_signal_col]][i]) else "none"
    penalty <- if (!is.na(known_penalty_col)) as_number(safety_table[[known_penalty_col]][i], default = 0) else 0
    notes <- if (!is.na(cell_notes_col)) as.character(safety_table[[cell_notes_col]][i]) else ""

    protein_level <- as.character(safety_table[[protein_col]][i])
    rna_median <- as_number(safety_table[[rna_median_col]][i])
    rna_p95 <- as_number(safety_table[[rna_p95_col]][i])

    high_rna_flag <- ifelse(!is.na(rna_p95) && rna_p95 >= RNA_HIGH_RISK_P95_TPM, "yes", "no")
    review_rna_flag <- ifelse(!is.na(rna_p95) && rna_p95 >= RNA_REVIEW_P95_TPM, "yes", "no")
    protein_detected_flag <- ifelse(protein_level_score(protein_level) < 1, "yes", "no")

    tissue_rows[[length(tissue_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      cancer_type = mapped_cancer,
      normal_tissue = tissue,
      normal_tissue_key = tissue_key,
      critical_tissue = ifelse(critical_by_mapping || critical_by_table, "yes", "no"),
      rna_median_tpm = fmt(rna_median),
      rna_p95_tpm = fmt(rna_p95),
      protein_detection_level = protein_level,
      protein_detection_score_0_1 = fmt(protein_level_score(protein_level)),
      known_safety_signal = signal,
      known_safety_penalty = fmt(penalty),
      high_rna_p95_flag = high_rna_flag,
      review_rna_p95_flag = review_rna_flag,
      protein_detected_flag = protein_detected_flag,
      cell_type_notes = notes,
      stringsAsFactors = FALSE
    )
  }
}

tissue_df <- if (length(tissue_rows) > 0) {
  do.call(rbind, tissue_rows)
} else {
  data.frame(
    approved_symbol = character(),
    cancer_type = character(),
    normal_tissue = character(),
    normal_tissue_key = character(),
    critical_tissue = character(),
    rna_median_tpm = character(),
    rna_p95_tpm = character(),
    protein_detection_level = character(),
    protein_detection_score_0_1 = character(),
    known_safety_signal = character(),
    known_safety_penalty = character(),
    high_rna_p95_flag = character(),
    review_rna_p95_flag = character(),
    protein_detected_flag = character(),
    cell_type_notes = character(),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------
# Open Targets safety context
# ---------------------------------------------------------------------

ot_by_gene <- list()

if (nrow(ot_safety) > 0 && !is.na(ot_gene_col)) {
  for (gene in target_genes) {
    rows <- ot_safety[trimws(ot_safety[[ot_gene_col]]) == gene, , drop = FALSE]
    if (nrow(rows) > 0) ot_by_gene[[gene]] <- rows[1, , drop = FALSE]
  }
}

if (length(ot_by_gene) == 0 && nrow(ot_annotation) > 0) {
  ann_gene_col <- pick_col(ot_annotation, c("approved_symbol", "approved_hgnc_symbol", "gene"))
  ann_safety_col <- pick_col(ot_annotation, c("target_safety_annotation", "safety_annotation"))
  if (!is.na(ann_gene_col) && !is.na(ann_safety_col)) {
    for (gene in target_genes) {
      rows <- ot_annotation[trimws(ot_annotation[[ann_gene_col]]) == gene, , drop = FALSE]
      if (nrow(rows) > 0) ot_by_gene[[gene]] <- rows[1, , drop = FALSE]
    }
  }
}

ot_context_rows <- list()

for (gene in target_genes) {
  row <- ot_by_gene[[gene]]
  has_row <- !is.null(row)

  annotation <- if (has_row) {
    pick_value(row, c("target_safety_annotation", "safety_annotation"), "none_recorded")
  } else {
    "not_available"
  }

  penalty <- if (has_row) {
    toxicity_penalty_score(pick_value(row, c("safety_penalty", "open_targets_safety_penalty"), "0"))
  } else {
    NA_real_
  }

  flag <- if (has_row) {
    pick_value(row, c("safety_flag", "known_toxicity_flag"), "")
  } else {
    "missing_open_targets_safety"
  }

  if (flag == "") flag <- ifelse(annotation %in% c("none", "none_recorded"), "none_recorded", "curated_safety_warning")

  ot_context_rows[[length(ot_context_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    open_targets_safety_annotation = annotation,
    open_targets_safety_penalty_0_1 = fmt(penalty),
    open_targets_safety_flag = flag,
    open_targets_safety_scoring_role = "curated_warning_penalty_not_positive_score",
    stringsAsFactors = FALSE
  )
}

ot_context_df <- if (length(ot_context_rows) > 0) do.call(rbind, ot_context_rows) else data.frame()

# ---------------------------------------------------------------------
# Per-target safety records
# ---------------------------------------------------------------------

record_rows <- list()
critical_flag_rows <- list()
discrepancy_rows <- list()
cell_type_rows <- list()
immune_rows <- list()
feature_rows <- list()

add_feature <- function(gene, feature_name, value, unit, source_table, scoring_use, note = "") {
  feature_rows[[length(feature_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    evidence_domain = "normal_tissue_and_protein_safety",
    feature_name = feature_name,
    feature_value = fmt(value),
    feature_unit = unit,
    source_type = "normal_tissue_safety",
    source_table = source_table,
    scoring_use = scoring_use,
    processing_note = note,
    stringsAsFactors = FALSE
  )
}

for (gene in target_genes) {
  gene_tissues <- tissue_df[tissue_df$approved_symbol == gene, , drop = FALSE]
  critical_rows <- gene_tissues[gene_tissues$critical_tissue == "yes", , drop = FALSE]

  if (nrow(gene_tissues) == 0) {
    add_issue("WARNING", "NORMAL_TISSUE_PROTEIN_SAFETY", gene, "No normal-tissue safety rows found for this target.")
  }

  if (nrow(critical_rows) == 0) {
    add_issue("WARNING", "NORMAL_TISSUE_PROTEIN_SAFETY", gene, "No critical-tissue rows found for this target.")
  }

  rna_p95_values <- suppressWarnings(as.numeric(gene_tissues$rna_p95_tpm))
  rna_median_values <- suppressWarnings(as.numeric(gene_tissues$rna_median_tpm))
  critical_p95_values <- suppressWarnings(as.numeric(critical_rows$rna_p95_tpm))
  critical_median_values <- suppressWarnings(as.numeric(critical_rows$rna_median_tpm))
  protein_scores <- suppressWarnings(as.numeric(critical_rows$protein_detection_score_0_1))
  known_penalties <- suppressWarnings(as.numeric(gene_tissues$known_safety_penalty))

  highest_normal_rna_p95 <- safe_max(rna_p95_values)
  highest_normal_rna_median <- safe_max(rna_median_values)
  highest_critical_rna_p95 <- safe_max(critical_p95_values)
  highest_critical_rna_median <- safe_max(critical_median_values)

  highest_normal_tissue <- ""
  if (any(!is.na(rna_p95_values))) {
    highest_normal_tissue <- gene_tissues$normal_tissue[which.max(rna_p95_values)]
  }

  highest_critical_tissue <- ""
  if (nrow(critical_rows) > 0 && any(!is.na(critical_p95_values))) {
    highest_critical_tissue <- critical_rows$normal_tissue[which.max(critical_p95_values)]
  }

  worst_protein_rank <- NA_real_
  worst_protein_tissue <- ""
  if (nrow(critical_rows) > 0) {
    ranks <- vapply(critical_rows$protein_detection_level, protein_level_rank, numeric(1))
    if (any(ranks > 0)) {
      worst_protein_rank <- max(ranks)
      worst_protein_tissue <- critical_rows$normal_tissue[which.max(ranks)]
    }
  }

  missing_protein_data <- ifelse(nrow(critical_rows) == 0 || is.na(worst_protein_rank), "yes", "no")
  missing_cell_type_data <- ifelse(
    nrow(gene_tissues) == 0 || all(trimws(gene_tissues$cell_type_notes) == ""),
    "yes",
    "no"
  )

  has_detailed_immune_data <- "no"
  missing_immune_cell_expression_data <- "yes"

  known_safety_signal_values <- unique(trimws(gene_tissues$known_safety_signal))
  known_safety_signal_values <- known_safety_signal_values[known_safety_signal_values != ""]
  known_safety_signal_values <- known_safety_signal_values[!tolower(known_safety_signal_values) %in% c("none", "none_recorded", "na", "n/a")]
  known_safety_signal <- ifelse(length(known_safety_signal_values) == 0, "none_recorded", paste(known_safety_signal_values, collapse = ";"))

  known_tissue_penalty <- safe_max(known_penalties)
  if (is.na(known_tissue_penalty)) known_tissue_penalty <- 0

  ot_row <- ot_context_df[ot_context_df$approved_symbol == gene, , drop = FALSE]
  ot_annotation <- if (nrow(ot_row) > 0) ot_row$open_targets_safety_annotation[1] else "not_available"
  ot_flag <- if (nrow(ot_row) > 0) ot_row$open_targets_safety_flag[1] else "missing_open_targets_safety"
  ot_penalty <- if (nrow(ot_row) > 0) as_number(ot_row$open_targets_safety_penalty_0_1[1], default = 0) else 0

  rna_subscore <- rna_safety_score(highest_critical_rna_p95)
  protein_subscore <- ifelse(length(protein_scores[!is.na(protein_scores)]) > 0, min(protein_scores, na.rm = TRUE), NA_real_)

  combined_known_penalty <- max(c(known_tissue_penalty, ot_penalty), na.rm = TRUE)
  if (!is.finite(combined_known_penalty)) combined_known_penalty <- 0

  safety_score <- mean(c(rna_subscore, protein_subscore), na.rm = TRUE)
  if (!is.finite(safety_score)) safety_score <- NA_real_
  if (!is.na(safety_score)) safety_score <- clamp(safety_score - (0.25 * combined_known_penalty), 0, 1)

  liability_score <- ifelse(is.na(safety_score), NA_real_, 1 - safety_score)

  tissue_flags <- character()
  if (!is.na(highest_critical_rna_p95) && highest_critical_rna_p95 >= RNA_REVIEW_P95_TPM) {
    tissue_flags <- c(tissue_flags, "critical_tissue_high_rna")
  }
  if (!is.na(worst_protein_rank) && worst_protein_rank >= 3) {
    tissue_flags <- c(tissue_flags, "critical_tissue_protein_detected")
  }
  if (missing_protein_data == "yes") {
    tissue_flags <- c(tissue_flags, "missing_protein_data")
  }
  if (missing_cell_type_data == "yes") {
    tissue_flags <- c(tissue_flags, "missing_cell_type_detail")
  }
  if (missing_immune_cell_expression_data == "yes") {
    tissue_flags <- c(tissue_flags, "missing_immune_cell_expression_detail")
  }
  if (known_safety_signal != "none_recorded") {
    tissue_flags <- c(tissue_flags, "known_tissue_safety_signal")
  }
  if (!ot_flag %in% c("none", "none_recorded", "")) {
    tissue_flags <- c(tissue_flags, "open_targets_safety_warning")
  }

  safety_class <- if (is.na(safety_score)) {
    "missing"
  } else if (safety_score >= 0.75 && length(setdiff(tissue_flags, c("missing_cell_type_detail", "missing_immune_cell_expression_detail"))) == 0) {
    "low_observed_normal_tissue_risk"
  } else if (safety_score >= 0.45) {
    "moderate_or_review_required_normal_tissue_risk"
  } else {
    "high_normal_tissue_risk"
  }

  if (length(tissue_flags) == 0) tissue_flags <- "none" else tissue_flags <- paste(unique(tissue_flags), collapse = ";")

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    highest_expressing_normal_tissue = highest_normal_tissue,
    highest_normal_rna_median_tpm = fmt(highest_normal_rna_median),
    highest_normal_rna_p95_tpm = fmt(highest_normal_rna_p95),
    highest_critical_tissue = highest_critical_tissue,
    highest_critical_tissue_rna_median_tpm = fmt(highest_critical_rna_median),
    highest_critical_tissue_rna_p95_tpm = fmt(highest_critical_rna_p95),
    worst_critical_tissue_protein_detection_level = protein_rank_label(worst_protein_rank),
    worst_critical_tissue_protein_detection_tissue = worst_protein_tissue,
    rna_safety_subscore_0_1 = fmt(rna_subscore),
    protein_safety_subscore_0_1 = fmt(protein_subscore),
    normal_tissue_safety_score_0_1 = fmt(safety_score),
    normal_tissue_liability_score_0_1 = fmt(liability_score),
    known_tissue_safety_signal = known_safety_signal,
    known_tissue_safety_penalty_0_1 = fmt(known_tissue_penalty),
    open_targets_safety_annotation = ot_annotation,
    open_targets_safety_flag = ot_flag,
    open_targets_safety_penalty_0_1 = fmt(ot_penalty),
    missing_protein_data_flag = missing_protein_data,
    missing_cell_type_data_flag = missing_cell_type_data,
    missing_immune_cell_expression_data_flag = missing_immune_cell_expression_data,
    safety_class = safety_class,
    critical_tissue_flags = tissue_flags,
    stringsAsFactors = FALSE
  )

  if (nrow(critical_rows) > 0) {
    for (j in seq_len(nrow(critical_rows))) {
      critical_flag_rows[[length(critical_flag_rows) + 1]] <- data.frame(
        approved_symbol = gene,
        cancer_type = mapped_cancer,
        critical_tissue = critical_rows$normal_tissue[j],
        rna_median_tpm = critical_rows$rna_median_tpm[j],
        rna_p95_tpm = critical_rows$rna_p95_tpm[j],
        protein_detection_level = critical_rows$protein_detection_level[j],
        high_rna_p95_flag = critical_rows$high_rna_p95_flag[j],
        review_rna_p95_flag = critical_rows$review_rna_p95_flag[j],
        protein_detected_flag = critical_rows$protein_detected_flag[j],
        known_safety_signal = critical_rows$known_safety_signal[j],
        known_safety_penalty = critical_rows$known_safety_penalty[j],
        stringsAsFactors = FALSE
      )
    }
  }

  if (nrow(gene_tissues) > 0) {
    discrepancy_rows[[length(discrepancy_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      cancer_type = mapped_cancer,
      discrepancy_type = ifelse(
        !is.na(highest_critical_rna_p95) &&
          highest_critical_rna_p95 >= RNA_REVIEW_P95_TPM &&
          !is.na(worst_protein_rank) &&
          worst_protein_rank <= 1,
        "high_rna_low_or_absent_protein",
        ifelse(
          !is.na(highest_critical_rna_p95) &&
            highest_critical_rna_p95 < RNA_REVIEW_P95_TPM &&
            !is.na(worst_protein_rank) &&
            worst_protein_rank >= 3,
          "low_rna_detected_protein",
          "no_major_discrepancy_detected"
        )
      ),
      highest_critical_tissue = highest_critical_tissue,
      highest_critical_tissue_rna_p95_tpm = fmt(highest_critical_rna_p95),
      worst_critical_tissue_protein_detection_level = protein_rank_label(worst_protein_rank),
      worst_critical_tissue_protein_detection_tissue = worst_protein_tissue,
      stringsAsFactors = FALSE
    )
  }

  cell_type_rows[[length(cell_type_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    hpa_cell_type_information_available = ifelse(missing_cell_type_data == "yes", "no", "yes"),
    cell_type_notes = paste(unique(gene_tissues$cell_type_notes[trimws(gene_tissues$cell_type_notes) != ""]), collapse = " | "),
    cell_type_safety_flag = ifelse(missing_cell_type_data == "yes", "missing_cell_type_detail", "cell_type_notes_available"),
    stringsAsFactors = FALSE
  )

  immune_rows[[length(immune_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    hpa_immune_cell_expression_available = has_detailed_immune_data,
    immune_cell_expression_flag = ifelse(
      missing_immune_cell_expression_data == "yes",
      "missing_immune_cell_expression_detail",
      "available"
    ),
    immune_cell_expression_notes = "Dedicated immune-cell expression values were not present in the current safety input table.",
    stringsAsFactors = FALSE
  )

  add_feature(gene, "highest_normal_rna_p95_tpm", highest_normal_rna_p95, "TPM", NORMAL_TISSUE_PROTEIN_SAFETY, "normal_tissue_safety")
  add_feature(gene, "highest_critical_tissue_rna_p95_tpm", highest_critical_rna_p95, "TPM", NORMAL_TISSUE_PROTEIN_SAFETY, "critical_tissue_safety")
  add_feature(gene, "rna_safety_subscore_0_1", rna_subscore, "score", NORMAL_TISSUE_PROTEIN_SAFETY, "safety_bucket")
  add_feature(gene, "protein_safety_subscore_0_1", protein_subscore, "score", NORMAL_TISSUE_PROTEIN_SAFETY, "safety_bucket")
  add_feature(gene, "normal_tissue_safety_score_0_1", safety_score, "score", NORMAL_TISSUE_PROTEIN_SAFETY, "safety_bucket")
  add_feature(gene, "normal_tissue_liability_score_0_1", liability_score, "score", NORMAL_TISSUE_PROTEIN_SAFETY, "risk_penalty")
  add_feature(gene, "known_tissue_safety_penalty_0_1", known_tissue_penalty, "penalty", NORMAL_TISSUE_PROTEIN_SAFETY, "risk_penalty")
  add_feature(gene, "open_targets_safety_penalty_0_1", ot_penalty, "penalty", OPEN_TARGETS_SAFETY, "curated_warning_penalty_not_positive_score")
}

record_df <- if (length(record_rows) > 0) do.call(rbind, record_rows) else data.frame()
critical_flags_df <- if (length(critical_flag_rows) > 0) do.call(rbind, critical_flag_rows) else data.frame()
discrepancy_df <- if (length(discrepancy_rows) > 0) do.call(rbind, discrepancy_rows) else data.frame()
cell_type_df <- if (length(cell_type_rows) > 0) do.call(rbind, cell_type_rows) else data.frame()
immune_df <- if (length(immune_rows) > 0) do.call(rbind, immune_rows) else data.frame()
feature_df <- if (length(feature_rows) > 0) do.call(rbind, feature_rows) else data.frame()

# ---------------------------------------------------------------------
# Provenance and reports
# ---------------------------------------------------------------------

provenance <- data.frame(
  resource = c(
    "validated_targets",
    "cancer_dataset_mapping",
    "normal_tissue_protein_safety",
    "open_targets_safety_flags",
    "open_targets_annotation",
    "source_releases"
  ),
  path = c(
    VALIDATED_TARGETS,
    CANCER_MAPPING,
    NORMAL_TISSUE_PROTEIN_SAFETY,
    OPEN_TARGETS_SAFETY,
    OPEN_TARGETS_ANNOTATION,
    SOURCE_RELEASES
  ),
  role = c(
    "target universe",
    "critical-tissue context",
    "normal tissue RNA, HPA protein-detection and tissue-level safety signals",
    "curated Open Targets warning and penalty source",
    "fallback Open Targets target safety annotations",
    "source version and access metadata"
  ),
  version_or_access = c(
    source_version_lookup(source_releases, c("HGNC")),
    source_version_lookup(source_releases, c("Cancer")),
    source_version_lookup(source_releases, c("GTEx", "HPA")),
    source_version_lookup(source_releases, c("Open Targets")),
    source_version_lookup(source_releases, c("Open Targets")),
    source_version_lookup(source_releases, c("Source", "Release"))
  ),
  scoring_rule = c(
    "Use approved target symbols.",
    "Evaluate at least mapped or default critical tissues.",
    "Low normal RNA and absent/low critical-tissue protein are favourable; high critical-tissue RNA/protein creates flags.",
    "Use Open Targets safety only as warning/penalty evidence.",
    "Use as fallback when safety-specific table is unavailable.",
    "Record versions, access dates and refresh policy."
  ),
  stringsAsFactors = FALSE
)

adapter_notes <- paste0(
  "# Normal-tissue and protein safety adapter\n\n",
  "This node evaluates normal-tissue RNA and protein evidence for target safety.\n\n",
  "- Critical tissues are taken from the cancer mapping, with a default critical-tissue panel if unavailable.\n",
  "- RNA safety uses the highest critical-tissue RNA p95 value.\n",
  "- Protein safety uses the worst critical-tissue HPA protein-detection level.\n",
  "- Open Targets safety annotations are curated warnings and penalties, not positive target-validity scores.\n",
  "- Missing protein, cell-type and immune-cell detail is recorded as explicit flags.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

write_tsv(record_df, OUT_RECORD)
write_tsv(feature_df, OUT_FEATURE_VALUES)
write_tsv(tissue_df, OUT_TISSUE_VALUES)
write_tsv(critical_flags_df, OUT_CRITICAL_FLAGS)
write_tsv(discrepancy_df, OUT_RNA_PROTEIN_DISCREPANCIES)
write_tsv(cell_type_df, OUT_CELL_TYPE_CONTEXT)
write_tsv(immune_df, OUT_IMMUNE_CONTEXT)
write_tsv(ot_context_df, OUT_OPEN_TARGETS_SAFETY)
write_tsv(provenance, OUT_PROVENANCE)

write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

status <- status_from_issues()

summary <- list(
  status = status,
  target_count = length(target_genes),
  cancer_type = mapped_cancer,
  evaluated_critical_tissues = critical_tissues,
  targets_with_normal_tissue_data = if (nrow(record_df) > 0) sum(record_df$highest_normal_rna_p95_tpm != "") else 0,
  targets_with_critical_tissue_data = if (nrow(record_df) > 0) sum(record_df$highest_critical_tissue_rna_p95_tpm != "") else 0,
  targets_with_missing_protein_data = if (nrow(record_df) > 0) sum(record_df$missing_protein_data_flag == "yes") else 0,
  targets_with_known_toxicity_or_safety_warning = if (nrow(record_df) > 0) sum(record_df$known_tissue_safety_signal != "none_recorded" | !record_df$open_targets_safety_flag %in% c("none", "none_recorded", "")) else 0,
  targets_with_high_normal_tissue_risk = if (nrow(record_df) > 0) sum(record_df$safety_class == "high_normal_tissue_risk") else 0,
  warning_count = if (nrow(issues) > 0) sum(issues$severity == "WARNING") else 0,
  error_count = if (nrow(issues) > 0) sum(issues$severity == "ERROR") else 0,
  outputs = list(
    record = OUT_RECORD,
    feature_values = OUT_FEATURE_VALUES,
    tissue_values = OUT_TISSUE_VALUES,
    critical_tissue_flags = OUT_CRITICAL_FLAGS,
    rna_protein_discrepancies = OUT_RNA_PROTEIN_DISCREPANCIES,
    cell_type_context = OUT_CELL_TYPE_CONTEXT,
    immune_context = OUT_IMMUNE_CONTEXT,
    open_targets_safety_context = OUT_OPEN_TARGETS_SAFETY,
    provenance = OUT_PROVENANCE,
    report = OUT_REPORT
  )
)

jsonlite::write_json(summary, OUT_SUMMARY, pretty = TRUE, auto_unbox = TRUE)

top_rows <- record_df
if (nrow(top_rows) > 20) top_rows <- top_rows[seq_len(20), , drop = FALSE]

table_rows <- ""
if (nrow(top_rows) > 0) {
  table_rows <- paste(
    apply(top_rows, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["approved_symbol"]]), "</td>",
        "<td>", html_escape(row[["highest_critical_tissue"]]), "</td>",
        "<td>", html_escape(row[["highest_critical_tissue_rna_p95_tpm"]]), "</td>",
        "<td>", html_escape(row[["worst_critical_tissue_protein_detection_level"]]), "</td>",
        "<td>", html_escape(row[["rna_safety_subscore_0_1"]]), "</td>",
        "<td>", html_escape(row[["protein_safety_subscore_0_1"]]), "</td>",
        "<td>", html_escape(row[["normal_tissue_safety_score_0_1"]]), "</td>",
        "<td>", html_escape(row[["open_targets_safety_flag"]]), "</td>",
        "<td>", html_escape(row[["critical_tissue_flags"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows <- ""
if (nrow(issues) > 0) {
  issue_rows <- paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["source"]]), "</td>",
        "<td>", html_escape(row[["item"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["recommendation"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  issue_rows <- "<tr><td colspan=\"5\">No issues found.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Normal tissue and protein safety</title></head><body>\n",
  "<h1>Normal tissue and protein safety</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Cancer context: <code>", html_escape(mapped_cancer), "</code></p>\n",
  "<h2>Processing Rule</h2>\n",
  "<p>Normal-tissue RNA, HPA protein detection and Open Targets safety annotations are used to produce safety flags and penalties. Open Targets safety is a curated warning source, not a positive score.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Targets: <code>", length(target_genes), "</code></li>",
  "<li>Targets with critical-tissue data: <code>", summary$targets_with_critical_tissue_data, "</code></li>",
  "<li>Targets with missing protein data: <code>", summary$targets_with_missing_protein_data, "</code></li>",
  "<li>Targets with safety warnings: <code>", summary$targets_with_known_toxicity_or_safety_warning, "</code></li>",
  "<li>Warnings: <code>", summary$warning_count, "</code></li>",
  "<li>Errors: <code>", summary$error_count, "</code></li>",
  "</ul>\n",
  "<h2>Target Safety Features</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th><th>Highest critical tissue</th><th>Critical p95 RNA TPM</th>",
  "<th>Worst critical protein level</th><th>RNA safety</th><th>Protein safety</th>",
  "<th>Combined safety</th><th>Open Targets flag</th><th>Critical tissue flags</th>",
  "</tr>\n",
  table_rows,
  "\n</table>\n",
  "<h2>Issues</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Severity</th><th>Source</th><th>Item</th><th>Issue</th><th>Recommendation</th></tr>\n",
  issue_rows,
  "\n</table>\n",
  "<h2>Output Files</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/normal_tissue_and_protein_safety_record.tsv\">normal_tissue_and_protein_safety_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/normal_tissue_and_protein_safety_feature_values.tsv\">normal_tissue_and_protein_safety_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/normal_tissue_expression_and_protein_by_tissue.tsv\">normal_tissue_expression_and_protein_by_tissue.tsv</a></li>\n",
  "<li><a href=\"../data/processed/critical_tissue_safety_flags.tsv\">critical_tissue_safety_flags.tsv</a></li>\n",
  "<li><a href=\"../data/processed/rna_protein_discrepancies.tsv\">rna_protein_discrepancies.tsv</a></li>\n",
  "<li><a href=\"../data/processed/hpa_cell_type_context.tsv\">hpa_cell_type_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/hpa_immune_cell_expression_context.tsv\">hpa_immune_cell_expression_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_safety_warning_context.tsv\">open_targets_safety_warning_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/normal_tissue_and_protein_safety_provenance.tsv\">normal_tissue_and_protein_safety_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/normal_tissue_and_protein_safety_summary.json\">normal_tissue_and_protein_safety_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("Normal-tissue and protein safety analysis complete.")
message("Status: ", status)
message("Targets: ", length(target_genes))
message("Targets with critical-tissue data: ", summary$targets_with_critical_tissue_data)
message("Targets with missing protein data: ", summary$targets_with_missing_protein_data)
message("Targets with safety warnings: ", summary$targets_with_known_toxicity_or_safety_warning)
message("Warnings: ", summary$warning_count)
message("Errors: ", summary$error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Normal-tissue and protein safety analysis failed. See ", OUT_ISSUES, call. = FALSE)
}