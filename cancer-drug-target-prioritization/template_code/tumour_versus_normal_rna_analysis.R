#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("src/expression", recursive = TRUE, showWarnings = FALSE)

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
TUMOUR_NORMAL_RNA <- "data/cached/expression/tumor_normal_rna.tsv"
NORMAL_TISSUE_RNA <- "data/cached/expression/normal_tissue_protein_safety.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_RECORD <- "data/processed/tumour_vs_normal_rna_record.tsv"
OUT_FEATURE_VALUES <- "data/processed/tumour_vs_normal_rna_feature_values.tsv"
OUT_RAW_VALUES <- "data/processed/tumour_vs_normal_rna_raw_values.tsv"
OUT_GTEX_DISTRIBUTION <- "data/processed/gtex_normal_expression_distribution.tsv"
OUT_PROVENANCE <- "data/processed/tumour_vs_normal_rna_provenance.tsv"
OUT_ISSUES <- "data/processed/tumour_vs_normal_rna_issues.csv"
OUT_SUMMARY <- "data/processed/tumour_vs_normal_rna_summary.json"
OUT_REPORT <- "outputs/tumour_vs_normal_rna_analysis_report.html"
OUT_ADAPTER_NOTES <- "src/expression/tumour_vs_normal_rna_adapter_notes.md"

PSEUDOCOUNT <- 0.1
EXPRESSION_THRESHOLD_TPM <- 1.0
HIGH_CRITICAL_NORMAL_P95_TPM <- 10.0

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

as_number <- function(x) {
  if (length(x) == 0 || is.na(x) || trimws(as.character(x)) == "") return(NA_real_)
  value <- suppressWarnings(as.numeric(x))
  if (is.nan(value)) return(NA_real_)
  value
}

fmt <- function(x, digits = 5) {
  if (length(x) == 0 || is.na(x) || is.infinite(x)) return("")
  as.character(round(as.numeric(x), digits))
}

norm_key <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

split_terms <- function(x) {
  if (length(x) == 0 || is.na(x) || trimws(as.character(x)) == "") return(character())
  parts <- unlist(strsplit(as.character(x), "[;,|]"))
  parts <- trimws(parts)
  parts[parts != ""]
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

log2_ratio <- function(numerator, denominator, pseudocount = PSEUDOCOUNT) {
  if (is.na(numerator) || is.na(denominator)) return(NA_real_)
  log2((numerator + pseudocount) / (denominator + pseudocount))
}

is_harmonized_source <- function(source_label) {
  source_label <- tolower(trimws(as.character(source_label)))
  if (source_label == "") return(FALSE)
  if (grepl("unharmonized|independent|raw_tcga_gtex|separately_processed", source_label)) {
    return(FALSE)
  }
  TRUE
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

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE, source = "VALIDATED_TARGETS")
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE, source = "CANCER_MAPPING")
tumour_normal <- read_table_file(TUMOUR_NORMAL_RNA, required = TRUE, source = "TUMOUR_NORMAL_RNA")
normal_rna <- read_table_file(NORMAL_TISSUE_RNA, required = FALSE, source = "NORMAL_TISSUE_RNA")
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
gtex_normal_tissues <- split_terms(pick_value(mapping, c("gtex_normal_tissues", "normal_comparison"), ""))
critical_tissues <- split_terms(pick_value(mapping, c("critical_tissues"), ""))

if (mapped_cancer == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "Mapped cancer name was not available.")
}

if (length(critical_tissues) == 0) {
  add_issue("WARNING", "CANCER_MAPPING", CANCER_MAPPING, "No critical tissues were listed for this cancer context.")
}

tn_gene_col <- pick_col(tumour_normal, c("gene", "approved_symbol", "approved_hgnc_symbol", "gene_symbol"))
tn_cancer_col <- pick_col(tumour_normal, c("cancer_type", "normalized_cancer_name", "disease_label"))
tn_harmonized_col <- pick_col(tumour_normal, c("harmonized_compendium", "compendium", "processing_compendium"))

required_tn_cols <- c(
  "tumor_median_tpm",
  "tumor_lowest_quartile_tpm",
  "matched_normal_median_tpm",
  "matched_normal_p95_tpm"
)

missing_tn_cols <- setdiff(required_tn_cols, names(tumour_normal))
if (length(missing_tn_cols) > 0) {
  add_issue(
    "ERROR",
    "TUMOUR_NORMAL_RNA",
    TUMOUR_NORMAL_RNA,
    paste("Tumour-normal RNA table missing required columns:", paste(missing_tn_cols, collapse = ", "))
  )
}

if (is.na(tn_gene_col)) {
  add_issue("ERROR", "TUMOUR_NORMAL_RNA", TUMOUR_NORMAL_RNA, "Tumour-normal RNA table must contain a gene column.")
}

if (is.na(tn_harmonized_col)) {
  add_issue(
    "ERROR",
    "TUMOUR_NORMAL_RNA",
    TUMOUR_NORMAL_RNA,
    "Tumour-normal direct comparisons require a harmonized_compendium column."
  )
}

normal_gene_col <- pick_col(normal_rna, c("gene", "approved_symbol", "approved_hgnc_symbol", "gene_symbol"))
normal_tissue_col <- pick_col(normal_rna, c("normal_tissue", "tissue", "gtex_tissue"))
normal_median_col <- pick_col(normal_rna, c("rna_median_tpm", "gtex_median_tpm", "normal_median_tpm"))
normal_p95_col <- pick_col(normal_rna, c("rna_p95_tpm", "gtex_p95_tpm", "normal_p95_tpm"))
normal_critical_col <- pick_col(normal_rna, c("critical_tissue", "is_critical_tissue"))

if (nrow(normal_rna) > 0) {
  if (is.na(normal_gene_col) || is.na(normal_tissue_col) || is.na(normal_median_col) || is.na(normal_p95_col)) {
    add_issue(
      "WARNING",
      "NORMAL_TISSUE_RNA",
      NORMAL_TISSUE_RNA,
      "Normal tissue RNA table should contain gene, normal_tissue, rna_median_tpm and rna_p95_tpm."
    )
  }
}

tumour_normal_by_gene <- list()

if (nrow(tumour_normal) > 0 && !is.na(tn_gene_col)) {
  for (gene in target_genes) {
    gene_rows <- tumour_normal[trimws(tumour_normal[[tn_gene_col]]) == gene, , drop = FALSE]

    if (nrow(gene_rows) > 0 && !is.na(tn_cancer_col) && mapped_cancer != "") {
      exact_rows <- gene_rows[norm_key(gene_rows[[tn_cancer_col]]) == norm_key(mapped_cancer), , drop = FALSE]
      if (nrow(exact_rows) > 0) gene_rows <- exact_rows
    }

    if (nrow(gene_rows) > 1) {
      add_issue(
        "WARNING",
        "TUMOUR_NORMAL_RNA",
        gene,
        "Multiple tumour-normal RNA rows matched this gene and cancer. The first matching row was used."
      )
    }

    if (nrow(gene_rows) > 0) {
      tumour_normal_by_gene[[gene]] <- gene_rows[1, , drop = FALSE]
    }
  }
}

normal_distribution_rows <- list()

if (
  nrow(normal_rna) > 0 &&
    !is.na(normal_gene_col) &&
    !is.na(normal_tissue_col) &&
    !is.na(normal_median_col) &&
    !is.na(normal_p95_col)
) {
  for (i in seq_len(nrow(normal_rna))) {
    gene <- trimws(as.character(normal_rna[[normal_gene_col]][i]))
    tissue <- trimws(as.character(normal_rna[[normal_tissue_col]][i]))

    if (!gene %in% target_genes) next

    tissue_key <- norm_key(tissue)
    mapped_normal <- tissue_key %in% norm_key(gtex_normal_tissues)
    critical_by_mapping <- tissue_key %in% norm_key(critical_tissues)

    critical_by_table <- FALSE
    if (!is.na(normal_critical_col)) {
      critical_by_table <- tolower(trimws(as.character(normal_rna[[normal_critical_col]][i]))) %in% c("yes", "true", "1")
    }

    normal_distribution_rows[[length(normal_distribution_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      normal_tissue = tissue,
      rna_median_tpm = fmt(as_number(normal_rna[[normal_median_col]][i])),
      rna_p95_tpm = fmt(as_number(normal_rna[[normal_p95_col]][i])),
      mapped_normal_tissue = ifelse(mapped_normal, "yes", "no"),
      critical_tissue = ifelse(critical_by_mapping || critical_by_table, "yes", "no"),
      source_role = "independent_normal_tissue_distribution",
      stringsAsFactors = FALSE
    )
  }
}

gtex_distribution <- if (length(normal_distribution_rows) > 0) {
  do.call(rbind, normal_distribution_rows)
} else {
  data.frame(
    approved_symbol = character(),
    normal_tissue = character(),
    rna_median_tpm = character(),
    rna_p95_tpm = character(),
    mapped_normal_tissue = character(),
    critical_tissue = character(),
    source_role = character(),
    stringsAsFactors = FALSE
  )
}

record_rows <- list()
raw_rows <- list()
feature_rows <- list()

add_feature <- function(gene, cancer_type, feature_name, value, unit, source_type, source_table, scoring_use, note = "") {
  feature_rows[[length(feature_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    cancer_type = cancer_type,
    evidence_domain = "tumour_vs_normal_rna",
    feature_name = feature_name,
    feature_value = fmt(value),
    feature_unit = unit,
    source_type = source_type,
    source_table = source_table,
    scoring_use = scoring_use,
    processing_note = note,
    stringsAsFactors = FALSE
  )
}

for (gene in target_genes) {
  tn_row <- tumour_normal_by_gene[[gene]]
  has_tn <- !is.null(tn_row)

  gene_normal <- gtex_distribution[gtex_distribution$approved_symbol == gene, , drop = FALSE]
  mapped_normal_rows <- gene_normal[gene_normal$mapped_normal_tissue == "yes", , drop = FALSE]
  critical_normal_rows <- gene_normal[gene_normal$critical_tissue == "yes", , drop = FALSE]

  cancer_type <- mapped_cancer
  evidence_status <- "available"
  review_flags <- character()

  if (!has_tn) {
    evidence_status <- "missing_tumour_normal"
    review_flags <- c(review_flags, "missing_harmonized_tumour_normal_row")
    add_issue("WARNING", "TUMOUR_NORMAL_RNA", gene, "No harmonized tumour-normal RNA row found for this target.")
  }

  compendium <- if (has_tn) pick_value(tn_row, c("harmonized_compendium", "compendium", "processing_compendium"), "") else ""
  direct_comparison_allowed <- ifelse(is_harmonized_source(compendium), "yes", "no")

  if (has_tn && direct_comparison_allowed == "no") {
    add_issue(
      "ERROR",
      "TUMOUR_NORMAL_RNA",
      gene,
      "Direct tumour-normal comparison source is missing or appears unharmonized.",
      "Use a harmonized compendium such as a jointly processed TCGA/TARGET/GTEx RNA-seq compendium."
    )
    review_flags <- c(review_flags, "direct_comparison_source_not_harmonized")
  }

  tumour_median <- if (has_tn) as_number(pick_value(tn_row, c("tumor_median_tpm", "tumour_median_tpm"), "")) else NA_real_
  tumour_q25 <- if (has_tn) as_number(pick_value(tn_row, c("tumor_lowest_quartile_tpm", "tumour_lowest_quartile_tpm", "tumor_q25_tpm"), "")) else NA_real_
  matched_normal_median <- if (has_tn) as_number(pick_value(tn_row, c("matched_normal_median_tpm"), "")) else NA_real_
  matched_normal_p95 <- if (has_tn) as_number(pick_value(tn_row, c("matched_normal_p95_tpm"), "")) else NA_real_
  tumour_fraction_ge_1 <- if (has_tn) as_number(pick_value(tn_row, c("tumor_expression_fraction_tpm_ge_1", "tumour_expression_fraction_tpm_ge_1"), "")) else NA_real_

  pct_above_critical <- NA_real_
  pct_method <- "not_available"

  pct_raw <- if (has_tn) {
    pick_value(
      tn_row,
      c(
        "percent_tumors_exceeding_critical_normal_p95",
        "percent_tumours_exceeding_critical_normal_p95",
        "percentage_tumors_exceeding_critical_normal_p95",
        "percentage_tumours_exceeding_critical_normal_p95",
        "tumor_fraction_above_critical_normal_p95",
        "tumour_fraction_above_critical_normal_p95"
      ),
      ""
    )
  } else {
    ""
  }

  if (pct_raw != "") {
    pct_value <- as_number(pct_raw)
    if (!is.na(pct_value)) {
      pct_above_critical <- ifelse(pct_value <= 1, pct_value * 100, pct_value)
      pct_method <- "precomputed_from_tumour_sample_distribution"
    }
  } else if (has_tn) {
    add_issue(
      "WARNING",
      "TUMOUR_NORMAL_RNA",
      gene,
      "Percentage of tumours exceeding critical-normal 95th percentile was not available.",
      "Provide a per-sample tumour-expression table or a precomputed percent_tumours_exceeding_critical_normal_p95 column."
    )
    review_flags <- c(review_flags, "missing_percent_tumours_above_critical_normal_p95")
  }

  mapped_normal_median <- NA_real_
  mapped_normal_p95 <- NA_real_
  mapped_normal_tissue_label <- ""

  if (nrow(mapped_normal_rows) > 0) {
    mapped_normal_median <- safe_median(mapped_normal_rows$rna_median_tpm)
    mapped_normal_p95 <- safe_max(mapped_normal_rows$rna_p95_tpm)
    mapped_normal_tissue_label <- paste(unique(mapped_normal_rows$normal_tissue), collapse = ";")
  }

  critical_normal_median <- NA_real_
  critical_normal_p95 <- NA_real_
  highest_critical_tissue <- ""

  if (nrow(critical_normal_rows) > 0) {
    critical_p95s <- suppressWarnings(as.numeric(critical_normal_rows$rna_p95_tpm))
    critical_medians <- suppressWarnings(as.numeric(critical_normal_rows$rna_median_tpm))

    if (any(!is.na(critical_p95s))) {
      idx <- which.max(critical_p95s)
      critical_normal_p95 <- critical_p95s[idx]
      critical_normal_median <- critical_medians[idx]
      highest_critical_tissue <- critical_normal_rows$normal_tissue[idx]
    }
  }

  fallback_critical_p95 <- if (has_tn) {
    as_number(pick_value(tn_row, c("gtex_highest_critical_normal_p95_tpm", "highest_critical_normal_p95_tpm"), ""))
  } else {
    NA_real_
  }

  fallback_critical_tissue <- if (has_tn) {
    pick_value(tn_row, c("highest_critical_normal_tissue"), "")
  } else {
    ""
  }

  if (is.na(critical_normal_p95) && !is.na(fallback_critical_p95)) {
    critical_normal_p95 <- fallback_critical_p95
    highest_critical_tissue <- fallback_critical_tissue
    review_flags <- c(review_flags, "critical_normal_p95_from_harmonized_summary_fallback")
  }

  tumour_to_matched_log2fc <- log2_ratio(tumour_median, matched_normal_median)
  tumour_to_matched_p95_log2fc <- log2_ratio(tumour_median, matched_normal_p95)
  tumour_to_critical_log2fc <- log2_ratio(tumour_median, critical_normal_p95)
  tumour_q25_to_critical_log2fc <- log2_ratio(tumour_q25, critical_normal_p95)

  if (is.na(tumour_median)) review_flags <- c(review_flags, "missing_tumour_median_expression")
  if (is.na(matched_normal_median)) review_flags <- c(review_flags, "missing_matched_normal_median")
  if (is.na(critical_normal_p95)) review_flags <- c(review_flags, "missing_critical_normal_p95")
  if (!is.na(tumour_median) && tumour_median < EXPRESSION_THRESHOLD_TPM) review_flags <- c(review_flags, "low_tumour_expression")
  if (!is.na(critical_normal_p95) && critical_normal_p95 >= HIGH_CRITICAL_NORMAL_P95_TPM) review_flags <- c(review_flags, "high_critical_normal_expression")
  if (!is.na(tumour_to_matched_log2fc) && tumour_to_matched_log2fc < 0) review_flags <- c(review_flags, "matched_normal_higher_than_tumour")
  if (!is.na(tumour_to_critical_log2fc) && tumour_to_critical_log2fc < 0) review_flags <- c(review_flags, "critical_normal_higher_than_tumour")

  evidence_quality <- "high"
  if (!has_tn || direct_comparison_allowed == "no") {
    evidence_quality <- "missing"
  } else if (is.na(pct_above_critical) || is.na(critical_normal_p95)) {
    evidence_quality <- "medium"
  } else if (length(review_flags) > 0) {
    evidence_quality <- "medium"
  }

  review_flags_text <- if (length(review_flags) == 0) "none" else paste(unique(review_flags), collapse = ";")

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = cancer_type,
    evidence_status = evidence_status,
    direct_comparison_allowed = direct_comparison_allowed,
    harmonized_compendium = compendium,
    tumour_median_tpm = fmt(tumour_median),
    tumour_lowest_quartile_tpm = fmt(tumour_q25),
    matched_normal_median_tpm = fmt(matched_normal_median),
    matched_normal_p95_tpm = fmt(matched_normal_p95),
    gtex_mapped_normal_tissues = mapped_normal_tissue_label,
    gtex_mapped_normal_median_tpm = fmt(mapped_normal_median),
    gtex_mapped_normal_p95_tpm = fmt(mapped_normal_p95),
    highest_critical_normal_tissue = highest_critical_tissue,
    gtex_highest_critical_normal_median_tpm = fmt(critical_normal_median),
    gtex_highest_critical_normal_p95_tpm = fmt(critical_normal_p95),
    tumour_to_matched_normal_log2fc = fmt(tumour_to_matched_log2fc),
    tumour_to_matched_normal_p95_log2fc = fmt(tumour_to_matched_p95_log2fc),
    tumour_to_highest_critical_normal_log2fc = fmt(tumour_to_critical_log2fc),
    tumour_lowest_quartile_to_highest_critical_normal_log2fc = fmt(tumour_q25_to_critical_log2fc),
    percent_tumours_exceeding_critical_normal_p95 = fmt(pct_above_critical),
    percent_tumours_exceeding_critical_normal_p95_method = pct_method,
    tumour_expression_fraction_tpm_ge_1 = fmt(tumour_fraction_ge_1),
    evidence_quality = evidence_quality,
    review_flags = review_flags_text,
    stringsAsFactors = FALSE
  )

  raw_rows[[length(raw_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = cancer_type,
    source_table = TUMOUR_NORMAL_RNA,
    normal_distribution_source_table = NORMAL_TISSUE_RNA,
    harmonized_compendium = compendium,
    tumour_median_tpm_raw = fmt(tumour_median),
    tumour_lowest_quartile_tpm_raw = fmt(tumour_q25),
    matched_normal_median_tpm_raw = fmt(matched_normal_median),
    matched_normal_p95_tpm_raw = fmt(matched_normal_p95),
    gtex_highest_critical_normal_p95_tpm_raw = fmt(critical_normal_p95),
    percent_tumours_exceeding_critical_normal_p95_raw = fmt(pct_above_critical),
    stringsAsFactors = FALSE
  )

  add_feature(gene, cancer_type, "tumour_median_tpm", tumour_median, "TPM", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "patient_expression")
  add_feature(gene, cancer_type, "tumour_lowest_quartile_tpm", tumour_q25, "TPM", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "patient_expression")
  add_feature(gene, cancer_type, "matched_normal_median_tpm", matched_normal_median, "TPM", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "normal_expression")
  add_feature(gene, cancer_type, "matched_normal_p95_tpm", matched_normal_p95, "TPM", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "normal_expression")
  add_feature(gene, cancer_type, "gtex_mapped_normal_median_tpm", mapped_normal_median, "TPM", "independent_normal_distribution", NORMAL_TISSUE_RNA, "normal_expression")
  add_feature(gene, cancer_type, "gtex_mapped_normal_p95_tpm", mapped_normal_p95, "TPM", "independent_normal_distribution", NORMAL_TISSUE_RNA, "normal_expression")
  add_feature(gene, cancer_type, "gtex_highest_critical_normal_p95_tpm", critical_normal_p95, "TPM", "independent_normal_distribution", NORMAL_TISSUE_RNA, "safety_expression")
  add_feature(gene, cancer_type, "tumour_to_matched_normal_log2fc", tumour_to_matched_log2fc, "log2 fold change", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "tumour_selectivity")
  add_feature(gene, cancer_type, "tumour_to_highest_critical_normal_log2fc", tumour_to_critical_log2fc, "log2 fold change", "harmonized_direct_comparison_plus_independent_normal_distribution", paste(TUMOUR_NORMAL_RNA, NORMAL_TISSUE_RNA, sep = ";"), "critical_tissue_selectivity")
  add_feature(gene, cancer_type, "percent_tumours_exceeding_critical_normal_p95", pct_above_critical, "percent", "tumour_expression_distribution", TUMOUR_NORMAL_RNA, "patient_prevalence")
  add_feature(gene, cancer_type, "tumour_expression_fraction_tpm_ge_1", tumour_fraction_ge_1, "fraction", "harmonized_direct_comparison", TUMOUR_NORMAL_RNA, "patient_expression")
}

record_df <- if (length(record_rows) > 0) do.call(rbind, record_rows) else data.frame()
raw_df <- if (length(raw_rows) > 0) do.call(rbind, raw_rows) else data.frame()
feature_df <- if (length(feature_rows) > 0) do.call(rbind, feature_rows) else data.frame()

provenance <- data.frame(
  resource = c(
    "validated_targets",
    "cancer_dataset_mapping",
    "harmonized_tumour_normal_rna",
    "independent_normal_tissue_rna",
    "source_releases"
  ),
  path = c(
    VALIDATED_TARGETS,
    CANCER_MAPPING,
    TUMOUR_NORMAL_RNA,
    NORMAL_TISSUE_RNA,
    SOURCE_RELEASES
  ),
  role = c(
    "target universe",
    "cancer and tissue context",
    "direct tumour-normal comparison",
    "GTEx-style normal tissue distribution",
    "source version and access metadata"
  ),
  version_or_access = c(
    source_version_lookup(source_releases, c("HGNC")),
    source_version_lookup(source_releases, c("Cancer")),
    source_version_lookup(source_releases, c("UCSC", "RNA", "TCGA", "Compendium")),
    source_version_lookup(source_releases, c("GTEx", "HPA")),
    source_version_lookup(source_releases, c("Source", "Release"))
  ),
  processing_rule = c(
    "Use approved target symbols.",
    "Use reviewed cancer mapping, GTEx normal tissues and critical tissues.",
    "Use only harmonized compendium values for direct tumour-normal fold changes.",
    "Use independent normal-tissue distributions for critical-normal context, not direct TCGA-vs-GTEx comparison.",
    "Record data versions, access dates and refresh policy."
  ),
  stringsAsFactors = FALSE
)

adapter_notes <- paste0(
  "# Tumour-versus-normal RNA adapter\n\n",
  "This node separates direct tumour-normal comparison from independent normal-tissue distribution lookup.\n\n",
  "- Direct tumour-versus-normal fold changes require a harmonized compendium column.\n",
  "- GTEx-style normal tissue values are used for normal tissue and critical tissue context.\n",
  "- Independently processed TCGA and GTEx matrices are not directly compared as if they were one expression matrix.\n",
  "- Raw values, derived fold changes, warnings and provenance are written under data/processed and outputs.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

write_tsv(record_df, OUT_RECORD)
write_tsv(feature_df, OUT_FEATURE_VALUES)
write_tsv(raw_df, OUT_RAW_VALUES)
write_tsv(gtex_distribution, OUT_GTEX_DISTRIBUTION)
write_tsv(provenance, OUT_PROVENANCE)
write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

status <- status_from_issues()

summary <- list(
  status = status,
  target_count = length(target_genes),
  cancer_type = mapped_cancer,
  targets_with_harmonized_tumour_normal_rna = if (nrow(record_df) > 0) sum(record_df$evidence_status == "available") else 0,
  targets_with_direct_comparison_allowed = if (nrow(record_df) > 0) sum(record_df$direct_comparison_allowed == "yes") else 0,
  targets_with_gtex_normal_distribution = length(unique(gtex_distribution$approved_symbol)),
  targets_with_critical_normal_p95 = if (nrow(record_df) > 0) sum(record_df$gtex_highest_critical_normal_p95_tpm != "") else 0,
  targets_with_percent_tumours_above_critical_normal_p95 = if (nrow(record_df) > 0) sum(record_df$percent_tumours_exceeding_critical_normal_p95 != "") else 0,
  warning_count = if (nrow(issues) > 0) sum(issues$severity == "WARNING") else 0,
  error_count = if (nrow(issues) > 0) sum(issues$severity == "ERROR") else 0,
  outputs = list(
    record = OUT_RECORD,
    feature_values = OUT_FEATURE_VALUES,
    raw_values = OUT_RAW_VALUES,
    gtex_normal_expression_distribution = OUT_GTEX_DISTRIBUTION,
    provenance = OUT_PROVENANCE,
    issues = OUT_ISSUES,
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
        "<td>", html_escape(row[["tumour_median_tpm"]]), "</td>",
        "<td>", html_escape(row[["matched_normal_median_tpm"]]), "</td>",
        "<td>", html_escape(row[["gtex_highest_critical_normal_p95_tpm"]]), "</td>",
        "<td>", html_escape(row[["tumour_to_matched_normal_log2fc"]]), "</td>",
        "<td>", html_escape(row[["tumour_to_highest_critical_normal_log2fc"]]), "</td>",
        "<td>", html_escape(row[["percent_tumours_exceeding_critical_normal_p95"]]), "</td>",
        "<td>", html_escape(row[["evidence_quality"]]), "</td>",
        "<td>", html_escape(row[["review_flags"]]), "</td>",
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
  "<html><head><meta charset=\"utf-8\"><title>Tumour-versus-normal RNA analysis</title></head><body>\n",
  "<h1>Tumour-versus-normal RNA analysis</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Cancer context: <code>", html_escape(mapped_cancer), "</code></p>\n",
  "<h2>Processing Rule</h2>\n",
  "<p>Direct tumour-normal fold changes are calculated only from a harmonized tumour/normal compendium. Independent normal-tissue expression values are used for GTEx-style normal and critical-tissue context.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Targets: <code>", length(target_genes), "</code></li>",
  "<li>Targets with direct comparison allowed: <code>", summary$targets_with_direct_comparison_allowed, "</code></li>",
  "<li>Targets with critical-normal p95: <code>", summary$targets_with_critical_normal_p95, "</code></li>",
  "<li>Warnings: <code>", summary$warning_count, "</code></li>",
  "<li>Errors: <code>", summary$error_count, "</code></li>",
  "</ul>\n",
  "<h2>Target RNA Features</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th><th>Tumour median TPM</th><th>Matched-normal median TPM</th>",
  "<th>Highest critical-normal p95 TPM</th><th>Tumour/matched log2FC</th>",
  "<th>Tumour/critical log2FC</th><th>% tumours above critical p95</th>",
  "<th>Evidence quality</th><th>Review flags</th>",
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
  "<li><a href=\"../data/processed/tumour_vs_normal_rna_record.tsv\">tumour_vs_normal_rna_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tumour_vs_normal_rna_feature_values.tsv\">tumour_vs_normal_rna_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tumour_vs_normal_rna_raw_values.tsv\">tumour_vs_normal_rna_raw_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/gtex_normal_expression_distribution.tsv\">gtex_normal_expression_distribution.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tumour_vs_normal_rna_provenance.tsv\">tumour_vs_normal_rna_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tumour_vs_normal_rna_summary.json\">tumour_vs_normal_rna_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("Tumour-versus-normal RNA analysis complete.")
message("Status: ", status)
message("Targets: ", length(target_genes))
message("Direct comparison allowed: ", summary$targets_with_direct_comparison_allowed)
message("Targets with critical-normal p95: ", summary$targets_with_critical_normal_p95)
message("Warnings: ", summary$warning_count)
message("Errors: ", summary$error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Tumour-versus-normal RNA analysis failed. See ", OUT_ISSUES, call. = FALSE)
}