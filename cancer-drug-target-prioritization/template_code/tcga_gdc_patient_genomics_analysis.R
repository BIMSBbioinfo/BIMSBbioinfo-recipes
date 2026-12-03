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

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
TCGA_GDC_PATIENT_GENOMICS <- "data/cached/gdc/tcga_gdc_patient_genomics.tsv"
MECHANISM_RULES <- "config/mechanism_rules.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_RECORD <- "data/processed/tcga_gdc_patient_genomics_record.tsv"
OUT_FEATURE_VALUES <- "data/processed/tcga_gdc_patient_genomics_feature_values.tsv"
OUT_PER_PATIENT <- "data/processed/tcga_gdc_per_patient_target_table.tsv"
OUT_EXPRESSION_DISTRIBUTION <- "data/processed/tcga_gdc_expression_distribution.tsv"
OUT_MUTATION_CLASSES <- "data/processed/tcga_gdc_mutation_class_summary.tsv"
OUT_COPY_NUMBER <- "data/processed/tcga_gdc_copy_number_summary.tsv"
OUT_MECHANISM <- "data/processed/tcga_gdc_mechanism_compatible_alterations.tsv"
OUT_SUBTYPE <- "data/processed/tcga_gdc_subtype_enrichment.tsv"
OUT_SURVIVAL <- "data/processed/tcga_gdc_survival_association_display_only.tsv"
OUT_PROVENANCE <- "data/processed/tcga_gdc_patient_genomics_provenance.tsv"
OUT_ISSUES <- "data/processed/tcga_gdc_patient_genomics_issues.csv"
OUT_SUMMARY <- "data/processed/tcga_gdc_patient_genomics_summary.json"
OUT_REPORT <- "outputs/tcga_gdc_patient_genomics_report.html"

SCORING_RULE_VERSION <- "tcga_gdc_patient_genomics_rules_v1.0"
EXPRESSION_THRESHOLD_TPM <- 1
RECURRENT_ALTERATION_REFERENCE_FRACTION <- 0.20

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

issues <- list()

add_issue <- function(level, source, item, message) {
  issues[[length(issues) + 1]] <<- data.frame(
    level = level,
    source = source,
    item = as.character(item),
    message = message,
    stringsAsFactors = FALSE
  )
}

scalar <- function(x, default = "") {
  if (is.null(x)) {
    return(default)
  }
  if (length(x) == 0) {
    return(default)
  }
  if (is.list(x) && !is.data.frame(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) {
        return(scalar(x[[key]], default))
      }
    }
    return(default)
  }
  if (is.na(x[[1]])) {
    return(default)
  }
  as.character(x[[1]])
}

norm_text <- function(x) {
  x <- tolower(trimws(as.character(x)))
  gsub("[^a-z0-9]+", "", x)
}

split_values <- function(value) {
  value <- scalar(value, "")
  if (value == "") {
    return(character())
  }

  parts <- unlist(strsplit(value, "[;|,]", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  unique(parts[parts != ""])
}

collapse_values <- function(values) {
  values <- unique(trimws(as.character(values)))
  values <- values[values != ""]
  paste(values, collapse = ";")
}

detect_delimiter <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  if (length(first) == 0) {
    return("\t")
  }
  if (grepl("\t", first)) {
    return("\t")
  }
  if (grepl(",", first)) {
    return(",")
  }
  "\t"
}

read_table_file <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "FILE", path, paste0("Required file does not exist: ", path))
    }
    return(data.frame())
  }

  sep <- detect_delimiter(path)

  df <- tryCatch(
    utils::read.table(
      path,
      sep = sep,
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "",
      comment.char = "",
      fill = TRUE,
      na.strings = character(0),
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) {
      add_issue("ERROR", "FILE", path, paste0("Could not read table: ", conditionMessage(e)))
      data.frame()
    }
  )

  if (nrow(df) > 0) {
    keep <- apply(df, 1, function(row) any(trimws(as.character(row)) != ""))
    df <- df[keep, , drop = FALSE]
  }

  df
}

empty_df <- function(fieldnames) {
  df <- as.data.frame(
    matrix(character(0), nrow = 0, ncol = length(fieldnames)),
    stringsAsFactors = FALSE
  )
  names(df) <- fieldnames
  df
}

rows_to_df <- function(rows, fieldnames) {
  if (is.data.frame(rows)) {
    df <- rows
    for (field in fieldnames) {
      if (!field %in% names(df)) {
        df[[field]] <- ""
      }
    }
    return(df[, fieldnames, drop = FALSE])
  }

  if (length(rows) == 0) {
    return(empty_df(fieldnames))
  }

  data <- lapply(rows, function(row) {
    values <- lapply(fieldnames, function(field) {
      if (is.null(row[[field]])) "" else scalar(row[[field]], "")
    })
    names(values) <- fieldnames
    values
  })

  df <- do.call(rbind.data.frame, c(data, stringsAsFactors = FALSE))
  names(df) <- fieldnames
  df
}

write_tsv <- function(path, rows, fieldnames) {
  df <- rows_to_df(rows, fieldnames)
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

write_csv <- function(path, rows, fieldnames) {
  df <- rows_to_df(rows, fieldnames)
  utils::write.csv(
    df,
    file = path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
  )
}

row_as_list <- function(df, i) {
  row <- as.list(df[i, , drop = FALSE])
  lapply(row, scalar)
}

pick <- function(row, candidates, default = "") {
  if (is.null(row) || length(row) == 0) {
    return(default)
  }

  row_names <- names(row)
  if (is.null(row_names)) {
    return(default)
  }

  lower_names <- tolower(row_names)

  for (candidate in candidates) {
    idx <- which(lower_names == tolower(candidate))
    if (length(idx) > 0) {
      value <- scalar(row[[row_names[idx[1]]]], default)
      if (trimws(value) != "") {
        return(trimws(value))
      }
    }
  }

  default
}

existing_field <- function(df, candidates) {
  if (ncol(df) == 0) {
    return(NA_character_)
  }

  lower_names <- tolower(names(df))
  for (candidate in candidates) {
    idx <- which(lower_names == tolower(candidate))
    if (length(idx) > 0) {
      return(names(df)[idx[1]])
    }
  }

  NA_character_
}

as_number <- function(x) {
  value <- suppressWarnings(as.numeric(scalar(x, "")))
  if (is.na(value)) {
    return(NA_real_)
  }
  value
}

fmt <- function(x, digits = 4) {
  if (is.null(x) || length(x) == 0 || is.na(x)) {
    return("")
  }
  if (is.numeric(x)) {
    return(format(round(x, digits), nsmall = digits, trim = TRUE, scientific = FALSE))
  }
  scalar(x, "")
}

median_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  stats::median(x)
}

mean_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  mean(x)
}

quantile_or_na <- function(x, prob) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  as.numeric(stats::quantile(x, probs = prob, names = FALSE, type = 7))
}

min_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  min(x)
}

max_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  max(x)
}

fraction <- function(numerator, denominator) {
  if (is.na(denominator) || denominator <= 0) {
    return(NA_real_)
  }
  numerator / denominator
}

clamp <- function(x, lower = 0, upper = 1) {
  if (is.na(x)) {
    return(NA_real_)
  }
  max(lower, min(upper, x))
}

fraction_subscore <- function(x, reference_fraction = RECURRENT_ALTERATION_REFERENCE_FRACTION) {
  if (is.na(x)) {
    return(NA_real_)
  }
  clamp(x / reference_fraction)
}

expression_subscore <- function(x) {
  if (is.na(x)) {
    return(NA_real_)
  }
  clamp(x)
}

is_none_like <- function(value) {
  value <- tolower(trimws(scalar(value, "")))
  value %in% c(
    "",
    "none",
    "no",
    "neutral",
    "wildtype",
    "wt",
    "not_detected",
    "not_evaluated",
    "na",
    "n/a"
  )
}

is_positive_text <- function(value) {
  value <- tolower(trimws(scalar(value, "")))
  value %in% c("yes", "true", "1", "positive", "present", "compatible")
}

increment_counter <- function(counter, key) {
  key <- scalar(key, "not_available")
  if (key == "") {
    key <- "not_available"
  }

  current <- counter[[key]]
  if (is.null(current)) {
    current <- 0
  }

  counter[[key]] <- current + 1
  counter
}

counter_to_string <- function(counter) {
  if (length(counter) == 0) {
    return("")
  }

  parts <- vapply(
    sort(names(counter)),
    function(key) paste0(key, ":", counter[[key]]),
    character(1)
  )

  paste(parts, collapse = ";")
}

status_from_issues <- function(issues_df) {
  if (nrow(issues_df) == 0) {
    return("PASS")
  }
  if (any(issues_df$level == "ERROR")) {
    return("FAIL")
  }
  if (any(issues_df$level == "WARNING")) {
    return("WARNING")
  }
  "PASS"
}

escape_html <- function(x) {
  x <- scalar(x, "")
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

source_info <- function(source_releases, patterns) {
  if (nrow(source_releases) == 0) {
    return(list())
  }

  source_col <- existing_field(source_releases, c("source_name", "source", "database"))
  if (is.na(source_col)) {
    return(list())
  }

  for (i in seq_len(nrow(source_releases))) {
    row <- row_as_list(source_releases, i)
    source_name <- pick(row, source_col, "")
    for (pattern in patterns) {
      if (grepl(pattern, source_name, ignore.case = TRUE)) {
        return(row)
      }
    }
  }

  list()
}

make_feature <- function(
  approved_symbol,
  ensembl_gene_id,
  feature_name,
  raw_value,
  normalized_subscore,
  sample_count,
  quality_flag,
  notes
) {
  list(
    approved_symbol = approved_symbol,
    ensembl_gene_id = ensembl_gene_id,
    feature_name = feature_name,
    raw_value = scalar(raw_value, ""),
    normalized_subscore = scalar(normalized_subscore, ""),
    data_source = "TCGA/GDC",
    source_version = gdc_source_version,
    retrieval_date = gdc_retrieval_date,
    sample_count = as.character(sample_count),
    scoring_rule_version = SCORING_RULE_VERSION,
    quality_flag = quality_flag,
    notes = notes
  )
}

mutation_is_lof <- function(mutation_class) {
  x <- tolower(trimws(scalar(mutation_class, "")))
  grepl("loss|lof|trunc|nonsense|frameshift|splice|inactivating|deletion", x)
}

mutation_is_activating <- function(mutation_class) {
  x <- tolower(trimws(scalar(mutation_class, "")))
  grepl("activating|hotspot|missense|driver|v600|g12|exon|fusion|rearrangement", x)
}

mutation_is_fusion <- function(mutation_class) {
  x <- tolower(trimws(scalar(mutation_class, "")))
  grepl("fusion|rearrangement", x)
}

copy_number_is_amplification <- function(copy_number_event) {
  x <- tolower(trimws(scalar(copy_number_event, "")))
  !is_none_like(x) && grepl("amp|gain", x)
}

copy_number_is_deep_deletion <- function(copy_number_event) {
  x <- tolower(trimws(scalar(copy_number_event, "")))
  !is_none_like(x) && grepl("deep|del|loss|homozygous", x)
}

classify_mechanism_compatibility <- function(row, rule) {
  mutation_class <- pick(row, c("mutation_class", "variant_class", "somatic_mutation_class"), "")
  copy_number_event <- pick(row, c("copy_number_event", "cna", "cnv"), "")
  tumor_tpm <- as_number(pick(row, c("tumor_tpm", "expression_tpm", "tpm"), ""))

  if (is.null(rule) || length(rule) == 0) {
    return(list(
      compatible = "no",
      classification = "not_classified",
      reason = "No reviewed mechanism rule was available.",
      review_required = "yes"
    ))
  }

  review_status <- tolower(pick(rule, c("review_status"), ""))
  target_role <- tolower(pick(rule, c("target_role"), ""))
  canonical_intervention <- tolower(pick(rule, c("canonical_intervention"), ""))
  direct_inhibition_allowed <- tolower(pick(rule, c("direct_inhibition_allowed"), ""))

  if (review_status != "approved") {
    return(list(
      compatible = "no",
      classification = "unapproved_rule",
      reason = "Mechanism rule was not approved.",
      review_required = "yes"
    ))
  }

  if (direct_inhibition_allowed == "no") {
    return(list(
      compatible = "no",
      classification = "mechanism_incompatible",
      reason = "Reviewed mechanism rule marks direct inhibition as incompatible.",
      review_required = "no"
    ))
  }

  if (grepl("tumor_suppressor", target_role)) {
    return(list(
      compatible = "no",
      classification = "tumor_suppressor_not_inhibition_positive",
      reason = "Tumour suppressor loss is not positive evidence for direct inhibition.",
      review_required = "no"
    ))
  }

  activating <- mutation_is_activating(mutation_class)
  lof <- mutation_is_lof(mutation_class)
  fusion <- mutation_is_fusion(mutation_class)
  amplified <- copy_number_is_amplification(copy_number_event)
  deep_deleted <- copy_number_is_deep_deletion(copy_number_event)
  overexpressed <- !is.na(tumor_tpm) && tumor_tpm >= EXPRESSION_THRESHOLD_TPM

  if (lof || deep_deleted) {
    return(list(
      compatible = "no",
      classification = "loss_not_positive_for_inhibition",
      reason = "Loss-of-function mutation or deletion is not counted as positive evidence for direct inhibition.",
      review_required = "no"
    ))
  }

  compatible_event <- FALSE
  classification <- "no_compatible_event"
  reason <- "No activating, amplification, fusion, or overexpression event compatible with the reviewed mechanism rule."

  if (grepl("oncogene_fusion", target_role)) {
    compatible_event <- fusion
    classification <- ifelse(fusion, "compatible_fusion", classification)
    reason <- ifelse(fusion, "Fusion event is compatible with the reviewed target mechanism.", reason)
  } else if (grepl("oncogene|adaptive_resistance|pathway_dependency|mitotic_dependency|context", target_role)) {
    compatible_event <- activating || amplified || overexpressed
    if (activating) {
      classification <- "compatible_activating_mutation"
      reason <- "Activating mutation is compatible with the reviewed target mechanism."
    } else if (amplified) {
      classification <- "compatible_amplification"
      reason <- "Amplification is compatible with the reviewed target mechanism."
    } else if (overexpressed) {
      classification <- "compatible_overexpression"
      reason <- "Overexpression is compatible with the reviewed target mechanism."
    }
  } else if (grepl("angiogenesis|microenvironment", target_role) || grepl("neutralization", canonical_intervention)) {
    compatible_event <- amplified || overexpressed
    if (amplified) {
      classification <- "compatible_amplification"
      reason <- "Amplification is compatible with the reviewed extracellular/neutralization mechanism."
    } else if (overexpressed) {
      classification <- "compatible_overexpression"
      reason <- "Overexpression is compatible with the reviewed extracellular/neutralization mechanism."
    }
  } else if (grepl("synthetic", canonical_intervention)) {
    compatible_event <- FALSE
    classification <- "synthetic_lethal_context_not_implemented"
    reason <- "Synthetic-lethal partner logic is not implemented in this node."
  }

  if (!compatible_event) {
    return(list(
      compatible = "no",
      classification = classification,
      reason = reason,
      review_required = ifelse(direct_inhibition_allowed == "review", "yes", "no")
    ))
  }

  if (direct_inhibition_allowed == "review") {
    return(list(
      compatible = "yes",
      classification = paste0(classification, "_requires_review"),
      reason = paste0(reason, " The reviewed rule requires downstream review before prioritization."),
      review_required = "yes"
    ))
  }

  list(
    compatible = "yes",
    classification = classification,
    reason = reason,
    review_required = "no"
  )
}

population_label <- function(expression_fraction, mechanism_fraction) {
  if (!is.na(mechanism_fraction) && mechanism_fraction >= 0.20) {
    return("broad_biomarker_defined_population")
  }
  if (!is.na(mechanism_fraction) && mechanism_fraction >= 0.01) {
    return("biomarker_defined_population")
  }
  if (!is.na(expression_fraction) && expression_fraction >= 0.80) {
    return("broad_expression_context")
  }
  "limited_patient_population_evidence"
}

# ---------------------------------------------------------------------
# Read inputs
# ---------------------------------------------------------------------

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE)
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE)
gdc <- read_table_file(TCGA_GDC_PATIENT_GENOMICS, required = TRUE)
mechanism_rules <- read_table_file(MECHANISM_RULES, required = TRUE)
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE)

mapping <- if (nrow(cancer_mapping) > 0) row_as_list(cancer_mapping, 1) else list()

normalized_cancer_name <- pick(mapping, c("normalized_cancer_name", "requested_cancer_type"), "")
tcga_projects <- split_values(pick(mapping, c("tcga_projects", "tcga_project"), ""))

if (normalized_cancer_name == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "Mapped cancer name is missing.")
}

if (length(tcga_projects) == 0) {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "Mapped TCGA/GDC project is missing.")
}

target_symbol_col <- existing_field(validated_targets, c("approved_hgnc_symbol", "approved_symbol", "gene", "gene_symbol"))
target_ensembl_col <- existing_field(validated_targets, c("ensembl_gene_id", "ensembl_id", "ensembl"))

if (is.na(target_symbol_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated target table lacks an approved gene symbol column.")
}

target_rows <- list()
target_symbols <- character()

if (!is.na(target_symbol_col) && nrow(validated_targets) > 0) {
  for (i in seq_len(nrow(validated_targets))) {
    row <- row_as_list(validated_targets, i)
    symbol <- pick(row, target_symbol_col, "")
    ensembl <- if (!is.na(target_ensembl_col)) pick(row, target_ensembl_col, "") else ""

    if (symbol != "") {
      target_rows[[length(target_rows) + 1]] <- list(
        approved_symbol = symbol,
        ensembl_gene_id = ensembl
      )
      target_symbols <- c(target_symbols, symbol)
    }
  }
}

target_symbols <- unique(target_symbols)

if (length(target_symbols) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated target genes were available.")
}

required_cols <- c("patient_id", "sample_id", "gene")
missing_cols <- setdiff(required_cols, names(gdc))

if (length(missing_cols) > 0) {
  add_issue(
    "ERROR",
    "TCGA_GDC_PATIENT_GENOMICS",
    TCGA_GDC_PATIENT_GENOMICS,
    paste0("Missing required column(s): ", paste(missing_cols, collapse = ", "))
  )
}

gdc_source <- source_info(source_releases, c("TCGA", "GDC"))
gdc_source_version <- pick(gdc_source, c("source_version", "release_or_snapshot", "version"), "")
gdc_retrieval_date <- pick(gdc_source, c("access_date", "retrieval_date", "date"), "")
gdc_access_mode <- pick(gdc_source, c("access_mode"), "")
gdc_refresh_policy <- pick(gdc_source, c("refresh_policy"), "")

if (gdc_source_version == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "TCGA/GDC", "No TCGA/GDC source version is recorded.")
}

if (gdc_retrieval_date == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "TCGA/GDC", "No TCGA/GDC retrieval or access date is recorded.")
}

# ---------------------------------------------------------------------
# Mechanism rule lookup
# ---------------------------------------------------------------------

mechanism_lookup <- list()

if (nrow(mechanism_rules) > 0) {
  mechanism_gene_col <- existing_field(mechanism_rules, c("gene", "approved_symbol", "gene_symbol"))

  if (is.na(mechanism_gene_col)) {
    add_issue("ERROR", "MECHANISM_RULES", MECHANISM_RULES, "Mechanism rules table lacks a gene column.")
  } else {
    for (i in seq_len(nrow(mechanism_rules))) {
      row <- row_as_list(mechanism_rules, i)
      gene <- pick(row, mechanism_gene_col, "")
      if (gene != "") {
        mechanism_lookup[[gene]] <- row
      }
    }
  }
}

for (gene in target_symbols) {
  rule <- mechanism_lookup[[gene]]
  if (is.null(rule) || length(rule) == 0) {
    add_issue("WARNING", "MECHANISM_RULES", gene, "No reviewed mechanism rule found for this target.")
  } else if (tolower(pick(rule, c("review_status"), "")) != "approved") {
    add_issue("WARNING", "MECHANISM_RULES", gene, "Mechanism rule exists but is not approved.")
  }
}

# ---------------------------------------------------------------------
# Filter GDC rows to mapped cancer and target genes
# ---------------------------------------------------------------------

gdc_filtered_rows <- list()
all_sample_keys <- character()
sample_subtype_lookup <- list()

if (nrow(gdc) > 0) {
  for (i in seq_len(nrow(gdc))) {
    row <- row_as_list(gdc, i)

    gene <- pick(row, c("gene", "approved_symbol", "gene_symbol"), "")
    cancer_type <- pick(row, c("cancer_type", "disease_label"), "")
    tcga_project <- pick(row, c("tcga_project", "project_id", "project"), "")

    cancer_match <- norm_text(cancer_type) == norm_text(normalized_cancer_name)
    project_match <- tcga_project %in% tcga_projects
    gene_match <- gene %in% target_symbols

    if ((cancer_match || project_match) && gene_match) {
      gdc_filtered_rows[[length(gdc_filtered_rows) + 1]] <- row

      sample_id <- pick(row, c("sample_id", "patient_id"), "")
      subtype <- pick(row, c("molecular_subtype", "subtype"), "not_available")
      if (subtype == "") {
        subtype <- "not_available"
      }

      if (sample_id != "") {
        all_sample_keys <- unique(c(all_sample_keys, sample_id))
        if (is.null(sample_subtype_lookup[[sample_id]])) {
          sample_subtype_lookup[[sample_id]] <- subtype
        }
      }
    }
  }
}

all_sample_count <- length(all_sample_keys)

if (all_sample_count == 0) {
  add_issue("ERROR", "TCGA_GDC_PATIENT_GENOMICS", TCGA_GDC_PATIENT_GENOMICS, "No mapped cancer samples were found.")
}

subtype_background_counts <- list()
for (sample_id in names(sample_subtype_lookup)) {
  subtype_background_counts <- increment_counter(subtype_background_counts, sample_subtype_lookup[[sample_id]])
}

rows_by_gene <- list()
for (row in gdc_filtered_rows) {
  gene <- pick(row, c("gene", "approved_symbol", "gene_symbol"), "")
  if (gene != "") {
    if (is.null(rows_by_gene[[gene]])) {
      rows_by_gene[[gene]] <- list()
    }
    rows_by_gene[[gene]][[length(rows_by_gene[[gene]]) + 1]] <- row
  }
}

for (gene in target_symbols) {
  if (is.null(rows_by_gene[[gene]])) {
    add_issue("WARNING", "TCGA_GDC_PATIENT_GENOMICS", gene, "No patient-genomics rows found for this target.")
  }
}

# ---------------------------------------------------------------------
# Analyze each gene
# ---------------------------------------------------------------------

record_rows <- list()
feature_rows <- list()
per_patient_rows <- list()
expression_rows <- list()
mutation_rows <- list()
copy_number_rows <- list()
mechanism_rows <- list()
subtype_rows <- list()
survival_rows <- list()

mechanism_mismatch_count <- 0

for (target in target_rows) {
  gene <- target$approved_symbol
  ensembl <- target$ensembl_gene_id
  gene_rows <- rows_by_gene[[gene]]

  if (is.null(gene_rows)) {
    gene_rows <- list()
  }

  mechanism_rule <- mechanism_lookup[[gene]]
  if (is.null(mechanism_rule)) {
    mechanism_rule <- list()
  }

  sample_keys <- character()
  expression_positive_samples <- character()
  mutation_samples <- character()
  amplification_samples <- character()
  deep_deletion_samples <- character()
  cna_samples <- character()
  altered_samples <- character()
  mechanism_compatible_samples <- character()

  tumor_tpm_values <- numeric()
  mutation_counter <- list()
  copy_number_counter <- list()
  mechanism_counter <- list()
  subtype_total_counter <- list()
  subtype_mechanism_counter <- list()

  survival_hr_values <- numeric()
  survival_pvalue_values <- numeric()
  survival_available <- FALSE

  for (row in gene_rows) {
    patient_id <- pick(row, c("patient_id"), "")
    sample_id <- pick(row, c("sample_id"), patient_id)
    sample_key <- ifelse(sample_id != "", sample_id, patient_id)

    if (sample_key == "") {
      next
    }

    sample_keys <- unique(c(sample_keys, sample_key))

    cancer_type <- pick(row, c("cancer_type", "disease_label"), "")
    tcga_project <- pick(row, c("tcga_project", "project_id", "project"), "")
    molecular_subtype <- pick(row, c("molecular_subtype", "subtype"), "not_available")
    if (molecular_subtype == "") {
      molecular_subtype <- "not_available"
    }

    tumor_tpm <- as_number(pick(row, c("tumor_tpm", "expression_tpm", "tpm"), ""))
    mutation_class <- pick(row, c("mutation_class", "variant_class", "somatic_mutation_class"), "")
    copy_number_event <- pick(row, c("copy_number_event", "cna", "cnv"), "")
    input_mechanism <- pick(row, c("mechanism_compatible_alteration"), "")

    if (!is.na(tumor_tpm)) {
      tumor_tpm_values <- c(tumor_tpm_values, tumor_tpm)
      if (tumor_tpm >= EXPRESSION_THRESHOLD_TPM) {
        expression_positive_samples <- unique(c(expression_positive_samples, sample_key))
      }
    }

    if (!is_none_like(mutation_class)) {
      mutation_samples <- unique(c(mutation_samples, sample_key))
      mutation_counter <- increment_counter(mutation_counter, mutation_class)
    }

    if (!is_none_like(copy_number_event)) {
      cna_samples <- unique(c(cna_samples, sample_key))
      copy_number_counter <- increment_counter(copy_number_counter, copy_number_event)
    }

    if (copy_number_is_amplification(copy_number_event)) {
      amplification_samples <- unique(c(amplification_samples, sample_key))
    }

    if (copy_number_is_deep_deletion(copy_number_event)) {
      deep_deletion_samples <- unique(c(deep_deletion_samples, sample_key))
    }

    if (!is_none_like(mutation_class) || !is_none_like(copy_number_event)) {
      altered_samples <- unique(c(altered_samples, sample_key))
    }

    mechanism_class <- classify_mechanism_compatibility(row, mechanism_rule)

    if (mechanism_class$compatible == "yes") {
      mechanism_compatible_samples <- unique(c(mechanism_compatible_samples, sample_key))
      mechanism_counter <- increment_counter(mechanism_counter, mechanism_class$classification)

      mechanism_rows[[length(mechanism_rows) + 1]] <- list(
        approved_symbol = gene,
        ensembl_gene_id = ensembl,
        patient_id = patient_id,
        sample_id = sample_id,
        molecular_subtype = molecular_subtype,
        mutation_class = mutation_class,
        copy_number_event = copy_number_event,
        tumor_tpm = fmt(tumor_tpm),
        mechanism_classification = mechanism_class$classification,
        mechanism_reason = mechanism_class$reason,
        review_required = mechanism_class$review_required,
        reviewed_target_role = pick(mechanism_rule, c("target_role"), ""),
        reviewed_intervention = pick(mechanism_rule, c("canonical_intervention"), ""),
        reviewed_rule_status = pick(mechanism_rule, c("review_status"), "")
      )
    }

    if (input_mechanism != "" && is_positive_text(input_mechanism) != (mechanism_class$compatible == "yes")) {
      mechanism_mismatch_count <- mechanism_mismatch_count + 1
    }

    subtype_total_counter <- increment_counter(subtype_total_counter, molecular_subtype)
    if (mechanism_class$compatible == "yes") {
      subtype_mechanism_counter <- increment_counter(subtype_mechanism_counter, molecular_subtype)
    }

    survival_hr <- as_number(pick(row, c("survival_hr", "overall_survival_hr", "hazard_ratio"), ""))
    survival_pvalue <- as_number(pick(row, c("survival_pvalue", "survival_p", "overall_survival_pvalue"), ""))

    if (!is.na(survival_hr)) {
      survival_hr_values <- c(survival_hr_values, survival_hr)
      survival_available <- TRUE
    }

    if (!is.na(survival_pvalue)) {
      survival_pvalue_values <- c(survival_pvalue_values, survival_pvalue)
      survival_available <- TRUE
    }

    per_patient_rows[[length(per_patient_rows) + 1]] <- list(
      approved_symbol = gene,
      ensembl_gene_id = ensembl,
      patient_id = patient_id,
      sample_id = sample_id,
      cancer_type = cancer_type,
      tcga_project = tcga_project,
      molecular_subtype = molecular_subtype,
      tumor_tpm = fmt(tumor_tpm),
      expressed_above_threshold = ifelse(!is.na(tumor_tpm) && tumor_tpm >= EXPRESSION_THRESHOLD_TPM, "yes", "no"),
      mutation_class = mutation_class,
      copy_number_event = copy_number_event,
      mutation_present = ifelse(!is_none_like(mutation_class), "yes", "no"),
      amplification_present = ifelse(copy_number_is_amplification(copy_number_event), "yes", "no"),
      deep_deletion_present = ifelse(copy_number_is_deep_deletion(copy_number_event), "yes", "no"),
      mechanism_compatible = mechanism_class$compatible,
      mechanism_classification = mechanism_class$classification,
      mechanism_review_required = mechanism_class$review_required,
      input_mechanism_compatible_alteration = input_mechanism
    )
  }

  evaluable_patients <- length(sample_keys)

  expression_fraction <- fraction(length(expression_positive_samples), evaluable_patients)
  mutation_frequency <- fraction(length(mutation_samples), evaluable_patients)
  amplification_frequency <- fraction(length(amplification_samples), evaluable_patients)
  deep_deletion_frequency <- fraction(length(deep_deletion_samples), evaluable_patients)
  copy_number_frequency <- fraction(length(cna_samples), evaluable_patients)
  genomic_alteration_frequency <- fraction(length(altered_samples), evaluable_patients)
  mechanism_frequency <- fraction(length(mechanism_compatible_samples), evaluable_patients)

  median_tpm <- median_or_na(tumor_tpm_values)
  mean_tpm <- mean_or_na(tumor_tpm_values)
  q25_tpm <- quantile_or_na(tumor_tpm_values, 0.25)
  q75_tpm <- quantile_or_na(tumor_tpm_values, 0.75)
  min_tpm <- min_or_na(tumor_tpm_values)
  max_tpm <- max_or_na(tumor_tpm_values)

  population_context <- population_label(expression_fraction, mechanism_frequency)

  dominant_subtype <- ""
  dominant_subtype_count <- 0

  if (length(subtype_total_counter) > 0) {
    subtype_names <- names(subtype_total_counter)
    subtype_counts <- as.integer(unlist(subtype_total_counter, use.names = FALSE))
    idx <- which.max(subtype_counts)
    dominant_subtype <- subtype_names[idx]
    dominant_subtype_count <- subtype_counts[idx]
  }

  survival_hr_summary <- median_or_na(survival_hr_values)
  survival_pvalue_summary <- min_or_na(survival_pvalue_values)

  review_flags <- character()

  if (evaluable_patients == 0) {
    review_flags <- c(review_flags, "missing_patient_genomics")
  }
  if (!is.na(expression_fraction) && expression_fraction < 0.2) {
    review_flags <- c(review_flags, "low_expression_fraction")
  }
  if (!is.na(mechanism_frequency) && mechanism_frequency == 0) {
    review_flags <- c(review_flags, "no_mechanism_compatible_alterations")
  }
  if (tolower(pick(mechanism_rule, c("review_status"), "")) != "approved") {
    review_flags <- c(review_flags, "mechanism_rule_not_approved")
  }
  if (survival_available) {
    review_flags <- c(review_flags, "survival_reported_display_only")
  }

  if (length(review_flags) == 0) {
    review_flags <- "none"
  } else {
    review_flags <- paste(unique(review_flags), collapse = ";")
  }

  mechanism_quality <- if (tolower(pick(mechanism_rule, c("review_status"), "")) == "approved") {
    "ok"
  } else {
    "unapproved_or_missing_mechanism_rule"
  }

  record_rows[[length(record_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    tcga_projects = paste(tcga_projects, collapse = ";"),
    cancer_type = normalized_cancer_name,
    evaluable_patient_count = as.character(evaluable_patients),
    median_tumour_expression_tpm = fmt(median_tpm),
    mean_tumour_expression_tpm = fmt(mean_tpm),
    q25_tumour_expression_tpm = fmt(q25_tpm),
    q75_tumour_expression_tpm = fmt(q75_tpm),
    min_tumour_expression_tpm = fmt(min_tpm),
    max_tumour_expression_tpm = fmt(max_tpm),
    expression_threshold_tpm = fmt(EXPRESSION_THRESHOLD_TPM),
    fraction_tumours_above_expression_threshold = fmt(expression_fraction),
    mutation_frequency = fmt(mutation_frequency),
    mutation_classes = counter_to_string(mutation_counter),
    amplification_frequency = fmt(amplification_frequency),
    deep_deletion_frequency = fmt(deep_deletion_frequency),
    copy_number_alteration_frequency = fmt(copy_number_frequency),
    copy_number_events = counter_to_string(copy_number_counter),
    genomic_alteration_frequency = fmt(genomic_alteration_frequency),
    mechanism_compatible_alteration_frequency = fmt(mechanism_frequency),
    mechanism_compatible_classes = counter_to_string(mechanism_counter),
    dominant_molecular_subtype = dominant_subtype,
    dominant_molecular_subtype_count = as.character(dominant_subtype_count),
    population_context = population_context,
    survival_association_reported = ifelse(survival_available, "yes", "no"),
    survival_hr_display_only = fmt(survival_hr_summary),
    survival_pvalue_display_only = fmt(survival_pvalue_summary),
    survival_scoring_allowed = "no",
    mechanism_rule_status = pick(mechanism_rule, c("review_status"), ""),
    mechanism_rule_target_role = pick(mechanism_rule, c("target_role"), ""),
    mechanism_rule_intervention = pick(mechanism_rule, c("canonical_intervention"), ""),
    review_flags = review_flags,
    source_version = gdc_source_version,
    retrieval_date = gdc_retrieval_date,
    scoring_rule_version = SCORING_RULE_VERSION
  )

  expression_rows[[length(expression_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    evaluable_patient_count = as.character(evaluable_patients),
    median_tumour_expression_tpm = fmt(median_tpm),
    mean_tumour_expression_tpm = fmt(mean_tpm),
    q25_tumour_expression_tpm = fmt(q25_tpm),
    q75_tumour_expression_tpm = fmt(q75_tpm),
    min_tumour_expression_tpm = fmt(min_tpm),
    max_tumour_expression_tpm = fmt(max_tpm),
    expression_threshold_tpm = fmt(EXPRESSION_THRESHOLD_TPM),
    fraction_tumours_above_expression_threshold = fmt(expression_fraction)
  )

  survival_rows[[length(survival_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    survival_association_reported = ifelse(survival_available, "yes", "no"),
    survival_hr_display_only = fmt(survival_hr_summary),
    survival_pvalue_display_only = fmt(survival_pvalue_summary),
    scoring_allowed = "no",
    reason_not_scored = "Survival associations are reported only as context because they are confounded and do not establish target causality."
  )

  if (length(mutation_counter) > 0) {
    for (mutation_class in sort(names(mutation_counter))) {
      mutation_rows[[length(mutation_rows) + 1]] <- list(
        approved_symbol = gene,
        ensembl_gene_id = ensembl,
        mutation_class = mutation_class,
        patient_count = as.character(mutation_counter[[mutation_class]]),
        frequency = fmt(fraction(mutation_counter[[mutation_class]], evaluable_patients))
      )
    }
  }

  if (length(copy_number_counter) > 0) {
    for (copy_number_event in sort(names(copy_number_counter))) {
      copy_number_rows[[length(copy_number_rows) + 1]] <- list(
        approved_symbol = gene,
        ensembl_gene_id = ensembl,
        copy_number_event = copy_number_event,
        patient_count = as.character(copy_number_counter[[copy_number_event]]),
        frequency = fmt(fraction(copy_number_counter[[copy_number_event]], evaluable_patients))
      )
    }
  }

  subtype_names <- unique(c(names(subtype_background_counts), names(subtype_total_counter)))
  subtype_names <- subtype_names[subtype_names != ""]

  for (subtype in sort(subtype_names)) {
    subtype_total <- if (!is.null(subtype_total_counter[[subtype]])) subtype_total_counter[[subtype]] else 0
    subtype_background <- if (!is.null(subtype_background_counts[[subtype]])) subtype_background_counts[[subtype]] else 0
    subtype_mechanism <- if (!is.null(subtype_mechanism_counter[[subtype]])) subtype_mechanism_counter[[subtype]] else 0

    subtype_mechanism_fraction <- fraction(subtype_mechanism, subtype_total)
    overall_mechanism_fraction <- mechanism_frequency

    enrichment_ratio <- if (
      !is.na(subtype_mechanism_fraction) &&
        !is.na(overall_mechanism_fraction) &&
        overall_mechanism_fraction > 0
    ) {
      subtype_mechanism_fraction / overall_mechanism_fraction
    } else {
      NA_real_
    }

    subtype_rows[[length(subtype_rows) + 1]] <- list(
      approved_symbol = gene,
      ensembl_gene_id = ensembl,
      molecular_subtype = subtype,
      subtype_patient_count_for_gene = as.character(subtype_total),
      subtype_background_patient_count = as.character(subtype_background),
      mechanism_compatible_patient_count = as.character(subtype_mechanism),
      subtype_mechanism_compatible_fraction = fmt(subtype_mechanism_fraction),
      overall_mechanism_compatible_fraction = fmt(overall_mechanism_fraction),
      subtype_enrichment_ratio = fmt(enrichment_ratio),
      enrichment_label = ifelse(!is.na(enrichment_ratio) && enrichment_ratio >= 2, "enriched", "not_enriched")
    )
  }

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_evaluable_patient_count",
    as.character(evaluable_patients),
    "",
    evaluable_patients,
    ifelse(evaluable_patients > 0, "ok", "missing"),
    "Number of patients with evaluable patient-genomics evidence for this target."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_median_tumour_expression_tpm",
    fmt(median_tpm),
    "",
    evaluable_patients,
    ifelse(length(tumor_tpm_values) > 0, "ok", "missing_expression"),
    "Median tumour expression is retained as a raw patient-context value."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_fraction_tumours_above_expression_threshold",
    fmt(expression_fraction),
    fmt(expression_subscore(expression_fraction)),
    evaluable_patients,
    ifelse(!is.na(expression_fraction), "ok", "missing_expression"),
    paste0("Fraction of tumours with expression TPM >= ", EXPRESSION_THRESHOLD_TPM, ".")
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_mutation_frequency",
    fmt(mutation_frequency),
    fmt(fraction_subscore(mutation_frequency)),
    evaluable_patients,
    ifelse(!is.na(mutation_frequency), "ok", "missing_mutation_data"),
    "Fraction of evaluable tumours with any non-neutral somatic mutation class."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_mutation_classes",
    counter_to_string(mutation_counter),
    "",
    evaluable_patients,
    ifelse(length(mutation_counter) > 0, "ok", "none_detected"),
    "Mutation classes are retained as raw categorical evidence."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_amplification_frequency",
    fmt(amplification_frequency),
    fmt(fraction_subscore(amplification_frequency)),
    evaluable_patients,
    ifelse(!is.na(amplification_frequency), "ok", "missing_copy_number_data"),
    "Fraction of evaluable tumours with copy-number amplification."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_deep_deletion_frequency",
    fmt(deep_deletion_frequency),
    "",
    evaluable_patients,
    ifelse(!is.na(deep_deletion_frequency), "ok", "missing_copy_number_data"),
    "Deep deletions are reported but not treated as positive evidence for direct inhibition."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_mechanism_compatible_alteration_frequency",
    fmt(mechanism_frequency),
    fmt(fraction_subscore(mechanism_frequency)),
    evaluable_patients,
    mechanism_quality,
    "Only alterations compatible with the reviewed target-mechanism rule are counted."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_population_context",
    population_context,
    "",
    evaluable_patients,
    "ok",
    "Classifies evidence as broad, biomarker-defined, broad expression context, or limited patient-population evidence."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "tcga_gdc_survival_association",
    paste0("HR=", fmt(survival_hr_summary), ";p=", fmt(survival_pvalue_summary)),
    "",
    evaluable_patients,
    ifelse(survival_available, "display_only", "not_available"),
    "Survival evidence is display-only and must not materially affect first-version scoring."
  )
}

# ---------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------

record_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "tcga_projects",
  "cancer_type",
  "evaluable_patient_count",
  "median_tumour_expression_tpm",
  "mean_tumour_expression_tpm",
  "q25_tumour_expression_tpm",
  "q75_tumour_expression_tpm",
  "min_tumour_expression_tpm",
  "max_tumour_expression_tpm",
  "expression_threshold_tpm",
  "fraction_tumours_above_expression_threshold",
  "mutation_frequency",
  "mutation_classes",
  "amplification_frequency",
  "deep_deletion_frequency",
  "copy_number_alteration_frequency",
  "copy_number_events",
  "genomic_alteration_frequency",
  "mechanism_compatible_alteration_frequency",
  "mechanism_compatible_classes",
  "dominant_molecular_subtype",
  "dominant_molecular_subtype_count",
  "population_context",
  "survival_association_reported",
  "survival_hr_display_only",
  "survival_pvalue_display_only",
  "survival_scoring_allowed",
  "mechanism_rule_status",
  "mechanism_rule_target_role",
  "mechanism_rule_intervention",
  "review_flags",
  "source_version",
  "retrieval_date",
  "scoring_rule_version"
)

feature_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "feature_name",
  "raw_value",
  "normalized_subscore",
  "data_source",
  "source_version",
  "retrieval_date",
  "sample_count",
  "scoring_rule_version",
  "quality_flag",
  "notes"
)

per_patient_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "patient_id",
  "sample_id",
  "cancer_type",
  "tcga_project",
  "molecular_subtype",
  "tumor_tpm",
  "expressed_above_threshold",
  "mutation_class",
  "copy_number_event",
  "mutation_present",
  "amplification_present",
  "deep_deletion_present",
  "mechanism_compatible",
  "mechanism_classification",
  "mechanism_review_required",
  "input_mechanism_compatible_alteration"
)

expression_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "evaluable_patient_count",
  "median_tumour_expression_tpm",
  "mean_tumour_expression_tpm",
  "q25_tumour_expression_tpm",
  "q75_tumour_expression_tpm",
  "min_tumour_expression_tpm",
  "max_tumour_expression_tpm",
  "expression_threshold_tpm",
  "fraction_tumours_above_expression_threshold"
)

mutation_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "mutation_class",
  "patient_count",
  "frequency"
)

copy_number_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "copy_number_event",
  "patient_count",
  "frequency"
)

mechanism_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "patient_id",
  "sample_id",
  "molecular_subtype",
  "mutation_class",
  "copy_number_event",
  "tumor_tpm",
  "mechanism_classification",
  "mechanism_reason",
  "review_required",
  "reviewed_target_role",
  "reviewed_intervention",
  "reviewed_rule_status"
)

subtype_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "molecular_subtype",
  "subtype_patient_count_for_gene",
  "subtype_background_patient_count",
  "mechanism_compatible_patient_count",
  "subtype_mechanism_compatible_fraction",
  "overall_mechanism_compatible_fraction",
  "subtype_enrichment_ratio",
  "enrichment_label"
)

survival_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "survival_association_reported",
  "survival_hr_display_only",
  "survival_pvalue_display_only",
  "scoring_allowed",
  "reason_not_scored"
)

write_tsv(OUT_RECORD, record_rows, record_fields)
write_tsv(OUT_FEATURE_VALUES, feature_rows, feature_fields)
write_tsv(OUT_PER_PATIENT, per_patient_rows, per_patient_fields)
write_tsv(OUT_EXPRESSION_DISTRIBUTION, expression_rows, expression_fields)
write_tsv(OUT_MUTATION_CLASSES, mutation_rows, mutation_fields)
write_tsv(OUT_COPY_NUMBER, copy_number_rows, copy_number_fields)
write_tsv(OUT_MECHANISM, mechanism_rows, mechanism_fields)
write_tsv(OUT_SUBTYPE, subtype_rows, subtype_fields)
write_tsv(OUT_SURVIVAL, survival_rows, survival_fields)

record_df <- rows_to_df(record_rows, record_fields)

if (mechanism_mismatch_count > 0) {
  add_issue(
    "WARNING",
    "TCGA_GDC_PATIENT_GENOMICS",
    "mechanism_compatible_alteration",
    paste0(
      mechanism_mismatch_count,
      " row-level mechanism labels in the input table differed from classification based on config/mechanism_rules.tsv."
    )
  )
}

provenance_rows <- list(
  list(
    output = OUT_RECORD,
    data_source = "TCGA/GDC patient genomics",
    source_version = gdc_source_version,
    retrieval_date = gdc_retrieval_date,
    access_mode = gdc_access_mode,
    refresh_policy = gdc_refresh_policy,
    input_table = TCGA_GDC_PATIENT_GENOMICS,
    mapped_tcga_projects = paste(tcga_projects, collapse = ";"),
    mapped_cancer_type = normalized_cancer_name,
    row_count = as.character(nrow(gdc)),
    filtered_row_count = as.character(length(gdc_filtered_rows)),
    sample_count = as.character(all_sample_count),
    note = "Patient-genomics evidence includes tumour expression, somatic mutation, copy-number alteration, and sample metadata."
  ),
  list(
    output = OUT_MECHANISM,
    data_source = "Reviewed mechanism rules",
    source_version = "",
    retrieval_date = "",
    access_mode = "reviewed_config",
    refresh_policy = "manual_review",
    input_table = MECHANISM_RULES,
    mapped_tcga_projects = paste(tcga_projects, collapse = ";"),
    mapped_cancer_type = normalized_cancer_name,
    row_count = as.character(nrow(mechanism_rules)),
    filtered_row_count = "",
    sample_count = "",
    note = "Mechanism-compatible alterations are classified using reviewed rules; unapproved rules are not used as positive scoring evidence."
  )
)

provenance_fields <- c(
  "output",
  "data_source",
  "source_version",
  "retrieval_date",
  "access_mode",
  "refresh_policy",
  "input_table",
  "mapped_tcga_projects",
  "mapped_cancer_type",
  "row_count",
  "filtered_row_count",
  "sample_count",
  "note"
)

write_tsv(OUT_PROVENANCE, provenance_rows, provenance_fields)

issues_df <- if (length(issues) > 0) {
  do.call(rbind, issues)
} else {
  data.frame(
    level = character(),
    source = character(),
    item = character(),
    message = character(),
    stringsAsFactors = FALSE
  )
}

write_csv(OUT_ISSUES, issues_df, c("level", "source", "item", "message"))

status <- status_from_issues(issues_df)

expr_values <- suppressWarnings(as.numeric(record_df$fraction_tumours_above_expression_threshold))
mechanism_values <- suppressWarnings(as.numeric(record_df$mechanism_compatible_alteration_frequency))
mutation_values <- suppressWarnings(as.numeric(record_df$mutation_frequency))
amplification_values <- suppressWarnings(as.numeric(record_df$amplification_frequency))

targets_expressed_majority <- sum(expr_values >= 0.5, na.rm = TRUE)
targets_recurrent_mechanism <- sum(mechanism_values >= 0.01, na.rm = TRUE)
targets_recurrent_mutation <- sum(mutation_values >= 0.01, na.rm = TRUE)
targets_recurrent_amplification <- sum(amplification_values >= 0.01, na.rm = TRUE)
targets_broad_population <- sum(record_df$population_context %in% c("broad_biomarker_defined_population", "broad_expression_context"))

summary <- list(
  status = status,
  normalized_cancer_name = normalized_cancer_name,
  tcga_projects = tcga_projects,
  validated_target_count = length(target_symbols),
  filtered_gdc_rows = length(gdc_filtered_rows),
  evaluable_cancer_sample_count = all_sample_count,
  expression_threshold_tpm = EXPRESSION_THRESHOLD_TPM,
  targets_expressed_in_majority_of_tumours = targets_expressed_majority,
  targets_with_recurrent_mechanism_compatible_alteration = targets_recurrent_mechanism,
  targets_with_recurrent_mutation = targets_recurrent_mutation,
  targets_with_recurrent_amplification = targets_recurrent_amplification,
  targets_with_broad_population_context = targets_broad_population,
  mechanism_mismatch_count = mechanism_mismatch_count,
  survival_scoring_allowed = FALSE,
  source_version = gdc_source_version,
  retrieval_date = gdc_retrieval_date,
  warnings = sum(issues_df$level == "WARNING"),
  errors = sum(issues_df$level == "ERROR"),
  outputs = list(
    patient_genomics_record = OUT_RECORD,
    feature_values = OUT_FEATURE_VALUES,
    per_patient_target_table = OUT_PER_PATIENT,
    expression_distribution = OUT_EXPRESSION_DISTRIBUTION,
    mutation_class_summary = OUT_MUTATION_CLASSES,
    copy_number_summary = OUT_COPY_NUMBER,
    mechanism_compatible_alterations = OUT_MECHANISM,
    subtype_enrichment = OUT_SUBTYPE,
    survival_display_only = OUT_SURVIVAL,
    provenance = OUT_PROVENANCE,
    issues = OUT_ISSUES,
    report = OUT_REPORT
  )
)

writeLines(
  jsonlite::toJSON(summary, auto_unbox = TRUE, pretty = TRUE, null = "null"),
  con = OUT_SUMMARY
)

# ---------------------------------------------------------------------
# HTML report
# ---------------------------------------------------------------------

mechanism_order <- order(mechanism_values, decreasing = TRUE, na.last = TRUE)
record_df_ordered <- record_df[mechanism_order, , drop = FALSE]

record_html_rows <- if (nrow(record_df_ordered) == 0) {
  "<tr><td colspan=\"10\">No patient-genomics records produced.</td></tr>"
} else {
  paste(
    apply(record_df_ordered, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["approved_symbol"]]), "</td>",
        "<td>", escape_html(row[["evaluable_patient_count"]]), "</td>",
        "<td>", escape_html(row[["median_tumour_expression_tpm"]]), "</td>",
        "<td>", escape_html(row[["fraction_tumours_above_expression_threshold"]]), "</td>",
        "<td>", escape_html(row[["mutation_frequency"]]), "</td>",
        "<td>", escape_html(row[["amplification_frequency"]]), "</td>",
        "<td>", escape_html(row[["deep_deletion_frequency"]]), "</td>",
        "<td>", escape_html(row[["mechanism_compatible_alteration_frequency"]]), "</td>",
        "<td>", escape_html(row[["population_context"]]), "</td>",
        "<td>", escape_html(row[["review_flags"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_html_rows <- if (nrow(issues_df) == 0) {
  "<tr><td colspan=\"4\">No issues detected.</td></tr>"
} else {
  paste(
    apply(issues_df, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["level"]]), "</td>",
        "<td>", escape_html(row[["source"]]), "</td>",
        "<td>", escape_html(row[["item"]]), "</td>",
        "<td>", escape_html(row[["message"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

report_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>TCGA/GDC patient-genomics analysis</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;line-height:1.45;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0;}",
  "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f3f3f3;}",
  "code{background:#f5f5f5;padding:2px 4px;}",
  "</style></head><body>\n",
  "<h1>TCGA/GDC patient-genomics analysis</h1>\n",
  "<p>Status: <strong>", escape_html(status), "</strong></p>\n",
  "<h2>Context</h2>\n",
  "<ul>\n",
  "<li>Cancer: <code>", escape_html(normalized_cancer_name), "</code></li>\n",
  "<li>TCGA/GDC project(s): <code>", escape_html(paste(tcga_projects, collapse = ";")), "</code></li>\n",
  "<li>Evaluable cancer samples: <code>", all_sample_count, "</code></li>\n",
  "<li>Expression threshold: <code>TPM >= ", EXPRESSION_THRESHOLD_TPM, "</code></li>\n",
  "<li>Survival scoring allowed: <code>no</code></li>\n",
  "</ul>\n",
  "<h2>Patient-genomics records</h2>\n",
  "<table><thead><tr>",
  "<th>Gene</th>",
  "<th>Patients</th>",
  "<th>Median TPM</th>",
  "<th>Expr fraction</th>",
  "<th>Mutation frequency</th>",
  "<th>Amplification frequency</th>",
  "<th>Deep deletion frequency</th>",
  "<th>Mechanism-compatible frequency</th>",
  "<th>Population context</th>",
  "<th>Review flags</th>",
  "</tr></thead><tbody>",
  record_html_rows,
  "</tbody></table>\n",
  "<h2>Issues</h2>\n",
  "<table><thead><tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr></thead><tbody>",
  issue_html_rows,
  "</tbody></table>\n",
  "<h2>Primary outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/tcga_gdc_patient_genomics_record.tsv\">tcga_gdc_patient_genomics_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_patient_genomics_feature_values.tsv\">tcga_gdc_patient_genomics_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_per_patient_target_table.tsv\">tcga_gdc_per_patient_target_table.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_expression_distribution.tsv\">tcga_gdc_expression_distribution.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_mutation_class_summary.tsv\">tcga_gdc_mutation_class_summary.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_copy_number_summary.tsv\">tcga_gdc_copy_number_summary.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_mechanism_compatible_alterations.tsv\">tcga_gdc_mechanism_compatible_alterations.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_subtype_enrichment.tsv\">tcga_gdc_subtype_enrichment.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_survival_association_display_only.tsv\">tcga_gdc_survival_association_display_only.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_patient_genomics_provenance.tsv\">tcga_gdc_patient_genomics_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/tcga_gdc_patient_genomics_summary.json\">tcga_gdc_patient_genomics_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(report_html, con = OUT_REPORT)

cat("TCGA/GDC patient-genomics analysis complete.\n")
cat("Status:", status, "\n")
cat("Targets:", length(target_symbols), "\n")
cat("Evaluable cancer samples:", all_sample_count, "\n")
cat("Targets with recurrent mechanism-compatible alteration:", targets_recurrent_mechanism, "\n")
cat("Targets with recurrent mutation:", targets_recurrent_mutation, "\n")
cat("Targets with recurrent amplification:", targets_recurrent_amplification, "\n")
cat("Targets with broad population context:", targets_broad_population, "\n")
cat("Survival scoring allowed: no\n")
cat("Warnings:", sum(issues_df$level == "WARNING"), "\n")
cat("Errors:", sum(issues_df$level == "ERROR"), "\n")
cat("Outputs written to data/processed/ and outputs/.\n")

if (status == "FAIL") {
  stop(
    paste0(
      "TCGA/GDC patient-genomics analysis failed. See ",
      OUT_ISSUES
    ),
    call. = FALSE
  )
}