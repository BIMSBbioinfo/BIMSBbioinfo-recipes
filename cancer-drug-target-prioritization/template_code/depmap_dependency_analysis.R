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
DEPMAP_CELL_METADATA <- "data/cached/depmap/depmap_cell_metadata.tsv"
DEPMAP_GENE_EFFECT <- "data/cached/depmap/depmap_gene_effect.tsv"
DEPMAP_DEPENDENCY_PROBABILITY <- "data/cached/depmap/depmap_dependency_probability.tsv"
DEPMAP_COMMON_ESSENTIALS <- "data/cached/depmap/common_essential_genes.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_RECORD <- "data/processed/depmap_dependency_record.tsv"
OUT_FEATURE_VALUES <- "data/processed/depmap_dependency_feature_values.tsv"
OUT_PER_CELL <- "data/processed/depmap_per_cell_line_dependency.tsv"
OUT_RELEVANT_CELL_LINES <- "data/processed/depmap_relevant_cell_lines.tsv"
OUT_COMMON_ESSENTIALS <- "data/processed/depmap_common_essential_flags.tsv"
OUT_OUTLIERS <- "data/processed/depmap_dependency_outlier_cell_lines.tsv"
OUT_PROVENANCE <- "data/processed/depmap_dependency_provenance.tsv"
OUT_ISSUES <- "data/processed/depmap_dependency_issues.csv"
OUT_SUMMARY <- "data/processed/depmap_dependency_summary.json"
OUT_REPORT <- "outputs/depmap_dependency_analysis_report.html"

SCORING_RULE_VERSION <- "depmap_dependency_rules_v1.0"

MIN_RELEVANT_CELL_LINES <- 5
LOW_CONFIDENCE_MAX_CELL_LINES <- 9
DEPENDENCY_PROBABILITY_THRESHOLD <- 0.5
CHRONOS_DEPENDENT_THRESHOLD <- -0.5
CHRONOS_STRONG_DEPENDENT_THRESHOLD <- -1.0
OUTLIER_CHRONOS_THRESHOLD <- -1.0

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

clean_text <- function(x) {
  trimws(as.character(x))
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

iqr_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  stats::IQR(x, na.rm = TRUE)
}

fraction_true <- function(x, predicate) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  mean(vapply(x, predicate, logical(1)))
}

clamp <- function(x, lower = 0, upper = 1) {
  max(lower, min(upper, x))
}

dependency_strength_subscore <- function(median_chronos) {
  if (is.na(median_chronos)) {
    return(NA_real_)
  }

  if (median_chronos <= -1) {
    return(1)
  }
  if (median_chronos >= -0.3) {
    return(0)
  }

  clamp((-0.3 - median_chronos) / 0.7)
}

selectivity_subscore <- function(selectivity_delta) {
  if (is.na(selectivity_delta)) {
    return(NA_real_)
  }

  clamp((selectivity_delta + 0.2) / 0.8)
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
    data_source = "DepMap",
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date,
    sample_count = as.character(sample_count),
    scoring_rule_version = SCORING_RULE_VERSION,
    quality_flag = quality_flag,
    notes = notes
  )
}

metadata_columns <- c(
  "depmap_id",
  "model_id",
  "cell_line",
  "cell_line_name",
  "lineage",
  "subtype",
  "primary_disease",
  "molecular_subtype"
)

gene_columns <- function(df) {
  setdiff(names(df), metadata_columns)
}

# ---------------------------------------------------------------------
# Read inputs
# ---------------------------------------------------------------------

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE)
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE)
cell_metadata <- read_table_file(DEPMAP_CELL_METADATA, required = TRUE)
gene_effect <- read_table_file(DEPMAP_GENE_EFFECT, required = TRUE)
dependency_probability <- read_table_file(DEPMAP_DEPENDENCY_PROBABILITY, required = TRUE)
common_essentials <- read_table_file(DEPMAP_COMMON_ESSENTIALS, required = TRUE)
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE)

mapping <- if (nrow(cancer_mapping) > 0) row_as_list(cancer_mapping, 1) else list()

normalized_cancer_name <- pick(mapping, c("normalized_cancer_name", "requested_cancer_type"), "")
depmap_lineage <- pick(mapping, c("depmap_lineage"), "")
depmap_subtype <- pick(mapping, c("depmap_subtype"), "")
depmap_subtype_terms <- split_values(depmap_subtype)

if (normalized_cancer_name == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "Mapped cancer name is missing.")
}

if (depmap_lineage == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "DepMap lineage is missing from cancer mapping.")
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

depmap_source <- source_info(source_releases, c("DepMap"))
depmap_source_version <- pick(depmap_source, c("source_version", "release_or_snapshot", "version"), "")
depmap_retrieval_date <- pick(depmap_source, c("access_date", "retrieval_date", "date"), "")
depmap_access_mode <- pick(depmap_source, c("access_mode"), "")
depmap_refresh_policy <- pick(depmap_source, c("refresh_policy"), "")

if (depmap_source_version == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "DepMap", "No DepMap source version is recorded.")
}

if (depmap_retrieval_date == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "DepMap", "No DepMap retrieval or access date is recorded.")
}

# ---------------------------------------------------------------------
# Validate required columns
# ---------------------------------------------------------------------

metadata_id_col <- existing_field(cell_metadata, c("depmap_id", "model_id"))
metadata_lineage_col <- existing_field(cell_metadata, c("lineage", "primary_disease"))
metadata_subtype_col <- existing_field(cell_metadata, c("subtype", "molecular_subtype"))
metadata_primary_disease_col <- existing_field(cell_metadata, c("primary_disease", "cancer_type"))
metadata_cell_line_col <- existing_field(cell_metadata, c("cell_line", "cell_line_name", "model_name"))

effect_id_col <- existing_field(gene_effect, c("depmap_id", "model_id"))
probability_id_col <- existing_field(dependency_probability, c("depmap_id", "model_id"))

if (is.na(metadata_id_col)) {
  add_issue("ERROR", "DEPMAP_CELL_METADATA", DEPMAP_CELL_METADATA, "Cell-line metadata lacks depmap_id/model_id column.")
}

if (is.na(metadata_lineage_col)) {
  add_issue("ERROR", "DEPMAP_CELL_METADATA", DEPMAP_CELL_METADATA, "Cell-line metadata lacks lineage/primary_disease column.")
}

if (is.na(effect_id_col)) {
  add_issue("ERROR", "DEPMAP_GENE_EFFECT", DEPMAP_GENE_EFFECT, "Gene-effect matrix lacks depmap_id/model_id column.")
}

if (is.na(probability_id_col)) {
  add_issue("ERROR", "DEPMAP_DEPENDENCY_PROBABILITY", DEPMAP_DEPENDENCY_PROBABILITY, "Dependency-probability matrix lacks depmap_id/model_id column.")
}

effect_gene_cols <- gene_columns(gene_effect)
probability_gene_cols <- gene_columns(dependency_probability)

# ---------------------------------------------------------------------
# Select relevant cancer-lineage cell lines
# ---------------------------------------------------------------------

relevant_cell_rows <- list()
relevant_depmap_ids <- character()

if (nrow(cell_metadata) > 0 && !is.na(metadata_id_col)) {
  for (i in seq_len(nrow(cell_metadata))) {
    row <- row_as_list(cell_metadata, i)

    depmap_id <- pick(row, metadata_id_col, "")
    lineage <- if (!is.na(metadata_lineage_col)) pick(row, metadata_lineage_col, "") else ""
    subtype <- if (!is.na(metadata_subtype_col)) pick(row, metadata_subtype_col, "") else ""
    primary_disease <- if (!is.na(metadata_primary_disease_col)) pick(row, metadata_primary_disease_col, "") else ""
    cell_line <- if (!is.na(metadata_cell_line_col)) pick(row, metadata_cell_line_col, "") else ""

    lineage_match <- norm_text(lineage) == norm_text(depmap_lineage)
    disease_match <- norm_text(primary_disease) == norm_text(normalized_cancer_name)

    subtype_match <- TRUE
    if (length(depmap_subtype_terms) > 0 && subtype != "") {
      subtype_key <- norm_text(subtype)
      subtype_match <- any(vapply(depmap_subtype_terms, function(term) {
        grepl(norm_text(term), subtype_key, fixed = TRUE)
      }, logical(1)))
    }

    if (depmap_id != "" && (disease_match || (lineage_match && subtype_match))) {
      relevant_depmap_ids <- c(relevant_depmap_ids, depmap_id)

      relevant_cell_rows[[length(relevant_cell_rows) + 1]] <- list(
        depmap_id = depmap_id,
        cell_line = cell_line,
        lineage = lineage,
        subtype = subtype,
        primary_disease = primary_disease,
        molecular_subtype = pick(row, c("molecular_subtype"), ""),
        match_reason = ifelse(disease_match, "primary_disease", "lineage_subtype")
      )
    }
  }
}

relevant_depmap_ids <- unique(relevant_depmap_ids)

if (length(relevant_depmap_ids) < MIN_RELEVANT_CELL_LINES) {
  add_issue(
    "WARNING",
    "DEPMAP_CELL_METADATA",
    normalized_cancer_name,
    paste0(
      "Fewer than ",
      MIN_RELEVANT_CELL_LINES,
      " relevant DepMap cell lines were selected; dependency scores will not be calculated."
    )
  )
}

write_tsv(
  OUT_RELEVANT_CELL_LINES,
  relevant_cell_rows,
  c(
    "depmap_id",
    "cell_line",
    "lineage",
    "subtype",
    "primary_disease",
    "molecular_subtype",
    "match_reason"
  )
)

# ---------------------------------------------------------------------
# Build row lookups
# ---------------------------------------------------------------------

probability_by_id <- list()
if (nrow(dependency_probability) > 0 && !is.na(probability_id_col)) {
  for (i in seq_len(nrow(dependency_probability))) {
    row <- row_as_list(dependency_probability, i)
    depmap_id <- pick(row, probability_id_col, "")
    if (depmap_id != "") {
      probability_by_id[[depmap_id]] <- row
    }
  }
}

metadata_by_id <- list()
if (nrow(cell_metadata) > 0 && !is.na(metadata_id_col)) {
  for (i in seq_len(nrow(cell_metadata))) {
    row <- row_as_list(cell_metadata, i)
    depmap_id <- pick(row, metadata_id_col, "")
    if (depmap_id != "") {
      metadata_by_id[[depmap_id]] <- row
    }
  }
}

common_essential_lookup <- list()
if (nrow(common_essentials) > 0) {
  gene_col <- existing_field(common_essentials, c("gene", "approved_symbol", "gene_symbol"))
  if (is.na(gene_col)) {
    add_issue("WARNING", "DEPMAP_COMMON_ESSENTIALS", DEPMAP_COMMON_ESSENTIALS, "Common-essential table lacks a gene column.")
  } else {
    for (i in seq_len(nrow(common_essentials))) {
      row <- row_as_list(common_essentials, i)
      gene <- pick(row, gene_col, "")
      if (gene != "") {
        common_essential_lookup[[gene]] <- row
      }
    }
  }
}

# ---------------------------------------------------------------------
# Calculate dependency metrics
# ---------------------------------------------------------------------

record_rows <- list()
feature_rows <- list()
per_cell_rows <- list()
common_rows <- list()
outlier_rows <- list()

for (target in target_rows) {
  gene <- target$approved_symbol
  ensembl <- target$ensembl_gene_id

  if (!gene %in% effect_gene_cols) {
    add_issue("WARNING", "DEPMAP_GENE_EFFECT", gene, "Target gene is missing from the Chronos gene-effect matrix.")
  }

  if (!gene %in% probability_gene_cols) {
    add_issue("WARNING", "DEPMAP_DEPENDENCY_PROBABILITY", gene, "Target gene is missing from the dependency-probability matrix.")
  }

  cancer_effects <- numeric()
  cancer_probs <- numeric()
  other_effects <- numeric()
  global_probs <- numeric()
  global_effects <- numeric()
  outlier_ids <- character()

  if (nrow(gene_effect) > 0 && !is.na(effect_id_col)) {
    for (i in seq_len(nrow(gene_effect))) {
      effect_row <- row_as_list(gene_effect, i)
      depmap_id <- pick(effect_row, effect_id_col, "")

      effect_value <- if (gene %in% effect_gene_cols) {
        as_number(pick(effect_row, gene, ""))
      } else {
        NA_real_
      }

      probability_row <- probability_by_id[[depmap_id]]
      if (is.null(probability_row)) {
        probability_row <- list()
      }

      probability_value <- if (gene %in% probability_gene_cols) {
        as_number(pick(probability_row, gene, ""))
      } else {
        NA_real_
      }

      metadata_row <- metadata_by_id[[depmap_id]]
      if (is.null(metadata_row)) {
        metadata_row <- list()
      }

      cell_line <- pick(metadata_row, c("cell_line", "cell_line_name"), pick(effect_row, c("cell_line", "cell_line_name"), ""))
      lineage <- pick(metadata_row, c("lineage"), pick(effect_row, c("lineage"), ""))
      subtype <- pick(metadata_row, c("subtype", "molecular_subtype"), pick(effect_row, c("subtype"), ""))

      if (!is.na(effect_value)) {
        global_effects <- c(global_effects, effect_value)
      }

      if (!is.na(probability_value)) {
        global_probs <- c(global_probs, probability_value)
      }

      if (depmap_id %in% relevant_depmap_ids) {
        cancer_effects <- c(cancer_effects, effect_value)
        cancer_probs <- c(cancer_probs, probability_value)

        is_outlier <- !is.na(effect_value) && effect_value <= OUTLIER_CHRONOS_THRESHOLD
        if (is_outlier) {
          outlier_ids <- c(outlier_ids, depmap_id)
          outlier_rows[[length(outlier_rows) + 1]] <- list(
            approved_symbol = gene,
            ensembl_gene_id = ensembl,
            depmap_id = depmap_id,
            cell_line = cell_line,
            lineage = lineage,
            subtype = subtype,
            chronos_gene_effect = fmt(effect_value),
            dependency_probability = fmt(probability_value),
            outlier_rule = paste0("chronos_gene_effect <= ", OUTLIER_CHRONOS_THRESHOLD)
          )
        }

        per_cell_rows[[length(per_cell_rows) + 1]] <- list(
          approved_symbol = gene,
          ensembl_gene_id = ensembl,
          depmap_id = depmap_id,
          cell_line = cell_line,
          lineage = lineage,
          subtype = subtype,
          chronos_gene_effect = fmt(effect_value),
          dependency_probability = fmt(probability_value),
          dependency_probability_ge_0_5 = ifelse(!is.na(probability_value) && probability_value >= DEPENDENCY_PROBABILITY_THRESHOLD, "yes", "no"),
          chronos_le_neg_0_5 = ifelse(!is.na(effect_value) && effect_value <= CHRONOS_DEPENDENT_THRESHOLD, "yes", "no"),
          chronos_le_neg_1 = ifelse(!is.na(effect_value) && effect_value <= CHRONOS_STRONG_DEPENDENT_THRESHOLD, "yes", "no")
        )
      } else {
        if (!is.na(effect_value)) {
          other_effects <- c(other_effects, effect_value)
        }
      }
    }
  }

  relevant_n <- sum(!is.na(cancer_effects))
  other_n <- sum(!is.na(other_effects))
  global_n <- sum(!is.na(global_effects))

  median_effect <- median_or_na(cancer_effects)
  mean_effect <- mean_or_na(cancer_effects)
  q25_effect <- quantile_or_na(cancer_effects, 0.25)
  q75_effect <- quantile_or_na(cancer_effects, 0.75)
  iqr_effect <- iqr_or_na(cancer_effects)

  frac_prob_dependent <- fraction_true(
    cancer_probs,
    function(x) x >= DEPENDENCY_PROBABILITY_THRESHOLD
  )

  frac_chronos_dependent <- fraction_true(
    cancer_effects,
    function(x) x <= CHRONOS_DEPENDENT_THRESHOLD
  )

  frac_chronos_strong <- fraction_true(
    cancer_effects,
    function(x) x <= CHRONOS_STRONG_DEPENDENT_THRESHOLD
  )

  other_median_effect <- median_or_na(other_effects)

  lineage_selectivity <- if (!is.na(other_median_effect) && !is.na(median_effect)) {
    other_median_effect - median_effect
  } else {
    NA_real_
  }

  global_dependent_fraction <- if (sum(!is.na(global_probs)) > 0) {
    fraction_true(global_probs, function(x) x >= DEPENDENCY_PROBABILITY_THRESHOLD)
  } else {
    fraction_true(global_effects, function(x) x <= CHRONOS_DEPENDENT_THRESHOLD)
  }

  common_row <- common_essential_lookup[[gene]]
  if (is.null(common_row)) {
    common_row <- list()
  }

  common_status <- pick(common_row, c("common_essential_status", "status"), "not_common_essential")
  common_evidence <- pick(common_row, c("evidence", "note", "notes"), "")
  is_common_essential <- grepl("common_essential", tolower(common_status), fixed = TRUE)

  sample_confidence <- if (relevant_n < MIN_RELEVANT_CELL_LINES) {
    "insufficient_sample_count"
  } else if (relevant_n <= LOW_CONFIDENCE_MAX_CELL_LINES) {
    "low_confidence_sample_count"
  } else {
    "normal_sample_count"
  }

  score_allowed <- ifelse(relevant_n >= MIN_RELEVANT_CELL_LINES, "yes", "no")

  strength_score <- dependency_strength_subscore(median_effect)
  prevalence_score <- if (!is.na(frac_prob_dependent)) frac_prob_dependent else frac_chronos_dependent
  selectivity_score <- selectivity_subscore(lineage_selectivity)

  dependency_score <- if (score_allowed == "yes") {
    mean(c(strength_score, prevalence_score, selectivity_score), na.rm = TRUE)
  } else {
    NA_real_
  }

  if (is.nan(dependency_score)) {
    dependency_score <- NA_real_
  }

  review_flags <- character()

  if (sample_confidence == "insufficient_sample_count") {
    review_flags <- c(review_flags, "score_not_calculated_fewer_than_5_cell_lines")
  }
  if (sample_confidence == "low_confidence_sample_count") {
    review_flags <- c(review_flags, "low_confidence_5_to_9_cell_lines")
  }
  if (is_common_essential) {
    review_flags <- c(review_flags, "common_essential")
  }
  if (length(outlier_ids) > 0) {
    review_flags <- c(review_flags, "outlier_cell_lines_present")
  }
  if (gene %in% setdiff(target_symbols, effect_gene_cols)) {
    review_flags <- c(review_flags, "missing_chronos_gene_effect")
  }
  if (gene %in% setdiff(target_symbols, probability_gene_cols)) {
    review_flags <- c(review_flags, "missing_dependency_probability")
  }

  if (length(review_flags) == 0) {
    review_flags <- "none"
  } else {
    review_flags <- paste(unique(review_flags), collapse = ";")
  }

  record_rows[[length(record_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    depmap_lineage = depmap_lineage,
    depmap_subtype = depmap_subtype,
    relevant_cell_line_count = as.character(relevant_n),
    other_lineage_cell_line_count = as.character(other_n),
    global_cell_line_count = as.character(global_n),
    median_chronos_gene_effect = fmt(median_effect),
    mean_chronos_gene_effect = fmt(mean_effect),
    q25_chronos_gene_effect = fmt(q25_effect),
    q75_chronos_gene_effect = fmt(q75_effect),
    iqr_chronos_gene_effect = fmt(iqr_effect),
    fraction_dependency_probability_ge_0_5 = fmt(frac_prob_dependent),
    fraction_chronos_le_neg_0_5 = fmt(frac_chronos_dependent),
    fraction_chronos_le_neg_1 = fmt(frac_chronos_strong),
    other_lineage_median_chronos_gene_effect = fmt(other_median_effect),
    cancer_lineage_selectivity = fmt(lineage_selectivity),
    global_dependent_fraction = fmt(global_dependent_fraction),
    common_essential_status = common_status,
    common_essential = ifelse(is_common_essential, "yes", "no"),
    outlier_cell_lines = collapse_values(outlier_ids),
    outlier_cell_line_count = as.character(length(outlier_ids)),
    dependency_strength_subscore = fmt(strength_score),
    dependency_prevalence_subscore = fmt(prevalence_score),
    dependency_selectivity_subscore = fmt(selectivity_score),
    dependency_score_0_1 = fmt(dependency_score),
    dependency_score_allowed = score_allowed,
    sample_confidence = sample_confidence,
    review_flags = review_flags,
    scoring_rule_version = SCORING_RULE_VERSION,
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date
  )

  common_rows[[length(common_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    common_essential_status = common_status,
    common_essential = ifelse(is_common_essential, "yes", "no"),
    global_dependent_fraction = fmt(global_dependent_fraction),
    common_essential_evidence = common_evidence,
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date
  )

  feature_quality <- sample_confidence
  if (score_allowed == "no") {
    feature_quality <- "insufficient_sample_count"
  }

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_relevant_cell_line_count",
    as.character(relevant_n),
    "",
    relevant_n,
    feature_quality,
    "Fewer than five relevant cell lines blocks dependency scoring; five to nine relevant cell lines are low confidence."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_median_chronos_gene_effect",
    fmt(median_effect),
    ifelse(score_allowed == "yes", fmt(strength_score), ""),
    relevant_n,
    feature_quality,
    "Lower Chronos values indicate stronger dependency."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_mean_chronos_gene_effect",
    fmt(mean_effect),
    "",
    relevant_n,
    feature_quality,
    "Mean Chronos effect is retained as a raw dependency descriptor."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_iqr_chronos_gene_effect",
    fmt(iqr_effect),
    "",
    relevant_n,
    feature_quality,
    "Interquartile range records heterogeneity across relevant cell lines."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_fraction_dependency_probability_ge_0_5",
    fmt(frac_prob_dependent),
    ifelse(score_allowed == "yes", fmt(prevalence_score), ""),
    relevant_n,
    feature_quality,
    "Fraction of relevant cell lines with dependency probability >= 0.5."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_fraction_chronos_le_neg_0_5",
    fmt(frac_chronos_dependent),
    "",
    relevant_n,
    feature_quality,
    "Fraction of relevant cell lines with Chronos gene effect <= -0.5."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_fraction_chronos_le_neg_1",
    fmt(frac_chronos_strong),
    "",
    relevant_n,
    feature_quality,
    "Fraction of relevant cell lines with Chronos gene effect <= -1."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_other_lineage_median_chronos_gene_effect",
    fmt(other_median_effect),
    "",
    other_n,
    ifelse(other_n > 0, "ok", "missing_background"),
    "Median Chronos effect across non-selected lineages."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_cancer_lineage_selectivity",
    fmt(lineage_selectivity),
    ifelse(score_allowed == "yes", fmt(selectivity_score), ""),
    relevant_n,
    feature_quality,
    "Positive values indicate stronger dependency in the selected cancer lineage than other lineages."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_global_dependent_fraction",
    fmt(global_dependent_fraction),
    "",
    global_n,
    ifelse(global_n > 0, "ok", "missing_global_background"),
    "Global dependency prevalence across all available DepMap models."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_common_essential_status",
    common_status,
    ifelse(is_common_essential, "1.0000", "0.0000"),
    global_n,
    ifelse(is_common_essential, "review", "ok"),
    "Common-essential status is a safety/eligibility flag, not positive target-validity evidence."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "depmap_outlier_cell_lines",
    collapse_values(outlier_ids),
    "",
    relevant_n,
    ifelse(length(outlier_ids) > 0, "review", "ok"),
    "Outlier cell lines have Chronos gene effect <= -1 and should be reviewed for biomarker context."
  )
}

# ---------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------

record_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "depmap_lineage",
  "depmap_subtype",
  "relevant_cell_line_count",
  "other_lineage_cell_line_count",
  "global_cell_line_count",
  "median_chronos_gene_effect",
  "mean_chronos_gene_effect",
  "q25_chronos_gene_effect",
  "q75_chronos_gene_effect",
  "iqr_chronos_gene_effect",
  "fraction_dependency_probability_ge_0_5",
  "fraction_chronos_le_neg_0_5",
  "fraction_chronos_le_neg_1",
  "other_lineage_median_chronos_gene_effect",
  "cancer_lineage_selectivity",
  "global_dependent_fraction",
  "common_essential_status",
  "common_essential",
  "outlier_cell_lines",
  "outlier_cell_line_count",
  "dependency_strength_subscore",
  "dependency_prevalence_subscore",
  "dependency_selectivity_subscore",
  "dependency_score_0_1",
  "dependency_score_allowed",
  "sample_confidence",
  "review_flags",
  "scoring_rule_version",
  "source_version",
  "retrieval_date"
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

per_cell_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "depmap_id",
  "cell_line",
  "lineage",
  "subtype",
  "chronos_gene_effect",
  "dependency_probability",
  "dependency_probability_ge_0_5",
  "chronos_le_neg_0_5",
  "chronos_le_neg_1"
)

common_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "common_essential_status",
  "common_essential",
  "global_dependent_fraction",
  "common_essential_evidence",
  "source_version",
  "retrieval_date"
)

outlier_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "depmap_id",
  "cell_line",
  "lineage",
  "subtype",
  "chronos_gene_effect",
  "dependency_probability",
  "outlier_rule"
)

write_tsv(OUT_RECORD, record_rows, record_fields)
write_tsv(OUT_FEATURE_VALUES, feature_rows, feature_fields)
write_tsv(OUT_PER_CELL, per_cell_rows, per_cell_fields)
write_tsv(OUT_COMMON_ESSENTIALS, common_rows, common_fields)
write_tsv(OUT_OUTLIERS, outlier_rows, outlier_fields)

record_df <- rows_to_df(record_rows, record_fields)

provenance_rows <- list(
  list(
    output = OUT_RECORD,
    data_source = "DepMap Chronos gene effect",
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date,
    access_mode = depmap_access_mode,
    refresh_policy = depmap_refresh_policy,
    input_table = DEPMAP_GENE_EFFECT,
    row_count = as.character(nrow(gene_effect)),
    relevant_cell_line_count = as.character(length(relevant_depmap_ids)),
    note = "Chronos gene-effect values are centered so nonessential genes are near 0 and common-essential genes near -1."
  ),
  list(
    output = OUT_RECORD,
    data_source = "DepMap dependency probability",
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date,
    access_mode = depmap_access_mode,
    refresh_policy = depmap_refresh_policy,
    input_table = DEPMAP_DEPENDENCY_PROBABILITY,
    row_count = as.character(nrow(dependency_probability)),
    relevant_cell_line_count = as.character(length(relevant_depmap_ids)),
    note = "Dependency probability >= 0.5 is used as the initial binary dependency threshold."
  ),
  list(
    output = OUT_COMMON_ESSENTIALS,
    data_source = "DepMap common-essential annotation",
    source_version = depmap_source_version,
    retrieval_date = depmap_retrieval_date,
    access_mode = depmap_access_mode,
    refresh_policy = depmap_refresh_policy,
    input_table = DEPMAP_COMMON_ESSENTIALS,
    row_count = as.character(nrow(common_essentials)),
    relevant_cell_line_count = "",
    note = "Common-essential status is retained for eligibility and safety review."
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
  "row_count",
  "relevant_cell_line_count",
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

score_values <- suppressWarnings(as.numeric(record_df$dependency_score_0_1))
high_dependency_count <- sum(score_values >= 0.75, na.rm = TRUE)
medium_dependency_count <- sum(score_values >= 0.45 & score_values < 0.75, na.rm = TRUE)
score_not_calculated_count <- sum(record_df$dependency_score_allowed == "no")
low_confidence_count <- sum(record_df$sample_confidence == "low_confidence_sample_count")
common_essential_count <- sum(record_df$common_essential == "yes")
outlier_target_count <- sum(suppressWarnings(as.numeric(record_df$outlier_cell_line_count)) > 0, na.rm = TRUE)

summary <- list(
  status = status,
  normalized_cancer_name = normalized_cancer_name,
  depmap_lineage = depmap_lineage,
  depmap_subtype = depmap_subtype,
  validated_target_count = length(target_symbols),
  relevant_cell_line_count = length(relevant_depmap_ids),
  background_cell_line_count = nrow(gene_effect),
  minimum_relevant_cell_lines_for_score = MIN_RELEVANT_CELL_LINES,
  low_confidence_cell_line_range = "5-9",
  dependency_probability_threshold = DEPENDENCY_PROBABILITY_THRESHOLD,
  chronos_dependent_threshold = CHRONOS_DEPENDENT_THRESHOLD,
  chronos_strong_dependent_threshold = CHRONOS_STRONG_DEPENDENT_THRESHOLD,
  targets_high_dependency = high_dependency_count,
  targets_medium_dependency = medium_dependency_count,
  targets_score_not_calculated = score_not_calculated_count,
  targets_low_confidence_sample_count = low_confidence_count,
  common_essential_targets = common_essential_count,
  targets_with_outlier_cell_lines = outlier_target_count,
  source_version = depmap_source_version,
  retrieval_date = depmap_retrieval_date,
  warnings = sum(issues_df$level == "WARNING"),
  errors = sum(issues_df$level == "ERROR"),
  outputs = list(
    dependency_record = OUT_RECORD,
    feature_values = OUT_FEATURE_VALUES,
    per_cell_line_dependency = OUT_PER_CELL,
    relevant_cell_lines = OUT_RELEVANT_CELL_LINES,
    common_essential_flags = OUT_COMMON_ESSENTIALS,
    outlier_cell_lines = OUT_OUTLIERS,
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

record_order <- order(score_values, decreasing = TRUE, na.last = TRUE)
record_df_ordered <- record_df[record_order, , drop = FALSE]

record_html_rows <- if (nrow(record_df_ordered) == 0) {
  "<tr><td colspan=\"10\">No DepMap dependency records produced.</td></tr>"
} else {
  paste(
    apply(record_df_ordered, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["approved_symbol"]]), "</td>",
        "<td>", escape_html(row[["relevant_cell_line_count"]]), "</td>",
        "<td>", escape_html(row[["median_chronos_gene_effect"]]), "</td>",
        "<td>", escape_html(row[["mean_chronos_gene_effect"]]), "</td>",
        "<td>", escape_html(row[["iqr_chronos_gene_effect"]]), "</td>",
        "<td>", escape_html(row[["fraction_dependency_probability_ge_0_5"]]), "</td>",
        "<td>", escape_html(row[["fraction_chronos_le_neg_0_5"]]), "</td>",
        "<td>", escape_html(row[["cancer_lineage_selectivity"]]), "</td>",
        "<td>", escape_html(row[["common_essential"]]), "</td>",
        "<td>", escape_html(row[["dependency_score_0_1"]]), "</td>",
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
  "<html><head><meta charset=\"utf-8\"><title>DepMap dependency analysis</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;line-height:1.45;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0;}",
  "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f3f3f3;}",
  "code{background:#f5f5f5;padding:2px 4px;}",
  "</style></head><body>\n",
  "<h1>DepMap dependency analysis</h1>\n",
  "<p>Status: <strong>", escape_html(status), "</strong></p>\n",
  "<h2>Context</h2>\n",
  "<ul>\n",
  "<li>Cancer: <code>", escape_html(normalized_cancer_name), "</code></li>\n",
  "<li>DepMap lineage: <code>", escape_html(depmap_lineage), "</code></li>\n",
  "<li>DepMap subtype: <code>", escape_html(depmap_subtype), "</code></li>\n",
  "<li>Relevant cell lines: <code>", length(relevant_depmap_ids), "</code></li>\n",
  "<li>Minimum cell lines for score calculation: <code>", MIN_RELEVANT_CELL_LINES, "</code></li>\n",
  "<li>Low-confidence range: <code>5-9</code></li>\n",
  "</ul>\n",
  "<h2>Dependency records</h2>\n",
  "<table><thead><tr>",
  "<th>Gene</th>",
  "<th>Relevant cell lines</th>",
  "<th>Median Chronos</th>",
  "<th>Mean Chronos</th>",
  "<th>IQR</th>",
  "<th>Dep prob >= 0.5</th>",
  "<th>Chronos <= -0.5</th>",
  "<th>Selectivity</th>",
  "<th>Common essential</th>",
  "<th>Score 0-1</th>",
  "</tr></thead><tbody>",
  record_html_rows,
  "</tbody></table>\n",
  "<h2>Issues</h2>\n",
  "<table><thead><tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr></thead><tbody>",
  issue_html_rows,
  "</tbody></table>\n",
  "<h2>Primary outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/depmap_dependency_record.tsv\">depmap_dependency_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_dependency_feature_values.tsv\">depmap_dependency_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_per_cell_line_dependency.tsv\">depmap_per_cell_line_dependency.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_relevant_cell_lines.tsv\">depmap_relevant_cell_lines.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_common_essential_flags.tsv\">depmap_common_essential_flags.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_dependency_outlier_cell_lines.tsv\">depmap_dependency_outlier_cell_lines.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_dependency_provenance.tsv\">depmap_dependency_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/depmap_dependency_summary.json\">depmap_dependency_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(report_html, con = OUT_REPORT)

cat("DepMap dependency analysis complete.\n")
cat("Status:", status, "\n")
cat("Targets:", length(target_symbols), "\n")
cat("Relevant cell lines:", length(relevant_depmap_ids), "\n")
cat("Targets with high dependency:", high_dependency_count, "\n")
cat("Targets with medium dependency:", medium_dependency_count, "\n")
cat("Targets without calculated score:", score_not_calculated_count, "\n")
cat("Common-essential targets:", common_essential_count, "\n")
cat("Targets with outlier cell lines:", outlier_target_count, "\n")
cat("Warnings:", sum(issues_df$level == "WARNING"), "\n")
cat("Errors:", sum(issues_df$level == "ERROR"), "\n")
cat("Outputs written to data/processed/ and outputs/.\n")

if (status == "FAIL") {
  stop(
    paste0(
      "DepMap dependency analysis failed. See ",
      OUT_ISSUES
    ),
    call. = FALSE
  )
}