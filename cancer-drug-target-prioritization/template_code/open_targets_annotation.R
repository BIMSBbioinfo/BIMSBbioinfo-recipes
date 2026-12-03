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
OPEN_TARGETS_CACHE <- "data/cached/open_targets/open_targets_evidence.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_ANNOTATION <- "data/processed/open_targets_annotation.tsv"
OUT_FEATURE_VALUES <- "data/processed/open_targets_feature_values.tsv"
OUT_MODALITY <- "data/processed/open_targets_modality_tractability.tsv"
OUT_SAFETY <- "data/processed/open_targets_safety_flags.tsv"
OUT_PUBLICATIONS <- "data/processed/open_targets_publication_seeds.tsv"
OUT_DISEASE_EVIDENCE <- "data/processed/open_targets_target_disease_evidence.tsv"
OUT_DISPLAY_ONLY <- "data/processed/open_targets_display_only_association.tsv"
OUT_PROVENANCE <- "data/processed/open_targets_annotation_provenance.tsv"
OUT_ISSUES <- "data/processed/open_targets_annotation_issues.csv"
OUT_SUMMARY <- "data/processed/open_targets_annotation_summary.json"
OUT_REPORT <- "outputs/open_targets_annotation_report.html"

SCORING_RULE_VERSION <- "open_targets_annotation_rules_v1.0"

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

as_number <- function(x, default = NA_real_) {
  value <- suppressWarnings(as.numeric(scalar(x, "")))
  if (is.na(value)) {
    return(default)
  }
  value
}

yes_no_score <- function(x) {
  value <- tolower(trimws(scalar(x, "")))
  if (value %in% c("yes", "true", "1", "y", "available", "known")) {
    return(1)
  }
  if (value %in% c("predicted", "possible", "partial")) {
    return(0.5)
  }
  0
}

label_score <- function(x) {
  value <- tolower(trimws(scalar(x, "")))

  if (value %in% c("strong", "high", "yes", "tractable", "available")) {
    return(1)
  }
  if (value %in% c("predicted", "medium", "moderate", "likely")) {
    return(0.65)
  }
  if (value %in% c("weak", "low", "possible")) {
    return(0.35)
  }
  if (value %in% c("", "none", "no", "not_available", "na", "n/a")) {
    return(0)
  }

  0
}

safety_penalty <- function(x) {
  value <- tolower(trimws(scalar(x, "")))

  if (value %in% c("", "none", "none_recorded", "no_known_signal", "not_available", "no")) {
    return(0)
  }
  if (grepl("review|monitor", value)) {
    return(0.25)
  }
  if (grepl("tox|adverse|warning|liability|safety", value)) {
    return(0.75)
  }
  if (grepl("contra|severe|lethal", value)) {
    return(1)
  }

  0.5
}

location_class <- function(x) {
  value <- tolower(trimws(scalar(x, "")))

  if (value == "") {
    return("not_available")
  }
  if (grepl("plasma membrane|cell surface|surface|extracellular|secreted", value)) {
    return("surface_or_extracellular")
  }
  if (grepl("nucleus|nuclear", value)) {
    return("nuclear")
  }
  if (grepl("cytosol|cytoplasm|intracellular|kinase", value)) {
    return("intracellular")
  }

  "other_or_mixed"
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

select_best_label <- function(values) {
  values <- unique(trimws(as.character(values)))
  values <- values[values != ""]

  if (length(values) == 0) {
    return("none")
  }

  scores <- vapply(values, label_score, numeric(1))
  values[which.max(scores)]
}

select_max_numeric <- function(values, default = 0) {
  nums <- suppressWarnings(as.numeric(values))
  nums <- nums[!is.na(nums)]
  if (length(nums) == 0) {
    return(default)
  }
  max(nums)
}

any_yes <- function(values) {
  scores <- vapply(values, yes_no_score, numeric(1))
  if (any(scores > 0)) "yes" else "no"
}

make_feature <- function(
  approved_symbol,
  ensembl_gene_id,
  feature_name,
  raw_value,
  normalized_subscore,
  destination_bucket,
  scoring_allowed,
  data_source,
  source_version,
  retrieval_date,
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
    data_source = data_source,
    source_version = source_version,
    retrieval_date = retrieval_date,
    sample_count = as.character(sample_count),
    scoring_rule_version = SCORING_RULE_VERSION,
    quality_flag = quality_flag,
    destination_bucket = destination_bucket,
    scoring_allowed = scoring_allowed,
    notes = notes
  )
}

# ---------------------------------------------------------------------
# Read upstream data
# ---------------------------------------------------------------------

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE)
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE)
open_targets_cache <- read_table_file(OPEN_TARGETS_CACHE, required = TRUE)
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE)

mapping <- if (nrow(cancer_mapping) > 0) row_as_list(cancer_mapping, 1) else list()

requested_modality <- pick(mapping, c("requested_modality"), "any")
requested_cancer_type <- pick(mapping, c("requested_cancer_type"), "")
normalized_cancer_name <- pick(mapping, c("normalized_cancer_name"), requested_cancer_type)
mapped_efo_id <- pick(mapping, c("opentargets_disease_id", "efo_id"), "")
mapped_disease_label <- pick(mapping, c("opentargets_disease_label"), normalized_cancer_name)

if (mapped_efo_id == "") {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "Mapped Open Targets EFO disease identifier is missing.")
}

target_symbol_col <- existing_field(validated_targets, c("approved_hgnc_symbol", "approved_symbol", "gene", "gene_symbol"))
target_ensembl_col <- existing_field(validated_targets, c("ensembl_gene_id", "ensembl_id", "ensembl"))

if (is.na(target_symbol_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated target table lacks an approved gene symbol column.")
}

if (is.na(target_ensembl_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated target table lacks an Ensembl gene ID column.")
}

target_rows <- list()
target_symbols <- character()
target_ensembl_ids <- character()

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
      target_ensembl_ids <- c(target_ensembl_ids, ensembl)
    }
  }
}

target_symbols <- unique(target_symbols)
target_ensembl_ids <- unique(target_ensembl_ids[target_ensembl_ids != ""])

if (length(target_symbols) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated targets were available.")
}

ot_source <- source_info(source_releases, c("Open Targets"))
source_version_default <- pick(ot_source, c("source_version", "release_or_snapshot", "version"), "")
retrieval_date <- pick(ot_source, c("access_date", "retrieval_date", "date"), "")
access_mode <- pick(ot_source, c("access_mode"), "cached_table")
refresh_policy <- pick(ot_source, c("refresh_policy"), "")

if (source_version_default == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "Open Targets", "No Open Targets source version is recorded.")
}

if (retrieval_date == "") {
  add_issue("WARNING", "SOURCE_RELEASES", "Open Targets", "No Open Targets retrieval or access date is recorded.")
}

if (length(target_symbols) <= 50) {
  recommended_retrieval_strategy <- "GraphQL API for individual targets"
} else {
  recommended_retrieval_strategy <- "downloaded Parquet datasets"
}

# ---------------------------------------------------------------------
# Match Open Targets rows by Ensembl ID/gene and EFO disease ID
# ---------------------------------------------------------------------

ot_rows_by_gene <- list()

if (nrow(open_targets_cache) > 0) {
  for (i in seq_len(nrow(open_targets_cache))) {
    row <- row_as_list(open_targets_cache, i)

    gene <- pick(row, c("approved_symbol", "gene", "gene_symbol"), "")
    ensembl <- pick(row, c("ensembl_gene_id", "target_id", "targetId", "target_ensembl_id"), "")
    disease_id <- pick(row, c("disease_id", "opentargets_disease_id", "efo_id", "diseaseId"), "")
    disease_label <- pick(row, c("disease_label", "opentargets_disease_label"), "")

    gene_match <- FALSE
    if (ensembl != "" && ensembl %in% target_ensembl_ids) {
      gene_match <- TRUE
    }
    if (!gene_match && gene != "" && gene %in% target_symbols) {
      gene_match <- TRUE
    }

    disease_match <- FALSE
    if (mapped_efo_id != "" && disease_id != "") {
      disease_match <- norm_text(disease_id) == norm_text(mapped_efo_id)
    }
    if (!disease_match && mapped_disease_label != "" && disease_label != "") {
      disease_match <- norm_text(disease_label) == norm_text(mapped_disease_label)
    }

    if (gene_match && disease_match) {
      resolved_symbol <- gene
      if (resolved_symbol == "") {
        idx <- match(ensembl, vapply(target_rows, function(x) x$ensembl_gene_id, character(1)))
        if (!is.na(idx)) {
          resolved_symbol <- target_rows[[idx]]$approved_symbol
        }
      }

      if (!is.null(ot_rows_by_gene[[resolved_symbol]])) {
        ot_rows_by_gene[[resolved_symbol]][[length(ot_rows_by_gene[[resolved_symbol]]) + 1]] <- row
      } else {
        ot_rows_by_gene[[resolved_symbol]] <- list(row)
      }
    }
  }
}

# ---------------------------------------------------------------------
# Build Open Targets annotation outputs
# ---------------------------------------------------------------------

annotation_rows <- list()
feature_rows <- list()
modality_rows <- list()
safety_rows <- list()
publication_rows <- list()
disease_evidence_rows <- list()
display_rows <- list()

for (target in target_rows) {
  gene <- target$approved_symbol
  ensembl <- target$ensembl_gene_id
  rows <- ot_rows_by_gene[[gene]]

  if (is.null(rows) || length(rows) == 0) {
    add_issue(
      "WARNING",
      "OPEN_TARGETS",
      gene,
      "No matching Open Targets record was found for this target and mapped disease."
    )

    annotation_rows[[length(annotation_rows) + 1]] <- list(
      approved_symbol = gene,
      ensembl_gene_id = ensembl,
      disease_id = mapped_efo_id,
      disease_label = mapped_disease_label,
      evidence_status = "missing",
      evidence_record_count = "0",
      tractability_small_molecule = "",
      tractability_antibody = "",
      tractability_degrader = "",
      known_drugs = "",
      maximum_clinical_phase = "",
      drug_modalities = "",
      subcellular_location = "",
      subcellular_location_class = "",
      target_safety_annotation = "",
      publications = "",
      target_disease_evidence_sources = "",
      clinical_precedent = "",
      overall_association_score_display_only = "",
      source_version = source_version_default
    )

    feature_rows[[length(feature_rows) + 1]] <- make_feature(
      gene,
      ensembl,
      "open_targets_record_available",
      "no",
      "",
      "quality_control",
      "no",
      "Open Targets",
      source_version_default,
      retrieval_date,
      0,
      "missing",
      "No target-disease Open Targets record was available."
    )

    next
  }

  small_label <- select_best_label(vapply(rows, function(row) pick(row, c("tractability_small_molecule", "small_molecule_tractability"), ""), character(1)))
  antibody_label <- select_best_label(vapply(rows, function(row) pick(row, c("tractability_antibody", "antibody_tractability"), ""), character(1)))
  degrader_label <- select_best_label(vapply(rows, function(row) pick(row, c("tractability_degrader", "protac_tractability", "degrader_tractability"), ""), character(1)))

  known_drugs <- any_yes(vapply(rows, function(row) pick(row, c("known_drugs", "has_known_drugs"), ""), character(1)))
  max_phase <- select_max_numeric(vapply(rows, function(row) pick(row, c("maximum_clinical_phase", "max_clinical_phase", "clinical_phase"), ""), character(1)), 0)

  drug_modalities <- collapse_values(unlist(lapply(rows, function(row) {
    split_values(pick(row, c("drug_modalities", "drug_modality", "known_drug_modalities"), ""))
  })))

  locations <- collapse_values(vapply(rows, function(row) pick(row, c("subcellular_location", "location"), ""), character(1)))
  location_cls <- location_class(locations)

  safety_annotations <- collapse_values(vapply(rows, function(row) pick(row, c("target_safety_annotation", "safety_annotation", "safety_signal"), ""), character(1)))
  safety_pen <- max(vapply(split_values(safety_annotations), safety_penalty, numeric(1)), 0)

  publications <- collapse_values(unlist(lapply(rows, function(row) {
    split_values(pick(row, c("publications", "publication_pmids", "pmids", "literature_pmids"), ""))
  })))

  evidence_sources <- collapse_values(unlist(lapply(rows, function(row) {
    split_values(pick(row, c("target_disease_evidence_sources", "evidence_sources", "datasource_ids", "data_sources"), ""))
  })))

  clinical_precedent <- any_yes(vapply(rows, function(row) pick(row, c("clinical_precedent", "known_drugs", "has_known_drugs"), ""), character(1)))

  association_values <- vapply(rows, function(row) {
    pick(row, c("overall_association_score_display_only", "overall_association_score", "association_score"), "")
  }, character(1))
  association_display <- select_max_numeric(association_values, NA_real_)

  source_versions <- collapse_values(vapply(rows, function(row) {
    pick(row, c("source_version", "release_or_snapshot"), source_version_default)
  }, character(1)))
  if (source_versions == "") {
    source_versions <- source_version_default
  }

  disease_id <- pick(rows[[1]], c("disease_id", "opentargets_disease_id", "efo_id", "diseaseId"), mapped_efo_id)
  disease_label <- pick(rows[[1]], c("disease_label", "opentargets_disease_label"), mapped_disease_label)

  small_score <- label_score(small_label)
  antibody_score <- label_score(antibody_label)
  degrader_score <- label_score(degrader_label)
  known_drug_score <- yes_no_score(known_drugs)
  phase_score <- min(max(max_phase, 0), 4) / 4

  annotation_rows[[length(annotation_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    disease_id = disease_id,
    disease_label = disease_label,
    evidence_status = "available",
    evidence_record_count = as.character(length(rows)),
    tractability_small_molecule = small_label,
    tractability_antibody = antibody_label,
    tractability_degrader = degrader_label,
    known_drugs = known_drugs,
    maximum_clinical_phase = as.character(max_phase),
    drug_modalities = drug_modalities,
    subcellular_location = locations,
    subcellular_location_class = location_cls,
    target_safety_annotation = safety_annotations,
    publications = publications,
    target_disease_evidence_sources = evidence_sources,
    clinical_precedent = clinical_precedent,
    overall_association_score_display_only = ifelse(is.na(association_display), "", sprintf("%.4f", association_display)),
    source_version = source_versions
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_tractability_small_molecule",
    small_label,
    sprintf("%.4f", small_score),
    "tractability",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Small-molecule tractability contributes to tractability and modality assignment."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_tractability_antibody",
    antibody_label,
    sprintf("%.4f", antibody_score),
    "tractability",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Antibody tractability contributes to biologic modality assignment."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_tractability_degrader",
    degrader_label,
    sprintf("%.4f", degrader_score),
    "tractability",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "PROTAC/degrader tractability contributes to degrader modality assignment."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_known_drugs",
    known_drugs,
    sprintf("%.4f", known_drug_score),
    "tractability_precedent",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Known drugs contribute to therapeutic precedent."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_maximum_clinical_phase",
    as.character(max_phase),
    sprintf("%.4f", phase_score),
    "tractability_precedent",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Maximum clinical phase contributes to clinical precedent."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_safety_annotation",
    safety_annotations,
    sprintf("%.4f", safety_pen),
    "safety_flags_and_penalties",
    "yes",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    ifelse(safety_pen > 0, "review", "ok"),
    "Safety annotations contribute to safety flags and penalties."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_subcellular_location",
    locations,
    "",
    "modality_assignment",
    "no",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Subcellular location is used for modality assignment rather than direct scoring."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_target_disease_evidence_sources",
    evidence_sources,
    "",
    "supporting_annotation_and_contradiction_checks",
    "no",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "ok",
    "Target-disease evidence sources are used for support and contradiction checks, not as direct final score input."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_publications",
    publications,
    "",
    "literature_search_seed",
    "no",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    ifelse(publications == "", "missing", "ok"),
    "Publications are retained as literature-search seeds."
  )

  feature_rows[[length(feature_rows) + 1]] <- make_feature(
    gene,
    ensembl,
    "open_targets_overall_association_score",
    ifelse(is.na(association_display), "", sprintf("%.4f", association_display)),
    "",
    "display_only",
    "no",
    "Open Targets",
    source_versions,
    retrieval_date,
    length(rows),
    "display_only",
    "The overall Open Targets association score is displayed only and must not be used in deterministic scoring."
  )

  modality_rows[[length(modality_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    modality = "small_molecule",
    tractability_label = small_label,
    tractability_score = sprintf("%.4f", small_score),
    subcellular_location_class = location_cls,
    requested_modality = requested_modality,
    source_version = source_versions
  )

  modality_rows[[length(modality_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    modality = "antibody",
    tractability_label = antibody_label,
    tractability_score = sprintf("%.4f", antibody_score),
    subcellular_location_class = location_cls,
    requested_modality = requested_modality,
    source_version = source_versions
  )

  modality_rows[[length(modality_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    modality = "protein_degrader",
    tractability_label = degrader_label,
    tractability_score = sprintf("%.4f", degrader_score),
    subcellular_location_class = location_cls,
    requested_modality = requested_modality,
    source_version = source_versions
  )

  safety_rows[[length(safety_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    target_safety_annotation = safety_annotations,
    safety_penalty = sprintf("%.4f", safety_pen),
    safety_flag = ifelse(safety_pen > 0, "review", "none_recorded"),
    source_version = source_versions,
    retrieval_date = retrieval_date
  )

  for (pmid in split_values(publications)) {
    publication_rows[[length(publication_rows) + 1]] <- list(
      approved_symbol = gene,
      ensembl_gene_id = ensembl,
      pmid = pmid,
      seed_source = "Open Targets",
      disease_id = disease_id,
      disease_label = disease_label,
      source_version = source_versions,
      retrieval_date = retrieval_date
    )
  }

  disease_evidence_rows[[length(disease_evidence_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    disease_id = disease_id,
    disease_label = disease_label,
    evidence_sources = evidence_sources,
    clinical_precedent = clinical_precedent,
    known_drugs = known_drugs,
    maximum_clinical_phase = as.character(max_phase),
    source_version = source_versions,
    retrieval_date = retrieval_date
  )

  display_rows[[length(display_rows) + 1]] <- list(
    approved_symbol = gene,
    ensembl_gene_id = ensembl,
    disease_id = disease_id,
    disease_label = disease_label,
    overall_association_score_display_only = ifelse(is.na(association_display), "", sprintf("%.4f", association_display)),
    scoring_allowed = "no",
    reason_not_scored = "Open Targets overall association score already integrates multiple evidence types and would double-count evidence collected by other workflow nodes.",
    source_version = source_versions,
    retrieval_date = retrieval_date
  )
}

# ---------------------------------------------------------------------
# Write tables
# ---------------------------------------------------------------------

annotation_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "disease_id",
  "disease_label",
  "evidence_status",
  "evidence_record_count",
  "tractability_small_molecule",
  "tractability_antibody",
  "tractability_degrader",
  "known_drugs",
  "maximum_clinical_phase",
  "drug_modalities",
  "subcellular_location",
  "subcellular_location_class",
  "target_safety_annotation",
  "publications",
  "target_disease_evidence_sources",
  "clinical_precedent",
  "overall_association_score_display_only",
  "source_version"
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
  "destination_bucket",
  "scoring_allowed",
  "notes"
)

modality_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "modality",
  "tractability_label",
  "tractability_score",
  "subcellular_location_class",
  "requested_modality",
  "source_version"
)

safety_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "target_safety_annotation",
  "safety_penalty",
  "safety_flag",
  "source_version",
  "retrieval_date"
)

publication_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "pmid",
  "seed_source",
  "disease_id",
  "disease_label",
  "source_version",
  "retrieval_date"
)

disease_evidence_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "disease_id",
  "disease_label",
  "evidence_sources",
  "clinical_precedent",
  "known_drugs",
  "maximum_clinical_phase",
  "source_version",
  "retrieval_date"
)

display_fields <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "disease_id",
  "disease_label",
  "overall_association_score_display_only",
  "scoring_allowed",
  "reason_not_scored",
  "source_version",
  "retrieval_date"
)

write_tsv(OUT_ANNOTATION, annotation_rows, annotation_fields)
write_tsv(OUT_FEATURE_VALUES, feature_rows, feature_fields)
write_tsv(OUT_MODALITY, modality_rows, modality_fields)
write_tsv(OUT_SAFETY, safety_rows, safety_fields)
write_tsv(OUT_PUBLICATIONS, publication_rows, publication_fields)
write_tsv(OUT_DISEASE_EVIDENCE, disease_evidence_rows, disease_evidence_fields)
write_tsv(OUT_DISPLAY_ONLY, display_rows, display_fields)

annotation_df <- rows_to_df(annotation_rows, annotation_fields)

targets_with_evidence <- sum(annotation_df$evidence_status == "available")
targets_missing_evidence <- sum(annotation_df$evidence_status == "missing")
targets_with_known_drugs <- sum(tolower(annotation_df$known_drugs) == "yes")
targets_with_phase_4 <- sum(suppressWarnings(as.numeric(annotation_df$maximum_clinical_phase)) >= 4, na.rm = TRUE)
targets_with_safety_review <- sum(vapply(annotation_df$target_safety_annotation, safety_penalty, numeric(1)) > 0)

provenance_rows <- list(
  list(
    output = OUT_ANNOTATION,
    data_source = "Open Targets",
    source_version = source_version_default,
    retrieval_date = retrieval_date,
    access_mode = access_mode,
    refresh_policy = refresh_policy,
    input_table = OPEN_TARGETS_CACHE,
    mapped_disease_id = mapped_efo_id,
    mapped_disease_label = mapped_disease_label,
    recommended_retrieval_strategy = recommended_retrieval_strategy,
    note = "Overall association score is display-only and is not used as a deterministic scoring input."
  ),
  list(
    output = OUT_FEATURE_VALUES,
    data_source = "Open Targets",
    source_version = source_version_default,
    retrieval_date = retrieval_date,
    access_mode = access_mode,
    refresh_policy = refresh_policy,
    input_table = OPEN_TARGETS_CACHE,
    mapped_disease_id = mapped_efo_id,
    mapped_disease_label = mapped_disease_label,
    recommended_retrieval_strategy = recommended_retrieval_strategy,
    note = "Allowed feature values are separated into scoring and non-scoring destinations."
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
  "mapped_disease_id",
  "mapped_disease_label",
  "recommended_retrieval_strategy",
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

summary <- list(
  status = status,
  requested_cancer_type = requested_cancer_type,
  normalized_cancer_name = normalized_cancer_name,
  mapped_efo_id = mapped_efo_id,
  mapped_disease_label = mapped_disease_label,
  requested_modality = requested_modality,
  target_count = length(target_symbols),
  targets_with_open_targets_evidence = targets_with_evidence,
  targets_missing_open_targets_evidence = targets_missing_evidence,
  targets_with_known_drugs = targets_with_known_drugs,
  targets_with_phase_4_drugs = targets_with_phase_4,
  targets_with_safety_review = targets_with_safety_review,
  overall_association_score_scoring_allowed = FALSE,
  source_version = source_version_default,
  retrieval_date = retrieval_date,
  access_mode = access_mode,
  recommended_retrieval_strategy = recommended_retrieval_strategy,
  warnings = sum(issues_df$level == "WARNING"),
  errors = sum(issues_df$level == "ERROR"),
  outputs = list(
    open_targets_annotation = OUT_ANNOTATION,
    open_targets_feature_values = OUT_FEATURE_VALUES,
    open_targets_modality_tractability = OUT_MODALITY,
    open_targets_safety_flags = OUT_SAFETY,
    open_targets_publication_seeds = OUT_PUBLICATIONS,
    open_targets_target_disease_evidence = OUT_DISEASE_EVIDENCE,
    open_targets_display_only_association = OUT_DISPLAY_ONLY,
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

annotation_order <- order(annotation_df$evidence_status, annotation_df$approved_symbol)
annotation_df <- annotation_df[annotation_order, , drop = FALSE]

annotation_html_rows <- if (nrow(annotation_df) == 0) {
  "<tr><td colspan=\"9\">No Open Targets annotations produced.</td></tr>"
} else {
  paste(
    apply(annotation_df, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["approved_symbol"]]), "</td>",
        "<td>", escape_html(row[["evidence_status"]]), "</td>",
        "<td>", escape_html(row[["tractability_small_molecule"]]), "</td>",
        "<td>", escape_html(row[["tractability_antibody"]]), "</td>",
        "<td>", escape_html(row[["tractability_degrader"]]), "</td>",
        "<td>", escape_html(row[["known_drugs"]]), "</td>",
        "<td>", escape_html(row[["maximum_clinical_phase"]]), "</td>",
        "<td>", escape_html(row[["target_safety_annotation"]]), "</td>",
        "<td>", escape_html(row[["overall_association_score_display_only"]]), "</td>",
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
  "<html><head><meta charset=\"utf-8\"><title>Open Targets annotation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;line-height:1.45;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0;}",
  "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f3f3f3;}",
  "code{background:#f5f5f5;padding:2px 4px;}",
  "</style></head><body>\n",
  "<h1>Open Targets annotation</h1>\n",
  "<p>Status: <strong>", escape_html(status), "</strong></p>\n",
  "<h2>Context</h2>\n",
  "<ul>\n",
  "<li>Disease ID: <code>", escape_html(mapped_efo_id), "</code></li>\n",
  "<li>Disease label: <code>", escape_html(mapped_disease_label), "</code></li>\n",
  "<li>Requested modality: <code>", escape_html(requested_modality), "</code></li>\n",
  "<li>Targets with evidence: <code>", targets_with_evidence, "</code></li>\n",
  "<li>Targets missing evidence: <code>", targets_missing_evidence, "</code></li>\n",
  "<li>Recommended retrieval strategy: <code>", escape_html(recommended_retrieval_strategy), "</code></li>\n",
  "</ul>\n",
  "<p>The Open Targets overall association score is retained only for display and is not used as a deterministic scoring input.</p>\n",
  "<h2>Annotations</h2>\n",
  "<table><thead><tr>",
  "<th>Gene</th>",
  "<th>Status</th>",
  "<th>Small molecule</th>",
  "<th>Antibody</th>",
  "<th>Degrader</th>",
  "<th>Known drugs</th>",
  "<th>Max phase</th>",
  "<th>Safety annotation</th>",
  "<th>Association score display-only</th>",
  "</tr></thead><tbody>",
  annotation_html_rows,
  "</tbody></table>\n",
  "<h2>Issues</h2>\n",
  "<table><thead><tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr></thead><tbody>",
  issue_html_rows,
  "</tbody></table>\n",
  "<h2>Primary outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/open_targets_annotation.tsv\">open_targets_annotation.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_feature_values.tsv\">open_targets_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_modality_tractability.tsv\">open_targets_modality_tractability.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_safety_flags.tsv\">open_targets_safety_flags.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_publication_seeds.tsv\">open_targets_publication_seeds.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_target_disease_evidence.tsv\">open_targets_target_disease_evidence.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_display_only_association.tsv\">open_targets_display_only_association.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_annotation_provenance.tsv\">open_targets_annotation_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/open_targets_annotation_summary.json\">open_targets_annotation_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(report_html, con = OUT_REPORT)

cat("Open Targets annotation complete.\n")
cat("Status:", status, "\n")
cat("Targets:", length(target_symbols), "\n")
cat("Targets with evidence:", targets_with_evidence, "\n")
cat("Targets missing evidence:", targets_missing_evidence, "\n")
cat("Targets with known drugs:", targets_with_known_drugs, "\n")
cat("Targets with phase 4 drugs:", targets_with_phase_4, "\n")
cat("Targets with safety review:", targets_with_safety_review, "\n")
cat("Overall association score scoring allowed: no\n")
cat("Warnings:", sum(issues_df$level == "WARNING"), "\n")
cat("Errors:", sum(issues_df$level == "ERROR"), "\n")
cat("Outputs written to data/processed/ and outputs/.\n")

if (status == "FAIL") {
  stop(
    paste0(
      "Open Targets annotation failed. See ",
      OUT_ISSUES
    ),
    call. = FALSE
  )
}