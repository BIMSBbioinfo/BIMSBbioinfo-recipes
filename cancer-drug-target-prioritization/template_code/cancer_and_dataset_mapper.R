#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

# ---------------------------------------------------------------------
# Output paths
# ---------------------------------------------------------------------

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

VALIDATED_CONTEXT <- "data/processed/validated_cancer_context.json"
VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPINGS <- "config/cancer_mappings.tsv"
CRITICAL_TISSUES <- "config/critical_tissues.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
OUT_CONTEXT <- "data/processed/evidence_collection_context.tsv"
OUT_CRITICAL_TISSUES <- "data/processed/critical_tissue_context.tsv"
OUT_PROVENANCE <- "data/processed/cancer_dataset_mapping_provenance.tsv"
OUT_ISSUES <- "data/processed/cancer_dataset_mapping_issues.csv"
OUT_SUMMARY <- "data/processed/cancer_dataset_mapping_summary.json"
OUT_REPORT <- "outputs/cancer_dataset_mapping_report.html"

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

clean_text <- function(x) {
  trimws(as.character(x))
}

split_values <- function(value) {
  value <- scalar(value, "")
  if (value == "") {
    return(character())
  }

  parts <- unlist(strsplit(value, "[;|,]", perl = TRUE), use.names = FALSE)
  parts <- trimws(parts)
  parts[parts != ""]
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

json_read <- function(path) {
  if (!file.exists(path)) {
    add_issue("ERROR", "FILE", path, paste0("Required file does not exist: ", path))
    return(list())
  }

  tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) {
      add_issue("ERROR", "FILE", path, paste0("Could not parse JSON: ", conditionMessage(e)))
      list()
    }
  )
}

make_candidate_terms <- function(row) {
  fields <- c(
    "requested_cancer_type",
    "user_cancer_name",
    "cancer_type",
    "normalized_cancer_name",
    "cancer_name",
    "disease_label",
    "opentargets_disease_label",
    "hpa_cancer_label",
    "oncotree_code",
    "efo_id",
    "opentargets_disease_id",
    "cancer_aliases",
    "aliases",
    "synonyms"
  )

  values <- character()

  for (field in fields) {
    value <- pick(row, field, "")
    if (value != "") {
      values <- c(values, value, split_values(value))
    }
  }

  unique(values[values != ""])
}

get_source_row <- function(source_releases, source_patterns) {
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
    for (pattern in source_patterns) {
      if (grepl(pattern, source_name, ignore.case = TRUE)) {
        return(row)
      }
    }
  }

  list()
}

# ---------------------------------------------------------------------
# Read validated inputs
# ---------------------------------------------------------------------

validated_context <- json_read(VALIDATED_CONTEXT)
validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE)
cancer_mappings <- read_table_file(CANCER_MAPPINGS, required = TRUE)
critical_tissues <- read_table_file(CRITICAL_TISSUES, required = TRUE)
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE)

requested_cancer_type <- pick(
  validated_context,
  c("requested_cancer_type", "cancer_type", "cancer_type_input"),
  ""
)

requested_modality <- pick(
  validated_context,
  c("requested_modality_normalized", "requested_modality", "treatment_modality"),
  "any"
)

scoring_profile_version <- pick(
  validated_context,
  c("scoring_profile_version"),
  "default"
)

if (requested_cancer_type == "") {
  add_issue("ERROR", "VALIDATED_CONTEXT", VALIDATED_CONTEXT, "Validated cancer context does not contain requested_cancer_type.")
}

if (requested_modality == "") {
  requested_modality <- "any"
}

target_symbol_col <- existing_field(
  validated_targets,
  c("approved_hgnc_symbol", "approved_symbol", "gene", "gene_symbol")
)

target_genes <- character()
if (!is.na(target_symbol_col) && nrow(validated_targets) > 0) {
  target_genes <- unique(trimws(as.character(validated_targets[[target_symbol_col]])))
  target_genes <- target_genes[target_genes != ""]
}

if (length(target_genes) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated target genes were available for dataset mapping.")
}

# ---------------------------------------------------------------------
# Map requested cancer to approved mapping row
# ---------------------------------------------------------------------

mapping_matches <- integer()

if (nrow(cancer_mappings) > 0 && requested_cancer_type != "") {
  requested_key <- norm_text(requested_cancer_type)

  for (i in seq_len(nrow(cancer_mappings))) {
    row <- row_as_list(cancer_mappings, i)
    terms <- make_candidate_terms(row)
    term_keys <- unique(vapply(terms, norm_text, character(1)))

    if (requested_key %in% term_keys) {
      mapping_matches <- c(mapping_matches, i)
    }
  }
}

if (length(mapping_matches) == 0) {
  add_issue(
    "ERROR",
    "CANCER_MAPPINGS",
    requested_cancer_type,
    "Requested cancer type does not match any row in the approved cancer mapping table."
  )
  selected_mapping <- list()
} else if (length(mapping_matches) > 1) {
  add_issue(
    "ERROR",
    "CANCER_MAPPINGS",
    requested_cancer_type,
    paste0("Requested cancer type maps to multiple rows: ", paste(mapping_matches, collapse = ", "))
  )
  selected_mapping <- row_as_list(cancer_mappings, mapping_matches[1])
} else {
  selected_mapping <- row_as_list(cancer_mappings, mapping_matches[1])
}

# ---------------------------------------------------------------------
# Extract required mapping fields
# ---------------------------------------------------------------------

normalized_cancer_name <- pick(
  selected_mapping,
  c("normalized_cancer_name", "cancer_name", "cancer_type", "requested_cancer_type"),
  requested_cancer_type
)

tcga_projects <- split_values(pick(selected_mapping, c("tcga_projects", "tcga_project", "gdc_project"), ""))
gdc_primary_site <- pick(selected_mapping, c("gdc_primary_site", "primary_site"), "")
depmap_lineage <- pick(selected_mapping, c("depmap_lineage", "depmap_primary_disease", "lineage"), "")
depmap_subtype <- pick(selected_mapping, c("depmap_subtype", "depmap_molecular_subtype", "subtype"), "")
gtex_normal_tissues <- split_values(pick(selected_mapping, c("gtex_normal_tissues", "gtex_tissues", "normal_comparison"), ""))
hpa_cancer_label <- pick(selected_mapping, c("hpa_cancer_label", "hpa_cancer"), "")
hpa_normal_tissues <- split_values(pick(selected_mapping, c("hpa_normal_tissues", "hpa_tissues"), ""))
efo_id <- pick(selected_mapping, c("efo_id", "opentargets_disease_id", "open_targets_efo_id"), "")
opentargets_disease_id <- efo_id
opentargets_disease_label <- pick(
  selected_mapping,
  c("opentargets_disease_label", "open_targets_disease_label", "disease_label"),
  normalized_cancer_name
)
critical_tissue_names <- split_values(pick(selected_mapping, c("critical_tissues", "critical_normal_tissues"), ""))
external_validation_cohorts <- split_values(pick(selected_mapping, c("external_validation_cohorts", "validation_cohorts"), ""))
mapping_status <- pick(selected_mapping, c("mapping_status", "status"), "approved_mapping")
mapping_version <- pick(selected_mapping, c("mapping_version", "version"), "")

# ---------------------------------------------------------------------
# Required field checks
# ---------------------------------------------------------------------

if (normalized_cancer_name == "") {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks normalized_cancer_name.")
}

if (length(tcga_projects) == 0) {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks TCGA/GDC project identifier.")
}

if (depmap_lineage == "") {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks DepMap lineage.")
}

if (length(gtex_normal_tissues) == 0) {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks GTEx normal tissue mapping.")
}

if (hpa_cancer_label == "") {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks Human Protein Atlas cancer label.")
}

if (length(hpa_normal_tissues) == 0) {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks Human Protein Atlas normal tissue mapping.")
}

if (efo_id == "") {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks Open Targets EFO disease identifier.")
}

if (length(critical_tissue_names) == 0) {
  add_issue("ERROR", "CANCER_MAPPINGS", requested_cancer_type, "Mapped cancer row lacks critical normal tissues.")
}

if (depmap_subtype == "") {
  add_issue("WARNING", "CANCER_MAPPINGS", requested_cancer_type, "No DepMap subtype was provided. Downstream DepMap matching will use lineage only.")
}

if (mapping_version == "") {
  source_row <- get_source_row(source_releases, c("Cancer mappings", "cancer"))
  mapping_version <- pick(source_row, c("source_version", "release_or_snapshot", "version"), "")
}

if (mapping_version == "") {
  add_issue("WARNING", "CANCER_MAPPINGS", CANCER_MAPPINGS, "Cancer mapping table has no explicit mapping version.")
}

# ---------------------------------------------------------------------
# Critical tissue context
# ---------------------------------------------------------------------

critical_rows <- list()

if (nrow(critical_tissues) > 0) {
  for (i in seq_len(nrow(critical_tissues))) {
    row <- row_as_list(critical_tissues, i)

    row_cancer <- pick(row, c("cancer_type", "normalized_cancer_name", "requested_cancer_type"), "")
    row_modality <- pick(row, c("modality", "treatment_modality"), "any")
    row_tissue <- pick(row, c("critical_tissue", "critical_normal_tissue", "normal_tissue", "tissue"), "")

    cancer_match <- norm_text(row_cancer) == norm_text(normalized_cancer_name) ||
      norm_text(row_cancer) == norm_text(requested_cancer_type)

    modality_match <- tolower(row_modality) %in% c("any", tolower(requested_modality))

    tissue_match <- row_tissue %in% critical_tissue_names ||
      norm_text(row_tissue) %in% vapply(critical_tissue_names, norm_text, character(1))

    if (cancer_match && modality_match && (length(critical_tissue_names) == 0 || tissue_match)) {
      critical_rows[[length(critical_rows) + 1]] <- list(
        requested_cancer_type = requested_cancer_type,
        normalized_cancer_name = normalized_cancer_name,
        requested_modality = requested_modality,
        critical_tissue = row_tissue,
        criticality = pick(row, c("criticality", "severity", "risk_level"), "not_specified"),
        reason = pick(row, c("reason", "rationale", "note", "notes"), ""),
        source = CRITICAL_TISSUES,
        mapping_version = mapping_version
      )
    }
  }
}

if (length(critical_rows) == 0 && length(critical_tissue_names) > 0) {
  for (tissue in critical_tissue_names) {
    critical_rows[[length(critical_rows) + 1]] <- list(
      requested_cancer_type = requested_cancer_type,
      normalized_cancer_name = normalized_cancer_name,
      requested_modality = requested_modality,
      critical_tissue = tissue,
      criticality = "not_specified",
      reason = "Critical tissue listed in approved cancer mapping table.",
      source = CANCER_MAPPINGS,
      mapping_version = mapping_version
    )
  }
}

if (length(critical_rows) == 0) {
  add_issue(
    "ERROR",
    "CRITICAL_TISSUES",
    requested_cancer_type,
    "No critical tissue context could be produced."
  )
}

# ---------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------

cancer_mapping_source <- get_source_row(source_releases, c("Cancer mappings", "cancer"))
critical_tissue_source <- get_source_row(source_releases, c("Critical", "tissue"))
depmap_source <- get_source_row(source_releases, c("DepMap"))
gdc_source <- get_source_row(source_releases, c("TCGA", "GDC"))
gtex_hpa_source <- get_source_row(source_releases, c("GTEx", "HPA", "normal"))
opentargets_source <- get_source_row(source_releases, c("Open Targets"))

provenance_rows <- list(
  list(
    output = OUT_MAPPING,
    data_source = "Cancer mappings",
    source_version = pick(cancer_mapping_source, c("source_version", "release_or_snapshot", "version"), mapping_version),
    retrieval_date = pick(cancer_mapping_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = CANCER_MAPPINGS,
    role = "Approved cancer-to-dataset mapping table."
  ),
  list(
    output = OUT_CRITICAL_TISSUES,
    data_source = "Critical tissues",
    source_version = pick(critical_tissue_source, c("source_version", "release_or_snapshot", "version"), mapping_version),
    retrieval_date = pick(critical_tissue_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = CRITICAL_TISSUES,
    role = "Critical normal tissue mapping for safety interpretation."
  ),
  list(
    output = OUT_CONTEXT,
    data_source = "DepMap",
    source_version = pick(depmap_source, c("source_version", "release_or_snapshot", "version"), ""),
    retrieval_date = pick(depmap_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = "data/cached/depmap",
    role = "Lineage and subtype identifiers for dependency evidence collection."
  ),
  list(
    output = OUT_CONTEXT,
    data_source = "TCGA/GDC",
    source_version = pick(gdc_source, c("source_version", "release_or_snapshot", "version"), ""),
    retrieval_date = pick(gdc_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = "data/cached/gdc",
    role = "Project identifier for patient-genomics evidence collection."
  ),
  list(
    output = OUT_CONTEXT,
    data_source = "GTEx/HPA",
    source_version = pick(gtex_hpa_source, c("source_version", "release_or_snapshot", "version"), ""),
    retrieval_date = pick(gtex_hpa_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = "data/cached/expression",
    role = "Normal tissue labels for RNA and protein safety evidence collection."
  ),
  list(
    output = OUT_CONTEXT,
    data_source = "Open Targets",
    source_version = pick(opentargets_source, c("source_version", "release_or_snapshot", "version"), ""),
    retrieval_date = pick(opentargets_source, c("access_date", "retrieval_date", "date"), ""),
    source_file = "data/cached/open_targets",
    role = "EFO disease identifier for target-disease evidence collection."
  )
)

for (row in provenance_rows) {
  if (row$source_version == "") {
    add_issue("WARNING", "PROVENANCE", row$data_source, "No source version was available for this mapped dataset source.")
  }
  if (row$retrieval_date == "") {
    add_issue("WARNING", "PROVENANCE", row$data_source, "No retrieval or access date was available for this mapped dataset source.")
  }
}

# ---------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------

mapping_fields <- c(
  "requested_cancer_type",
  "normalized_cancer_name",
  "requested_modality",
  "scoring_profile_version",
  "tcga_projects",
  "gdc_primary_site",
  "depmap_lineage",
  "depmap_subtype",
  "gtex_normal_tissues",
  "hpa_cancer_label",
  "hpa_normal_tissues",
  "efo_id",
  "opentargets_disease_id",
  "opentargets_disease_label",
  "critical_tissues",
  "external_validation_cohorts",
  "target_count",
  "mapping_status",
  "mapping_version",
  "mapping_source",
  "manual_review_required"
)

mapping_row <- list(
  requested_cancer_type = requested_cancer_type,
  normalized_cancer_name = normalized_cancer_name,
  requested_modality = requested_modality,
  scoring_profile_version = scoring_profile_version,
  tcga_projects = paste(tcga_projects, collapse = ";"),
  gdc_primary_site = gdc_primary_site,
  depmap_lineage = depmap_lineage,
  depmap_subtype = depmap_subtype,
  gtex_normal_tissues = paste(gtex_normal_tissues, collapse = ";"),
  hpa_cancer_label = hpa_cancer_label,
  hpa_normal_tissues = paste(hpa_normal_tissues, collapse = ";"),
  efo_id = efo_id,
  opentargets_disease_id = opentargets_disease_id,
  opentargets_disease_label = opentargets_disease_label,
  critical_tissues = paste(critical_tissue_names, collapse = ";"),
  external_validation_cohorts = paste(external_validation_cohorts, collapse = ";"),
  target_count = as.character(length(target_genes)),
  mapping_status = mapping_status,
  mapping_version = mapping_version,
  mapping_source = CANCER_MAPPINGS,
  manual_review_required = ifelse(length(mapping_matches) == 1, "no", "yes")
)

write_tsv(OUT_MAPPING, list(mapping_row), mapping_fields)

context_fields <- c(
  "context_name",
  "context_value",
  "source_table",
  "mapping_version"
)

context_rows <- list(
  list(context_name = "requested_cancer_type", context_value = requested_cancer_type, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "normalized_cancer_name", context_value = normalized_cancer_name, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "requested_modality", context_value = requested_modality, source_table = VALIDATED_CONTEXT, mapping_version = mapping_version),
  list(context_name = "tcga_projects", context_value = paste(tcga_projects, collapse = ";"), source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "gdc_primary_site", context_value = gdc_primary_site, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "depmap_lineage", context_value = depmap_lineage, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "depmap_subtype", context_value = depmap_subtype, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "gtex_normal_tissues", context_value = paste(gtex_normal_tissues, collapse = ";"), source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "hpa_cancer_label", context_value = hpa_cancer_label, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "hpa_normal_tissues", context_value = paste(hpa_normal_tissues, collapse = ";"), source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "efo_id", context_value = efo_id, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "opentargets_disease_label", context_value = opentargets_disease_label, source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "critical_tissues", context_value = paste(critical_tissue_names, collapse = ";"), source_table = CANCER_MAPPINGS, mapping_version = mapping_version),
  list(context_name = "external_validation_cohorts", context_value = paste(external_validation_cohorts, collapse = ";"), source_table = CANCER_MAPPINGS, mapping_version = mapping_version)
)

write_tsv(OUT_CONTEXT, context_rows, context_fields)

critical_fields <- c(
  "requested_cancer_type",
  "normalized_cancer_name",
  "requested_modality",
  "critical_tissue",
  "criticality",
  "reason",
  "source",
  "mapping_version"
)

write_tsv(OUT_CRITICAL_TISSUES, critical_rows, critical_fields)

provenance_fields <- c(
  "output",
  "data_source",
  "source_version",
  "retrieval_date",
  "source_file",
  "role"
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
  requested_modality = requested_modality,
  scoring_profile_version = scoring_profile_version,
  target_count = length(target_genes),
  tcga_projects = tcga_projects,
  gdc_primary_site = gdc_primary_site,
  depmap_lineage = depmap_lineage,
  depmap_subtype = depmap_subtype,
  gtex_normal_tissues = gtex_normal_tissues,
  hpa_cancer_label = hpa_cancer_label,
  hpa_normal_tissues = hpa_normal_tissues,
  efo_id = efo_id,
  opentargets_disease_id = opentargets_disease_id,
  opentargets_disease_label = opentargets_disease_label,
  critical_tissues = critical_tissue_names,
  external_validation_cohorts = external_validation_cohorts,
  mapping_version = mapping_version,
  mapping_source = CANCER_MAPPINGS,
  warnings = sum(issues_df$level == "WARNING"),
  errors = sum(issues_df$level == "ERROR"),
  outputs = list(
    cancer_dataset_mapping = OUT_MAPPING,
    evidence_collection_context = OUT_CONTEXT,
    critical_tissue_context = OUT_CRITICAL_TISSUES,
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

issue_rows <- if (nrow(issues_df) == 0) {
  "<tr><td colspan=\"4\">No mapping issues detected.</td></tr>"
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

critical_html_rows <- if (length(critical_rows) == 0) {
  "<tr><td colspan=\"4\">No critical tissue rows produced.</td></tr>"
} else {
  paste(
    vapply(critical_rows, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row$critical_tissue), "</td>",
        "<td>", escape_html(row$criticality), "</td>",
        "<td>", escape_html(row$reason), "</td>",
        "<td>", escape_html(row$source), "</td>",
        "</tr>"
      )
    }, character(1)),
    collapse = "\n"
  )
}

report_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Cancer dataset mapping</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;line-height:1.45;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0;}",
  "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f3f3f3;}",
  "code{background:#f5f5f5;padding:2px 4px;}",
  "</style></head><body>\n",
  "<h1>Cancer dataset mapping</h1>\n",
  "<p>Status: <strong>", escape_html(status), "</strong></p>\n",
  "<h2>Mapped indication</h2>\n",
  "<ul>\n",
  "<li>Requested cancer type: <code>", escape_html(requested_cancer_type), "</code></li>\n",
  "<li>Normalized cancer name: <code>", escape_html(normalized_cancer_name), "</code></li>\n",
  "<li>Requested modality: <code>", escape_html(requested_modality), "</code></li>\n",
  "<li>TCGA/GDC project(s): <code>", escape_html(paste(tcga_projects, collapse = ";")), "</code></li>\n",
  "<li>DepMap lineage: <code>", escape_html(depmap_lineage), "</code></li>\n",
  "<li>DepMap subtype: <code>", escape_html(depmap_subtype), "</code></li>\n",
  "<li>GTEx normal tissue(s): <code>", escape_html(paste(gtex_normal_tissues, collapse = ";")), "</code></li>\n",
  "<li>HPA cancer label: <code>", escape_html(hpa_cancer_label), "</code></li>\n",
  "<li>HPA normal tissue(s): <code>", escape_html(paste(hpa_normal_tissues, collapse = ";")), "</code></li>\n",
  "<li>Open Targets EFO disease identifier: <code>", escape_html(efo_id), "</code></li>\n",
  "<li>Open Targets disease label: <code>", escape_html(opentargets_disease_label), "</code></li>\n",
  "<li>Mapping version: <code>", escape_html(mapping_version), "</code></li>\n",
  "</ul>\n",
  "<h2>Critical tissue context</h2>\n",
  "<table><thead><tr><th>Tissue</th><th>Criticality</th><th>Reason</th><th>Source</th></tr></thead><tbody>",
  critical_html_rows,
  "</tbody></table>\n",
  "<h2>Mapping issues</h2>\n",
  "<table><thead><tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr></thead><tbody>",
  issue_rows,
  "</tbody></table>\n",
  "<h2>Primary outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/cancer_dataset_mapping.tsv\">cancer_dataset_mapping.tsv</a></li>\n",
  "<li><a href=\"../data/processed/evidence_collection_context.tsv\">evidence_collection_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/critical_tissue_context.tsv\">critical_tissue_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/cancer_dataset_mapping_provenance.tsv\">cancer_dataset_mapping_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/cancer_dataset_mapping_summary.json\">cancer_dataset_mapping_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(report_html, con = OUT_REPORT)

cat("Mapped cancer indication to dataset identifiers.\n")
cat("Status:", status, "\n")
cat("Cancer:", normalized_cancer_name, "\n")
cat("TCGA/GDC project(s):", paste(tcga_projects, collapse = ";"), "\n")
cat("DepMap lineage:", depmap_lineage, "\n")
cat("Open Targets EFO disease identifier:", efo_id, "\n")
cat("Critical tissues:", paste(critical_tissue_names, collapse = ";"), "\n")
cat("Warnings:", sum(issues_df$level == "WARNING"), "\n")
cat("Errors:", sum(issues_df$level == "ERROR"), "\n")
cat("Outputs written to data/processed/ and outputs/.\n")

if (status == "FAIL") {
  stop(
    paste0(
      "Cancer dataset mapping failed. See ",
      OUT_ISSUES
    ),
    call. = FALSE
  )
}