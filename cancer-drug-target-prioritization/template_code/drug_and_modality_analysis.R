#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("src/chembl", recursive = TRUE, showWarnings = FALSE)

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
CHEMBL_ACTIVITY <- "data/cached/chembl/chembl_activity.tsv"
OPEN_TARGETS_TRACTABILITY <- "data/processed/open_targets_modality_tractability.tsv"
OPEN_TARGETS_ANNOTATION <- "data/processed/open_targets_annotation.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"

OUT_RECORD <- "data/processed/drug_and_modality_record.tsv"
OUT_FEATURE_VALUES <- "data/processed/drug_and_modality_feature_values.tsv"
OUT_RETAINED_ACTIVITIES <- "data/processed/chembl_retained_activity_evidence.tsv"
OUT_REJECTED_ACTIVITIES <- "data/processed/chembl_rejected_activity_evidence.tsv"
OUT_COMPOUNDS <- "data/processed/known_compounds_and_clinical_candidates.tsv"
OUT_MODALITY_ASSIGNMENT <- "data/processed/modality_assignment.tsv"
OUT_PROTEIN_STRUCTURE <- "data/processed/protein_class_and_structure_context.tsv"
OUT_PROVENANCE <- "data/processed/drug_and_modality_provenance.tsv"
OUT_ISSUES <- "data/processed/drug_and_modality_issues.csv"
OUT_SUMMARY <- "data/processed/drug_and_modality_summary.json"
OUT_REPORT <- "outputs/drug_and_modality_analysis_report.html"
OUT_ADAPTER_NOTES <- "src/chembl/drug_and_modality_adapter_notes.md"

POTENT_NM <- 100
WEAK_NM <- 10000
MIN_TARGET_CONFIDENCE <- 8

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
  if (length(x) == 0) return(default)

  x_chr <- trimws(as.character(x))
  x_chr[is.na(x_chr) | x_chr == ""] <- NA_character_

  value <- suppressWarnings(as.numeric(x_chr))
  value[is.nan(value)] <- NA_real_

  if (!is.na(default)) {
    value[is.na(value)] <- default
  }

  if (length(value) == 1) return(value[[1]])
  value
}

fmt <- function(x, digits = 5) {
  if (length(x) == 0) return("")
  if (length(x) > 1) {
    return(paste(vapply(x, fmt, character(1), digits = digits), collapse = ";"))
  }
  if (is.na(x) || is.infinite(x)) return("")
  as.character(round(as.numeric(x), digits))
}

collapse_unique <- function(x) {
  x <- trimws(as.character(x))
  x <- x[!is.na(x) & x != ""]
  x <- unique(x)
  if (length(x) == 0) return("")
  paste(x, collapse = ";")
}

safe_min <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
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

potency_score <- function(best_nm) {
  if (is.na(best_nm)) return(0)
  if (best_nm <= POTENT_NM) return(1)
  if (best_nm >= WEAK_NM) return(0)
  clamp(1 - ((log10(best_nm) - log10(POTENT_NM)) / (log10(WEAK_NM) - log10(POTENT_NM))))
}

clinical_phase_score <- function(phase) {
  if (is.na(phase)) return(0)
  clamp(phase / 4)
}

tractability_label_score <- function(label) {
  label <- tolower(trimws(as.character(label)))
  if (label %in% c("strong", "high", "clinical_precedent")) return(1)
  if (label %in% c("predicted", "medium", "moderate")) return(0.65)
  if (label %in% c("weak", "low")) return(0.3)
  0
}

normalise_modality <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)

  if (x %in% c("small_molecule", "small_molecule_inhibitor", "inhibitor")) return("small_molecule_inhibitor")
  if (x %in% c("small_molecule_activator", "activator")) return("small_molecule_activator")
  if (x %in% c("degrader", "protein_degrader", "protac", "molecular_glue", "glue")) return("molecular_glue_or_degrader")
  if (x %in% c("antibody", "monoclonal_antibody", "mab")) return("antibody")
  if (x %in% c("adc", "antibody_drug_conjugate")) return("ADC")
  if (x %in% c("bispecific", "bispecific_antibody")) return("bispecific")
  if (x %in% c("car_t", "cart", "car_t_cell", "car-t")) return("CAR_T")
  if (x %in% c("rna", "rna_based", "sirna", "antisense", "aso", "rna_suppression")) return("RNA_based_suppression")
  if (x == "") return("")
  x
}

quality_filter_activity <- function(row) {
  standard_type <- toupper(pick_value(row, c("standard_type", "activity_type"), ""))
  standard_value <- as_number(pick_value(row, c("standard_value_nm", "standard_value", "activity_value_nm"), ""))
  assay_type <- toupper(pick_value(row, c("assay_type"), ""))
  confidence <- as_number(pick_value(row, c("target_confidence_score", "confidence_score"), "0"), default = 0)
  quality <- tolower(pick_value(row, c("activity_quality", "quality"), ""))
  organism <- tolower(pick_value(row, c("target_organism", "organism"), ""))
  target_type <- tolower(pick_value(row, c("target_type"), ""))
  relationship <- toupper(pick_value(row, c("target_relationship", "assay_relationship_type"), ""))

  accepted_types <- c("IC50", "EC50", "KI", "KD", "POTENCY", "NEUTRALIZATION")
  accepted_assays <- c("B", "F")

  reasons <- character()

  if (!standard_type %in% accepted_types) reasons <- c(reasons, "unsupported_standard_type")
  if (is.na(standard_value) || standard_value <= 0) reasons <- c(reasons, "missing_or_invalid_standard_value_nm")
  if (!assay_type %in% accepted_assays) reasons <- c(reasons, "unsupported_assay_type")
  if (confidence < MIN_TARGET_CONFIDENCE) reasons <- c(reasons, "low_target_confidence")
  if (!grepl("homo sapiens|human", organism)) reasons <- c(reasons, "non_human_or_missing_target_organism")
  if (!grepl("single protein", target_type)) reasons <- c(reasons, "not_direct_single_protein_target")
  if (!(relationship == "" || relationship == "D")) reasons <- c(reasons, "not_direct_target_relationship")
  if (quality %in% c("low", "poor", "ambiguous")) reasons <- c(reasons, "low_activity_quality")

  list(
    keep = length(reasons) == 0,
    reasons = ifelse(length(reasons) == 0, "passes_quality_filters", paste(reasons, collapse = ";"))
  )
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

empty_activity_table <- function() {
  data.frame(
    approved_symbol = character(),
    chembl_target_id = character(),
    compound_name = character(),
    compound_id = character(),
    standard_type = character(),
    standard_value_nm = character(),
    assay_type = character(),
    assay_id = character(),
    document_id = character(),
    assay_description = character(),
    assay_relationship_type = character(),
    target_confidence_score = character(),
    target_organism = character(),
    target_type = character(),
    target_relationship = character(),
    mechanism_of_action = character(),
    action_type = character(),
    protein_class = character(),
    protein_family = character(),
    structural_annotation = character(),
    binding_site_evidence = character(),
    structure_or_binding_site_evidence = character(),
    selectivity_comment = character(),
    selectivity_score = character(),
    selectivity_class = character(),
    independent_assay_count_hint = character(),
    independent_study_count_hint = character(),
    max_clinical_phase = character(),
    modality = character(),
    activity_quality = character(),
    quality_filter_status = character(),
    quality_filter_reason = character(),
    stringsAsFactors = FALSE
  )
}

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE, source = "VALIDATED_TARGETS")
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE, source = "CANCER_MAPPING")
chembl <- read_table_file(CHEMBL_ACTIVITY, required = TRUE, source = "CHEMBL_ACTIVITY")
ot_tractability <- read_table_file(OPEN_TARGETS_TRACTABILITY, required = FALSE, source = "OPEN_TARGETS_TRACTABILITY")
ot_annotation <- read_table_file(OPEN_TARGETS_ANNOTATION, required = FALSE, source = "OPEN_TARGETS_ANNOTATION")
source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE, source = "SOURCE_RELEASES")

target_col <- pick_col(validated_targets, c("approved_symbol", "approved_hgnc_symbol", "hgnc_symbol", "gene", "gene_symbol"))
if (is.na(target_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated targets must contain approved_symbol or approved_hgnc_symbol.")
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
requested_modality <- normalise_modality(pick_value(mapping, c("requested_modality"), "any"))
if (requested_modality == "") requested_modality <- "any"

chembl_gene_col <- pick_col(chembl, c("gene", "approved_symbol", "approved_hgnc_symbol", "gene_symbol"))
compound_col <- pick_col(chembl, c("compound_name", "molecule_name", "drug_name"))
compound_id_col <- pick_col(chembl, c("compound_id", "molecule_chembl_id", "chembl_id"))
standard_type_col <- pick_col(chembl, c("standard_type", "activity_type"))
standard_value_col <- pick_col(chembl, c("standard_value_nm", "activity_value_nm", "standard_value"))
assay_type_col <- pick_col(chembl, c("assay_type"))
confidence_col <- pick_col(chembl, c("target_confidence_score", "confidence_score"))
clinical_phase_col <- pick_col(chembl, c("max_clinical_phase", "maximum_clinical_phase"))
chembl_modality_col <- pick_col(chembl, c("modality", "drug_modality"))
activity_quality_col <- pick_col(chembl, c("activity_quality", "quality"))
target_id_col <- pick_col(chembl, c("chembl_target_id", "target_chembl_id"))

mechanism_col <- pick_col(chembl, c("mechanism_of_action"))
action_type_col <- pick_col(chembl, c("action_type"))
organism_col <- pick_col(chembl, c("target_organism", "organism"))
target_type_col <- pick_col(chembl, c("target_type"))
target_relationship_col <- pick_col(chembl, c("target_relationship"))
protein_class_col <- pick_col(chembl, c("protein_class"))
protein_family_col <- pick_col(chembl, c("protein_family"))
structure_col <- pick_col(chembl, c("structural_annotation"))
binding_site_col <- pick_col(chembl, c("binding_site_evidence"))
structure_flag_col <- pick_col(chembl, c("structure_or_binding_site_evidence"))
assay_id_col <- pick_col(chembl, c("assay_id"))
document_id_col <- pick_col(chembl, c("document_id", "pubmed_id", "reference_id"))
assay_description_col <- pick_col(chembl, c("assay_description"))
assay_relationship_col <- pick_col(chembl, c("assay_relationship_type"))
selectivity_comment_col <- pick_col(chembl, c("selectivity_comment"))
selectivity_score_col <- pick_col(chembl, c("selectivity_score"))
selectivity_class_col <- pick_col(chembl, c("selectivity_class"))
independent_assay_hint_col <- pick_col(chembl, c("independent_assay_count_hint"))
independent_study_hint_col <- pick_col(chembl, c("independent_study_count_hint"))

required_map <- list(
  gene = chembl_gene_col,
  compound_name = compound_col,
  standard_type = standard_type_col,
  standard_value_nm = standard_value_col,
  assay_type = assay_type_col,
  target_confidence_score = confidence_col,
  target_organism = organism_col,
  target_type = target_type_col,
  mechanism_of_action = mechanism_col,
  action_type = action_type_col,
  protein_class = protein_class_col,
  structural_annotation = structure_col,
  binding_site_evidence = binding_site_col,
  assay_id = assay_id_col,
  document_id = document_id_col,
  selectivity_score = selectivity_score_col
)

required_chembl_cols <- names(required_map)[vapply(required_map, is.na, logical(1))]
if (length(required_chembl_cols) > 0) {
  add_issue(
    "ERROR",
    "CHEMBL_ACTIVITY",
    CHEMBL_ACTIVITY,
    paste("ChEMBL table missing required enriched columns:", paste(required_chembl_cols, collapse = ", "))
  )
}

ot_gene_col <- pick_col(ot_tractability, c("approved_symbol", "approved_hgnc_symbol", "gene"))
ot_modality_col <- pick_col(ot_tractability, c("modality"))
ot_label_col <- pick_col(ot_tractability, c("tractability_label", "tractability"))
ot_score_col <- pick_col(ot_tractability, c("tractability_score"))
ot_location_class_col <- pick_col(ot_tractability, c("subcellular_location_class"))

ann_gene_col <- pick_col(ot_annotation, c("approved_symbol", "approved_hgnc_symbol", "gene"))

retained_rows <- list()
rejected_rows <- list()

if (length(required_chembl_cols) == 0 && nrow(chembl) > 0) {
  for (i in seq_len(nrow(chembl))) {
    row <- chembl[i, , drop = FALSE]
    gene <- trimws(as.character(row[[chembl_gene_col]][1]))

    if (!gene %in% target_genes) next

    qc <- quality_filter_activity(row)

    output_row <- data.frame(
      approved_symbol = gene,
      chembl_target_id = if (!is.na(target_id_col)) as.character(row[[target_id_col]][1]) else "",
      compound_name = as.character(row[[compound_col]][1]),
      compound_id = if (!is.na(compound_id_col)) as.character(row[[compound_id_col]][1]) else "",
      standard_type = as.character(row[[standard_type_col]][1]),
      standard_value_nm = fmt(as_number(row[[standard_value_col]][1])),
      assay_type = as.character(row[[assay_type_col]][1]),
      assay_id = if (!is.na(assay_id_col)) as.character(row[[assay_id_col]][1]) else "",
      document_id = if (!is.na(document_id_col)) as.character(row[[document_id_col]][1]) else "",
      assay_description = if (!is.na(assay_description_col)) as.character(row[[assay_description_col]][1]) else "",
      assay_relationship_type = if (!is.na(assay_relationship_col)) as.character(row[[assay_relationship_col]][1]) else "",
      target_confidence_score = fmt(as_number(row[[confidence_col]][1])),
      target_organism = if (!is.na(organism_col)) as.character(row[[organism_col]][1]) else "",
      target_type = if (!is.na(target_type_col)) as.character(row[[target_type_col]][1]) else "",
      target_relationship = if (!is.na(target_relationship_col)) as.character(row[[target_relationship_col]][1]) else "",
      mechanism_of_action = if (!is.na(mechanism_col)) as.character(row[[mechanism_col]][1]) else "",
      action_type = if (!is.na(action_type_col)) as.character(row[[action_type_col]][1]) else "",
      protein_class = if (!is.na(protein_class_col)) as.character(row[[protein_class_col]][1]) else "",
      protein_family = if (!is.na(protein_family_col)) as.character(row[[protein_family_col]][1]) else "",
      structural_annotation = if (!is.na(structure_col)) as.character(row[[structure_col]][1]) else "",
      binding_site_evidence = if (!is.na(binding_site_col)) as.character(row[[binding_site_col]][1]) else "",
      structure_or_binding_site_evidence = if (!is.na(structure_flag_col)) as.character(row[[structure_flag_col]][1]) else "",
      selectivity_comment = if (!is.na(selectivity_comment_col)) as.character(row[[selectivity_comment_col]][1]) else "",
      selectivity_score = if (!is.na(selectivity_score_col)) fmt(as_number(row[[selectivity_score_col]][1], default = 0)) else "",
      selectivity_class = if (!is.na(selectivity_class_col)) as.character(row[[selectivity_class_col]][1]) else "",
      independent_assay_count_hint = if (!is.na(independent_assay_hint_col)) fmt(as_number(row[[independent_assay_hint_col]][1], default = 0)) else "",
      independent_study_count_hint = if (!is.na(independent_study_hint_col)) fmt(as_number(row[[independent_study_hint_col]][1], default = 0)) else "",
      max_clinical_phase = if (!is.na(clinical_phase_col)) fmt(as_number(row[[clinical_phase_col]][1])) else "",
      modality = if (!is.na(chembl_modality_col)) normalise_modality(row[[chembl_modality_col]][1]) else "",
      activity_quality = if (!is.na(activity_quality_col)) as.character(row[[activity_quality_col]][1]) else "",
      quality_filter_status = ifelse(qc$keep, "retained", "rejected"),
      quality_filter_reason = qc$reasons,
      stringsAsFactors = FALSE
    )

    if (qc$keep) {
      retained_rows[[length(retained_rows) + 1]] <- output_row
    } else {
      rejected_rows[[length(rejected_rows) + 1]] <- output_row
    }
  }
}

retained_df <- if (length(retained_rows) > 0) do.call(rbind, retained_rows) else empty_activity_table()
rejected_df <- if (length(rejected_rows) > 0) do.call(rbind, rejected_rows) else empty_activity_table()

ot_by_gene <- list()
if (nrow(ot_tractability) > 0 && !is.na(ot_gene_col)) {
  for (gene in target_genes) {
    rows <- ot_tractability[trimws(ot_tractability[[ot_gene_col]]) == gene, , drop = FALSE]
    if (nrow(rows) > 0) ot_by_gene[[gene]] <- rows
  }
}

ann_by_gene <- list()
if (nrow(ot_annotation) > 0 && !is.na(ann_gene_col)) {
  for (gene in target_genes) {
    rows <- ot_annotation[trimws(ot_annotation[[ann_gene_col]]) == gene, , drop = FALSE]
    if (nrow(rows) > 0) ann_by_gene[[gene]] <- rows[1, , drop = FALSE]
  }
}

modalities <- c(
  "small_molecule_inhibitor",
  "small_molecule_activator",
  "molecular_glue_or_degrader",
  "antibody",
  "ADC",
  "bispecific",
  "CAR_T",
  "RNA_based_suppression",
  "difficult_or_currently_untractable"
)

record_rows <- list()
compound_rows <- list()
modality_rows <- list()
structure_rows <- list()
feature_rows <- list()

add_feature <- function(gene, feature_name, value, unit, source_table, scoring_use, note = "") {
  feature_rows[[length(feature_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    evidence_domain = "drug_and_modality",
    feature_name = feature_name,
    feature_value = fmt(value),
    feature_unit = unit,
    source_type = "drug_modality",
    source_table = source_table,
    scoring_use = scoring_use,
    processing_note = note,
    stringsAsFactors = FALSE
  )
}

for (gene in target_genes) {
  gene_activities <- retained_df[retained_df$approved_symbol == gene, , drop = FALSE]
  rejected_gene_activities <- rejected_df[rejected_df$approved_symbol == gene, , drop = FALSE]
  ot_rows <- ot_by_gene[[gene]]
  ann_row <- ann_by_gene[[gene]]

  if (nrow(gene_activities) == 0) {
    add_issue("WARNING", "CHEMBL_ACTIVITY", gene, "No ChEMBL activities passed quality filters for this target.")
  }

  best_potency <- if (nrow(gene_activities) > 0) safe_min(gene_activities$standard_value_nm) else NA_real_
  median_potency <- if (nrow(gene_activities) > 0) safe_median(gene_activities$standard_value_nm) else NA_real_
  retained_activity_count <- nrow(gene_activities)
  rejected_activity_count <- nrow(rejected_gene_activities)
  unique_compound_count <- if (nrow(gene_activities) > 0) length(unique(gene_activities$compound_name)) else 0

  independent_assay_count <- if (nrow(gene_activities) > 0) safe_max(gene_activities$independent_assay_count_hint) else 0
  independent_study_count <- if (nrow(gene_activities) > 0) safe_max(gene_activities$independent_study_count_hint) else 0
  if (is.na(independent_assay_count)) independent_assay_count <- retained_activity_count
  if (is.na(independent_study_count)) independent_study_count <- length(unique(gene_activities$document_id))

  selectivity_score_value <- if (nrow(gene_activities) > 0) safe_median(gene_activities$selectivity_score) else 0
  if (is.na(selectivity_score_value)) selectivity_score_value <- 0

  selectivity_class <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$selectivity_class) else "not_available"
  selectivity_comment <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$selectivity_comment) else "not_available"

  chembl_max_phase <- if (nrow(gene_activities) > 0) safe_max(gene_activities$max_clinical_phase) else NA_real_
  ot_max_phase <- if (!is.null(ann_row)) as_number(pick_value(ann_row, c("maximum_clinical_phase", "max_clinical_phase"), ""), default = NA_real_) else NA_real_
  max_clinical_phase <- safe_max(c(chembl_max_phase, ot_max_phase))

  known_drugs <- if (!is.null(ann_row)) pick_value(ann_row, c("known_drugs"), "no") else "not_available"
  drug_modalities <- if (!is.null(ann_row)) unlist(strsplit(pick_value(ann_row, c("drug_modalities"), ""), "[;,|]")) else character()
  drug_modalities <- trimws(drug_modalities)
  drug_modalities <- drug_modalities[drug_modalities != ""]

  subcellular_location <- if (!is.null(ann_row)) pick_value(ann_row, c("subcellular_location"), "") else ""
  subcellular_location_class <- if (!is.null(ann_row)) pick_value(ann_row, c("subcellular_location_class"), "") else ""

  if (subcellular_location_class == "" && !is.null(ot_rows) && !is.na(ot_location_class_col)) {
    subcellular_location_class <- collapse_unique(ot_rows[[ot_location_class_col]])
  }

  protein_class <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$protein_class) else "not_available"
  protein_family <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$protein_family) else "not_available"
  mechanism_of_action <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$mechanism_of_action) else "not_available"
  action_type <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$action_type) else "not_available"
  structural_annotation <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$structural_annotation) else "not_available"
  binding_site_evidence <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$binding_site_evidence) else "not_available"
  structure_or_binding_site_evidence <- if (nrow(gene_activities) > 0) collapse_unique(gene_activities$structure_or_binding_site_evidence) else "not_available"

  ot_modality_scores <- setNames(rep(0, length(modalities)), modalities)
  ot_modality_labels <- setNames(rep("none", length(modalities)), modalities)

  if (!is.null(ot_rows) && !is.na(ot_modality_col)) {
    for (i in seq_len(nrow(ot_rows))) {
      modality <- normalise_modality(ot_rows[[ot_modality_col]][i])
      if (modality == "protein_degrader") modality <- "molecular_glue_or_degrader"
      if (modality == "small_molecule") modality <- "small_molecule_inhibitor"
      if (!(modality %in% names(ot_modality_scores))) next

      label <- if (!is.na(ot_label_col)) as.character(ot_rows[[ot_label_col]][i]) else ""
      score <- if (!is.na(ot_score_col)) as_number(ot_rows[[ot_score_col]][i], default = NA_real_) else NA_real_
      if (is.na(score)) score <- tractability_label_score(label)

      if (score > ot_modality_scores[[modality]]) {
        ot_modality_scores[[modality]] <- score
        ot_modality_labels[[modality]] <- ifelse(label == "", "score_only", label)
      }
    }
  }

  chembl_modality_score <- setNames(rep(0, length(modalities)), modalities)

  if (nrow(gene_activities) > 0) {
    for (modality in unique(gene_activities$modality)) {
      m <- normalise_modality(modality)
      if (m == "small_molecule") m <- "small_molecule_inhibitor"
      if (!(m %in% names(chembl_modality_score))) next

      chembl_modality_score[[m]] <- max(
        chembl_modality_score[[m]],
        0.40 +
          0.25 * potency_score(best_potency) +
          0.15 * clinical_phase_score(max_clinical_phase) +
          0.10 * clamp(independent_assay_count / 3) +
          0.10 * selectivity_score_value
      )
    }
  }

  if (length(drug_modalities) > 0) {
    for (modality in drug_modalities) {
      m <- normalise_modality(modality)
      if (m == "small_molecule") m <- "small_molecule_inhibitor"
      if (!(m %in% names(chembl_modality_score))) next
      chembl_modality_score[[m]] <- max(chembl_modality_score[[m]], 0.75)
    }
  }

  if (grepl("surface|extracellular|secreted|membrane", tolower(subcellular_location_class))) {
    chembl_modality_score[["antibody"]] <- max(chembl_modality_score[["antibody"]], 0.4)
    chembl_modality_score[["ADC"]] <- max(chembl_modality_score[["ADC"]], 0.35)
    chembl_modality_score[["bispecific"]] <- max(chembl_modality_score[["bispecific"]], 0.3)
    chembl_modality_score[["CAR_T"]] <- max(chembl_modality_score[["CAR_T"]], 0.2)
  }

  if (grepl("degrader|protac|glue", tolower(action_type))) {
    chembl_modality_score[["molecular_glue_or_degrader"]] <- max(chembl_modality_score[["molecular_glue_or_degrader"]], 0.65)
  }

  if (grepl("activator", tolower(action_type))) {
    chembl_modality_score[["small_molecule_activator"]] <- max(chembl_modality_score[["small_molecule_activator"]], 0.65)
  }

  combined_modality_score <- pmax(ot_modality_scores, chembl_modality_score)

  if (all(combined_modality_score == 0)) {
    combined_modality_score[["difficult_or_currently_untractable"]] <- 1
  }

  if (requested_modality != "any" && requested_modality %in% names(combined_modality_score)) {
    best_modality <- requested_modality
  } else {
    best_modality <- names(which.max(combined_modality_score))
  }

  best_modality_score <- combined_modality_score[[best_modality]]
  if (is.na(best_modality_score)) best_modality_score <- 0

  chemical_probe_evidence <- ifelse(
    nrow(gene_activities) > 0 && any(as_number(gene_activities$standard_value_nm) <= POTENT_NM, na.rm = TRUE),
    "potent_compounds_available",
    "not_available"
  )

  clinical_candidate_evidence <- ifelse(!is.na(max_clinical_phase) && max_clinical_phase >= 1, "yes", "no")
  approved_drug_evidence <- ifelse(!is.na(max_clinical_phase) && max_clinical_phase >= 4, "yes", "no")

  tractability_score <- clamp(
    0.30 * best_modality_score +
      0.20 * potency_score(best_potency) +
      0.20 * clinical_phase_score(max_clinical_phase) +
      0.10 * clamp(independent_assay_count / 3) +
      0.10 * clamp(independent_study_count / 3) +
      0.10 * selectivity_score_value
  )

  modality_quality <- if (tractability_score >= 0.75) {
    "high"
  } else if (tractability_score >= 0.45) {
    "medium"
  } else if (best_modality == "difficult_or_currently_untractable") {
    "currently_untractable"
  } else {
    "low"
  }

  review_flags <- character()
  if (nrow(gene_activities) == 0) review_flags <- c(review_flags, "no_high_quality_chembl_activity")
  if (is.na(best_potency)) review_flags <- c(review_flags, "missing_potency")
  if (is.na(max_clinical_phase) || max_clinical_phase == 0) review_flags <- c(review_flags, "no_clinical_precedent")
  if (best_modality %in% c("CAR_T", "bispecific")) review_flags <- c(review_flags, "later_modality_specific_branch_required")
  if (best_modality == "difficult_or_currently_untractable") review_flags <- c(review_flags, "currently_untractable")
  if (requested_modality != "any" && best_modality_score == 0) review_flags <- c(review_flags, "requested_modality_not_supported")
  if (grepl("poor|limited|not_curated", tolower(selectivity_class))) review_flags <- c(review_flags, "limited_selectivity_evidence")
  if (grepl("limited|not_available", tolower(structure_or_binding_site_evidence))) review_flags <- c(review_flags, "limited_structure_or_binding_site_evidence")

  review_flags <- if (length(review_flags) == 0) "none" else paste(unique(review_flags), collapse = ";")

  record_rows[[length(record_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    requested_modality = requested_modality,
    assigned_best_modality = best_modality,
    assigned_best_modality_score_0_1 = fmt(best_modality_score),
    chembl_tractability_score_0_1 = fmt(tractability_score),
    modality_quality = modality_quality,
    known_compounds_count = retained_activity_count,
    independent_compound_count = unique_compound_count,
    independent_assay_count = fmt(independent_assay_count),
    independent_study_count = fmt(independent_study_count),
    rejected_activity_count = rejected_activity_count,
    best_potency_nm = fmt(best_potency),
    median_potency_nm = fmt(median_potency),
    max_clinical_phase = fmt(max_clinical_phase),
    clinical_candidate_evidence = clinical_candidate_evidence,
    approved_drug_evidence = approved_drug_evidence,
    known_drugs_from_open_targets = known_drugs,
    drug_modalities_from_open_targets = paste(drug_modalities, collapse = ";"),
    chemical_probe_evidence = chemical_probe_evidence,
    selectivity_score_0_1 = fmt(selectivity_score_value),
    selectivity_class = selectivity_class,
    selectivity_comment = selectivity_comment,
    protein_class = protein_class,
    protein_family = protein_family,
    mechanism_of_action = mechanism_of_action,
    action_type = action_type,
    structural_annotation = structural_annotation,
    binding_site_evidence = binding_site_evidence,
    structure_or_binding_site_evidence = structure_or_binding_site_evidence,
    subcellular_location = subcellular_location,
    subcellular_location_class = subcellular_location_class,
    review_flags = review_flags,
    stringsAsFactors = FALSE
  )

  structure_rows[[length(structure_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    cancer_type = mapped_cancer,
    protein_class = protein_class,
    protein_family = protein_family,
    mechanism_of_action = mechanism_of_action,
    action_type = action_type,
    structural_annotation = structural_annotation,
    binding_site_evidence = binding_site_evidence,
    structure_or_binding_site_evidence = structure_or_binding_site_evidence,
    subcellular_location = subcellular_location,
    subcellular_location_class = subcellular_location_class,
    stringsAsFactors = FALSE
  )

  for (modality in names(combined_modality_score)) {
    modality_rows[[length(modality_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      cancer_type = mapped_cancer,
      modality = modality,
      open_targets_tractability_label = ot_modality_labels[[modality]],
      open_targets_tractability_score_0_1 = fmt(ot_modality_scores[[modality]]),
      chembl_modality_support_score_0_1 = fmt(chembl_modality_score[[modality]]),
      combined_modality_score_0_1 = fmt(combined_modality_score[[modality]]),
      selected_best_modality = ifelse(modality == best_modality, "yes", "no"),
      stringsAsFactors = FALSE
    )
  }

  if (nrow(gene_activities) > 0) {
    for (i in seq_len(nrow(gene_activities))) {
      compound_rows[[length(compound_rows) + 1]] <- data.frame(
        approved_symbol = gene,
        cancer_type = mapped_cancer,
        compound_name = gene_activities$compound_name[i],
        compound_id = gene_activities$compound_id[i],
        standard_type = gene_activities$standard_type[i],
        standard_value_nm = gene_activities$standard_value_nm[i],
        assay_type = gene_activities$assay_type[i],
        assay_id = gene_activities$assay_id[i],
        document_id = gene_activities$document_id[i],
        mechanism_of_action = gene_activities$mechanism_of_action[i],
        action_type = gene_activities$action_type[i],
        max_clinical_phase = gene_activities$max_clinical_phase[i],
        modality = gene_activities$modality[i],
        selectivity_class = gene_activities$selectivity_class[i],
        evidence_role = ifelse(as_number(gene_activities$max_clinical_phase[i], default = 0) >= 1, "clinical_candidate_or_approved", "preclinical_or_probe"),
        stringsAsFactors = FALSE
      )
    }
  }

  add_feature(gene, "chembl_tractability_score_0_1", tractability_score, "score", CHEMBL_ACTIVITY, "tractability_bucket")
  add_feature(gene, "best_potency_nm", best_potency, "nM", CHEMBL_ACTIVITY, "drug_evidence")
  add_feature(gene, "known_compounds_count", retained_activity_count, "count", CHEMBL_ACTIVITY, "drug_evidence")
  add_feature(gene, "independent_assay_count", independent_assay_count, "count", CHEMBL_ACTIVITY, "drug_evidence")
  add_feature(gene, "independent_study_count", independent_study_count, "count", CHEMBL_ACTIVITY, "drug_evidence")
  add_feature(gene, "selectivity_score_0_1", selectivity_score_value, "score", CHEMBL_ACTIVITY, "selectivity")
  add_feature(gene, "max_clinical_phase", max_clinical_phase, "phase", paste(CHEMBL_ACTIVITY, OPEN_TARGETS_ANNOTATION, sep = ";"), "clinical_precedent")
  add_feature(gene, "assigned_best_modality_score_0_1", best_modality_score, "score", paste(CHEMBL_ACTIVITY, OPEN_TARGETS_TRACTABILITY, sep = ";"), "modality_assignment")
}

record_df <- if (length(record_rows) > 0) do.call(rbind, record_rows) else data.frame()
compound_df <- if (length(compound_rows) > 0) do.call(rbind, compound_rows) else data.frame()
modality_df <- if (length(modality_rows) > 0) do.call(rbind, modality_rows) else data.frame()
structure_df <- if (length(structure_rows) > 0) do.call(rbind, structure_rows) else data.frame()
feature_df <- if (length(feature_rows) > 0) do.call(rbind, feature_rows) else data.frame()

provenance <- data.frame(
  resource = c(
    "validated_targets",
    "cancer_dataset_mapping",
    "chembl_activity",
    "open_targets_tractability",
    "open_targets_annotation",
    "source_releases"
  ),
  path = c(
    VALIDATED_TARGETS,
    CANCER_MAPPING,
    CHEMBL_ACTIVITY,
    OPEN_TARGETS_TRACTABILITY,
    OPEN_TARGETS_ANNOTATION,
    SOURCE_RELEASES
  ),
  role = c(
    "target universe",
    "requested modality and cancer context",
    "ChEMBL target, mechanism, compound, assay, activity, selectivity, protein-class and structure evidence",
    "target modality tractability evidence",
    "known drugs, clinical phase, subcellular location and drug modalities",
    "source version and access metadata"
  ),
  version_or_access = c(
    source_version_lookup(source_releases, c("HGNC")),
    source_version_lookup(source_releases, c("Cancer")),
    source_version_lookup(source_releases, c("ChEMBL")),
    source_version_lookup(source_releases, c("Open Targets")),
    source_version_lookup(source_releases, c("Open Targets")),
    source_version_lookup(source_releases, c("Source", "Release"))
  ),
  processing_rule = c(
    "Use approved target symbols.",
    "Use requested modality as a preference unless explicitly constrained.",
    "Retain direct human single-protein high-confidence binding or functional activities with standardized potency values.",
    "Use Open Targets tractability as modality evidence.",
    "Use known drugs, max phase and location to support modality assignment.",
    "Record versions, access dates and refresh policy."
  ),
  stringsAsFactors = FALSE
)

adapter_notes <- paste0(
  "# Drug and modality adapter\n\n",
  "This node combines enriched ChEMBL target/activity/mechanism evidence with Open Targets tractability, known-drug and subcellular-location evidence.\n\n",
  "- ChEMBL activities are filtered for human direct single-protein targets.\n",
  "- Binding and functional assays with standardized potency values are retained.\n",
  "- Neutralization activity is accepted as functional antibody or ligand-target evidence when the other quality filters pass.\n",
  "- Target confidence, organism, target type, assay relationship and activity quality are explicit filters.\n",
  "- Mechanism of action, action type, protein class, structural evidence, binding-site evidence and selectivity are recorded.\n",
  "- CAR-T and bispecific classes are classified but flagged for later modality-specific handling.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

write_tsv(record_df, OUT_RECORD)
write_tsv(feature_df, OUT_FEATURE_VALUES)
write_tsv(retained_df, OUT_RETAINED_ACTIVITIES)
write_tsv(rejected_df, OUT_REJECTED_ACTIVITIES)
write_tsv(compound_df, OUT_COMPOUNDS)
write_tsv(modality_df, OUT_MODALITY_ASSIGNMENT)
write_tsv(structure_df, OUT_PROTEIN_STRUCTURE)
write_tsv(provenance, OUT_PROVENANCE)
write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

status <- status_from_issues()

phase_values <- if (nrow(record_df) > 0) as_number(record_df$max_clinical_phase, default = 0) else numeric()
structure_values <- if (nrow(record_df) > 0) record_df$structure_or_binding_site_evidence else character()

summary <- list(
  status = status,
  target_count = length(target_genes),
  cancer_type = mapped_cancer,
  requested_modality = requested_modality,
  retained_activity_rows = nrow(retained_df),
  rejected_activity_rows = nrow(rejected_df),
  targets_with_retained_chembl_activity = if (nrow(record_df) > 0) sum(as_number(record_df$known_compounds_count, default = 0) > 0) else 0,
  targets_with_clinical_precedent = if (length(phase_values) > 0) sum(phase_values >= 1, na.rm = TRUE) else 0,
  targets_with_approved_drug_evidence = if (nrow(record_df) > 0) sum(record_df$approved_drug_evidence == "yes") else 0,
  targets_with_structure_or_binding_site_evidence = if (length(structure_values) > 0) sum(!structure_values %in% c("not_available", "limited", "")) else 0,
  high_modality_quality_targets = if (nrow(record_df) > 0) sum(record_df$modality_quality == "high") else 0,
  warning_count = if (nrow(issues) > 0) sum(issues$severity == "WARNING") else 0,
  error_count = if (nrow(issues) > 0) sum(issues$severity == "ERROR") else 0,
  outputs = list(
    record = OUT_RECORD,
    feature_values = OUT_FEATURE_VALUES,
    retained_activities = OUT_RETAINED_ACTIVITIES,
    rejected_activities = OUT_REJECTED_ACTIVITIES,
    compounds = OUT_COMPOUNDS,
    modality_assignment = OUT_MODALITY_ASSIGNMENT,
    protein_structure = OUT_PROTEIN_STRUCTURE,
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
        "<td>", html_escape(row[["assigned_best_modality"]]), "</td>",
        "<td>", html_escape(row[["protein_class"]]), "</td>",
        "<td>", html_escape(row[["mechanism_of_action"]]), "</td>",
        "<td>", html_escape(row[["chembl_tractability_score_0_1"]]), "</td>",
        "<td>", html_escape(row[["known_compounds_count"]]), "</td>",
        "<td>", html_escape(row[["best_potency_nm"]]), "</td>",
        "<td>", html_escape(row[["max_clinical_phase"]]), "</td>",
        "<td>", html_escape(row[["selectivity_class"]]), "</td>",
        "<td>", html_escape(row[["structure_or_binding_site_evidence"]]), "</td>",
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
  "<html><head><meta charset=\"utf-8\"><title>Drug and modality analysis</title></head><body>\n",
  "<h1>Drug and modality analysis</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Cancer context: <code>", html_escape(mapped_cancer), "</code></p>\n",
  "<p>Requested modality: <code>", html_escape(requested_modality), "</code></p>\n",
  "<h2>Processing Rule</h2>\n",
  "<p>ChEMBL rows are filtered for human direct single-protein binding or functional activity with standardized potency and high-confidence target assignment. Neutralization is accepted as functional antibody or ligand-target evidence.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Targets: <code>", length(target_genes), "</code></li>",
  "<li>Retained ChEMBL activity rows: <code>", nrow(retained_df), "</code></li>",
  "<li>Rejected ChEMBL activity rows: <code>", nrow(rejected_df), "</code></li>",
  "<li>Targets with clinical precedent: <code>", summary$targets_with_clinical_precedent, "</code></li>",
  "<li>Warnings: <code>", summary$warning_count, "</code></li>",
  "<li>Errors: <code>", summary$error_count, "</code></li>",
  "</ul>\n",
  "<h2>Target Drug and Modality Features</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr>",
  "<th>Gene</th><th>Assigned modality</th><th>Protein class</th><th>Mechanism</th>",
  "<th>Tractability score</th><th>Compounds</th><th>Best potency nM</th>",
  "<th>Max phase</th><th>Selectivity</th><th>Structure/binding</th><th>Review flags</th>",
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
  "<li><a href=\"../data/processed/drug_and_modality_record.tsv\">drug_and_modality_record.tsv</a></li>\n",
  "<li><a href=\"../data/processed/drug_and_modality_feature_values.tsv\">drug_and_modality_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/chembl_retained_activity_evidence.tsv\">chembl_retained_activity_evidence.tsv</a></li>\n",
  "<li><a href=\"../data/processed/chembl_rejected_activity_evidence.tsv\">chembl_rejected_activity_evidence.tsv</a></li>\n",
  "<li><a href=\"../data/processed/known_compounds_and_clinical_candidates.tsv\">known_compounds_and_clinical_candidates.tsv</a></li>\n",
  "<li><a href=\"../data/processed/modality_assignment.tsv\">modality_assignment.tsv</a></li>\n",
  "<li><a href=\"../data/processed/protein_class_and_structure_context.tsv\">protein_class_and_structure_context.tsv</a></li>\n",
  "<li><a href=\"../data/processed/drug_and_modality_provenance.tsv\">drug_and_modality_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/drug_and_modality_summary.json\">drug_and_modality_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("Drug and modality analysis complete.")
message("Status: ", status)
message("Targets: ", length(target_genes))
message("Retained ChEMBL activity rows: ", nrow(retained_df))
message("Rejected ChEMBL activity rows: ", nrow(rejected_df))
message("Targets with clinical precedent: ", summary$targets_with_clinical_precedent)
message("Warnings: ", summary$warning_count)
message("Errors: ", summary$error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Drug and modality analysis failed. See ", OUT_ISSUES, call. = FALSE)
}