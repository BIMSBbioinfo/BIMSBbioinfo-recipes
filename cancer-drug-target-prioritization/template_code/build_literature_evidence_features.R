#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

processed_dir <- "data/processed"
cached_dir <- "data/cached/literature/pubmed"
outputs_dir <- "outputs"
src_dir <- "src/literature"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cached_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

TARGETS_PATH <- file.path(processed_dir, "validated_targets.tsv")
CANCER_MAPPING_PATH <- file.path(processed_dir, "cancer_dataset_mapping.tsv")
PUBMED_RECORDS_PATH <- file.path(processed_dir, "pubmed_records.tsv")
PUBMED_QUERY_RESULTS_PATH <- file.path(processed_dir, "pubmed_query_results.tsv")
PUBMED_THEME_COVERAGE_PATH <- file.path(processed_dir, "pubmed_gene_theme_coverage.tsv")
PUBMED_SUMMARY_PATH <- file.path(processed_dir, "pubmed_literature_retrieval_summary.json")
VALIDATED_LABEL_CANDIDATES <- c(
  file.path(processed_dir, "validated_literature_evidence_labels.tsv"),
  file.path(processed_dir, "literature_evidence_labels_validated.tsv")
)
LABEL_VALIDATION_SUMMARY_PATH <- file.path(processed_dir, "literature_evidence_label_validation_summary.json")

OUT_FEATURE_VALUES <- file.path(processed_dir, "literature_evidence_feature_values.tsv")
OUT_RECORDS <- file.path(processed_dir, "literature_evidence_records.tsv")
OUT_THEME_COUNTS <- file.path(processed_dir, "literature_theme_counts.tsv")
OUT_LLM_SUMMARY <- file.path(processed_dir, "literature_llm_label_summary.tsv")
OUT_EXTRACTED_LABELS <- file.path(processed_dir, "literature_evidence_extracted_labels.tsv")
OUT_JSONL <- file.path(processed_dir, "literature_evidence.jsonl")
OUT_PROVENANCE <- file.path(processed_dir, "literature_evidence_feature_provenance.tsv")
OUT_ISSUES <- file.path(processed_dir, "build_literature_evidence_features_issues.csv")
OUT_SUMMARY <- file.path(processed_dir, "build_literature_evidence_features_summary.json")
OUT_REPORT <- file.path(outputs_dir, "build_literature_evidence_features_report.html")
OUT_ADAPTER_NOTES <- file.path(src_dir, "build_literature_evidence_features_adapter_notes.md")

SCORING_RULE_VERSION <- "literature_evidence_rules_v1.2_structured_labels"
FEATURE_MODE_LLM <- "structured_llm_labels_with_pubmed_query_audit"
FEATURE_MODE_PROGRAMMATIC <- "pubmed_query_theme_deterministic_fallback"

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

lower <- function(x) tolower(clean(x))

clip01 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.na(x)] <- 0
  pmax(0, pmin(1, x))
}

fmt <- function(x) {
  if (length(x) == 0 || is.na(x)) return("")
  if (is.numeric(x)) {
    out <- sprintf("%.6f", x)
    out <- sub("0+$", "", out)
    out <- sub("\\.$", "", out)
    return(out)
  }
  as.character(x)
}

bool_true <- function(x) lower(x) %in% c("true", "yes", "1", "y")

pick_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

read_tsv <- function(path, required = FALSE) {
  if (!file.exists(path)) {
    if (required) stop("Required file does not exist: ", path, call. = FALSE)
    return(data.frame(stringsAsFactors = FALSE))
  }

  if (file.info(path)$size == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    colClasses = "character"
  )
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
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

read_json_safe <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) return(list())
  tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) list()
  )
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

split_terms <- function(x) {
  x <- clean(x)
  if (length(x) == 0 || x == "") return(character())
  parts <- unlist(strsplit(x, "[;|,]", perl = TRUE))
  parts <- clean(parts)
  parts[parts != ""]
}

contains_any <- function(x, patterns) {
  x <- lower(x)
  pattern <- paste(patterns, collapse = "|")
  grepl(pattern, x, perl = TRUE)
}

issues <- data.frame(
  severity = character(),
  source = character(),
  item = character(),
  issue = character(),
  action = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, source, item, issue, action) {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      source = source,
      item = item,
      issue = issue,
      action = action,
      stringsAsFactors = FALSE
    )
  )
}

targets <- read_tsv(TARGETS_PATH, required = TRUE)
cancer_mapping <- read_tsv(CANCER_MAPPING_PATH, required = TRUE)
pubmed_records <- read_tsv(PUBMED_RECORDS_PATH, required = TRUE)
pubmed_query_results <- read_tsv(PUBMED_QUERY_RESULTS_PATH, required = FALSE)
pubmed_theme_coverage <- read_tsv(PUBMED_THEME_COVERAGE_PATH, required = FALSE)

gene_col <- pick_col(targets, c("approved_hgnc_symbol", "approved_symbol", "gene", "Gene"))
if (is.na(gene_col)) {
  stop("Validated targets must contain approved_hgnc_symbol, approved_symbol, or gene.", call. = FALSE)
}

ensembl_col <- pick_col(targets, c("ensembl_gene_id", "ensembl_id"))
target_genes <- unique(clean(targets[[gene_col]]))
target_genes <- target_genes[target_genes != ""]

target_ensembl <- rep("", length(target_genes))
names(target_ensembl) <- target_genes
if (!is.na(ensembl_col)) {
  for (gene in target_genes) {
    vals <- clean(targets[[ensembl_col]][clean(targets[[gene_col]]) == gene])
    vals <- vals[vals != ""]
    if (length(vals) > 0) target_ensembl[[gene]] <- vals[1]
  }
}

mapped_cancer <- ""
if (nrow(cancer_mapping) > 0) {
  cancer_col <- pick_col(cancer_mapping, c("normalized_cancer_name", "requested_cancer_type", "cancer_type"))
  if (!is.na(cancer_col)) mapped_cancer <- clean(cancer_mapping[[cancer_col]][1])
}
if (mapped_cancer == "") {
  cancer_col <- pick_col(targets, c("cancer_type"))
  if (!is.na(cancer_col)) mapped_cancer <- clean(targets[[cancer_col]][1])
}
if (mapped_cancer == "") mapped_cancer <- "not_recorded"

pubmed_summary <- read_json_safe(PUBMED_SUMMARY_PATH)
label_summary <- read_json_safe(LABEL_VALIDATION_SUMMARY_PATH)

pubmed_source_version <- "NCBI E-utilities live retrieval"
pubmed_retrieval_date <- ""
if ("retrieval_date" %in% colnames(pubmed_records)) {
  dates <- unique(clean(pubmed_records$retrieval_date))
  dates <- dates[dates != ""]
  if (length(dates) > 0) pubmed_retrieval_date <- dates[1]
}
if (pubmed_retrieval_date == "") pubmed_retrieval_date <- as.character(Sys.Date())

validated_label_path <- NA_character_
for (candidate in VALIDATED_LABEL_CANDIDATES) {
  if (file.exists(candidate)) {
    validated_label_path <- candidate
    break
  }
}

validated_labels <- data.frame(stringsAsFactors = FALSE)
llm_labels_available <- FALSE

if (!is.na(validated_label_path)) {
  validated_labels <- read_tsv(validated_label_path, required = FALSE)
  llm_labels_available <- nrow(validated_labels) > 0
}

if (!llm_labels_available) {
  add_issue(
    "WARNING",
    "VALIDATED_LITERATURE_LABELS",
    paste(VALIDATED_LABEL_CANDIDATES, collapse = ";"),
    "Validated LLM literature labels are not available.",
    "Proceeding with PubMed query-theme audit features only. Literature scoring will remain zero until accepted structured labels exist."
  )
}

record_gene_col <- pick_col(pubmed_records, c("approved_symbol", "approved_hgnc_symbol", "gene"))
record_ens_col <- pick_col(pubmed_records, c("ensembl_gene_id"))
record_cancer_col <- pick_col(pubmed_records, c("cancer_type", "cancer"))
record_pmid_col <- pick_col(pubmed_records, c("pmid", "PMID"))
record_theme_col <- pick_col(pubmed_records, c("evidence_themes", "evidence_theme"))
record_abstract_col <- pick_col(pubmed_records, c("abstract"))
record_date_col <- pick_col(pubmed_records, c("retrieval_date"))

if (is.na(record_gene_col) || is.na(record_pmid_col)) {
  stop("PubMed records must contain gene and PMID columns.", call. = FALSE)
}

pubmed_records$approved_symbol <- clean(pubmed_records[[record_gene_col]])
pubmed_records$ensembl_gene_id <- if (!is.na(record_ens_col)) clean(pubmed_records[[record_ens_col]]) else unname(target_ensembl[pubmed_records$approved_symbol])
pubmed_records$ensembl_gene_id[is.na(pubmed_records$ensembl_gene_id)] <- ""
pubmed_records$cancer_type <- if (!is.na(record_cancer_col)) clean(pubmed_records[[record_cancer_col]]) else mapped_cancer
pubmed_records$cancer_type[pubmed_records$cancer_type == ""] <- mapped_cancer
pubmed_records$pmid <- clean(pubmed_records[[record_pmid_col]])
pubmed_records$evidence_themes <- if (!is.na(record_theme_col)) clean(pubmed_records[[record_theme_col]]) else ""
pubmed_records$abstract_available <- if (!is.na(record_abstract_col)) clean(pubmed_records[[record_abstract_col]]) != "" else FALSE
pubmed_records$retrieval_date <- if (!is.na(record_date_col)) clean(pubmed_records[[record_date_col]]) else pubmed_retrieval_date
pubmed_records$retrieval_date[pubmed_records$retrieval_date == ""] <- pubmed_retrieval_date

pubmed_records <- pubmed_records[
  pubmed_records$approved_symbol %in% target_genes & pubmed_records$pmid != "",
  ,
  drop = FALSE
]

record_key <- paste(pubmed_records$approved_symbol, pubmed_records$pmid, sep = "||")
pubmed_records <- pubmed_records[!duplicated(record_key), , drop = FALSE]

records_out_cols <- c(
  "approved_symbol",
  "ensembl_gene_id",
  "cancer_type",
  "pmid",
  "title",
  "publication_date",
  "publication_year",
  "journal",
  "publication_types",
  "doi",
  "evidence_themes",
  "exact_queries",
  "retrieval_origins",
  "seed_sources",
  "retrieval_sources",
  "retrieval_date",
  "retrieval_note"
)

for (col in records_out_cols) {
  if (!col %in% colnames(pubmed_records)) pubmed_records[[col]] <- ""
}

records_out <- pubmed_records[, records_out_cols, drop = FALSE]

feature_rows <- list()

add_feature <- function(
  gene,
  feature_name,
  raw_value,
  normalized_subscore,
  data_source,
  source_version,
  retrieval_date,
  sample_count,
  quality_flag,
  notes
) {
  feature_rows[[length(feature_rows) + 1]] <<- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = ifelse(is.na(target_ensembl[[gene]]), "", target_ensembl[[gene]]),
    cancer_type = mapped_cancer,
    evidence_domain = "literature",
    feature_name = feature_name,
    raw_value = clean(raw_value),
    normalized_subscore = clean(normalized_subscore),
    data_source = data_source,
    source_version = source_version,
    retrieval_date = retrieval_date,
    sample_count = clean(sample_count),
    scoring_rule_version = SCORING_RULE_VERSION,
    quality_flag = quality_flag,
    notes = notes,
    stringsAsFactors = FALSE
  )
}

theme_rows <- list()

if (nrow(pubmed_theme_coverage) > 0) {
  coverage_gene_col <- pick_col(pubmed_theme_coverage, c("approved_symbol", "approved_hgnc_symbol", "gene"))
  coverage_ens_col <- pick_col(pubmed_theme_coverage, c("ensembl_gene_id"))
  coverage_cancer_col <- pick_col(pubmed_theme_coverage, c("cancer_type", "cancer"))
  coverage_theme_col <- pick_col(pubmed_theme_coverage, c("evidence_theme", "theme"))
  coverage_query_col <- pick_col(pubmed_theme_coverage, c("pubmed_query", "query"))
  coverage_count_col <- pick_col(pubmed_theme_coverage, c("pubmed_count", "count"))
  coverage_retrieved_col <- pick_col(pubmed_theme_coverage, c("retrieved_unique_pmids", "retrieved_pmids"))
  coverage_present_col <- pick_col(pubmed_theme_coverage, c("theme_present", "present"))
  coverage_status_col <- pick_col(pubmed_theme_coverage, c("esearch_status", "status"))
  coverage_date_col <- pick_col(pubmed_theme_coverage, c("retrieval_date"))

  if (!is.na(coverage_gene_col) && !is.na(coverage_theme_col)) {
    for (i in seq_len(nrow(pubmed_theme_coverage))) {
      gene <- clean(pubmed_theme_coverage[[coverage_gene_col]][i])
      if (!gene %in% target_genes) next

      theme <- clean(pubmed_theme_coverage[[coverage_theme_col]][i])
      if (theme == "") next

      retrieved <- if (!is.na(coverage_retrieved_col)) clean(pubmed_theme_coverage[[coverage_retrieved_col]][i]) else ""
      pubmed_count <- if (!is.na(coverage_count_col)) clean(pubmed_theme_coverage[[coverage_count_col]][i]) else ""
      present <- if (!is.na(coverage_present_col)) clean(pubmed_theme_coverage[[coverage_present_col]][i]) else ifelse(suppressWarnings(as.numeric(retrieved)) > 0, "yes", "no")

      theme_rows[[length(theme_rows) + 1]] <- data.frame(
        approved_symbol = gene,
        ensembl_gene_id = if (!is.na(coverage_ens_col)) clean(pubmed_theme_coverage[[coverage_ens_col]][i]) else target_ensembl[[gene]],
        cancer_type = if (!is.na(coverage_cancer_col)) clean(pubmed_theme_coverage[[coverage_cancer_col]][i]) else mapped_cancer,
        evidence_theme = theme,
        pubmed_query = if (!is.na(coverage_query_col)) clean(pubmed_theme_coverage[[coverage_query_col]][i]) else "",
        pubmed_count = pubmed_count,
        retrieved_unique_pmids = retrieved,
        theme_present = present,
        esearch_status = if (!is.na(coverage_status_col)) clean(pubmed_theme_coverage[[coverage_status_col]][i]) else "",
        retrieval_date = if (!is.na(coverage_date_col)) clean(pubmed_theme_coverage[[coverage_date_col]][i]) else pubmed_retrieval_date,
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(theme_rows) == 0) {
  for (gene in target_genes) {
    rows <- pubmed_records[pubmed_records$approved_symbol == gene, , drop = FALSE]
    themes <- unique(unlist(lapply(rows$evidence_themes, split_terms)))
    for (theme in themes) {
      n_theme <- length(unique(rows$pmid[vapply(rows$evidence_themes, function(x) theme %in% split_terms(x), logical(1))]))
      theme_rows[[length(theme_rows) + 1]] <- data.frame(
        approved_symbol = gene,
        ensembl_gene_id = target_ensembl[[gene]],
        cancer_type = mapped_cancer,
        evidence_theme = theme,
        pubmed_query = "",
        pubmed_count = "",
        retrieved_unique_pmids = as.character(n_theme),
        theme_present = ifelse(n_theme > 0, "yes", "no"),
        esearch_status = "derived_from_pubmed_records",
        retrieval_date = pubmed_retrieval_date,
        stringsAsFactors = FALSE
      )
    }
  }
}

theme_counts <- if (length(theme_rows) == 0) {
  data.frame(
    approved_symbol = character(),
    ensembl_gene_id = character(),
    cancer_type = character(),
    evidence_theme = character(),
    pubmed_query = character(),
    pubmed_count = character(),
    retrieved_unique_pmids = character(),
    theme_present = character(),
    esearch_status = character(),
    retrieval_date = character(),
    stringsAsFactors = FALSE
  )
} else {
  do.call(rbind, theme_rows)
}

numeric_col <- function(df, col, default = 0) {
  if (!col %in% colnames(df)) return(rep(default, nrow(df)))
  out <- suppressWarnings(as.numeric(df[[col]]))
  out[is.na(out)] <- default
  out
}

themes_for_gene <- function(gene) {
  rows <- theme_counts[theme_counts$approved_symbol == gene, , drop = FALSE]
  if (nrow(rows) == 0) return(data.frame(stringsAsFactors = FALSE))
  rows
}

records_for_gene <- function(gene) {
  pubmed_records[pubmed_records$approved_symbol == gene, , drop = FALSE]
}

retrieved_theme_count <- function(theme_rows, theme) {
  if (nrow(theme_rows) == 0) return(0)
  rows <- theme_rows[theme_rows$evidence_theme == theme, , drop = FALSE]
  if (nrow(rows) == 0) return(0)
  vals <- suppressWarnings(as.numeric(rows$retrieved_unique_pmids))
  vals[is.na(vals)] <- 0
  sum(vals)
}

validated_label_output <- data.frame(stringsAsFactors = FALSE)
llm_summary_rows <- list()

if (llm_labels_available) {
  label_gene_col <- pick_col(validated_labels, c("approved_symbol", "gene", "Gene"))
  label_ens_col <- pick_col(validated_labels, c("ensembl_gene_id"))
  label_cancer_col <- pick_col(validated_labels, c("cancer", "cancer_type"))
  label_pmid_col <- pick_col(validated_labels, c("pmid", "PMID"))
  label_direction_col <- pick_col(validated_labels, c("evidence_direction", "direction"))
  label_intervention_col <- pick_col(validated_labels, c("intervention", "intervention_type"))
  label_model_col <- pick_col(validated_labels, c("model", "model_system"))
  label_review_col <- pick_col(validated_labels, c("needs_manual_review", "needs_extraction_review"))
  label_fallback_col <- pick_col(validated_labels, c("fallback_record"))
  label_context_col <- pick_col(validated_labels, c("cancer_context_match"))
  label_limitation_col <- pick_col(validated_labels, c("major_limitation"))
  label_conf_col <- pick_col(validated_labels, c("extraction_confidence"))
  label_sentence_col <- pick_col(validated_labels, c("supporting_abstract_sentence"))
  label_reason_col <- pick_col(validated_labels, c("manual_review_reasons", "manual_review_reason"))

  if (is.na(label_gene_col) || is.na(label_pmid_col)) {
    add_issue(
      "ERROR",
      "VALIDATED_LITERATURE_LABELS",
      validated_label_path,
      "Validated label table must contain gene and PMID columns.",
      "Rerun the literature label validation node."
    )
  } else {
    labels <- validated_labels
    labels$approved_symbol <- clean(labels[[label_gene_col]])
    labels$pmid <- clean(labels[[label_pmid_col]])
    labels <- labels[labels$approved_symbol %in% target_genes & labels$pmid != "", , drop = FALSE]

    n <- nrow(labels)

    get_label_col <- function(col, default = "") {
      if (is.na(col)) return(rep(default, n))
      out <- clean(labels[[col]])
      out[out == ""] <- default
      out
    }

    direction <- lower(get_label_col(label_direction_col, "not_stated"))
    intervention <- lower(get_label_col(label_intervention_col, "not_stated"))
    model <- lower(get_label_col(label_model_col, "not_stated"))
    confidence <- lower(get_label_col(label_conf_col, "low"))
    fallback <- if (!is.na(label_fallback_col)) bool_true(labels[[label_fallback_col]]) else rep(FALSE, n)
    cancer_context <- if (!is.na(label_context_col)) bool_true(labels[[label_context_col]]) else rep(TRUE, n)
    limitation <- lower(get_label_col(label_limitation_col, "not_stated"))
    supporting_sentence <- get_label_col(label_sentence_col, "")
    manual_reasons <- get_label_col(label_reason_col, "")

    serious_limitation <- limitation %in% c(
      "irrelevant_context",
      "weak_cancer_context",
      "indirect_target_context",
      "truncated_abstract",
      "missing_llm_extraction",
      "unsupported_claim"
    )

    extraction_review <- fallback |
      !cancer_context |
      direction %in% c("negative", "mixed", "irrelevant", "not_stated") |
      confidence == "low" |
      serious_limitation |
      supporting_sentence == "" |
      supporting_sentence == "not_stated"

    label_status <- ifelse(
      fallback,
      "fallback_not_scored",
      ifelse(
        extraction_review,
        "review_required",
        ifelse(direction == "supportive", "accepted", "review_required")
      )
    )

    record_id <- if ("record_id" %in% colnames(labels)) {
      clean(labels$record_id)
    } else {
      paste(labels$approved_symbol, labels$pmid, sep = ":")
    }

    validated_label_output <- data.frame(
      record_id = record_id,
      approved_symbol = labels$approved_symbol,
      gene = labels$approved_symbol,
      ensembl_gene_id = if (!is.na(label_ens_col)) clean(labels[[label_ens_col]]) else unname(target_ensembl[labels$approved_symbol]),
      cancer = if (!is.na(label_cancer_col)) clean(labels[[label_cancer_col]]) else mapped_cancer,
      pmid = labels$pmid,
      title = if ("title" %in% colnames(labels)) clean(labels$title) else "",
      publication_year = if ("publication_year" %in% colnames(labels)) clean(labels$publication_year) else "",
      journal = if ("journal" %in% colnames(labels)) clean(labels$journal) else "",
      publication_types = if ("publication_types" %in% colnames(labels)) clean(labels$publication_types) else "",
      doi = if ("doi" %in% colnames(labels)) clean(labels$doi) else "",
      evidence_themes = if ("evidence_themes" %in% colnames(labels)) clean(labels$evidence_themes) else "",
      evidence_direction = direction,
      intervention = intervention,
      model = model,
      number_of_models = if ("number_of_models" %in% colnames(labels)) clean(labels$number_of_models) else "not_stated",
      causal_intervention = if ("causal_intervention" %in% colnames(labels)) lower(labels$causal_intervention) else "not_stated",
      rescue_experiment = if ("rescue_experiment" %in% colnames(labels)) lower(labels$rescue_experiment) else "not_stated",
      target_engagement_evidence = if ("target_engagement_evidence" %in% colnames(labels)) lower(labels$target_engagement_evidence) else "not_stated",
      in_vivo_evidence = if ("in_vivo_evidence" %in% colnames(labels)) lower(labels$in_vivo_evidence) else "not_stated",
      human_therapeutic_evidence = if ("human_therapeutic_evidence" %in% colnames(labels)) lower(labels$human_therapeutic_evidence) else "not_stated",
      toxicity_evidence = if ("toxicity_evidence" %in% colnames(labels)) lower(labels$toxicity_evidence) else "not_stated",
      resistance_evidence = if ("resistance_evidence" %in% colnames(labels)) lower(labels$resistance_evidence) else "not_stated",
      major_limitation = limitation,
      supporting_abstract_sentence = supporting_sentence,
      extraction_confidence = confidence,
      needs_manual_review = if (!is.na(label_review_col)) toupper(as.character(bool_true(labels[[label_review_col]]))) else toupper(as.character(extraction_review)),
      needs_extraction_review = toupper(as.character(extraction_review)),
      manual_review_reasons = manual_reasons,
      label_status = label_status,
      fallback_record = toupper(as.character(fallback)),
      source_validated_labels = validated_label_path,
      scoring_rule_version = SCORING_RULE_VERSION,
      stringsAsFactors = FALSE
    )

    validated_label_output$ensembl_gene_id[is.na(validated_label_output$ensembl_gene_id)] <- ""
    validated_label_output$cancer[validated_label_output$cancer == ""] <- mapped_cancer

    key <- paste(validated_label_output$approved_symbol, validated_label_output$pmid, sep = "||")
    duplicate_keys <- unique(key[duplicated(key)])
    if (length(duplicate_keys) > 0) {
      add_issue(
        "WARNING",
        "VALIDATED_LITERATURE_LABELS",
        "duplicate_gene_pmid",
        paste(length(duplicate_keys), "duplicate gene-PMID label keys were found."),
        "Keeping the first occurrence for scoring compatibility."
      )
      validated_label_output <- validated_label_output[!duplicated(key), , drop = FALSE]
    }

    write_tsv(validated_label_output, OUT_EXTRACTED_LABELS)
  }
}

if (nrow(validated_label_output) == 0) {
  empty_labels <- data.frame(
    record_id = character(),
    approved_symbol = character(),
    gene = character(),
    ensembl_gene_id = character(),
    cancer = character(),
    pmid = character(),
    title = character(),
    publication_year = character(),
    journal = character(),
    publication_types = character(),
    doi = character(),
    evidence_themes = character(),
    evidence_direction = character(),
    intervention = character(),
    model = character(),
    number_of_models = character(),
    causal_intervention = character(),
    rescue_experiment = character(),
    target_engagement_evidence = character(),
    in_vivo_evidence = character(),
    human_therapeutic_evidence = character(),
    toxicity_evidence = character(),
    resistance_evidence = character(),
    major_limitation = character(),
    supporting_abstract_sentence = character(),
    extraction_confidence = character(),
    needs_manual_review = character(),
    needs_extraction_review = character(),
    manual_review_reasons = character(),
    label_status = character(),
    fallback_record = character(),
    source_validated_labels = character(),
    scoring_rule_version = character(),
    stringsAsFactors = FALSE
  )
  write_tsv(empty_labels, OUT_EXTRACTED_LABELS)
}

label_rows_for_gene <- function(gene) {
  if (nrow(validated_label_output) == 0) return(data.frame(stringsAsFactors = FALSE))
  validated_label_output[validated_label_output$approved_symbol == gene, , drop = FALSE]
}

yes_col <- function(rows, col) {
  if (nrow(rows) == 0 || !col %in% colnames(rows)) return(rep(FALSE, nrow(rows)))
  lower(rows[[col]]) %in% c("yes", "true", "1")
}

structured_support_score <- function(rows) {
  if (nrow(rows) == 0) return(0)

  accepted <- rows[
    lower(rows$label_status) == "accepted" &
      lower(rows$needs_extraction_review) %in% c("false", "no", "0"),
    ,
    drop = FALSE
  ]

  if (nrow(accepted) == 0) return(0)

  direction <- lower(accepted$evidence_direction)
  intervention <- lower(accepted$intervention)
  model <- lower(accepted$model)
  number_models <- suppressWarnings(as.numeric(accepted$number_of_models))
  number_models[is.na(number_models)] <- 1

  supportive <- direction == "supportive"
  base <- rep(0, nrow(accepted))

  human <- yes_col(accepted, "human_therapeutic_evidence")
  in_vivo <- yes_col(accepted, "in_vivo_evidence")
  rescue <- yes_col(accepted, "rescue_experiment")
  engagement <- yes_col(accepted, "target_engagement_evidence")

  base[human & supportive] <- pmax(base[human & supportive], 1.00)
  base[grepl("engineered_mouse", model) & supportive] <- pmax(base[grepl("engineered_mouse", model) & supportive], 0.85)
  base[grepl("pdx|xenograft", model) & in_vivo & supportive] <- pmax(base[grepl("pdx|xenograft", model) & in_vivo & supportive], 0.80)
  base[grepl("organoid", model) & supportive] <- pmax(base[grepl("organoid", model) & supportive], 0.65)

  genetic <- grepl("crispr|knockout|knockdown", intervention)
  multiple_models <- number_models >= 2

  base[genetic & multiple_models & rescue & supportive] <- pmax(base[genetic & multiple_models & rescue & supportive], 0.60)
  base[genetic & multiple_models & !rescue & supportive] <- pmax(base[genetic & multiple_models & !rescue & supportive], 0.45)
  base[genetic & !multiple_models & supportive] <- pmax(base[genetic & !multiple_models & supportive], 0.30)

  correlative <- grepl("correlation", intervention)
  base[correlative & supportive] <- pmax(base[correlative & supportive], 0.10)

  bonus <- 0
  if (any(rescue)) bonus <- bonus + 0.10
  if (any(engagement)) bonus <- bonus + 0.05

  clip01(max(base, na.rm = TRUE) + bonus)
}

for (gene in target_genes) {
  recs <- records_for_gene(gene)
  theme_recs <- themes_for_gene(gene)
  labels <- label_rows_for_gene(gene)

  total_records <- length(unique(clean(recs$pmid)))
  records_with_abstracts <- if (nrow(recs) > 0) sum(recs$abstract_available) else 0

  all_themes <- unique(unlist(lapply(recs$evidence_themes, split_terms)))
  all_themes <- all_themes[all_themes != ""]

  functional_count <- 0
  for (theme in c("knockout", "crispr", "knockdown", "rescue", "xenograft", "organoid")) {
    functional_count <- functional_count + retrieved_theme_count(theme_recs, theme)
  }

  clinical_count <- retrieved_theme_count(theme_recs, "clinical_trial")
  gene_cancer_count <- retrieved_theme_count(theme_recs, "gene_and_cancer")
  resistance_count <- retrieved_theme_count(theme_recs, "resistance")
  toxicity_count <- retrieved_theme_count(theme_recs, "toxicity")

  programmatic_support <- clip01(
    0.20 * (gene_cancer_count > 0) +
      0.30 * pmin(1, functional_count / 10) +
      0.30 * pmin(1, clinical_count / 5) +
      0.20 * pmin(1, length(all_themes) / 6)
  )

  programmatic_risk <- clip01(
    0.50 * pmin(1, toxicity_count / 5) +
      0.50 * pmin(1, resistance_count / 5)
  )

  programmatic_balance <- clip01(programmatic_support - 0.25 * programmatic_risk)

  add_feature(gene, "literature_total_retrieved_pubmed_records", total_records, pmin(1, total_records / 20), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, total_records, "pubmed_query_audit", "Total unique PubMed records retrieved for this target.")
  add_feature(gene, "literature_records_with_abstracts", records_with_abstracts, ifelse(total_records > 0, records_with_abstracts / total_records, 0), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, records_with_abstracts, "pubmed_query_audit", "Retrieved records with non-empty abstracts.")
  add_feature(gene, "literature_distinct_evidence_theme_count", length(all_themes), pmin(1, length(all_themes) / 10), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, length(all_themes), "pubmed_query_audit", "Number of predefined PubMed query themes represented by retrieved records.")
  add_feature(gene, "literature_functional_model_record_count", functional_count, pmin(1, functional_count / 10), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, functional_count, "pubmed_query_audit", "Records retrieved through knockout, CRISPR, knockdown, rescue, xenograft, or organoid query themes.")
  add_feature(gene, "literature_clinical_trial_record_count", clinical_count, pmin(1, clinical_count / 5), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, clinical_count, "pubmed_query_audit", "Records retrieved through the clinical-trial query theme.")
  add_feature(gene, "literature_gene_cancer_record_count", gene_cancer_count, pmin(1, gene_cancer_count / 10), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, gene_cancer_count, "pubmed_query_audit", "Records retrieved through the gene-and-cancer query theme.")
  add_feature(gene, "literature_resistance_record_count", resistance_count, pmin(1, resistance_count / 5), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, resistance_count, "risk_context_not_positive_score", "Resistance query evidence is retained as context and is not a positive score by itself.")
  add_feature(gene, "literature_toxicity_record_count", toxicity_count, pmin(1, toxicity_count / 5), "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, toxicity_count, "risk_context_not_positive_score", "Toxicity query evidence is retained as safety context and is not a positive score by itself.")
  add_feature(gene, "literature_programmatic_support_score", programmatic_support, programmatic_support, "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, total_records, "display_audit_not_final_literature_score", "Programmatic PubMed query-support summary retained for audit; final literature scoring uses accepted structured labels.")
  add_feature(gene, "literature_programmatic_risk_context_score", programmatic_risk, programmatic_risk, "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, total_records, "display_audit_not_final_literature_score", "Programmatic PubMed toxicity/resistance query summary retained as risk context.")
  add_feature(gene, "literature_programmatic_evidence_balance_score", programmatic_balance, programmatic_balance, "PubMed literature retrieval", pubmed_source_version, pubmed_retrieval_date, total_records, "display_audit_not_final_literature_score", "Programmatic support minus risk-context penalty retained for audit only.")

  for (theme in c("gene_and_cancer", "knockout", "crispr", "knockdown", "rescue", "xenograft", "organoid", "resistance", "toxicity", "clinical_trial")) {
    count <- retrieved_theme_count(theme_recs, theme)
    add_feature(
      gene,
      paste0("literature_theme_", theme, "_record_count"),
      count,
      pmin(1, count / 5),
      "PubMed literature retrieval",
      pubmed_source_version,
      pubmed_retrieval_date,
      count,
      "pubmed_query_theme_audit",
      paste("Retrieved PubMed record count for predefined literature theme:", theme)
    )
  }

  label_count <- nrow(labels)
  accepted_count <- if (label_count > 0) sum(lower(labels$label_status) == "accepted") else 0
  review_count <- if (label_count > 0) sum(lower(labels$needs_manual_review) %in% c("true", "yes", "1")) else 0
  extraction_review_count <- if (label_count > 0) sum(lower(labels$needs_extraction_review) %in% c("true", "yes", "1")) else 0
  fallback_count <- if (label_count > 0) sum(lower(labels$fallback_record) %in% c("true", "yes", "1")) else 0
  supportive_count <- if (label_count > 0) sum(lower(labels$evidence_direction) == "supportive") else 0
  negative_mixed_count <- if (label_count > 0) sum(lower(labels$evidence_direction) %in% c("negative", "mixed")) else 0
  irrelevant_count <- if (label_count > 0) sum(lower(labels$evidence_direction) == "irrelevant") else 0
  human_count <- if (label_count > 0) sum(yes_col(labels, "human_therapeutic_evidence")) else 0
  invivo_count <- if (label_count > 0) sum(yes_col(labels, "in_vivo_evidence")) else 0
  causal_count <- if (label_count > 0) sum(yes_col(labels, "causal_intervention")) else 0
  rescue_count <- if (label_count > 0) sum(yes_col(labels, "rescue_experiment")) else 0
  engagement_count <- if (label_count > 0) sum(yes_col(labels, "target_engagement_evidence")) else 0
  toxicity_label_count <- if (label_count > 0) sum(yes_col(labels, "toxicity_evidence")) else 0
  resistance_label_count <- if (label_count > 0) sum(yes_col(labels, "resistance_evidence")) else 0
  support_score <- structured_support_score(labels)
  caution_score <- clip01((negative_mixed_count + irrelevant_count + toxicity_label_count + fallback_count) / max(1, label_count))
  balance_score <- clip01(support_score - 0.25 * caution_score)

  label_quality <- if (llm_labels_available) "structured_llm_label_features" else "llm_labels_missing"

  add_feature(gene, "literature_structured_label_count", label_count, pmin(1, label_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, label_count, label_quality, "Number of validated structured paper-level literature labels.")
  add_feature(gene, "literature_accepted_structured_label_count", accepted_count, pmin(1, accepted_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, accepted_count, label_quality, "Structured labels accepted for code-based literature scoring.")
  add_feature(gene, "literature_manual_review_label_count", review_count, pmin(1, review_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, review_count, "review_context_not_positive_score", "Labels requiring manual review according to validation or extraction flags.")
  add_feature(gene, "literature_extraction_review_label_count", extraction_review_count, pmin(1, extraction_review_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, extraction_review_count, "review_context_not_positive_score", "Labels excluded from scoring until extraction review.")
  add_feature(gene, "literature_fallback_label_count", fallback_count, pmin(1, fallback_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, fallback_count, "llm_limitation_context", "Fallback labels created by validation when the LLM output omitted packet records.")
  add_feature(gene, "literature_supportive_structured_label_count", supportive_count, pmin(1, supportive_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, supportive_count, label_quality, "Structured labels with supportive evidence direction.")
  add_feature(gene, "literature_negative_or_mixed_structured_label_count", negative_mixed_count, pmin(1, negative_mixed_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, negative_mixed_count, "caution_context_not_positive_score", "Structured labels with negative or mixed evidence direction.")
  add_feature(gene, "literature_irrelevant_structured_label_count", irrelevant_count, pmin(1, irrelevant_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, irrelevant_count, "caution_context_not_positive_score", "Structured labels judged irrelevant to target-cancer validity.")
  add_feature(gene, "literature_human_therapeutic_evidence_label_count", human_count, pmin(1, human_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, human_count, label_quality, "Structured labels with human therapeutic evidence.")
  add_feature(gene, "literature_in_vivo_evidence_label_count", invivo_count, pmin(1, invivo_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, invivo_count, label_quality, "Structured labels with in-vivo evidence.")
  add_feature(gene, "literature_causal_intervention_label_count", causal_count, pmin(1, causal_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, causal_count, label_quality, "Structured labels with causal intervention evidence.")
  add_feature(gene, "literature_rescue_evidence_label_count", rescue_count, pmin(1, rescue_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, rescue_count, label_quality, "Structured labels with rescue evidence.")
  add_feature(gene, "literature_target_engagement_label_count", engagement_count, pmin(1, engagement_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, engagement_count, label_quality, "Structured labels with target-engagement evidence.")
  add_feature(gene, "literature_toxicity_evidence_label_count", toxicity_label_count, pmin(1, toxicity_label_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, toxicity_label_count, "safety_context_not_positive_score", "Structured labels containing toxicity evidence.")
  add_feature(gene, "literature_resistance_evidence_label_count", resistance_label_count, pmin(1, resistance_label_count / 2), "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, resistance_label_count, "resistance_context_not_positive_score", "Structured labels containing resistance evidence.")
  add_feature(gene, "literature_structured_support_score", support_score, support_score, "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, accepted_count, label_quality, "Code-derived support score from accepted structured labels; the LLM does not assign numeric score.")
  add_feature(gene, "literature_structured_caution_score", caution_score, caution_score, "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, label_count, "caution_context_not_positive_score", "Code-derived caution summary from negative, mixed, irrelevant, toxicity, and fallback labels.")
  add_feature(gene, "literature_structured_evidence_balance_score", balance_score, balance_score, "Validated literature evidence labels", SCORING_RULE_VERSION, pubmed_retrieval_date, label_count, label_quality, "Code-derived balance between accepted structured support and caution context.")

  if (llm_labels_available && accepted_count == 0) {
    add_issue(
      "WARNING",
      "STRUCTURED_LITERATURE_LABELS",
      gene,
      "No structured literature labels are accepted for scoring for this target.",
      "The experimental-literature bucket will score zero for this gene unless labels are reviewed and accepted."
    )
  }

  strongest_supportive <- ""
  strongest_cautionary <- ""

  if (label_count > 0) {
    accepted_rows <- labels[lower(labels$label_status) == "accepted", , drop = FALSE]
    if (nrow(accepted_rows) > 0) strongest_supportive <- clean(accepted_rows$pmid[1])

    caution_rows <- labels[
      lower(labels$evidence_direction) %in% c("negative", "mixed", "irrelevant") |
        yes_col(labels, "toxicity_evidence") |
        lower(labels$fallback_record) %in% c("true", "yes", "1"),
      ,
      drop = FALSE
    ]
    if (nrow(caution_rows) > 0) strongest_cautionary <- clean(caution_rows$pmid[1])
  }

  llm_summary_rows[[length(llm_summary_rows) + 1]] <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = target_ensembl[[gene]],
    cancer_type = mapped_cancer,
    structured_label_count = label_count,
    accepted_for_scoring_label_count = accepted_count,
    manual_review_label_count = review_count,
    extraction_review_label_count = extraction_review_count,
    fallback_label_count = fallback_count,
    supportive_label_count = supportive_count,
    negative_or_mixed_label_count = negative_mixed_count,
    irrelevant_label_count = irrelevant_count,
    human_therapeutic_label_count = human_count,
    in_vivo_label_count = invivo_count,
    causal_intervention_label_count = causal_count,
    rescue_label_count = rescue_count,
    target_engagement_label_count = engagement_count,
    toxicity_label_count = toxicity_label_count,
    resistance_label_count = resistance_label_count,
    structured_support_score = fmt(support_score),
    structured_caution_score = fmt(caution_score),
    structured_evidence_balance_score = fmt(balance_score),
    strongest_supportive_pmid = strongest_supportive,
    strongest_cautionary_pmid = strongest_cautionary,
    llm_labels_available = toupper(as.character(llm_labels_available)),
    source_validated_labels = ifelse(is.na(validated_label_path), "", validated_label_path),
    scoring_rule_version = SCORING_RULE_VERSION,
    stringsAsFactors = FALSE
  )
}

feature_df <- if (length(feature_rows) == 0) {
  data.frame(
    approved_symbol = character(),
    ensembl_gene_id = character(),
    cancer_type = character(),
    evidence_domain = character(),
    feature_name = character(),
    raw_value = character(),
    normalized_subscore = character(),
    data_source = character(),
    source_version = character(),
    retrieval_date = character(),
    sample_count = character(),
    scoring_rule_version = character(),
    quality_flag = character(),
    notes = character(),
    stringsAsFactors = FALSE
  )
} else {
  do.call(rbind, feature_rows)
}

llm_summary <- if (length(llm_summary_rows) == 0) {
  data.frame(
    approved_symbol = character(),
    ensembl_gene_id = character(),
    cancer_type = character(),
    structured_label_count = character(),
    accepted_for_scoring_label_count = character(),
    manual_review_label_count = character(),
    extraction_review_label_count = character(),
    fallback_label_count = character(),
    supportive_label_count = character(),
    negative_or_mixed_label_count = character(),
    irrelevant_label_count = character(),
    human_therapeutic_label_count = character(),
    in_vivo_label_count = character(),
    causal_intervention_label_count = character(),
    rescue_label_count = character(),
    target_engagement_label_count = character(),
    toxicity_label_count = character(),
    resistance_label_count = character(),
    structured_support_score = character(),
    structured_caution_score = character(),
    structured_evidence_balance_score = character(),
    strongest_supportive_pmid = character(),
    strongest_cautionary_pmid = character(),
    llm_labels_available = character(),
    source_validated_labels = character(),
    scoring_rule_version = character(),
    stringsAsFactors = FALSE
  )
} else {
  do.call(rbind, llm_summary_rows)
}

if (nrow(feature_df) == 0) {
  add_issue(
    "ERROR",
    "LITERATURE_FEATURES",
    OUT_FEATURE_VALUES,
    "No literature feature rows were produced.",
    "Check PubMed retrieval and target validation outputs."
  )
}

provenance <- data.frame(
  output = c(
    OUT_FEATURE_VALUES,
    OUT_RECORDS,
    OUT_THEME_COUNTS,
    OUT_LLM_SUMMARY,
    OUT_EXTRACTED_LABELS,
    OUT_JSONL
  ),
  data_source = c(
    "PubMed query-theme features plus validated structured labels",
    "PubMed PMID-level retrieved records",
    "PubMed gene-theme coverage",
    "Validated structured literature labels",
    "Accepted/review-required structured literature labels for scoring compatibility",
    "Machine-readable literature evidence labels"
  ),
  source_path = c(
    paste(PUBMED_RECORDS_PATH, PUBMED_THEME_COVERAGE_PATH, validated_label_path, sep = ";"),
    PUBMED_RECORDS_PATH,
    PUBMED_THEME_COVERAGE_PATH,
    ifelse(is.na(validated_label_path), "", validated_label_path),
    ifelse(is.na(validated_label_path), "", validated_label_path),
    ifelse(is.na(validated_label_path), PUBMED_RECORDS_PATH, validated_label_path)
  ),
  source_version = c(
    paste(pubmed_source_version, SCORING_RULE_VERSION, sep = ";"),
    pubmed_source_version,
    pubmed_source_version,
    SCORING_RULE_VERSION,
    SCORING_RULE_VERSION,
    SCORING_RULE_VERSION
  ),
  retrieval_date = c(
    pubmed_retrieval_date,
    pubmed_retrieval_date,
    pubmed_retrieval_date,
    pubmed_retrieval_date,
    pubmed_retrieval_date,
    pubmed_retrieval_date
  ),
  scoring_rule_version = rep(SCORING_RULE_VERSION, 6),
  notes = c(
    "Programmatic PubMed query counts are retained for audit; accepted structured labels are exported for code-based literature scoring.",
    "PMID-level literature table retained for traceability and reporting.",
    "Per-gene, per-theme PubMed query coverage.",
    "LLM output is consumed only after schema validation and code-side acceptance filtering.",
    "Compatibility file used by the deterministic scoring node.",
    "Final machine-readable paper-level literature evidence."
  ),
  stringsAsFactors = FALSE
)

write_tsv(feature_df, OUT_FEATURE_VALUES)
write_tsv(records_out, OUT_RECORDS)
write_tsv(theme_counts, OUT_THEME_COUNTS)
write_tsv(llm_summary, OUT_LLM_SUMMARY)
write_tsv(provenance, OUT_PROVENANCE)
write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

jsonl_source <- if (nrow(validated_label_output) > 0) validated_label_output else records_out
jsonl_con <- file(OUT_JSONL, open = "wt", encoding = "UTF-8")
if (nrow(jsonl_source) > 0) {
  for (i in seq_len(nrow(jsonl_source))) {
    writeLines(
      jsonlite::toJSON(as.list(jsonl_source[i, , drop = FALSE]), auto_unbox = TRUE, null = "null"),
      con = jsonl_con
    )
  }
}
close(jsonl_con)
invisible(file.copy(OUT_JSONL, file.path(outputs_dir, "literature_evidence.jsonl"), overwrite = TRUE))

warning_count <- sum(issues$severity == "WARNING")
error_count <- sum(issues$severity == "ERROR")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

summary <- list(
  status = status,
  target_count = length(target_genes),
  cancer_type = mapped_cancer,
  literature_feature_rows = nrow(feature_df),
  pubmed_record_rows = nrow(records_out),
  theme_count_rows = nrow(theme_counts),
  llm_labels_available = llm_labels_available,
  validated_llm_label_rows = nrow(validated_label_output),
  accepted_structured_label_rows = if (nrow(validated_label_output) > 0) sum(validated_label_output$label_status == "accepted") else 0,
  review_required_label_rows = if (nrow(validated_label_output) > 0) sum(lower(validated_label_output$needs_manual_review) %in% c("true", "yes", "1")) else 0,
  extraction_review_label_rows = if (nrow(validated_label_output) > 0) sum(lower(validated_label_output$needs_extraction_review) %in% c("true", "yes", "1")) else 0,
  fallback_label_rows = if (nrow(validated_label_output) > 0) sum(lower(validated_label_output$fallback_record) %in% c("true", "yes", "1")) else 0,
  literature_feature_mode = ifelse(llm_labels_available, FEATURE_MODE_LLM, FEATURE_MODE_PROGRAMMATIC),
  scoring_rule_version = SCORING_RULE_VERSION,
  warning_count = warning_count,
  error_count = error_count,
  outputs = list(
    feature_values = OUT_FEATURE_VALUES,
    records = OUT_RECORDS,
    theme_counts = OUT_THEME_COUNTS,
    llm_label_summary = OUT_LLM_SUMMARY,
    extracted_labels_for_scoring = OUT_EXTRACTED_LABELS,
    jsonl = OUT_JSONL,
    provenance = OUT_PROVENANCE,
    issues = OUT_ISSUES,
    report = OUT_REPORT
  )
)

jsonlite::write_json(summary, OUT_SUMMARY, pretty = TRUE, auto_unbox = TRUE)

adapter_notes <- paste0(
  "# Literature evidence feature builder\n\n",
  "This adapter converts PubMed retrieval outputs and validated structured literature labels into target-level literature features.\n\n",
  "Inputs:\n",
  "- `data/processed/pubmed_records.tsv`\n",
  "- `data/processed/pubmed_query_results.tsv`\n",
  "- `data/processed/pubmed_gene_theme_coverage.tsv`\n",
  "- `data/processed/validated_literature_evidence_labels.tsv`, when available\n\n",
  "The node does not allow LLM-generated numeric values into the ranking. The LLM supplies paper-level labels only. Acceptance, exclusion from scoring, feature calculation, and scoring compatibility are handled deterministically in code.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

top_summary <- llm_summary
if (nrow(top_summary) > 0) {
  top_summary <- top_summary[, c(
    "approved_symbol",
    "structured_label_count",
    "accepted_for_scoring_label_count",
    "manual_review_label_count",
    "fallback_label_count",
    "structured_support_score",
    "strongest_supportive_pmid",
    "strongest_cautionary_pmid"
  ), drop = FALSE]
}

summary_rows_html <- ""
if (nrow(top_summary) > 0) {
  summary_rows_html <- paste(
    apply(top_summary, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["approved_symbol"]]), "</td>",
        "<td>", html_escape(row[["structured_label_count"]]), "</td>",
        "<td>", html_escape(row[["accepted_for_scoring_label_count"]]), "</td>",
        "<td>", html_escape(row[["manual_review_label_count"]]), "</td>",
        "<td>", html_escape(row[["fallback_label_count"]]), "</td>",
        "<td>", html_escape(row[["structured_support_score"]]), "</td>",
        "<td>", html_escape(row[["strongest_supportive_pmid"]]), "</td>",
        "<td>", html_escape(row[["strongest_cautionary_pmid"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows_html <- ""
if (nrow(issues) > 0) {
  issue_rows_html <- paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["source"]]), "</td>",
        "<td>", html_escape(row[["item"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["action"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Literature Evidence Features</title></head><body>\n",
  "<h1>Literature Evidence Features</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Targets: <code>", length(target_genes), "</code></li>\n",
  "<li>PubMed records: <code>", nrow(records_out), "</code></li>\n",
  "<li>Feature rows: <code>", nrow(feature_df), "</code></li>\n",
  "<li>Validated LLM labels available: <code>", toupper(as.character(llm_labels_available)), "</code></li>\n",
  "<li>Accepted structured labels for scoring: <code>", summary$accepted_structured_label_rows, "</code></li>\n",
  "</ul>\n",
  "<h2>Structured-label summary</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Gene</th><th>Labels</th><th>Accepted</th><th>Manual review</th><th>Fallback</th><th>Support score</th><th>Supportive PMID</th><th>Cautionary PMID</th></tr>\n",
  summary_rows_html,
  "\n</table>\n",
  ifelse(
    nrow(issues) > 0,
    paste0(
      "<h2>Issues</h2>\n",
      "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
      "<tr><th>Severity</th><th>Source</th><th>Item</th><th>Issue</th><th>Action</th></tr>\n",
      issue_rows_html,
      "\n</table>\n"
    ),
    ""
  ),
  "<h2>Outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/literature_evidence_feature_values.tsv\">literature_evidence_feature_values.tsv</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence_extracted_labels.tsv\">literature_evidence_extracted_labels.tsv</a></li>\n",
  "<li><a href=\"../data/processed/literature_llm_label_summary.tsv\">literature_llm_label_summary.tsv</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence.jsonl\">literature_evidence.jsonl</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence_feature_provenance.tsv\">literature_evidence_feature_provenance.tsv</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("Built literature evidence features.")
message("Status: ", status)
message("Targets: ", length(target_genes))
message("Feature rows: ", nrow(feature_df))
message("PMID-level literature records: ", nrow(records_out))
message("Validated LLM label rows: ", nrow(validated_label_output))
message("Accepted structured labels for scoring: ", summary$accepted_structured_label_rows)
message("Feature mode: ", summary$literature_feature_mode)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Build literature evidence features failed. See ", OUT_ISSUES, call. = FALSE)
}