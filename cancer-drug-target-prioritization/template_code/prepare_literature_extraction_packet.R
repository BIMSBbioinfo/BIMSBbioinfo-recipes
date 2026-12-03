#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
src_dir <- file.path("src", "literature")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

packet_path <- file.path(processed_dir, "literature_extraction_packet_for_llm.tsv")

llm_candidates <- c(
  "literature_evidence_extraction_node_output.json",
  file.path("literature_evidence_extraction", "literature_evidence_extraction_node_output.json"),
  file.path(processed_dir, "literature_evidence_extraction_node_output.json")
)

existing_llm <- llm_candidates[file.exists(llm_candidates)]

if (!file.exists(packet_path)) {
  stop("Literature extraction packet does not exist: ", packet_path, call. = FALSE)
}

if (length(existing_llm) == 0) {
  stop(
    "Literature evidence extraction JSON was not found. Expected one of: ",
    paste(llm_candidates, collapse = ", "),
    call. = FALSE
  )
}

llm_json_path <- existing_llm[1]

read_tsv <- function(path) {
  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fill = TRUE,
    colClasses = "character"
  )
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

scalar <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return("")
  }

  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  if (length(x) == 0 || is.na(x[1])) {
    return("")
  }

  as.character(x[1])
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

clean_vector <- function(x) {
  vapply(x, clean, character(1))
}

normalize_key_text <- function(x) {
  x <- tolower(clean(x))
  x <- gsub("-", "_", x, fixed = TRUE)
  x <- gsub(" ", "_", x, fixed = TRUE)
  x
}

html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

truthy <- function(x) {
  normalize_key_text(x) %in% c("true", "t", "yes", "y", "1")
}

flatten_df <- function(df) {
  if (!is.data.frame(df)) {
    stop("Expected a data frame after parsing JSON.", call. = FALSE)
  }

  for (nm in colnames(df)) {
    df[[nm]] <- vapply(df[[nm]], scalar, character(1))
  }

  df
}

required_fields <- c(
  "pmid",
  "gene",
  "cancer",
  "evidence_direction",
  "intervention",
  "model",
  "number_of_models",
  "causal_intervention",
  "rescue_experiment",
  "target_engagement_evidence",
  "in_vivo_evidence",
  "human_therapeutic_evidence",
  "toxicity_evidence",
  "resistance_evidence",
  "major_limitation",
  "supporting_abstract_sentence",
  "extraction_confidence",
  "needs_manual_review"
)

empty_llm_df <- function() {
  as.data.frame(
    setNames(rep(list(character()), length(required_fields)), required_fields),
    stringsAsFactors = FALSE
  )
}

extract_llm_records <- function(path) {
  obj <- jsonlite::fromJSON(path, flatten = TRUE, simplifyDataFrame = TRUE)

  if (is.data.frame(obj) && all(c("gene", "pmid") %in% colnames(obj))) {
    return(flatten_df(obj))
  }

  if (is.list(obj)) {
    for (nm in c("rows", "records", "data", "output")) {
      if (!is.null(obj[[nm]])) {
        value <- obj[[nm]]

        if (is.data.frame(value)) {
          return(flatten_df(value))
        }

        if (is.list(value) && length(value) == 0) {
          return(empty_llm_df())
        }

        if (is.list(value)) {
          return(flatten_df(jsonlite::rbind_pages(value)))
        }
      }
    }

    if (length(obj) > 0 && all(vapply(obj, is.list, logical(1)))) {
      return(flatten_df(jsonlite::rbind_pages(obj)))
    }
  }

  empty_llm_df()
}

issue_rows <- list()

add_issue <- function(
  severity,
  record_id,
  field,
  action,
  message,
  original_value = "",
  corrected_value = ""
) {
  issue_rows[[length(issue_rows) + 1]] <<- data.frame(
    severity = severity,
    record_id = clean(record_id),
    field = clean(field),
    action = clean(action),
    message = clean(message),
    original_value = clean(original_value),
    corrected_value = clean(corrected_value),
    stringsAsFactors = FALSE
  )
}

normalize_evidence_direction <- function(x, record_id) {
  raw <- normalize_key_text(x)

  if (raw %in% c("", "na", "n_a", "none", "null", "not_stated", "notstated")) {
    return("not_stated")
  }

  mapping <- c(
    positive = "supportive",
    support = "supportive",
    supports = "supportive",
    supportive = "supportive",
    favorable = "supportive",
    negative = "negative",
    cautionary = "mixed",
    contradictory = "mixed",
    conflict = "mixed",
    conflicting = "mixed",
    mixed = "mixed",
    irrelevant = "irrelevant",
    unrelated = "irrelevant"
  )

  if (raw %in% names(mapping)) {
    value <- unname(mapping[[raw]])
    if (value != raw) {
      add_issue("WARNING", record_id, "evidence_direction", "corrected", "Evidence direction was normalized.", x, value)
    }
    return(value)
  }

  add_issue("WARNING", record_id, "evidence_direction", "corrected", "Invalid evidence direction was replaced with not_stated.", x, "not_stated")
  "not_stated"
}

normalize_intervention <- function(x, record_id) {
  raw <- normalize_key_text(x)

  if (raw %in% c("", "na", "n_a", "none", "null", "not_stated", "notstated")) {
    return("not_stated")
  }

  mapping <- c(
    knockout = "knockout",
    ko = "knockout",
    crispr_ko = "knockout",
    crispr_knockout = "knockout",
    knockdown = "knockdown",
    kd = "knockdown",
    sirna = "knockdown",
    shrna = "knockdown",
    rnai = "knockdown",
    crispr = "crispr",
    drug = "drug",
    inhibitor = "drug",
    small_molecule = "drug",
    small_molecule_inhibitor = "drug",
    tki = "drug",
    antibody = "antibody",
    mab = "antibody",
    monoclonal_antibody = "antibody",
    correlation = "correlation",
    expression_association = "correlation",
    association = "correlation",
    clinical_trial = "clinical_trial",
    trial = "clinical_trial",
    rescue = "other",
    other = "other"
  )

  if (raw %in% names(mapping)) {
    value <- unname(mapping[[raw]])
    if (value != raw) {
      add_issue("WARNING", record_id, "intervention", "corrected", "Intervention was normalized.", x, value)
    }
    return(value)
  }

  add_issue("WARNING", record_id, "intervention", "corrected", "Invalid intervention was replaced with other.", x, "other")
  "other"
}

normalize_model <- function(x, record_id, context_text = "") {
  raw <- normalize_key_text(x)
  context <- tolower(clean(context_text))

  if (raw %in% c("", "na", "n_a", "none", "null", "not_stated", "notstated")) {
    return("not_stated")
  }

  mapping <- c(
    cell_line = "cell_line",
    cell_lines = "cell_line",
    cells = "cell_line",
    organoid = "organoid",
    organoids = "organoid",
    pdx = "PDX",
    patient_derived_xenograft = "PDX",
    xenograft = "xenograft",
    xenografts = "xenograft",
    engineered_mouse = "engineered_mouse",
    genetically_engineered_mouse = "engineered_mouse",
    gemm = "engineered_mouse",
    mouse_model = "engineered_mouse",
    human = "human",
    patient = "human",
    patients = "human",
    clinical = "human",
    review = "review",
    other = "other"
  )

  if (raw %in% c("mouse", "murine", "animal", "animal_model")) {
    value <- if (grepl("xenograft", context)) "xenograft" else "engineered_mouse"
    add_issue("WARNING", record_id, "model", "corrected", "Generic mouse model label was normalized using record context.", x, value)
    return(value)
  }

  if (raw %in% names(mapping)) {
    value <- unname(mapping[[raw]])
    if (value != raw && !(raw == "pdx" && value == "PDX")) {
      add_issue("WARNING", record_id, "model", "corrected", "Model system was normalized.", x, value)
    }
    return(value)
  }

  add_issue("WARNING", record_id, "model", "corrected", "Invalid model system was replaced with other.", x, "other")
  "other"
}

normalize_yes_no_unclear <- function(x, field, record_id) {
  raw <- normalize_key_text(x)

  if (raw %in% c("", "na", "n_a", "none", "null", "not_stated", "notstated")) {
    return("not_stated")
  }

  mapping <- c(
    yes = "yes",
    y = "yes",
    true = "yes",
    t = "yes",
    present = "yes",
    no = "no",
    n = "no",
    false = "no",
    f = "no",
    absent = "no",
    unclear = "unclear",
    unknown = "unclear",
    ambiguous = "unclear"
  )

  if (raw %in% names(mapping)) {
    value <- unname(mapping[[raw]])
    if (value != raw) {
      add_issue("WARNING", record_id, field, "corrected", "Boolean evidence field was normalized.", x, value)
    }
    return(value)
  }

  add_issue("WARNING", record_id, field, "corrected", "Invalid boolean evidence field was replaced with unclear.", x, "unclear")
  "unclear"
}

normalize_confidence <- function(x, record_id) {
  raw <- normalize_key_text(x)

  if (raw %in% c("high", "medium", "low")) {
    return(raw)
  }

  value <- if (raw %in% c("moderate", "med")) "medium" else "low"
  add_issue("WARNING", record_id, "extraction_confidence", "corrected", "Extraction confidence was normalized.", x, value)
  value
}

normalize_number_of_models <- function(x) {
  value <- clean(x)

  if (value == "" || normalize_key_text(value) %in% c("na", "n_a", "none", "null", "not_stated", "notstated")) {
    return("not_stated")
  }

  number_match <- regmatches(value, regexpr("[0-9]+", value))
  if (length(number_match) > 0 && number_match != "") {
    return(number_match)
  }

  "not_stated"
}

packet <- read_tsv(packet_path)

required_packet_cols <- c(
  "record_id",
  "gene",
  "ensembl_gene_id",
  "cancer",
  "pmid",
  "title",
  "abstract",
  "abstract_truncated_for_packet",
  "publication_year",
  "journal",
  "publication_types",
  "doi",
  "evidence_themes",
  "packet_selection_category",
  "packet_selection_order",
  "cancer_context_match",
  "retrieval_date"
)

missing_packet_cols <- setdiff(required_packet_cols, colnames(packet))
if (length(missing_packet_cols) > 0) {
  stop(
    "Literature extraction packet is missing required columns: ",
    paste(missing_packet_cols, collapse = ", "),
    call. = FALSE
  )
}

packet$record_id <- clean_vector(packet$record_id)
packet$gene <- toupper(clean_vector(packet$gene))
packet$pmid <- clean_vector(packet$pmid)
packet$cancer <- clean_vector(packet$cancer)

packet_key <- paste(packet$gene, packet$pmid, sep = "|")

if (any(packet$record_id == "")) {
  stop("Literature extraction packet contains blank record_id values.", call. = FALSE)
}

if (any(packet$gene == "")) {
  stop("Literature extraction packet contains blank gene values.", call. = FALSE)
}

if (any(packet$pmid == "")) {
  stop("Literature extraction packet contains blank PMID values.", call. = FALSE)
}

if (any(duplicated(packet_key))) {
  duplicated_keys <- unique(packet_key[duplicated(packet_key)])
  stop(
    "Literature extraction packet contains duplicated gene-PMID records: ",
    paste(head(duplicated_keys, 20), collapse = ", "),
    call. = FALSE
  )
}

llm_raw <- extract_llm_records(llm_json_path)

for (field in required_fields) {
  if (!field %in% colnames(llm_raw)) {
    llm_raw[[field]] <- ""
  }
}

llm_raw <- llm_raw[, required_fields, drop = FALSE]
llm_raw <- flatten_df(llm_raw)

llm_raw$gene <- toupper(clean_vector(llm_raw$gene))
llm_raw$pmid <- clean_vector(llm_raw$pmid)
llm_raw$cancer <- clean_vector(llm_raw$cancer)

write_tsv(llm_raw, file.path(processed_dir, "literature_evidence_labels_raw.tsv"))

llm_key <- paste(llm_raw$gene, llm_raw$pmid, sep = "|")
valid_llm_key <- llm_key != "|" & llm_raw$gene != "" & llm_raw$pmid != ""

duplicate_llm_keys <- unique(llm_key[valid_llm_key & duplicated(llm_key)])
extra_llm_keys <- setdiff(unique(llm_key[valid_llm_key]), unique(packet_key))
missing_llm_keys <- setdiff(unique(packet_key), unique(llm_key[valid_llm_key]))

for (key in duplicate_llm_keys) {
  add_issue(
    "WARNING",
    key,
    "gene_pmid_key",
    "duplicate_llm_record",
    "The LLM output contains duplicate rows for this gene-PMID key. The first row is used."
  )
}

for (key in extra_llm_keys) {
  add_issue(
    "WARNING",
    key,
    "gene_pmid_key",
    "extra_llm_record",
    "The LLM output contains a gene-PMID row that was not present in the extraction packet."
  )
}

for (key in missing_llm_keys) {
  add_issue(
    "WARNING",
    key,
    "gene_pmid_key",
    "missing_llm_record_fallback",
    "The extraction packet contains a gene-PMID row without a matching LLM output row. A not_scorable fallback label was emitted so the deterministic workflow can continue."
  )
}

first_llm_index <- match(packet_key, llm_key)

validated_rows <- list()

for (i in seq_len(nrow(packet))) {
  p <- packet[i, , drop = FALSE]
  record_id <- p$record_id
  idx <- first_llm_index[i]
  fallback <- is.na(idx)

  if (fallback) {
    row <- as.list(setNames(rep("not_stated", length(required_fields)), required_fields))
    row$pmid <- p$pmid
    row$gene <- p$gene
    row$cancer <- p$cancer
    row$evidence_direction <- "not_stated"
    row$intervention <- "not_stated"
    row$model <- "not_stated"
    row$number_of_models <- "not_stated"
    row$causal_intervention <- "not_stated"
    row$rescue_experiment <- "not_stated"
    row$target_engagement_evidence <- "not_stated"
    row$in_vivo_evidence <- "not_stated"
    row$human_therapeutic_evidence <- "not_stated"
    row$toxicity_evidence <- "not_stated"
    row$resistance_evidence <- "not_stated"
    row$major_limitation <- "missing_llm_extraction"
    row$supporting_abstract_sentence <- "not_stated"
    row$extraction_confidence <- "low"
    row$needs_manual_review <- "true"
  } else {
    row <- as.list(llm_raw[idx, required_fields, drop = FALSE])
  }

  context_text <- paste(
    p$title,
    p$abstract,
    p$publication_types,
    p$evidence_themes,
    sep = " "
  )

  original_needs_manual_review <- clean(row$needs_manual_review)

  evidence_direction <- normalize_evidence_direction(row$evidence_direction, record_id)
  intervention <- normalize_intervention(row$intervention, record_id)
  model <- normalize_model(row$model, record_id, context_text)
  extraction_confidence <- normalize_confidence(row$extraction_confidence, record_id)

  causal_intervention <- normalize_yes_no_unclear(row$causal_intervention, "causal_intervention", record_id)
  rescue_experiment <- normalize_yes_no_unclear(row$rescue_experiment, "rescue_experiment", record_id)
  target_engagement_evidence <- normalize_yes_no_unclear(row$target_engagement_evidence, "target_engagement_evidence", record_id)
  in_vivo_evidence <- normalize_yes_no_unclear(row$in_vivo_evidence, "in_vivo_evidence", record_id)
  human_therapeutic_evidence <- normalize_yes_no_unclear(row$human_therapeutic_evidence, "human_therapeutic_evidence", record_id)
  toxicity_evidence <- normalize_yes_no_unclear(row$toxicity_evidence, "toxicity_evidence", record_id)
  resistance_evidence <- normalize_yes_no_unclear(row$resistance_evidence, "resistance_evidence", record_id)

  supporting_sentence <- clean(row$supporting_abstract_sentence)
  major_limitation <- clean(row$major_limitation)

  if (major_limitation == "") {
    major_limitation <- "not_stated"
  }

  if (supporting_sentence == "") {
    supporting_sentence <- "not_stated"
  }

  review_reasons <- character(0)

  if (fallback) {
    review_reasons <- c(review_reasons, "missing_llm_extraction")
  }

  if (evidence_direction %in% c("negative", "mixed", "irrelevant")) {
    review_reasons <- c(review_reasons, paste0("evidence_direction_", evidence_direction))
  }

  if (extraction_confidence == "low") {
    review_reasons <- c(review_reasons, "low_extraction_confidence")
  }

  if (toxicity_evidence == "yes") {
    review_reasons <- c(review_reasons, "toxicity_evidence")
  }

  if (
    supporting_sentence == "not_stated" &&
      evidence_direction %in% c("supportive", "negative", "mixed")
  ) {
    review_reasons <- c(review_reasons, "missing_supporting_sentence")
  }

  packet_truncated <- truthy(p$abstract_truncated_for_packet)
  if (packet_truncated) {
    review_reasons <- c(review_reasons, "packet_abstract_truncated")
  }

  cancer_match <- normalize_key_text(p$cancer_context_match)
  if (cancer_match %in% c("no", "false", "weak", "irrelevant", "mismatch")) {
    review_reasons <- c(review_reasons, "weak_or_missing_cancer_context")
  }

  limitation_key <- normalize_key_text(major_limitation)
  review_limitation_terms <- c(
    "weak_cancer_context",
    "irrelevant_context",
    "indirect_target_evidence",
    "unsupported_key_claim",
    "missing_llm_extraction"
  )

  if (limitation_key %in% review_limitation_terms) {
    review_reasons <- c(review_reasons, paste0("major_limitation_", limitation_key))
  }

  review_reasons <- unique(review_reasons)
  computed_needs_manual_review <- length(review_reasons) > 0

  validated_rows[[length(validated_rows) + 1]] <- data.frame(
    record_id = record_id,
    gene = p$gene,
    ensembl_gene_id = clean(p$ensembl_gene_id),
    cancer = p$cancer,
    pmid = p$pmid,
    title = clean(p$title),
    publication_year = clean(p$publication_year),
    journal = clean(p$journal),
    publication_types = clean(p$publication_types),
    doi = clean(p$doi),
    evidence_themes = clean(p$evidence_themes),
    packet_selection_category = clean(p$packet_selection_category),
    packet_selection_order = clean(p$packet_selection_order),
    cancer_context_match = clean(p$cancer_context_match),
    retrieval_date = clean(p$retrieval_date),
    evidence_direction = evidence_direction,
    intervention = intervention,
    model = model,
    number_of_models = normalize_number_of_models(row$number_of_models),
    causal_intervention = causal_intervention,
    rescue_experiment = rescue_experiment,
    target_engagement_evidence = target_engagement_evidence,
    in_vivo_evidence = in_vivo_evidence,
    human_therapeutic_evidence = human_therapeutic_evidence,
    toxicity_evidence = toxicity_evidence,
    resistance_evidence = resistance_evidence,
    major_limitation = major_limitation,
    supporting_abstract_sentence = supporting_sentence,
    extraction_confidence = extraction_confidence,
    llm_requested_manual_review = truthy(original_needs_manual_review),
    needs_manual_review = computed_needs_manual_review,
    manual_review_reasons = paste(review_reasons, collapse = ";"),
    fallback_record = fallback,
    source_packet = packet_path,
    source_llm_output = llm_json_path,
    validation_rule_version = "literature_label_validation_v1.3_partial_llm_fallback",
    stringsAsFactors = FALSE
  )
}

validated <- do.call(rbind, validated_rows)

validation_issues <- if (length(issue_rows) > 0) {
  do.call(rbind, issue_rows)
} else {
  data.frame(
    severity = character(),
    record_id = character(),
    field = character(),
    action = character(),
    message = character(),
    original_value = character(),
    corrected_value = character(),
    stringsAsFactors = FALSE
  )
}

write_tsv(
  validation_issues,
  file.path(processed_dir, "literature_evidence_label_validation_issues.csv")
)

write_tsv(
  validated,
  file.path(processed_dir, "validated_literature_evidence_labels.tsv")
)

write_tsv(
  validated,
  file.path(processed_dir, "literature_evidence_labels_validated.tsv")
)

manual_review <- validated[validated$needs_manual_review, , drop = FALSE]
manual_review <- manual_review[, c(
  "record_id",
  "gene",
  "cancer",
  "pmid",
  "title",
  "evidence_direction",
  "intervention",
  "model",
  "toxicity_evidence",
  "resistance_evidence",
  "extraction_confidence",
  "manual_review_reasons",
  "major_limitation",
  "supporting_abstract_sentence"
), drop = FALSE]

write_tsv(
  manual_review,
  file.path(processed_dir, "literature_evidence_manual_review_queue.tsv")
)

jsonl_path <- file.path(processed_dir, "literature_evidence.jsonl")
jsonl_lines <- vapply(seq_len(nrow(validated)), function(i) {
  row <- as.list(validated[i, , drop = FALSE])
  jsonlite::toJSON(row, auto_unbox = TRUE, null = "null", na = "null")
}, character(1))

writeLines(jsonl_lines, con = jsonl_path)
file.copy(jsonl_path, file.path(outputs_dir, "literature_evidence.jsonl"), overwrite = TRUE)

genes_with_support <- length(unique(validated$gene[validated$evidence_direction == "supportive"]))
genes_with_caution <- length(unique(validated$gene[
  validated$evidence_direction %in% c("negative", "mixed") |
    validated$toxicity_evidence == "yes"
]))

corrected_rows <- length(unique(validation_issues$record_id[validation_issues$action == "corrected"]))
fallback_rows <- sum(validated$fallback_record)
missing_rows <- length(missing_llm_keys)
extra_rows <- length(extra_llm_keys)
duplicate_rows <- length(duplicate_llm_keys)
manual_review_rows <- nrow(manual_review)

status <- if (nrow(validated) != nrow(packet)) {
  "FAIL"
} else if (
  missing_rows > 0 ||
    extra_rows > 0 ||
    duplicate_rows > 0 ||
    corrected_rows > 0 ||
    manual_review_rows > 0
) {
  "WARNING"
} else {
  "PASS"
}

summary_table <- data.frame(
  metric = c(
    "status",
    "packet_records",
    "raw_llm_rows",
    "validated_records",
    "missing_llm_records",
    "extra_llm_records",
    "duplicate_llm_keys",
    "manual_review_records",
    "corrected_rows",
    "fallback_rows",
    "genes_with_supportive_literature",
    "genes_with_cautionary_literature",
    "validation_rule_version",
    "llm_output_file"
  ),
  value = c(
    status,
    nrow(packet),
    nrow(llm_raw),
    nrow(validated),
    missing_rows,
    extra_rows,
    duplicate_rows,
    manual_review_rows,
    corrected_rows,
    fallback_rows,
    genes_with_support,
    genes_with_caution,
    "literature_label_validation_v1.3_partial_llm_fallback",
    llm_json_path
  ),
  stringsAsFactors = FALSE
)

write_tsv(
  summary_table,
  file.path(processed_dir, "literature_evidence_label_summary.tsv")
)

jsonlite::write_json(
  list(
    status = status,
    packet_records = nrow(packet),
    raw_llm_rows = nrow(llm_raw),
    validated_records = nrow(validated),
    missing_llm_records = missing_rows,
    extra_llm_records = extra_rows,
    duplicate_llm_keys = duplicate_rows,
    manual_review_records = manual_review_rows,
    corrected_rows = corrected_rows,
    fallback_rows = fallback_rows,
    genes_with_supportive_literature = genes_with_support,
    genes_with_cautionary_literature = genes_with_caution,
    validation_rule_version = "literature_label_validation_v1.3_partial_llm_fallback",
    source_files = list(
      packet = packet_path,
      llm_output = llm_json_path
    )
  ),
  path = file.path(processed_dir, "literature_evidence_label_validation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

provenance <- data.frame(
  output = c(
    "validated_literature_evidence_labels",
    "literature_evidence_jsonl",
    "manual_review_queue",
    "validation_issues",
    "validation_summary"
  ),
  path = c(
    file.path(processed_dir, "validated_literature_evidence_labels.tsv"),
    file.path(processed_dir, "literature_evidence.jsonl"),
    file.path(processed_dir, "literature_evidence_manual_review_queue.tsv"),
    file.path(processed_dir, "literature_evidence_label_validation_issues.csv"),
    file.path(processed_dir, "literature_evidence_label_validation_summary.json")
  ),
  source_packet = packet_path,
  source_llm_output = llm_json_path,
  rule_version = "literature_label_validation_v1.3_partial_llm_fallback",
  stringsAsFactors = FALSE
)

write_tsv(
  provenance,
  file.path(processed_dir, "literature_evidence_label_validation_provenance.tsv")
)

notes <- c(
  "# Literature Evidence Label Validation Adapter",
  "",
  "This node validates paper-level literature labels produced by the literature evidence extraction node.",
  "",
  "If the research node returns only a partial structured output, this validator emits explicit fallback records for missing gene-PMID rows instead of silently dropping papers.",
  "",
  "Fallback records are marked with `fallback_record = TRUE`, `extraction_confidence = low`, and `manual_review_reasons = missing_llm_extraction`.",
  "",
  "The deterministic workflow can continue, while the provenance and manual-review queue retain the limitation."
)

writeLines(notes, con = file.path(src_dir, "validate_literature_evidence_labels_adapter_notes.md"))

issue_preview <- if (nrow(validation_issues) > 0) {
  preview <- head(validation_issues, 100)
  paste(
    apply(preview, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td><code>", html_escape(row[["record_id"]]), "</code></td>",
        "<td>", html_escape(row[["field"]]), "</td>",
        "<td>", html_escape(row[["action"]]), "</td>",
        "<td>", html_escape(row[["message"]]), "</td>",
        "<td>", html_escape(row[["original_value"]]), "</td>",
        "<td>", html_escape(row[["corrected_value"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"7\">No schema issues or controlled-vocabulary corrections.</td></tr>"
}

review_preview <- if (nrow(manual_review) > 0) {
  preview <- head(manual_review, 100)
  paste(
    apply(preview, 1, function(row) {
      paste0(
        "<tr>",
        "<td><code>", html_escape(row[["record_id"]]), "</code></td>",
        "<td>", html_escape(row[["gene"]]), "</td>",
        "<td>", html_escape(row[["evidence_direction"]]), "</td>",
        "<td>", html_escape(row[["extraction_confidence"]]), "</td>",
        "<td>", html_escape(row[["manual_review_reasons"]]), "</td>",
        "<td>", html_escape(row[["title"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"6\">No actionable manual-review records.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Literature evidence label validation</title></head><body>\n",
  "<h1>Literature evidence label validation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Expected packet records: <code>", nrow(packet), "</code></li>\n",
  "<li>Raw LLM rows: <code>", nrow(llm_raw), "</code></li>\n",
  "<li>Validated records: <code>", nrow(validated), "</code></li>\n",
  "<li>Manual-review records: <code>", manual_review_rows, "</code></li>\n",
  "<li>Corrected rows: <code>", corrected_rows, "</code></li>\n",
  "<li>Fallback rows: <code>", fallback_rows, "</code></li>\n",
  "</ul>\n",
  "<h2>Outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/validated_literature_evidence_labels.tsv\">Validated labels</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence.jsonl\">Literature evidence JSONL</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence_manual_review_queue.tsv\">Manual-review queue</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence_label_validation_issues.csv\">Validation issues</a></li>\n",
  "</ul>\n",
  "<h2>Validation Issues</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Severity</th><th>Record</th><th>Field</th><th>Action</th><th>Message</th><th>Original</th><th>Corrected</th></tr>\n",
  issue_preview,
  "\n</table>\n",
  "<h2>Manual Review Queue</h2>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Record</th><th>Gene</th><th>Direction</th><th>Confidence</th><th>Reasons</th><th>Title</th></tr>\n",
  review_preview,
  "\n</table>\n",
  "</body></html>\n"
)

writeLines(html, con = file.path(outputs_dir, "literature_evidence_label_validation_report.html"))

message("Validated literature evidence labels.")
message("Status: ", status)
message("Expected packet records: ", nrow(packet))
message("Raw LLM rows: ", nrow(llm_raw))
message("Validated records: ", nrow(validated))
message("Manual-review records: ", manual_review_rows)
message("Corrected rows: ", corrected_rows)
message("Fallback rows: ", fallback_rows)
message("Outputs written to data/processed/, src/, and outputs/.")

if (status == "FAIL") {
  stop(
    "Literature evidence label validation failed. See data/processed/literature_evidence_label_validation_issues.csv",
    call. = FALSE
  )
}