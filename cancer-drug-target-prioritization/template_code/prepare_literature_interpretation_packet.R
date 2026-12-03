#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
prompts_dir <- "prompts/literature_extraction"
src_dir <- "src/literature"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(prompts_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

MAX_TARGETS <- 8L
MAX_RECORDS_PER_GENE <- 4L
MAX_ABSTRACT_CHARS <- 900L
PACKET_VERSION <- "literature_interpretation_packet_v2.1_gene_level_json"
PROMPT_VERSION <- "literature_interpretation_gene_level_json_v2.1"

packet_tsv_path <- file.path(processed_dir, "literature_interpretation_packet.tsv")
packet_json_path <- file.path(processed_dir, "literature_interpretation_packet.json")
selected_records_path <- file.path(processed_dir, "literature_interpretation_selected_records.tsv")
selected_records_jsonl_path <- file.path(processed_dir, "literature_interpretation_selected_records.jsonl")
targets_path <- file.path(processed_dir, "literature_interpretation_targets.tsv")
coverage_path <- file.path(processed_dir, "literature_interpretation_coverage.tsv")
schema_path <- file.path(processed_dir, "literature_interpretation_output_schema.json")
issues_path <- file.path(processed_dir, "literature_interpretation_packet_issues.csv")
summary_path <- file.path(processed_dir, "literature_interpretation_packet_summary.json")
prompt_path <- file.path(prompts_dir, "literature_interpretation_research_instructions.md")
report_path <- file.path(outputs_dir, "literature_interpretation_packet_report.html")
adapter_notes_path <- file.path(src_dir, "prepare_literature_interpretation_packet_adapter_notes.md")

issues <- data.frame(
  severity = character(),
  field = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, field, item, message) {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      field = field,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  trimws(x)
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

shorten <- function(x, n) {
  x <- clean(x)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

read_delim <- function(path) {
  if (!file.exists(path)) {
    stop("Required file does not exist: ", path, call. = FALSE)
  }

  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"

  read.table(
    path,
    sep = sep,
    header = TRUE,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fill = TRUE
  )
}

write_tsv <- function(df, path) {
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

pick_col <- function(df, candidates, required = TRUE) {
  lower_names <- tolower(colnames(df))

  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_names)
    if (!is.na(idx)) {
      return(colnames(df)[idx])
    }
  }

  if (required) {
    stop(
      "Could not find required column. Tried: ",
      paste(candidates, collapse = ", "),
      call. = FALSE
    )
  }

  NA_character_
}

value_or_blank <- function(df, col, i) {
  if (is.na(col) || !col %in% colnames(df)) {
    return("")
  }
  clean(df[[col]][i])
}

safe_number <- function(x, default = NA_real_) {
  y <- suppressWarnings(as.numeric(x))
  if (length(default) == length(y)) {
    y[is.na(y)] <- default[is.na(y)]
  } else {
    y[is.na(y)] <- default
  }
  y
}

safe_scalar_number <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y[1])) {
    return(NULL)
  }
  as.numeric(y[1])
}

format_score <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y[1])) {
    return("")
  }
  sprintf("%.4f", y[1])
}

format_fraction <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y[1])) {
    return("")
  }
  sprintf("%.3f", y[1])
}

classify_record <- function(text) {
  text <- tolower(clean(text))

  if (grepl("clinical trial|phase i|phase ii|phase iii|approved|patients|therapy|treatment|drug|inhibitor|antibody|response", text)) {
    return("human_or_therapy")
  }

  if (grepl("knockout|knockdown|crispr|sirna|shrna|rescue|xenograft|organoid|pdx|in vivo", text)) {
    return("causal_model")
  }

  if (grepl("toxicity|safety|adverse|resistance|relapse|failure", text)) {
    return("cautionary")
  }

  if (grepl("lung adenocarcinoma|nsclc|lung cancer|cancer|tumour|tumor", text)) {
    return("cancer_context")
  }

  "other"
}

category_priority <- function(category) {
  priorities <- c(
    human_or_therapy = 1,
    causal_model = 2,
    cautionary = 3,
    cancer_context = 4,
    other = 5
  )

  ifelse(category %in% names(priorities), unname(priorities[category]), 9)
}

ranked_candidates <- c(
  file.path(processed_dir, "final_ranked_target_scores.tsv"),
  file.path(processed_dir, "target_scores.csv"),
  file.path(outputs_dir, "target_scores.csv")
)

ranked_path <- ranked_candidates[file.exists(ranked_candidates)][1]
if (is.na(ranked_path)) {
  stop(
    "No ranked target score table found. Expected one of: ",
    paste(ranked_candidates, collapse = ", "),
    call. = FALSE
  )
}

pubmed_candidates <- c(
  file.path(processed_dir, "pubmed_records.tsv"),
  file.path(processed_dir, "literature_evidence_records.tsv"),
  file.path(processed_dir, "literature_evidence_extraction_input.tsv")
)

pubmed_path <- pubmed_candidates[file.exists(pubmed_candidates)][1]
if (is.na(pubmed_path)) {
  stop(
    "No PubMed record table found. Expected one of: ",
    paste(pubmed_candidates, collapse = ", "),
    call. = FALSE
  )
}

ranked <- read_delim(ranked_path)
pubmed <- read_delim(pubmed_path)

gene_col <- pick_col(ranked, c("approved_symbol", "Gene", "gene"))
cancer_col <- pick_col(ranked, c("cancer_type", "Cancer", "cancer"), required = FALSE)
rank_col <- pick_col(ranked, c("final_rank", "rank", "Rank"), required = FALSE)
score_col <- pick_col(ranked, c("total_score_0_100", "total_score", "Total score"))
eligibility_col <- pick_col(ranked, c("eligibility_decision", "Eligibility", "eligibility", "eligibility_category"), required = FALSE)
confidence_col <- pick_col(ranked, c("confidence_level", "Confidence", "confidence", "confidence_category"), required = FALSE)
modality_col <- pick_col(ranked, c("assigned_best_modality", "Suggested modality", "suggested_modality", "most_appropriate_modality"), required = FALSE)
coverage_col <- pick_col(ranked, c("patient_coverage_score_0_1", "Patient coverage", "patient_coverage"), required = FALSE)
ensembl_col <- pick_col(ranked, c("ensembl_gene_id", "Ensembl gene ID"), required = FALSE)
gene_name_col <- pick_col(ranked, c("gene_name", "Gene name"), required = FALSE)
review_col <- pick_col(ranked, c("review_required_reasons", "Review required reasons"), required = FALSE)
exclude_col <- pick_col(ranked, c("hard_exclude_reasons", "Hard exclude reasons"), required = FALSE)
info_col <- pick_col(ranked, c("informational_flags", "Informational flags"), required = FALSE)

if (is.na(rank_col)) {
  ranked$rank <- seq_len(nrow(ranked))
  rank_col <- "rank"
}

ranked[[rank_col]] <- safe_number(ranked[[rank_col]], seq_len(nrow(ranked)))
ranked[[score_col]] <- safe_number(ranked[[score_col]], NA_real_)

ranked <- ranked[order(ranked[[rank_col]], -ranked[[score_col]], na.last = TRUE), , drop = FALSE]

eligible_like <- rep(TRUE, nrow(ranked))
if (!is.na(eligibility_col)) {
  eligible_like <- !tolower(clean(ranked[[eligibility_col]])) %in% c(
    "hard_excluded",
    "hard excluded",
    "excluded",
    "invalid"
  )
}

selected_targets <- ranked[eligible_like, , drop = FALSE]
if (nrow(selected_targets) == 0) {
  add_issue(
    "WARNING",
    "eligibility",
    "ranked targets",
    "No non-excluded ranked targets were found; using top ranked rows instead."
  )
  selected_targets <- ranked
}

selected_targets <- selected_targets[seq_len(min(MAX_TARGETS, nrow(selected_targets))), , drop = FALSE]

pubmed_gene_col <- pick_col(pubmed, c("gene", "Gene", "approved_symbol"))
pmid_col <- pick_col(pubmed, c("pmid", "PMID"))
title_col <- pick_col(pubmed, c("title", "Title"), required = FALSE)
abstract_col <- pick_col(pubmed, c("abstract", "Abstract"), required = FALSE)
year_col <- pick_col(pubmed, c("publication_year", "year", "Year"), required = FALSE)
journal_col <- pick_col(pubmed, c("journal", "Journal"), required = FALSE)
doi_col <- pick_col(pubmed, c("doi", "DOI"), required = FALSE)
themes_col <- pick_col(pubmed, c("evidence_themes", "evidence_theme", "themes", "query_theme"), required = FALSE)
queries_col <- pick_col(pubmed, c("queries", "query", "query_string"), required = FALSE)
retrieval_col <- pick_col(pubmed, c("retrieval_date", "retrieved_at"), required = FALSE)

selected_records <- data.frame(
  gene = character(),
  cancer_type = character(),
  pmid = character(),
  title = character(),
  publication_year = character(),
  journal = character(),
  doi = character(),
  evidence_themes = character(),
  selection_category = character(),
  query_strings = character(),
  retrieval_date = character(),
  abstract_snippet = character(),
  stringsAsFactors = FALSE
)

packet_rows <- data.frame()
coverage_rows <- data.frame()
json_targets <- list()

for (i in seq_len(nrow(selected_targets))) {
  gene <- clean(selected_targets[[gene_col]][i])
  cancer <- if (!is.na(cancer_col)) clean(selected_targets[[cancer_col]][i]) else ""

  eligibility_value <- value_or_blank(selected_targets, eligibility_col, i)
  confidence_value <- value_or_blank(selected_targets, confidence_col, i)
  modality_value <- value_or_blank(selected_targets, modality_col, i)
  patient_coverage_value <- value_or_blank(selected_targets, coverage_col, i)

  if (eligibility_value == "") {
    add_issue("WARNING", "eligibility", gene, "Selected target has no eligibility value in ranked score table.")
  }
  if (modality_value == "") {
    add_issue("WARNING", "suggested_modality", gene, "Selected target has no modality value in ranked score table.")
  }
  if (patient_coverage_value == "") {
    add_issue("WARNING", "patient_coverage", gene, "Selected target has no patient-coverage value in ranked score table.")
  }

  gene_records <- pubmed[clean(pubmed[[pubmed_gene_col]]) == gene, , drop = FALSE]

  if (nrow(gene_records) == 0) {
    add_issue("WARNING", "pubmed_records", gene, "No PubMed records available for selected target.")
  }

  if (nrow(gene_records) > 0) {
    text_parts <- paste(
      if (!is.na(themes_col)) clean(gene_records[[themes_col]]) else "",
      if (!is.na(title_col)) clean(gene_records[[title_col]]) else "",
      if (!is.na(abstract_col)) clean(gene_records[[abstract_col]]) else ""
    )

    gene_records$selection_category <- vapply(text_parts, classify_record, character(1))
    gene_records$selection_priority <- category_priority(gene_records$selection_category)
    gene_records$publication_year_numeric <- if (!is.na(year_col)) safe_number(gene_records[[year_col]], 0) else 0
    gene_records$has_abstract <- if (!is.na(abstract_col)) nchar(clean(gene_records[[abstract_col]])) > 0 else FALSE

    selected_idx <- integer()

    for (category in c("human_or_therapy", "causal_model", "cautionary", "cancer_context", "other")) {
      idx <- which(gene_records$selection_category == category)
      if (length(idx) > 0 && length(selected_idx) < MAX_RECORDS_PER_GENE) {
        idx <- idx[order(
          -gene_records$has_abstract[idx],
          -gene_records$publication_year_numeric[idx],
          gene_records[[pmid_col]][idx]
        )]
        selected_idx <- unique(c(selected_idx, idx[1]))
      }
    }

    if (length(selected_idx) < MAX_RECORDS_PER_GENE) {
      remaining <- setdiff(seq_len(nrow(gene_records)), selected_idx)
      if (length(remaining) > 0) {
        remaining <- remaining[order(
          gene_records$selection_priority[remaining],
          -gene_records$has_abstract[remaining],
          -gene_records$publication_year_numeric[remaining],
          gene_records[[pmid_col]][remaining]
        )]

        selected_idx <- unique(c(
          selected_idx,
          remaining[seq_len(min(MAX_RECORDS_PER_GENE - length(selected_idx), length(remaining)))]
        ))
      }
    }

    selected <- gene_records[selected_idx, , drop = FALSE]
  } else {
    selected <- gene_records
  }

  if (nrow(selected) > 0) {
    selected_clean <- data.frame(
      gene = gene,
      cancer_type = cancer,
      pmid = clean(selected[[pmid_col]]),
      title = if (!is.na(title_col)) clean(selected[[title_col]]) else "",
      publication_year = if (!is.na(year_col)) clean(selected[[year_col]]) else "",
      journal = if (!is.na(journal_col)) clean(selected[[journal_col]]) else "",
      doi = if (!is.na(doi_col)) clean(selected[[doi_col]]) else "",
      evidence_themes = if (!is.na(themes_col)) clean(selected[[themes_col]]) else "",
      selection_category = clean(selected$selection_category),
      query_strings = if (!is.na(queries_col)) clean(selected[[queries_col]]) else "",
      retrieval_date = if (!is.na(retrieval_col)) clean(selected[[retrieval_col]]) else "",
      abstract_snippet = if (!is.na(abstract_col)) shorten(selected[[abstract_col]], MAX_ABSTRACT_CHARS) else "",
      stringsAsFactors = FALSE
    )

    selected_records <- rbind(selected_records, selected_clean)

    packet_items <- paste0(
      "PMID ", selected_clean$pmid,
      " | year ", selected_clean$publication_year,
      " | category ", selected_clean$selection_category,
      " | themes ", selected_clean$evidence_themes,
      " | title: ", selected_clean$title,
      " | abstract: ", selected_clean$abstract_snippet
    )

    literature_packet <- paste(packet_items, collapse = " || ")
    selected_pmids <- paste(selected_clean$pmid, collapse = ";")
    selected_categories <- paste(unique(selected_clean$selection_category), collapse = ";")

    json_records <- lapply(seq_len(nrow(selected_clean)), function(j) {
      list(
        pmid = selected_clean$pmid[j],
        title = selected_clean$title[j],
        publication_year = selected_clean$publication_year[j],
        journal = selected_clean$journal[j],
        doi = selected_clean$doi[j],
        evidence_themes = selected_clean$evidence_themes[j],
        selection_category = selected_clean$selection_category[j],
        abstract_snippet = selected_clean$abstract_snippet[j]
      )
    })
  } else {
    literature_packet <- ""
    selected_pmids <- ""
    selected_categories <- ""
    json_records <- list()
  }

  packet_status <- if (nrow(gene_records) == 0) {
    "no_pubmed_records"
  } else if (nrow(selected) == 0) {
    "no_selected_records"
  } else {
    "ready_for_gene_level_interpretation"
  }

  target_row <- data.frame(
    approved_symbol = gene,
    ensembl_gene_id = value_or_blank(selected_targets, ensembl_col, i),
    gene_name = value_or_blank(selected_targets, gene_name_col, i),
    cancer_type = cancer,
    rank = value_or_blank(selected_targets, rank_col, i),
    total_score = format_score(value_or_blank(selected_targets, score_col, i)),
    eligibility = eligibility_value,
    confidence = confidence_value,
    suggested_modality = modality_value,
    patient_coverage = format_fraction(patient_coverage_value),
    review_required_reasons = value_or_blank(selected_targets, review_col, i),
    hard_exclude_reasons = value_or_blank(selected_targets, exclude_col, i),
    informational_flags = value_or_blank(selected_targets, info_col, i),
    packet_status = packet_status,
    selected_record_count = length(json_records),
    total_pubmed_records = nrow(gene_records),
    selected_pmids = selected_pmids,
    evidence_categories_selected = selected_categories,
    interpretation_focus = "gene_level_summary_only_no_scoring",
    literature_packet = literature_packet,
    stringsAsFactors = FALSE
  )

  packet_rows <- rbind(packet_rows, target_row)

  coverage_rows <- rbind(
    coverage_rows,
    data.frame(
      gene = gene,
      cancer_type = cancer,
      packet_status = packet_status,
      total_pubmed_records = nrow(gene_records),
      selected_record_count = length(json_records),
      selected_pmids = selected_pmids,
      evidence_categories_selected = selected_categories,
      stringsAsFactors = FALSE
    )
  )

  selected_pmids_vector <- if (selected_pmids == "") {
    character(0)
  } else {
    strsplit(selected_pmids, ";", fixed = TRUE)[[1]]
  }

  json_targets[[length(json_targets) + 1]] <- list(
    gene = gene,
    approved_symbol = gene,
    ensembl_gene_id = target_row$ensembl_gene_id,
    gene_name = target_row$gene_name,
    cancer = target_row$cancer_type,
    rank = safe_scalar_number(target_row$rank),
    total_score = safe_scalar_number(target_row$total_score),
    eligibility = target_row$eligibility,
    confidence = target_row$confidence,
    suggested_modality = target_row$suggested_modality,
    patient_coverage = target_row$patient_coverage,
    review_required_reasons = target_row$review_required_reasons,
    hard_exclude_reasons = target_row$hard_exclude_reasons,
    informational_flags = target_row$informational_flags,
    packet_status = packet_status,
    selected_pmids = selected_pmids_vector,
    records = json_records
  )
}

expected_genes <- vapply(json_targets, function(x) x$gene, character(1))

packet_json <- list(
  packet_version = PACKET_VERSION,
  prompt_version = PROMPT_VERSION,
  expected_output_shape = "one_structured_row_per_gene",
  expected_genes = expected_genes,
  source_files = list(
    ranked_targets = ranked_path,
    pubmed_records = pubmed_path
  ),
  limits = list(
    max_targets = MAX_TARGETS,
    max_records_per_gene = MAX_RECORDS_PER_GENE,
    max_abstract_chars = MAX_ABSTRACT_CHARS
  ),
  instructions = list(
    use_only_this_packet = TRUE,
    do_not_retrieve_additional_literature = TRUE,
    do_not_calculate_scores = TRUE,
    do_not_change_ranks = TRUE,
    output_exactly_one_row_per_expected_gene = TRUE
  ),
  targets = json_targets
)

write_tsv(packet_rows, packet_tsv_path)
write_tsv(selected_records, selected_records_path)
write_tsv(selected_targets, targets_path)
write_tsv(coverage_rows, coverage_path)

jsonlite::write_json(
  packet_json,
  packet_json_path,
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null"
)

con <- file(selected_records_jsonl_path, open = "w", encoding = "UTF-8")
if (nrow(selected_records) > 0) {
  for (j in seq_len(nrow(selected_records))) {
    writeLines(
      jsonlite::toJSON(as.list(selected_records[j, , drop = FALSE]), auto_unbox = TRUE, null = "null"),
      con = con
    )
  }
}
close(con)

schema <- list(
  schema_version = PROMPT_VERSION,
  output_shape = "one_structured_row_per_gene",
  required_fields = c(
    "gene",
    "cancer",
    "rank",
    "total_score",
    "eligibility",
    "confidence",
    "suggested_modality",
    "strongest_supportive_pmid",
    "strongest_cautionary_pmid",
    "short_referenced_explanation",
    "key_risks",
    "recommended_validation_experiments",
    "interpretation_confidence",
    "needs_manual_review"
  ),
  allowed_values = list(
    interpretation_confidence = c("high", "medium", "low"),
    needs_manual_review = c("true", "false")
  )
)

jsonlite::write_json(schema, schema_path, pretty = TRUE, auto_unbox = TRUE)

prompt <- paste(
  "You are a literature evidence-interpretation agent for a cancer drug-target prioritization workflow.",
  "",
  "Use only this workspace file:",
  "",
  "data/processed/literature_interpretation_packet.json",
  "",
  "Read the JSON file completely. It contains an expected_genes array and a targets array.",
  "",
  "Return exactly one structured output row per gene in expected_genes.",
  "Do not add genes.",
  "Do not remove genes.",
  "Do not rename genes.",
  "Do not output paper-level rows.",
  "",
  "Do not use web_search, pubmed_search, clinicaltrials_search, patent_search, geo_search, search_recipes, or search_nodes.",
  "Do not retrieve additional literature.",
  "Do not use knowledge outside the supplied JSON packet.",
  "Do not calculate scores.",
  "Do not change ranks.",
  "Do not recommend changing the deterministic ranking.",
  "",
  "Structured output fields:",
  "gene, cancer, rank, total_score, eligibility, confidence, suggested_modality, strongest_supportive_pmid, strongest_cautionary_pmid, short_referenced_explanation, key_risks, recommended_validation_experiments, interpretation_confidence, needs_manual_review",
  "",
  "Rules:",
  "- The output gene set must exactly match expected_genes.",
  "- Use rank, total_score, eligibility, confidence, suggested_modality, and patient context exactly as provided in the target object.",
  "- The explanation must mention PMID identifiers from the records array.",
  "- Use not_stated if no suitable PMID is present.",
  "- Use only information explicitly present in title, abstract_snippet, evidence_themes, and selection_category.",
  "- If abstracts are truncated, ambiguous, weakly cancer-specific, or contradictory, set needs_manual_review to true.",
  "- Do not infer experimental details from title alone.",
  "- Toxicity and resistance evidence should be treated as cautionary context, not automatically as negative target-validity evidence.",
  "- Recommended validation experiments should be concrete, such as perturbation, rescue, target engagement, biomarker validation, safety-window testing, or modality-specific validation.",
  "- interpretation_confidence must be high, medium, or low.",
  sep = "\n"
)

writeLines(prompt, con = prompt_path)

adapter_notes <- paste(
  "# Literature interpretation packet adapter",
  "",
  "This node prepares a compact JSON packet for optional gene-level literature interpretation.",
  "PubMed retrieval, deduplication, and deterministic literature feature construction are handled by code upstream.",
  "The downstream interpretation node should produce explanations only and must not affect deterministic scores or ranks.",
  "",
  "Primary outputs:",
  paste0("- ", packet_json_path),
  paste0("- ", packet_tsv_path),
  paste0("- ", prompt_path),
  sep = "\n"
)

writeLines(adapter_notes, con = adapter_notes_path)

write.csv(issues, issues_path, row.names = FALSE, quote = TRUE)

summary_status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

summary <- list(
  status = summary_status,
  packet_version = PACKET_VERSION,
  prompt_version = PROMPT_VERSION,
  ranked_input = ranked_path,
  pubmed_input = pubmed_path,
  expected_genes = expected_genes,
  max_targets = MAX_TARGETS,
  max_records_per_gene = MAX_RECORDS_PER_GENE,
  packet_rows = nrow(packet_rows),
  selected_pubmed_records = nrow(selected_records),
  warnings = sum(issues$severity == "WARNING"),
  errors = sum(issues$severity == "ERROR"),
  outputs = list(
    json_packet = packet_json_path,
    tsv_packet = packet_tsv_path,
    selected_records = selected_records_path,
    selected_records_jsonl = selected_records_jsonl_path,
    targets = targets_path,
    coverage = coverage_path,
    schema = schema_path,
    prompt = prompt_path,
    report = report_path,
    issues = issues_path
  )
)

jsonlite::write_json(summary, summary_path, pretty = TRUE, auto_unbox = TRUE)

html_rows <- vapply(seq_len(nrow(packet_rows)), function(i) {
  row <- packet_rows[i, ]
  paste0(
    "<tr>",
    "<td>", html_escape(row$approved_symbol), "</td>",
    "<td>", html_escape(row$rank), "</td>",
    "<td>", html_escape(row$total_score), "</td>",
    "<td>", html_escape(row$eligibility), "</td>",
    "<td>", html_escape(row$confidence), "</td>",
    "<td>", html_escape(row$suggested_modality), "</td>",
    "<td>", html_escape(row$patient_coverage), "</td>",
    "<td>", html_escape(row$selected_record_count), "</td>",
    "<td>", html_escape(row$total_pubmed_records), "</td>",
    "<td>", html_escape(row$packet_status), "</td>",
    "</tr>"
  )
}, character(1))

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Literature Interpretation Packet</title></head><body>\n",
  "<h1>Literature Interpretation Packet</h1>\n",
  "<p>This report summarizes the compact PubMed packet prepared for optional gene-level literature interpretation.</p>\n",
  "<ul>\n",
  "<li>Packet rows: <code>", nrow(packet_rows), "</code></li>\n",
  "<li>Selected PubMed records: <code>", nrow(selected_records), "</code></li>\n",
  "<li>Maximum records per gene: <code>", MAX_RECORDS_PER_GENE, "</code></li>\n",
  "<li>Packet version: <code>", PACKET_VERSION, "</code></li>\n",
  "</ul>\n",
  "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
  "<tr><th>Gene</th><th>Rank</th><th>Total score</th><th>Eligibility</th><th>Confidence</th><th>Modality</th><th>Patient coverage</th><th>Selected records</th><th>Total PubMed records</th><th>Status</th></tr>\n",
  paste(html_rows, collapse = "\n"),
  "\n</table>\n",
  "<h2>Files</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/literature_interpretation_packet.json\">literature_interpretation_packet.json</a></li>\n",
  "<li><a href=\"../data/processed/literature_interpretation_packet.tsv\">literature_interpretation_packet.tsv</a></li>\n",
  "<li><a href=\"../data/processed/literature_interpretation_selected_records.tsv\">literature_interpretation_selected_records.tsv</a></li>\n",
  "<li><a href=\"../prompts/literature_extraction/literature_interpretation_research_instructions.md\">research instructions</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = report_path)

cat("Prepared literature interpretation packet.\n")
cat("Status:", summary_status, "\n")
cat("Packet rows:", nrow(packet_rows), "\n")
cat("Selected PubMed records:", nrow(selected_records), "\n")
cat("JSON packet:", packet_json_path, "\n")
cat("TSV packet:", packet_tsv_path, "\n")
cat("Outputs written to data/processed/, prompts/, src/, and outputs/.\n")

if (summary_status == "FAIL") {
  stop("Literature interpretation packet preparation failed. See ", issues_path, call. = FALSE)
}