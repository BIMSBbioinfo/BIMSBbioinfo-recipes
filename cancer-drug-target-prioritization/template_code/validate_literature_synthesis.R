#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
src_dir <- "src/literature"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

llm_output_candidates <- c(
  "literature_evidence_synthesis_node_output.json",
  "literature_evidence_interpretation_node_output.json"
)

llm_output_path <- llm_output_candidates[file.exists(llm_output_candidates)][1]
if (is.na(llm_output_path)) {
  stop(
    "No literature synthesis output JSON found. Expected one of: ",
    paste(llm_output_candidates, collapse = ", "),
    call. = FALSE
  )
}

packet_path <- file.path(processed_dir, "literature_interpretation_packet.json")
if (!file.exists(packet_path)) {
  stop("Literature interpretation packet not found: ", packet_path, call. = FALSE)
}

validated_tsv_out <- file.path(processed_dir, "literature_interpretation_validated.tsv")
validated_csv_out <- file.path(processed_dir, "literature_interpretation_validated.csv")
target_cards_tsv_out <- file.path(processed_dir, "literature_interpretation_for_target_cards.tsv")
issues_out <- file.path(processed_dir, "literature_interpretation_validation_issues.csv")
summary_json_out <- file.path(processed_dir, "literature_interpretation_validation_summary.json")
summary_tsv_out <- file.path(processed_dir, "literature_interpretation_validation_summary.tsv")
provenance_out <- file.path(processed_dir, "literature_interpretation_validation_provenance.tsv")
report_out <- file.path(outputs_dir, "literature_interpretation_validation_report.html")
adapter_notes_out <- file.path(src_dir, "validate_literature_interpretation_output_adapter_notes.md")

validation_rule_version <- "literature_interpretation_validation_v2.2_gene_level_synthesis"

required_cols <- c(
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
)

clean <- function(x, default = "") {
  if (is.null(x) || length(x) == 0) return(default)
  x <- as.character(x[1])
  if (is.na(x)) return(default)
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  x <- trimws(x)
  if (x == "") default else x
}

clean_vec <- function(x) {
  if (is.null(x)) return(character())
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  trimws(x)
}

html_escape <- function(x) {
  x <- clean_vec(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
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

read_llm_rows <- function(path) {
  raw <- jsonlite::fromJSON(path, simplifyDataFrame = TRUE)

  if (is.data.frame(raw)) {
    return(raw)
  }

  if (is.list(raw) && !is.null(raw$rows)) {
    if (is.data.frame(raw$rows)) {
      return(raw$rows)
    }
    return(as.data.frame(raw$rows, stringsAsFactors = FALSE, optional = TRUE))
  }

  if (is.list(raw) && !is.null(raw$data)) {
    if (is.data.frame(raw$data)) {
      return(raw$data)
    }
    return(as.data.frame(raw$data, stringsAsFactors = FALSE, optional = TRUE))
  }

  data.frame(stringsAsFactors = FALSE)
}

row_value <- function(df, i, col, default = "") {
  if (nrow(df) == 0 || is.na(i) || !col %in% colnames(df)) {
    return(default)
  }
  clean(df[[col]][i], default)
}

target_value <- function(target, field, default = "") {
  if (is.null(target[[field]])) return(default)
  clean(target[[field]], default)
}

target_pmids <- function(target) {
  pmids <- clean_vec(unlist(target$selected_pmids))
  records <- target$records

  if (!is.null(records) && length(records) > 0) {
    for (record in records) {
      pmids <- c(pmids, target_value(record, "pmid", ""))
    }
  }

  unique(pmids[pmids != ""])
}

extract_pmid_token <- function(x) {
  x <- clean(x)
  if (tolower(x) %in% c("", "not_stated", "none", "na", "n/a")) {
    return("not_stated")
  }

  hits <- regmatches(x, gregexpr("[0-9]{6,}", x, perl = TRUE))[[1]]
  if (length(hits) == 0) {
    return("")
  }

  hits[1]
}

validate_pmid <- function(value, allowed_pmids) {
  token <- extract_pmid_token(value)

  if (token == "not_stated") {
    return(list(value = "not_stated", warning = ""))
  }

  if (token == "") {
    return(list(value = "not_stated", warning = "invalid_pmid_format"))
  }

  if (!token %in% allowed_pmids) {
    return(list(value = "not_stated", warning = paste0("pmid_not_in_gene_packet:", token)))
  }

  list(value = token, warning = "")
}

normalize_bool <- function(x) {
  x <- tolower(clean(x))
  if (x %in% c("true", "yes", "1", "y")) return("true")
  if (x %in% c("false", "no", "0", "n")) return("false")
  "true"
}

normalize_confidence <- function(x) {
  x <- tolower(clean(x))
  if (x %in% c("high", "medium", "low")) return(x)
  "low"
}

paste_unique <- function(x) {
  x <- unique(clean_vec(x))
  x <- x[x != ""]
  if (length(x) == 0) "none" else paste(x, collapse = ";")
}

packet <- jsonlite::fromJSON(packet_path, simplifyVector = FALSE)
packet_version <- clean(packet$packet_version, "unknown_packet_version")
prompt_version <- clean(packet$prompt_version, "unknown_prompt_version")

expected_genes <- clean_vec(unlist(packet$expected_genes))
targets <- packet$targets

if (is.null(targets) || length(targets) == 0) {
  stop("literature_interpretation_packet.json contains no targets.", call. = FALSE)
}

target_by_gene <- list()
for (target in targets) {
  gene <- target_value(target, "gene", target_value(target, "approved_symbol", ""))
  if (gene != "") {
    target_by_gene[[gene]] <- target
  }
}

if (length(expected_genes) == 0) {
  expected_genes <- names(target_by_gene)
}

if (length(expected_genes) == 0) {
  stop("No expected genes found in literature interpretation packet.", call. = FALSE)
}

raw_rows <- read_llm_rows(llm_output_path)

for (col in required_cols) {
  if (!col %in% colnames(raw_rows)) {
    raw_rows[[col]] <- ""
  }
}

raw_rows$gene <- clean_vec(raw_rows$gene)

issues <- data.frame(
  severity = character(),
  gene = character(),
  field = character(),
  issue = character(),
  action = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, gene, field, issue, action) {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      gene = gene,
      field = field,
      issue = issue,
      action = action,
      stringsAsFactors = FALSE
    )
  )
}

missing_cols <- setdiff(required_cols, colnames(read_llm_rows(llm_output_path)))
if (length(missing_cols) > 0) {
  for (col in missing_cols) {
    add_issue("WARNING", "all", col, "Required output field was missing from raw LLM output.", "Field was added with fallback values.")
  }
}

extra_genes <- setdiff(unique(raw_rows$gene[raw_rows$gene != ""]), expected_genes)
if (length(extra_genes) > 0) {
  for (gene in extra_genes) {
    add_issue("WARNING", gene, "gene", "LLM output contained a gene not present in expected_genes.", "Extra gene was excluded from validated output.")
  }
}

validated_rows <- list()
manual_review_rows <- list()
fallback_count <- 0L
corrected_count <- 0L

for (gene in expected_genes) {
  target <- target_by_gene[[gene]]
  if (is.null(target)) {
    add_issue("ERROR", gene, "packet", "Expected gene was not present in packet targets.", "No validated row could be created.")
    next
  }

  idx <- which(raw_rows$gene == gene)

  row_warnings <- character()
  validation_status <- "accepted"

  if (length(idx) == 0) {
    fallback_count <- fallback_count + 1L
    validation_status <- "fallback_missing_llm_row"
    row_warnings <- c(row_warnings, "missing_llm_output_row")
    add_issue("WARNING", gene, "gene", "Expected gene was missing from LLM output.", "Fallback row created from packet context.")
    idx <- NA_integer_
  } else {
    if (length(idx) > 1) {
      corrected_count <- corrected_count + 1L
      row_warnings <- c(row_warnings, "duplicate_llm_rows")
      add_issue("WARNING", gene, "gene", "Multiple LLM rows found for expected gene.", "First row was used.")
    }
    idx <- idx[1]
  }

  allowed_pmids <- target_pmids(target)

  cancer <- target_value(target, "cancer", "not_stated")
  rank <- target_value(target, "rank", "not_stated")
  total_score <- target_value(target, "total_score", "not_stated")
  eligibility <- target_value(target, "eligibility", "not_stated")
  confidence <- target_value(target, "confidence", "not_stated")
  suggested_modality <- target_value(target, "suggested_modality", "not_stated")

  context_fields <- c("cancer", "rank", "total_score", "eligibility", "confidence", "suggested_modality")
  target_context <- c(cancer, rank, total_score, eligibility, confidence, suggested_modality)
  names(target_context) <- context_fields

  if (!is.na(idx)) {
    for (field in context_fields) {
      raw_value <- row_value(raw_rows, idx, field, "")
      if (raw_value != "" && raw_value != target_context[[field]]) {
        corrected_count <- corrected_count + 1L
        row_warnings <- c(row_warnings, paste0("corrected_", field))
        add_issue(
          "WARNING",
          gene,
          field,
          paste0("LLM output did not preserve packet ", field, "."),
          "Packet value was used."
        )
      }
    }
  }

  supportive <- if (is.na(idx)) {
    list(value = "not_stated", warning = "")
  } else {
    validate_pmid(row_value(raw_rows, idx, "strongest_supportive_pmid", "not_stated"), allowed_pmids)
  }

  cautionary <- if (is.na(idx)) {
    list(value = "not_stated", warning = "")
  } else {
    validate_pmid(row_value(raw_rows, idx, "strongest_cautionary_pmid", "not_stated"), allowed_pmids)
  }

  if (supportive$warning != "") {
    corrected_count <- corrected_count + 1L
    row_warnings <- c(row_warnings, supportive$warning)
    add_issue("WARNING", gene, "strongest_supportive_pmid", supportive$warning, "Value set to not_stated.")
  }

  if (cautionary$warning != "") {
    corrected_count <- corrected_count + 1L
    row_warnings <- c(row_warnings, cautionary$warning)
    add_issue("WARNING", gene, "strongest_cautionary_pmid", cautionary$warning, "Value set to not_stated.")
  }

  explanation <- if (is.na(idx)) {
    "not_stated"
  } else {
    row_value(raw_rows, idx, "short_referenced_explanation", "not_stated")
  }

  key_risks <- if (is.na(idx)) {
    "not_stated"
  } else {
    row_value(raw_rows, idx, "key_risks", "not_stated")
  }

  recommended_validation <- if (is.na(idx)) {
    "not_stated"
  } else {
    row_value(raw_rows, idx, "recommended_validation_experiments", "not_stated")
  }

  interpretation_confidence <- if (is.na(idx)) {
    "low"
  } else {
    normalize_confidence(row_value(raw_rows, idx, "interpretation_confidence", "low"))
  }

  needs_manual_review <- if (is.na(idx)) {
    "true"
  } else {
    normalize_bool(row_value(raw_rows, idx, "needs_manual_review", "true"))
  }

  if (!is.na(idx)) {
    raw_confidence <- tolower(row_value(raw_rows, idx, "interpretation_confidence", ""))
    if (!raw_confidence %in% c("high", "medium", "low")) {
      corrected_count <- corrected_count + 1L
      row_warnings <- c(row_warnings, "invalid_interpretation_confidence")
      add_issue("WARNING", gene, "interpretation_confidence", "Invalid interpretation confidence.", "Value set to low.")
      needs_manual_review <- "true"
    }

    raw_review <- tolower(row_value(raw_rows, idx, "needs_manual_review", ""))
    if (!raw_review %in% c("true", "false", "yes", "no", "1", "0", "y", "n")) {
      corrected_count <- corrected_count + 1L
      row_warnings <- c(row_warnings, "invalid_needs_manual_review")
      add_issue("WARNING", gene, "needs_manual_review", "Invalid manual-review flag.", "Value set to true.")
      needs_manual_review <- "true"
    }
  }

  if (
    explanation != "not_stated" &&
      !grepl("PMID|pmid", explanation) &&
      (supportive$value != "not_stated" || cautionary$value != "not_stated")
  ) {
    row_warnings <- c(row_warnings, "explanation_lacks_pmid_text")
    add_issue("WARNING", gene, "short_referenced_explanation", "Explanation does not mention PMID text.", "Manual review required.")
    needs_manual_review <- "true"
  }

  if (length(allowed_pmids) == 0) {
    row_warnings <- c(row_warnings, "no_packet_pmids")
    add_issue("WARNING", gene, "records", "No PMIDs were available in the gene packet.", "Manual review required.")
    needs_manual_review <- "true"
  }

  if (needs_manual_review == "true" && validation_status == "accepted") {
    validation_status <- "accepted_with_review"
  }

  if (length(row_warnings) > 0 && validation_status == "accepted") {
    validation_status <- "corrected"
  } else if (length(row_warnings) > 0 && validation_status == "accepted_with_review") {
    validation_status <- "corrected_with_review"
  }

  validated_row <- data.frame(
    gene = gene,
    cancer = cancer,
    rank = rank,
    total_score = total_score,
    eligibility = eligibility,
    confidence = confidence,
    suggested_modality = suggested_modality,
    strongest_supportive_pmid = supportive$value,
    strongest_cautionary_pmid = cautionary$value,
    short_referenced_explanation = explanation,
    key_risks = key_risks,
    recommended_validation_experiments = recommended_validation,
    interpretation_confidence = interpretation_confidence,
    needs_manual_review = needs_manual_review,
    validation_status = validation_status,
    validation_warnings = paste_unique(row_warnings),
    source_llm_output = llm_output_path,
    packet_version = packet_version,
    prompt_version = prompt_version,
    validation_rule_version = validation_rule_version,
    stringsAsFactors = FALSE
  )

  validated_rows[[length(validated_rows) + 1]] <- validated_row

  if (needs_manual_review == "true" || length(row_warnings) > 0) {
    manual_review_rows[[length(manual_review_rows) + 1]] <- data.frame(
      gene = gene,
      cancer = cancer,
      rank = rank,
      reason = paste_unique(c(row_warnings, if (needs_manual_review == "true") "llm_marked_manual_review" else "")),
      strongest_supportive_pmid = supportive$value,
      strongest_cautionary_pmid = cautionary$value,
      validation_status = validation_status,
      stringsAsFactors = FALSE
    )
  }
}

validated <- if (length(validated_rows) > 0) {
  do.call(rbind, validated_rows)
} else {
  data.frame(stringsAsFactors = FALSE)
}

manual_review <- if (length(manual_review_rows) > 0) {
  do.call(rbind, manual_review_rows)
} else {
  data.frame(
    gene = character(),
    cancer = character(),
    rank = character(),
    reason = character(),
    strongest_supportive_pmid = character(),
    strongest_cautionary_pmid = character(),
    validation_status = character(),
    stringsAsFactors = FALSE
  )
}

if (nrow(issues) == 0) {
  issues <- data.frame(
    severity = "INFO",
    gene = "all",
    field = "validation",
    issue = "No literature interpretation validation issues detected.",
    action = "No correction required.",
    stringsAsFactors = FALSE
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (
  any(issues$severity == "WARNING") ||
    nrow(manual_review) > 0 ||
    fallback_count > 0 ||
    corrected_count > 0
) {
  "WARNING"
} else {
  "PASS"
}

summary <- list(
  status = status,
  expected_genes = length(expected_genes),
  raw_synthesis_rows = nrow(raw_rows),
  validated_genes = nrow(validated),
  manual_review_rows = nrow(manual_review),
  corrected_rows = corrected_count,
  fallback_rows = fallback_count,
  missing_expected_genes = setdiff(expected_genes, validated$gene),
  extra_genes_excluded = extra_genes,
  llm_output = llm_output_path,
  packet = packet_path,
  packet_version = packet_version,
  prompt_version = prompt_version,
  validation_rule_version = validation_rule_version,
  outputs = list(
    validated_tsv = validated_tsv_out,
    validated_csv = validated_csv_out,
    target_cards_tsv = target_cards_tsv_out,
    issues = issues_out,
    summary = summary_json_out,
    report = report_out
  )
)

summary_tsv <- data.frame(
  metric = c(
    "status",
    "expected_genes",
    "raw_synthesis_rows",
    "validated_genes",
    "manual_review_rows",
    "corrected_rows",
    "fallback_rows",
    "extra_genes_excluded",
    "llm_output",
    "packet",
    "validation_rule_version"
  ),
  value = c(
    status,
    length(expected_genes),
    nrow(raw_rows),
    nrow(validated),
    nrow(manual_review),
    corrected_count,
    fallback_count,
    length(extra_genes),
    llm_output_path,
    packet_path,
    validation_rule_version
  ),
  stringsAsFactors = FALSE
)

provenance <- data.frame(
  source_file = c(llm_output_path, packet_path),
  role = c(
    "structured literature synthesis output from research node",
    "code-generated packet defining expected genes and allowed PMIDs"
  ),
  exists = file.exists(c(llm_output_path, packet_path)),
  md5 = unname(tools::md5sum(c(llm_output_path, packet_path))),
  validation_rule_version = validation_rule_version,
  stringsAsFactors = FALSE
)

write_tsv(validated, validated_tsv_out)
write.csv(validated, validated_csv_out, row.names = FALSE, quote = TRUE, na = "")
write_tsv(validated, target_cards_tsv_out)
write.csv(issues, issues_out, row.names = FALSE, quote = TRUE, na = "")
write_tsv(summary_tsv, summary_tsv_out)
write_tsv(provenance, provenance_out)

jsonlite::write_json(summary, summary_json_out, pretty = TRUE, auto_unbox = TRUE, null = "null")

adapter_notes <- c(
  "# Validate Literature Interpretation Output",
  "",
  "This node validates gene-level literature synthesis output from the research node.",
  "",
  "It preserves deterministic rank, score, eligibility, confidence, and modality fields from the packet rather than trusting those fields from the LLM output.",
  "",
  "The validated table used by reporting is:",
  "",
  "- data/processed/literature_interpretation_for_target_cards.tsv",
  "",
  "The LLM output is used only for PMID-traceable explanatory text, risks, validation suggestions, and manual-review flags."
)
writeLines(adapter_notes, con = adapter_notes_out)

display <- validated
if (nrow(display) > 50) {
  display <- display[seq_len(50), , drop = FALSE]
}

html_rows <- if (nrow(display) == 0) {
  "<tr><td colspan=\"9\">No validated rows.</td></tr>"
} else {
  paste(
    apply(display, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["gene"]]), "</td>",
        "<td>", html_escape(row[["rank"]]), "</td>",
        "<td>", html_escape(row[["total_score"]]), "</td>",
        "<td>", html_escape(row[["eligibility"]]), "</td>",
        "<td>", html_escape(row[["confidence"]]), "</td>",
        "<td>", html_escape(row[["suggested_modality"]]), "</td>",
        "<td>", html_escape(row[["strongest_supportive_pmid"]]), "</td>",
        "<td>", html_escape(row[["strongest_cautionary_pmid"]]), "</td>",
        "<td>", html_escape(row[["validation_status"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Literature Interpretation Validation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;line-height:1.4}",
  "table{border-collapse:collapse;width:100%;font-size:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top}",
  "th{background:#f2f2f2}",
  "code{background:#f6f6f6;padding:2px 4px}",
  "</style></head><body>\n",
  "<h1>Literature Interpretation Validation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<ul>\n",
  "<li>Expected genes: <code>", length(expected_genes), "</code></li>\n",
  "<li>Raw synthesis rows: <code>", nrow(raw_rows), "</code></li>\n",
  "<li>Validated genes: <code>", nrow(validated), "</code></li>\n",
  "<li>Manual-review rows: <code>", nrow(manual_review), "</code></li>\n",
  "<li>Corrected rows: <code>", corrected_count, "</code></li>\n",
  "<li>Fallback rows: <code>", fallback_count, "</code></li>\n",
  "<li>LLM output: <code>", html_escape(llm_output_path), "</code></li>\n",
  "</ul>\n",
  "<h2>Validated Rows</h2>\n",
  "<table>\n",
  "<tr><th>Gene</th><th>Rank</th><th>Total score</th><th>Eligibility</th><th>Confidence</th><th>Modality</th><th>Supportive PMID</th><th>Cautionary PMID</th><th>Validation status</th></tr>\n",
  html_rows,
  "\n</table>\n",
  "</body></html>\n"
)

writeLines(html, con = report_out)

cat("Validated literature interpretation output.\n")
cat("Status:", status, "\n")
cat("Expected genes:", length(expected_genes), "\n")
cat("Raw synthesis rows:", nrow(raw_rows), "\n")
cat("Validated genes:", nrow(validated), "\n")
cat("Manual-review rows:", nrow(manual_review), "\n")
cat("Corrected rows:", corrected_count, "\n")
cat("Fallback rows:", fallback_count, "\n")
cat("Outputs written to data/processed/, src/, and outputs/.\n")

if (status == "FAIL") {
  stop("Literature interpretation validation failed. See ", issues_out, call. = FALSE)
}