#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("data/cached/literature/pubmed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("src/literature", recursive = TRUE, showWarnings = FALSE)

INPUT_JSON <- "input.json"

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
CANCER_MAPPING <- "data/processed/cancer_dataset_mapping.tsv"
SOURCE_RELEASES <- "data/processed/source_releases_validated.tsv"
OPEN_TARGETS_PUBLICATION_SEEDS <- "data/processed/open_targets_publication_seeds.tsv"

OUT_QUERY_PLAN <- "data/processed/pubmed_query_plan.tsv"
OUT_QUERY_RESULTS <- "data/processed/pubmed_query_results.tsv"
OUT_THEME_COVERAGE <- "data/processed/pubmed_gene_theme_coverage.tsv"
OUT_RECORDS <- "data/processed/pubmed_records.tsv"
OUT_DEDUPLICATED <- "data/processed/pubmed_deduplicated_records.tsv"
OUT_EXTRACTION_INPUT <- "data/processed/literature_evidence_extraction_input.tsv"
OUT_PUBLICATION_SEEDS_USED <- "data/processed/pubmed_publication_seeds_used.tsv"
OUT_PROVENANCE <- "data/processed/pubmed_literature_retrieval_provenance.tsv"
OUT_ISSUES <- "data/processed/pubmed_literature_retrieval_issues.csv"
OUT_SUMMARY <- "data/processed/pubmed_literature_retrieval_summary.json"
OUT_REPORT <- "outputs/pubmed_literature_retrieval_report.html"
OUT_ADAPTER_NOTES <- "src/literature/pubmed_literature_retrieval_adapter_notes.md"

NCBI_BASE <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RETRIEVAL_DATE <- as.character(Sys.Date())

DEFAULT_MAX_RELEVANCE_PER_QUERY <- 5L
DEFAULT_MAX_RECENT_PER_QUERY <- 5L
EFETCH_BATCH_SIZE <- 100L

api_key <- Sys.getenv("NCBI_API_KEY", unset = "")
REQUEST_DELAY_SECONDS <- ifelse(api_key == "", 0.35, 0.12)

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
      item = as.character(item),
      issue = as.character(issue),
      recommendation = as.character(recommendation),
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

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

clean_xml_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("<[^>]+>", " ", x)
  x <- gsub("&amp;", "&", x, fixed = TRUE)
  x <- gsub("&lt;", "<", x, fixed = TRUE)
  x <- gsub("&gt;", ">", x, fixed = TRUE)
  x <- gsub("&quot;", "\"", x, fixed = TRUE)
  x <- gsub("&apos;", "'", x, fixed = TRUE)
  x <- gsub("&#39;", "'", x, fixed = TRUE)
  x <- gsub("&#x3b2;", "beta", x, fixed = TRUE)
  x <- gsub("&#xa0;", " ", x, fixed = TRUE)
  clean_text(x)
}

detect_delimiter <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  if (length(first) == 0) return("\t")
  if (grepl("\t", first)) return("\t")
  if (grepl(",", first)) return(",")
  "\t"
}

read_table_file <- function(path, required = TRUE, source = "TABLE") {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", source, path, "Required input table was not found.")
    } else {
      add_issue("INFO", source, path, "Optional input table was not found.")
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  sep <- detect_delimiter(path)

  out <- tryCatch(
    read.table(
      path,
      sep = sep,
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = "",
      fill = TRUE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) {
      add_issue("ERROR", source, path, paste("Could not read table:", conditionMessage(e)))
      data.frame(stringsAsFactors = FALSE)
    }
  )

  if (nrow(out) > 0) {
    keep <- apply(out, 1, function(row) any(clean_text(row) != ""))
    out <- out[keep, , drop = FALSE]
  }

  out
}

write_tsv <- function(df, path) {
  if (nrow(df) > 0) {
    for (col in names(df)) {
      if (is.character(df[[col]])) {
        df[[col]] <- clean_text(df[[col]])
      }
    }
  }

  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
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

collapse_unique <- function(x, sep = ";") {
  x <- clean_text(x)
  x <- x[!is.na(x) & x != ""]
  x <- unique(x)
  if (length(x) == 0) return("")
  paste(x, collapse = sep)
}

as_int <- function(x, default = 0L) {
  if (length(x) == 0 || is.na(x[1]) || trimws(as.character(x[1])) == "") return(default)
  value <- suppressWarnings(as.integer(as.numeric(x[1])))
  if (is.na(value)) default else value
}

read_input_json <- function() {
  if (!file.exists(INPUT_JSON)) return(list())
  tryCatch(
    jsonlite::fromJSON(INPUT_JSON, simplifyVector = FALSE),
    error = function(e) {
      add_issue("WARNING", "INPUT_JSON", INPUT_JSON, paste("Could not parse input.json:", conditionMessage(e)))
      list()
    }
  )
}

input_value <- function(inputs, key, default = "") {
  value <- inputs[[key]]
  if (is.null(value)) return(default)
  if (is.list(value)) {
    for (nested in c("value", "path", "input", "default")) {
      if (!is.null(value[[nested]])) return(as.character(value[[nested]]))
    }
    return(default)
  }
  as.character(value)
}

quote_pubmed_term <- function(x) {
  x <- clean_text(x)
  x <- x[x != ""]
  vapply(
    x,
    function(term) {
      if (grepl("\\s", term)) paste0("\"", term, "\"") else term
    },
    character(1)
  )
}

build_gene_part <- function(gene) {
  gene <- clean_text(gene)
  paste0("(\"", gene, "\"[Title/Abstract] OR ", gene, "[MeSH Terms])")
}

build_cancer_terms <- function(mapping_row) {
  terms <- character()

  specific_fields <- c(
    "requested_cancer_type",
    "normalized_cancer_name",
    "opentargets_disease_label",
    "hpa_cancer_label"
  )

  for (field in specific_fields) {
    value <- pick_value(mapping_row, field, "")
    if (value == "") next
    pieces <- unlist(strsplit(value, "[;|,]"))
    terms <- c(terms, pieces)
  }

  combined_context <- paste(
    pick_value(mapping_row, "requested_cancer_type", ""),
    pick_value(mapping_row, "normalized_cancer_name", ""),
    pick_value(mapping_row, "opentargets_disease_label", ""),
    pick_value(mapping_row, "hpa_cancer_label", ""),
    pick_value(mapping_row, "depmap_subtype", ""),
    pick_value(mapping_row, "tcga_projects", ""),
    sep = " "
  )

  if (grepl("\\bNSCLC\\b|non[- ]small cell lung cancer", combined_context, ignore.case = TRUE)) {
    terms <- c(terms, "NSCLC", "non-small cell lung cancer")
  }

  if (grepl("\\bLUAD\\b|lung adenocarcinoma", combined_context, ignore.case = TRUE)) {
    terms <- c(terms, "LUAD", "lung adenocarcinoma")
  }

  if (grepl("lung", combined_context, ignore.case = TRUE)) {
    terms <- c(terms, "lung cancer")
  }

  terms <- clean_text(terms)
  terms <- terms[terms != ""]
  terms <- gsub("^TCGA-", "", terms)

  generic_terms <- c(
    "adenocarcinoma",
    "carcinoma",
    "cancer",
    "tumor",
    "tumour",
    "neoplasm",
    "neoplasms",
    "lung",
    "bronchus",
    "bronchus and lung",
    "skin"
  )

  terms <- unique(terms)
  terms <- terms[!tolower(terms) %in% generic_terms]

  if (length(terms) == 0) {
    fallback <- pick_value(mapping_row, c("requested_cancer_type", "normalized_cancer_name"), "")
    if (fallback != "") terms <- fallback
  }

  unique(terms)
}

default_query_definitions <- function() {
  data.frame(
    evidence_theme = c(
      "gene_and_cancer",
      "knockout",
      "crispr",
      "knockdown",
      "rescue",
      "xenograft",
      "organoid",
      "resistance",
      "toxicity",
      "clinical_trial"
    ),
    theme_term = c(
      "",
      "knockout",
      "CRISPR",
      "knockdown",
      "rescue",
      "xenograft",
      "organoid",
      "resistance",
      "toxicity",
      "\"clinical trial\""
    ),
    query_pattern = c(
      "gene AND cancer",
      "gene AND cancer AND knockout",
      "gene AND cancer AND CRISPR",
      "gene AND cancer AND knockdown",
      "gene AND cancer AND rescue",
      "gene AND cancer AND xenograft",
      "gene AND cancer AND organoid",
      "gene AND cancer AND resistance",
      "gene AND toxicity",
      "gene AND clinical trial"
    ),
    include_cancer = c(
      "yes", "yes", "yes", "yes", "yes",
      "yes", "yes", "yes", "no", "no"
    ),
    max_relevance_records = DEFAULT_MAX_RELEVANCE_PER_QUERY,
    max_recent_records = DEFAULT_MAX_RECENT_PER_QUERY,
    stringsAsFactors = FALSE
  )
}

build_query <- function(gene, cancer_terms, theme_term, include_cancer = TRUE) {
  base_query <- build_gene_part(gene)

  if (include_cancer && length(cancer_terms) > 0) {
    cancer_part <- paste(quote_pubmed_term(cancer_terms), collapse = " OR ")
    base_query <- paste0(base_query, " AND (", cancer_part, ")")
  }

  if (is.na(theme_term) || trimws(theme_term) == "") {
    return(base_query)
  }

  paste0(base_query, " AND ", theme_term)
}

url_fetch_text <- function(url) {
  Sys.sleep(REQUEST_DELAY_SECONDS)

  tryCatch(
    paste(readLines(url, warn = FALSE, encoding = "UTF-8"), collapse = "\n"),
    error = function(e) {
      add_issue("WARNING", "NCBI_EUTILITIES", url, paste("Request failed:", conditionMessage(e)))
      ""
    }
  )
}

esearch_pubmed <- function(query, sort_mode, retmax) {
  url <- paste0(
    NCBI_BASE,
    "/esearch.fcgi?db=pubmed&retmode=json&retmax=",
    retmax,
    "&sort=",
    utils::URLencode(sort_mode, reserved = TRUE),
    "&term=",
    utils::URLencode(query, reserved = TRUE)
  )

  if (api_key != "") {
    url <- paste0(url, "&api_key=", utils::URLencode(api_key, reserved = TRUE))
  }

  text <- url_fetch_text(url)

  if (text == "") {
    return(list(count = 0L, pmids = character(), url = url, status = "request_failed"))
  }

  parsed <- tryCatch(
    jsonlite::fromJSON(text),
    error = function(e) {
      add_issue("WARNING", "NCBI_ESEARCH", query, paste("Could not parse ESearch JSON:", conditionMessage(e)))
      NULL
    }
  )

  if (is.null(parsed) || is.null(parsed$esearchresult)) {
    return(list(count = 0L, pmids = character(), url = url, status = "parse_failed"))
  }

  pmids <- parsed$esearchresult$idlist
  if (is.null(pmids)) pmids <- character()

  list(
    count = as_int(parsed$esearchresult$count, 0L),
    pmids = as.character(pmids),
    url = url,
    status = "ok"
  )
}

efetch_pubmed <- function(pmids, batch_index) {
  if (length(pmids) == 0) return("")

  cache_path <- file.path(
    "data/cached/literature/pubmed",
    paste0("pubmed_efetch_batch_", sprintf("%04d", batch_index), ".xml")
  )

  url <- paste0(
    NCBI_BASE,
    "/efetch.fcgi?db=pubmed&retmode=xml&id=",
    utils::URLencode(paste(pmids, collapse = ","), reserved = TRUE)
  )

  if (api_key != "") {
    url <- paste0(url, "&api_key=", utils::URLencode(api_key, reserved = TRUE))
  }

  xml <- url_fetch_text(url)

  if (xml != "") {
    writeLines(xml, con = cache_path, useBytes = TRUE)
  }

  xml
}

extract_first <- function(text, pattern) {
  hit <- regmatches(text, regexpr(pattern, text, perl = TRUE))
  if (length(hit) == 0 || identical(hit, character(0)) || hit == "") return("")
  sub(pattern, "\\1", hit, perl = TRUE)
}

extract_all <- function(text, pattern) {
  hits <- regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1]]
  if (length(hits) == 0 || identical(hits, character(0))) {
    return(character())
  }
  vapply(hits, function(hit) sub(pattern, "\\1", hit, perl = TRUE), character(1))
}

parse_pub_date <- function(article_xml) {
  article_date <- extract_first(
    article_xml,
    "(?s)<ArticleDate[^>]*>.*?<Year>([^<]+)</Year>.*?</ArticleDate>"
  )

  pubdate_block <- extract_first(article_xml, "(?s)<PubDate>(.*?)</PubDate>")

  year <- ""
  month <- ""
  day <- ""

  if (pubdate_block != "") {
    year <- extract_first(pubdate_block, "(?s)<Year>([^<]+)</Year>")
    month <- extract_first(pubdate_block, "(?s)<Month>([^<]+)</Month>")
    day <- extract_first(pubdate_block, "(?s)<Day>([^<]+)</Day>")
    medline_date <- extract_first(pubdate_block, "(?s)<MedlineDate>([^<]+)</MedlineDate>")
    if (year == "" && medline_date != "") {
      year_match <- regmatches(medline_date, regexpr("[0-9]{4}", medline_date))
      if (length(year_match) > 0 && year_match != "") year <- year_match
    }
  }

  if (year == "" && article_date != "") year <- article_date

  date_parts <- c(year, month, day)
  date_parts <- date_parts[date_parts != ""]

  list(
    publication_date = ifelse(length(date_parts) > 0, paste(date_parts, collapse = "-"), ""),
    publication_year = year
  )
}

parse_authors <- function(article_xml) {
  author_blocks <- regmatches(
    article_xml,
    gregexpr("(?s)<Author[^>]*>.*?</Author>", article_xml, perl = TRUE)
  )[[1]]

  if (length(author_blocks) == 0 || identical(author_blocks, character(0))) {
    return("")
  }

  authors <- vapply(
    author_blocks,
    function(block) {
      collective <- clean_xml_text(extract_first(block, "(?s)<CollectiveName>(.*?)</CollectiveName>"))
      if (collective != "") return(collective)

      last <- clean_xml_text(extract_first(block, "(?s)<LastName>(.*?)</LastName>"))
      initials <- clean_xml_text(extract_first(block, "(?s)<Initials>(.*?)</Initials>"))
      fore <- clean_xml_text(extract_first(block, "(?s)<ForeName>(.*?)</ForeName>"))

      if (last == "" && fore == "") return("")
      if (initials != "") return(paste(last, initials))
      paste(fore, last)
    },
    character(1)
  )

  authors <- authors[authors != ""]
  if (length(authors) == 0) return("")
  paste(unique(authors), collapse = ";")
}

parse_pubmed_article <- function(article_xml) {
  pmid <- clean_xml_text(extract_first(article_xml, "(?s)<PMID[^>]*>(.*?)</PMID>"))
  title <- clean_xml_text(extract_first(article_xml, "(?s)<ArticleTitle>(.*?)</ArticleTitle>"))

  journal_block <- extract_first(article_xml, "(?s)<Journal>(.*?)</Journal>")
  journal <- clean_xml_text(extract_first(journal_block, "(?s)<Title>(.*?)</Title>"))
  if (journal == "") {
    journal <- clean_xml_text(extract_first(journal_block, "(?s)<ISOAbbreviation>(.*?)</ISOAbbreviation>"))
  }

  abstract_parts <- extract_all(article_xml, "(?s)<AbstractText[^>]*>(.*?)</AbstractText>")
  abstract <- clean_xml_text(paste(vapply(abstract_parts, clean_xml_text, character(1)), collapse = " "))

  publication_types <- extract_all(article_xml, "(?s)<PublicationType[^>]*>(.*?)</PublicationType>")
  publication_types <- collapse_unique(vapply(publication_types, clean_xml_text, character(1)))

  mesh_terms <- extract_all(article_xml, "(?s)<DescriptorName[^>]*>(.*?)</DescriptorName>")
  mesh_terms <- collapse_unique(vapply(mesh_terms, clean_xml_text, character(1)))

  doi <- clean_xml_text(extract_first(article_xml, "(?s)<ArticleId[^>]*IdType=\"doi\"[^>]*>(.*?)</ArticleId>"))
  authors <- parse_authors(article_xml)
  pub_date <- parse_pub_date(article_xml)

  data.frame(
    pmid = pmid,
    title = title,
    abstract = abstract,
    publication_date = pub_date$publication_date,
    publication_year = pub_date$publication_year,
    journal = journal,
    publication_types = publication_types,
    authors = authors,
    mesh_terms = mesh_terms,
    doi = doi,
    stringsAsFactors = FALSE
  )
}

parse_pubmed_xml <- function(xml) {
  if (xml == "") return(data.frame(stringsAsFactors = FALSE))

  articles <- regmatches(
    xml,
    gregexpr("(?s)<PubmedArticle>.*?</PubmedArticle>", xml, perl = TRUE)
  )[[1]]

  if (length(articles) == 0 || identical(articles, character(0))) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  rows <- lapply(articles, parse_pubmed_article)
  parsed <- do.call(rbind, rows)
  parsed <- parsed[parsed$pmid != "", , drop = FALSE]
  parsed
}

source_version_lookup <- function(source_releases, source_patterns, value_fields, default = "not_recorded") {
  if (nrow(source_releases) == 0) return(default)

  source_col <- pick_col(source_releases, c("source_name", "source", "data_source", "dataset", "name"))
  if (is.na(source_col)) return(default)

  keep <- rep(FALSE, nrow(source_releases))
  for (pattern in source_patterns) {
    keep <- keep | grepl(pattern, source_releases[[source_col]], ignore.case = TRUE)
  }

  rows <- source_releases[keep, , drop = FALSE]
  if (nrow(rows) == 0) return(default)

  for (field in value_fields) {
    col <- pick_col(rows, field)
    if (!is.na(col)) {
      values <- clean_text(rows[[col]])
      values <- values[values != ""]
      if (length(values) > 0) return(collapse_unique(values))
    }
  }

  default
}

inputs <- read_input_json()

query_def_path <- input_value(
  inputs,
  "PUBMED_RETRIEVAL_QUERIES",
  "input/evidence/literature/pubmed_retrieval_queries.tsv"
)

validated_targets <- read_table_file(VALIDATED_TARGETS, required = TRUE, source = "VALIDATED_TARGETS")
cancer_mapping <- read_table_file(CANCER_MAPPING, required = TRUE, source = "CANCER_MAPPING")

source_releases <- read_table_file(SOURCE_RELEASES, required = FALSE, source = "SOURCE_RELEASES")
if (nrow(source_releases) == 0) {
  fallback_source_releases <- input_value(inputs, "SOURCE_RELEASES", "input/reference/source_releases.tsv")
  source_releases <- read_table_file(fallback_source_releases, required = FALSE, source = "SOURCE_RELEASES_FALLBACK")
}

open_targets_publication_seeds <- read_table_file(
  OPEN_TARGETS_PUBLICATION_SEEDS,
  required = FALSE,
  source = "OPEN_TARGETS_PUBLICATION_SEEDS"
)

if (nrow(validated_targets) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No validated targets were available.")
}

if (nrow(cancer_mapping) == 0) {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "No cancer mapping record was available.")
}

gene_col <- pick_col(validated_targets, c("approved_symbol", "approved_hgnc_symbol", "gene", "symbol"))
ensembl_col <- pick_col(validated_targets, c("ensembl_gene_id", "ensembl_id"))
status_col <- pick_col(validated_targets, c("mapping_status"))
coding_col <- pick_col(validated_targets, c("protein_coding_status", "is_protein_coding"))
cancer_col <- pick_col(validated_targets, c("cancer_type"))

if (is.na(gene_col)) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "Validated targets must contain approved_symbol or approved_hgnc_symbol.")
}

if (!is.na(status_col)) {
  invalid_rows <- !tolower(clean_text(validated_targets[[status_col]])) %in% c("approved_symbol", "unique_alias", "valid", "mapped")
  invalid_rows <- invalid_rows & clean_text(validated_targets[[status_col]]) != ""
  if (any(invalid_rows)) {
    add_issue(
      "WARNING",
      "VALIDATED_TARGETS",
      "mapping_status",
      paste(sum(invalid_rows), "target(s) have non-standard mapping_status values and will be ignored.")
    )
  }
}

if (!is.na(coding_col)) {
  noncoding <- !tolower(clean_text(validated_targets[[coding_col]])) %in% c("protein_coding", "yes", "true", "1")
  noncoding <- noncoding & clean_text(validated_targets[[coding_col]]) != ""
  if (any(noncoding)) {
    add_issue(
      "WARNING",
      "VALIDATED_TARGETS",
      "protein_coding_status",
      paste(sum(noncoding), "target(s) are not marked protein-coding and will be ignored for literature retrieval.")
    )
  }
}

query_definitions <- read_table_file(query_def_path, required = FALSE, source = "PUBMED_RETRIEVAL_QUERIES")
if (nrow(query_definitions) == 0) {
  query_definitions <- default_query_definitions()
}

required_query_cols <- c("evidence_theme", "theme_term", "include_cancer")
missing_query_cols <- setdiff(required_query_cols, names(query_definitions))
if (length(missing_query_cols) > 0) {
  add_issue(
    "INFO",
    "PUBMED_RETRIEVAL_QUERIES",
    query_def_path,
    paste(
      "Query-definition table is missing reusable query-family columns:",
      paste(missing_query_cols, collapse = ", "),
      "Using built-in predefined query definitions."
    ),
    "Use columns evidence_theme, theme_term, query_pattern, include_cancer, max_relevance_records, max_recent_records."
  )
  query_definitions <- default_query_definitions()
}

if (!"query_pattern" %in% names(query_definitions)) {
  query_definitions$query_pattern <- paste0(
    "gene",
    ifelse(tolower(clean_text(query_definitions$include_cancer)) %in% c("yes", "true", "1", "y"), " AND cancer", ""),
    ifelse(clean_text(query_definitions$theme_term) != "", paste0(" AND ", query_definitions$theme_term), "")
  )
}

if (!"max_relevance_records" %in% names(query_definitions)) {
  query_definitions$max_relevance_records <- DEFAULT_MAX_RELEVANCE_PER_QUERY
}

if (!"max_recent_records" %in% names(query_definitions)) {
  query_definitions$max_recent_records <- DEFAULT_MAX_RECENT_PER_QUERY
}

targets <- validated_targets

if (!is.na(status_col)) {
  status_values <- tolower(clean_text(targets[[status_col]]))
  keep <- status_values %in% c("approved_symbol", "unique_alias", "valid", "mapped") | status_values == ""
  targets <- targets[keep, , drop = FALSE]
}

if (!is.na(coding_col)) {
  coding_values <- tolower(clean_text(targets[[coding_col]]))
  keep <- coding_values %in% c("protein_coding", "yes", "true", "1") | coding_values == ""
  targets <- targets[keep, , drop = FALSE]
}

if (nrow(targets) == 0) {
  add_issue("ERROR", "VALIDATED_TARGETS", VALIDATED_TARGETS, "No valid protein-coding targets remain for PubMed retrieval.")
}

cancer_row <- if (nrow(cancer_mapping) > 0) cancer_mapping[1, , drop = FALSE] else data.frame()
cancer_type <- pick_value(cancer_row, c("normalized_cancer_name", "requested_cancer_type"), input_value(inputs, "CANCER_TYPE", ""))
if (cancer_type == "") cancer_type <- "unspecified_cancer"

cancer_terms <- build_cancer_terms(cancer_row)
if (length(cancer_terms) == 0) {
  add_issue("ERROR", "CANCER_MAPPING", CANCER_MAPPING, "No cancer search terms could be derived from cancer mapping.")
}

pubmed_source_version <- source_version_lookup(
  source_releases,
  c("PubMed", "NCBI"),
  c("source_version", "version", "release", "release_or_snapshot", "data_version"),
  "NCBI E-utilities live retrieval"
)

publication_seeds_used <- data.frame(
  approved_symbol = character(),
  ensembl_gene_id = character(),
  cancer_type = character(),
  pmid = character(),
  seed_source = character(),
  disease_id = character(),
  disease_label = character(),
  source_version = character(),
  source_retrieval_date = character(),
  stringsAsFactors = FALSE
)

if (nrow(open_targets_publication_seeds) > 0 && nrow(targets) > 0 && !is.na(gene_col)) {
  seed_gene_col <- pick_col(open_targets_publication_seeds, c("approved_symbol", "gene", "symbol"))
  seed_ensembl_col <- pick_col(open_targets_publication_seeds, c("ensembl_gene_id", "ensembl_id"))
  seed_pmid_col <- pick_col(open_targets_publication_seeds, c("pmid", "publication_id", "pubmed_id"))
  seed_source_col <- pick_col(open_targets_publication_seeds, c("seed_source", "source", "publication_source"))
  seed_disease_id_col <- pick_col(open_targets_publication_seeds, c("disease_id", "efo_id"))
  seed_disease_label_col <- pick_col(open_targets_publication_seeds, c("disease_label", "cancer_type"))
  seed_version_col <- pick_col(open_targets_publication_seeds, c("source_version", "version", "release"))
  seed_date_col <- pick_col(open_targets_publication_seeds, c("retrieval_date", "source_retrieval_date"))

  if (is.na(seed_gene_col) || is.na(seed_pmid_col)) {
    add_issue(
      "WARNING",
      "OPEN_TARGETS_PUBLICATION_SEEDS",
      OPEN_TARGETS_PUBLICATION_SEEDS,
      "Publication-seed table must contain approved_symbol and pmid columns.",
      "Regenerate Open Targets annotation outputs before running PubMed retrieval."
    )
  } else {
    target_symbols <- toupper(clean_text(targets[[gene_col]]))

    for (i in seq_len(nrow(open_targets_publication_seeds))) {
      seed_gene <- toupper(clean_text(open_targets_publication_seeds[[seed_gene_col]][i]))
      raw_pmids <- clean_text(open_targets_publication_seeds[[seed_pmid_col]][i])

      if (seed_gene == "" || raw_pmids == "") next

      target_index <- match(seed_gene, target_symbols)
      if (is.na(target_index)) {
        add_issue(
          "INFO",
          "OPEN_TARGETS_PUBLICATION_SEEDS",
          seed_gene,
          "Publication seed does not belong to the validated target set and was ignored."
        )
        next
      }

      pmids <- unlist(strsplit(raw_pmids, "[;,|[:space:]]+"))
      pmids <- unique(clean_text(pmids))
      invalid_pmids <- pmids[pmids != "" & !grepl("^[0-9]+$", pmids)]
      pmids <- pmids[grepl("^[0-9]+$", pmids)]

      if (length(invalid_pmids) > 0) {
        add_issue(
          "WARNING",
          "OPEN_TARGETS_PUBLICATION_SEEDS",
          paste(invalid_pmids, collapse = ";"),
          "Non-numeric PubMed publication identifiers were ignored."
        )
      }

      if (length(pmids) == 0) next

      target_ensembl <- if (!is.na(ensembl_col)) clean_text(targets[[ensembl_col]][target_index]) else ""
      seed_ensembl <- if (!is.na(seed_ensembl_col)) clean_text(open_targets_publication_seeds[[seed_ensembl_col]][i]) else ""
      if (seed_ensembl == "") seed_ensembl <- target_ensembl

      target_cancer <- if (!is.na(cancer_col)) clean_text(targets[[cancer_col]][target_index]) else cancer_type
      if (target_cancer == "") target_cancer <- cancer_type

      seed_source <- if (!is.na(seed_source_col)) clean_text(open_targets_publication_seeds[[seed_source_col]][i]) else ""
      if (seed_source == "") seed_source <- "Open Targets relevant publication"

      seed_version <- if (!is.na(seed_version_col)) clean_text(open_targets_publication_seeds[[seed_version_col]][i]) else ""
      if (seed_version == "") seed_version <- "not_recorded"

      seed_date <- if (!is.na(seed_date_col)) clean_text(open_targets_publication_seeds[[seed_date_col]][i]) else ""
      if (seed_date == "") seed_date <- RETRIEVAL_DATE

      for (pmid in pmids) {
        publication_seeds_used <- rbind(
          publication_seeds_used,
          data.frame(
            approved_symbol = clean_text(targets[[gene_col]][target_index]),
            ensembl_gene_id = seed_ensembl,
            cancer_type = target_cancer,
            pmid = pmid,
            seed_source = seed_source,
            disease_id = if (!is.na(seed_disease_id_col)) clean_text(open_targets_publication_seeds[[seed_disease_id_col]][i]) else "",
            disease_label = if (!is.na(seed_disease_label_col)) clean_text(open_targets_publication_seeds[[seed_disease_label_col]][i]) else "",
            source_version = seed_version,
            source_retrieval_date = seed_date,
            stringsAsFactors = FALSE
          )
        )
      }
    }

    if (nrow(publication_seeds_used) > 0) {
      publication_seeds_used <- publication_seeds_used[
        !duplicated(publication_seeds_used[, c("approved_symbol", "pmid"), drop = FALSE]),
        ,
        drop = FALSE
      ]
    }
  }
}

query_rows <- list()

if (nrow(targets) > 0 && !is.na(gene_col)) {
  for (i in seq_len(nrow(targets))) {
    gene <- clean_text(targets[[gene_col]][i])
    ensembl <- if (!is.na(ensembl_col)) clean_text(targets[[ensembl_col]][i]) else ""
    gene_cancer_type <- if (!is.na(cancer_col)) clean_text(targets[[cancer_col]][i]) else cancer_type
    if (gene_cancer_type == "") gene_cancer_type <- cancer_type
    if (gene == "") next

    for (j in seq_len(nrow(query_definitions))) {
      theme <- clean_text(query_definitions$evidence_theme[j])
      theme_term <- clean_text(query_definitions$theme_term[j])
      include_cancer <- tolower(clean_text(query_definitions$include_cancer[j])) %in% c("yes", "true", "1", "y")
      max_relevance <- as_int(query_definitions$max_relevance_records[j], DEFAULT_MAX_RELEVANCE_PER_QUERY)
      max_recent <- as_int(query_definitions$max_recent_records[j], DEFAULT_MAX_RECENT_PER_QUERY)

      query_rows[[length(query_rows) + 1]] <- data.frame(
        approved_symbol = gene,
        ensembl_gene_id = ensembl,
        cancer_type = gene_cancer_type,
        evidence_theme = theme,
        query_pattern = clean_text(query_definitions$query_pattern[j]),
        include_cancer = ifelse(include_cancer, "yes", "no"),
        pubmed_query = build_query(gene, cancer_terms, theme_term, include_cancer),
        max_relevance_records = max_relevance,
        max_recent_records = max_recent,
        retrieval_date = RETRIEVAL_DATE,
        stringsAsFactors = FALSE
      )
    }
  }
}

query_plan <- if (length(query_rows) > 0) do.call(rbind, query_rows) else data.frame(
  approved_symbol = character(),
  ensembl_gene_id = character(),
  cancer_type = character(),
  evidence_theme = character(),
  query_pattern = character(),
  include_cancer = character(),
  pubmed_query = character(),
  max_relevance_records = integer(),
  max_recent_records = integer(),
  retrieval_date = character(),
  stringsAsFactors = FALSE
)

write_tsv(query_plan, OUT_QUERY_PLAN)

query_result_rows <- list()

if (nrow(query_plan) > 0 && !any(issues$severity == "ERROR")) {
  for (i in seq_len(nrow(query_plan))) {
    row <- query_plan[i, , drop = FALSE]
    query <- row$pubmed_query[1]

    relevance <- esearch_pubmed(
      query,
      sort_mode = "relevance",
      retmax = as_int(row$max_relevance_records[1], DEFAULT_MAX_RELEVANCE_PER_QUERY)
    )

    recent <- esearch_pubmed(
      query,
      sort_mode = "pub+date",
      retmax = as_int(row$max_recent_records[1], DEFAULT_MAX_RECENT_PER_QUERY)
    )

    result_sets <- list(relevance = relevance, recent = recent)

    for (result_name in names(result_sets)) {
      result <- result_sets[[result_name]]
      pmids <- result$pmids

      if (length(pmids) == 0) {
        query_result_rows[[length(query_result_rows) + 1]] <- data.frame(
          approved_symbol = row$approved_symbol,
          ensembl_gene_id = row$ensembl_gene_id,
          cancer_type = row$cancer_type,
          evidence_theme = row$evidence_theme,
          query_pattern = row$query_pattern,
          include_cancer = row$include_cancer,
          pubmed_query = query,
          sort_mode = result_name,
          pubmed_count = result$count,
          pmid_rank = NA_integer_,
          pmid = "",
          esearch_status = result$status,
          esearch_url = result$url,
          retrieval_date = RETRIEVAL_DATE,
          stringsAsFactors = FALSE
        )
      } else {
        for (rank in seq_along(pmids)) {
          query_result_rows[[length(query_result_rows) + 1]] <- data.frame(
            approved_symbol = row$approved_symbol,
            ensembl_gene_id = row$ensembl_gene_id,
            cancer_type = row$cancer_type,
            evidence_theme = row$evidence_theme,
            query_pattern = row$query_pattern,
            include_cancer = row$include_cancer,
            pubmed_query = query,
            sort_mode = result_name,
            pubmed_count = result$count,
            pmid_rank = rank,
            pmid = pmids[rank],
            esearch_status = result$status,
            esearch_url = result$url,
            retrieval_date = RETRIEVAL_DATE,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

query_results <- if (length(query_result_rows) > 0) do.call(rbind, query_result_rows) else data.frame(
  approved_symbol = character(),
  ensembl_gene_id = character(),
  cancer_type = character(),
  evidence_theme = character(),
  query_pattern = character(),
  include_cancer = character(),
  pubmed_query = character(),
  sort_mode = character(),
  pubmed_count = integer(),
  pmid_rank = integer(),
  pmid = character(),
  esearch_status = character(),
  esearch_url = character(),
  retrieval_date = character(),
  stringsAsFactors = FALSE
)

write_tsv(query_results, OUT_QUERY_RESULTS)

query_pmids <- unique(clean_text(query_results$pmid))
query_pmids <- query_pmids[query_pmids != ""]

seed_pmids <- unique(clean_text(publication_seeds_used$pmid))
seed_pmids <- seed_pmids[seed_pmids != ""]

unique_pmids <- unique(c(query_pmids, seed_pmids))

metadata_rows <- list()

if (length(unique_pmids) > 0 && !any(issues$severity == "ERROR")) {
  batch_starts <- seq(1, length(unique_pmids), by = EFETCH_BATCH_SIZE)

  for (batch_index in seq_along(batch_starts)) {
    start <- batch_starts[batch_index]
    end <- min(start + EFETCH_BATCH_SIZE - 1, length(unique_pmids))
    batch_pmids <- unique_pmids[start:end]

    xml <- efetch_pubmed(batch_pmids, batch_index)
    parsed <- parse_pubmed_xml(xml)

    if (nrow(parsed) == 0) {
      add_issue(
        "WARNING",
        "NCBI_EFETCH",
        paste(batch_pmids, collapse = ","),
        "No parseable PubMed records were returned for this PMID batch."
      )
    } else {
      metadata_rows[[length(metadata_rows) + 1]] <- parsed
    }
  }
}

metadata <- if (length(metadata_rows) > 0) do.call(rbind, metadata_rows) else data.frame(
  pmid = character(),
  title = character(),
  abstract = character(),
  publication_date = character(),
  publication_year = character(),
  journal = character(),
  publication_types = character(),
  authors = character(),
  mesh_terms = character(),
  doi = character(),
  stringsAsFactors = FALSE
)

if (nrow(metadata) > 0) {
  metadata <- metadata[!duplicated(metadata$pmid), , drop = FALSE]
}

if (length(unique_pmids) > 0 && !any(issues$severity == "ERROR")) {
  missing_metadata_for_retry <- setdiff(unique_pmids, metadata$pmid)

  if (length(missing_metadata_for_retry) > 0) {
    retry_rows <- list()
    retry_offset <- ifelse(exists("batch_starts"), length(batch_starts), 0L)

    for (retry_index in seq_along(missing_metadata_for_retry)) {
      retry_pmid <- missing_metadata_for_retry[retry_index]
      retry_xml <- efetch_pubmed(retry_pmid, retry_offset + retry_index)
      retry_parsed <- parse_pubmed_xml(retry_xml)

      if (nrow(retry_parsed) > 0) {
        retry_rows[[length(retry_rows) + 1]] <- retry_parsed
      }
    }

    if (length(retry_rows) > 0) {
      metadata <- rbind(metadata, do.call(rbind, retry_rows))
      metadata <- metadata[!duplicated(metadata$pmid), , drop = FALSE]
    }
  }
}

unretrieved_pmid_count <- 0L

if (length(unique_pmids) > 0) {
  missing_metadata <- setdiff(unique_pmids, metadata$pmid)
  if (length(missing_metadata) > 0) {
    unretrieved_pmid_count <- length(missing_metadata)
    missing_fraction <- length(missing_metadata) / max(length(unique_pmids), 1)
    severity <- ifelse(missing_fraction <= 0.01 && length(missing_metadata) <= 10, "INFO", "WARNING")
    add_issue(
      severity,
      "NCBI_EFETCH",
      paste(head(missing_metadata, 20), collapse = ";"),
      paste(length(missing_metadata), "PMID(s) were found by ESearch but were not retrieved or parsed by EFetch.")
    )
  }
}

record_rows <- list()
valid_query_results <- query_results[query_results$pmid != "", , drop = FALSE]

query_key_df <- unique(
  valid_query_results[, c("approved_symbol", "ensembl_gene_id", "cancer_type", "pmid"), drop = FALSE]
)

seed_key_df <- publication_seeds_used[, c("approved_symbol", "ensembl_gene_id", "cancer_type", "pmid"), drop = FALSE]

key_df <- unique(rbind(query_key_df, seed_key_df))

if (nrow(key_df) > 0) {

  for (i in seq_len(nrow(key_df))) {
    key <- key_df[i, , drop = FALSE]
    gene <- key$approved_symbol[1]
    pmid <- key$pmid[1]

    gene_query_rows <- valid_query_results[
      valid_query_results$approved_symbol == gene &
        valid_query_results$pmid == pmid,
      ,
      drop = FALSE
    ]

    gene_seed_rows <- publication_seeds_used[
      publication_seeds_used$approved_symbol == gene &
        publication_seeds_used$pmid == pmid,
      ,
      drop = FALSE
    ]

    evidence_themes <- clean_text(gene_query_rows$evidence_theme)
    if (nrow(gene_seed_rows) > 0) {
      evidence_themes <- c(evidence_themes, "open_targets_publication_seed")
    }

    retrieval_origins <- character()
    retrieval_sources <- character()
    retrieval_notes <- character()

    if (nrow(gene_query_rows) > 0) {
      retrieval_origins <- c(retrieval_origins, "predefined_pubmed_query")
      retrieval_sources <- c(retrieval_sources, "NCBI E-utilities ESearch and EFetch")
      retrieval_notes <- c(
        retrieval_notes,
        "Retrieved through predefined relevance-ranked or publication-date-ranked PubMed searches."
      )
    }

    if (nrow(gene_seed_rows) > 0) {
      retrieval_origins <- c(retrieval_origins, "open_targets_publication_seed")
      retrieval_sources <- c(retrieval_sources, "Open Targets publication seed;NCBI E-utilities EFetch")
      retrieval_notes <- c(
        retrieval_notes,
        "Retained from Open Targets relevant-publication annotations and resolved through PubMed EFetch."
      )
    }

    meta <- metadata[metadata$pmid == pmid, , drop = FALSE]

    if (nrow(meta) == 0) {
      meta <- data.frame(
        pmid = pmid,
        title = "",
        abstract = "",
        publication_date = "",
        publication_year = "",
        journal = "",
        publication_types = "",
        authors = "",
        mesh_terms = "",
        doi = "",
        stringsAsFactors = FALSE
      )
    } else {
      meta <- meta[1, , drop = FALSE]
    }

    record_rows[[length(record_rows) + 1]] <- data.frame(
      approved_symbol = gene,
      ensembl_gene_id = key$ensembl_gene_id[1],
      cancer_type = key$cancer_type[1],
      pmid = pmid,
      title = meta$title[1],
      abstract = meta$abstract[1],
      publication_date = meta$publication_date[1],
      publication_year = meta$publication_year[1],
      journal = meta$journal[1],
      publication_types = meta$publication_types[1],
      authors = meta$authors[1],
      mesh_terms = meta$mesh_terms[1],
      doi = meta$doi[1],
      evidence_themes = collapse_unique(evidence_themes),
      exact_queries = collapse_unique(gene_query_rows$pubmed_query, sep = " || "),
      retrieval_origins = collapse_unique(retrieval_origins),
      seed_sources = collapse_unique(gene_seed_rows$seed_source),
      retrieval_sources = collapse_unique(retrieval_sources),
      retrieval_date = RETRIEVAL_DATE,
      retrieval_note = paste(unique(retrieval_notes), collapse = " "),
      stringsAsFactors = FALSE
    )
  }
}

records <- if (length(record_rows) > 0) do.call(rbind, record_rows) else data.frame(
  approved_symbol = character(),
  ensembl_gene_id = character(),
  cancer_type = character(),
  pmid = character(),
  title = character(),
  abstract = character(),
  publication_date = character(),
  publication_year = character(),
  journal = character(),
  publication_types = character(),
  authors = character(),
  mesh_terms = character(),
  doi = character(),
  evidence_themes = character(),
  exact_queries = character(),
  retrieval_origins = character(),
  seed_sources = character(),
  retrieval_sources = character(),
  retrieval_date = character(),
  retrieval_note = character(),
  stringsAsFactors = FALSE
)

if (nrow(records) == 0) {
  add_issue(
    "ERROR",
    "PUBMED_RECORDS",
    "retrieval",
    "No PubMed records were retrieved for any validated target.",
    "Check network access, NCBI availability, cancer mapping terms, and query definitions."
  )
}

if (nrow(records) > 0) {
  records <- records[order(records$approved_symbol, records$publication_year, records$pmid, decreasing = FALSE), , drop = FALSE]
}

extraction_input <- data.frame(
  gene = records$approved_symbol,
  cancer_type = records$cancer_type,
  pmid = records$pmid,
  title = records$title,
  abstract = records$abstract,
  publication_date = records$publication_date,
  publication_year = records$publication_year,
  journal = records$journal,
  publication_types = records$publication_types,
  authors = records$authors,
  mesh_terms = records$mesh_terms,
  doi = records$doi,
  evidence_theme = records$evidence_themes,
  exact_queries = records$exact_queries,
  retrieval_origins = records$retrieval_origins,
  seed_sources = records$seed_sources,
  retrieval_sources = records$retrieval_sources,
  retrieval_date = records$retrieval_date,
  retrieval_note = records$retrieval_note,
  stringsAsFactors = FALSE
)

theme_rows <- list()

if (nrow(query_plan) > 0) {
  for (i in seq_len(nrow(query_plan))) {
    row <- query_plan[i, , drop = FALSE]
    qrows <- query_results[
      query_results$approved_symbol == row$approved_symbol[1] &
        query_results$evidence_theme == row$evidence_theme[1] &
        query_results$pubmed_query == row$pubmed_query[1],
      ,
      drop = FALSE
    ]

    found_counts <- suppressWarnings(as.integer(qrows$pubmed_count))
    found_counts <- found_counts[!is.na(found_counts)]

    unique_query_pmids <- unique(clean_text(qrows$pmid))
    unique_query_pmids <- unique_query_pmids[unique_query_pmids != ""]

    statuses <- unique(clean_text(qrows$esearch_status))
    statuses <- statuses[statuses != ""]

    theme_rows[[length(theme_rows) + 1]] <- data.frame(
      approved_symbol = row$approved_symbol[1],
      ensembl_gene_id = row$ensembl_gene_id[1],
      cancer_type = row$cancer_type[1],
      evidence_theme = row$evidence_theme[1],
      query_pattern = row$query_pattern[1],
      include_cancer = row$include_cancer[1],
      pubmed_query = row$pubmed_query[1],
      pubmed_count = ifelse(length(found_counts) > 0, max(found_counts), 0L),
      retrieved_unique_pmids = length(unique_query_pmids),
      theme_present = ifelse(length(unique_query_pmids) > 0, "yes", "no"),
      esearch_status = ifelse(length(statuses) > 0, paste(statuses, collapse = ";"), "not_run"),
      retrieval_date = RETRIEVAL_DATE,
      stringsAsFactors = FALSE
    )
  }
}

theme_coverage <- if (length(theme_rows) > 0) do.call(rbind, theme_rows) else data.frame(
  approved_symbol = character(),
  ensembl_gene_id = character(),
  cancer_type = character(),
  evidence_theme = character(),
  query_pattern = character(),
  include_cancer = character(),
  pubmed_query = character(),
  pubmed_count = integer(),
  retrieved_unique_pmids = integer(),
  theme_present = character(),
  esearch_status = character(),
  retrieval_date = character(),
  stringsAsFactors = FALSE
)

open_targets_seed_source_version <- collapse_unique(publication_seeds_used$source_version)
if (open_targets_seed_source_version == "") {
  open_targets_seed_source_version <- source_version_lookup(
    source_releases,
    c("Open Targets"),
    c("source_version", "version", "release", "release_or_snapshot", "data_version"),
    "not_recorded"
  )
}

provenance <- data.frame(
  data_source = c(
    "validated target table",
    "cancer dataset mapping",
    "Open Targets publication seeds",
    "PubMed ESearch",
    "PubMed EFetch",
    "PubMed query definitions"
  ),
  source_path_or_endpoint = c(
    VALIDATED_TARGETS,
    CANCER_MAPPING,
    OPEN_TARGETS_PUBLICATION_SEEDS,
    paste0(NCBI_BASE, "/esearch.fcgi"),
    paste0(NCBI_BASE, "/efetch.fcgi"),
    ifelse(file.exists(query_def_path), query_def_path, "built_in_predefined_queries")
  ),
  source_version = c(
    "workflow_processed_table",
    "workflow_processed_table",
    open_targets_seed_source_version,
    pubmed_source_version,
    pubmed_source_version,
    "pubmed_query_set_v1.0"
  ),
  retrieval_date = c(
    RETRIEVAL_DATE,
    RETRIEVAL_DATE,
    RETRIEVAL_DATE,
    RETRIEVAL_DATE,
    RETRIEVAL_DATE,
    RETRIEVAL_DATE
  ),
  notes = c(
    "Approved target identifiers produced by the input validation node.",
    "Reviewed cancer-to-dataset mapping produced by the cancer mapping node.",
    "Relevant publication identifiers supplied by Open Targets annotation are retained as PubMed retrieval seeds and do not affect scores directly.",
    "Programmatic PubMed search using NCBI E-utilities.",
    "Programmatic PubMed metadata and abstract retrieval using NCBI E-utilities.",
    "Ten predefined query families: gene+cancer, knockout, CRISPR, knockdown, rescue, xenograft, organoid, resistance, toxicity, clinical trial."
  ),
  stringsAsFactors = FALSE
)

write_tsv(query_plan, OUT_QUERY_PLAN)
write_tsv(query_results, OUT_QUERY_RESULTS)
write_tsv(theme_coverage, OUT_THEME_COVERAGE)
write_tsv(records, OUT_RECORDS)
write_tsv(records, OUT_DEDUPLICATED)
write_tsv(extraction_input, OUT_EXTRACTION_INPUT)
write_tsv(publication_seeds_used, OUT_PUBLICATION_SEEDS_USED)
write_tsv(provenance, OUT_PROVENANCE)
write.csv(issues, OUT_ISSUES, row.names = FALSE, quote = TRUE)

summary <- list(
  status = status_from_issues(),
  target_count = ifelse(nrow(targets) > 0, nrow(targets), 0),
  cancer_type = cancer_type,
  cancer_terms = cancer_terms,
  predefined_query_families = unique(query_definitions$evidence_theme),
  planned_queries = nrow(query_plan),
  query_result_rows = nrow(query_results),
  query_derived_unique_pmids = length(query_pmids),
  open_targets_publication_seed_rows = nrow(publication_seeds_used),
  open_targets_publication_seed_unique_pmids = length(seed_pmids),
  unique_pmids_found = length(unique_pmids),
  pubmed_record_rows = nrow(records),
  unique_gene_pmid_records = ifelse(nrow(records) > 0, nrow(unique(records[, c("approved_symbol", "pmid"), drop = FALSE])), 0),
  genes_with_pubmed_records = ifelse(nrow(records) > 0, length(unique(records$approved_symbol)), 0),
  retrieval_date = RETRIEVAL_DATE,
  retrieval_limits = list(
    relevance_retmax_per_query = DEFAULT_MAX_RELEVANCE_PER_QUERY,
    recent_retmax_per_query = DEFAULT_MAX_RECENT_PER_QUERY,
    efetch_batch_size = EFETCH_BATCH_SIZE,
    request_delay_seconds = REQUEST_DELAY_SECONDS,
    api_key_used = api_key != ""
  ),
  unretrieved_pmid_count = unretrieved_pmid_count,
  info_count = sum(issues$severity == "INFO"),
  warning_count = sum(issues$severity == "WARNING"),
  error_count = sum(issues$severity == "ERROR"),
  outputs = list(
    query_plan = OUT_QUERY_PLAN,
    query_results = OUT_QUERY_RESULTS,
    gene_theme_coverage = OUT_THEME_COVERAGE,
    pubmed_records = OUT_RECORDS,
    pubmed_deduplicated_records = OUT_DEDUPLICATED,
    literature_evidence_extraction_input = OUT_EXTRACTION_INPUT,
    publication_seeds_used = OUT_PUBLICATION_SEEDS_USED,
    provenance = OUT_PROVENANCE,
    issues = OUT_ISSUES,
    report = OUT_REPORT
  )
)

jsonlite::write_json(summary, OUT_SUMMARY, pretty = TRUE, auto_unbox = TRUE)

adapter_notes <- paste0(
  "# PubMed literature retrieval adapter\n\n",
  "This adapter builds predefined PubMed searches for each validated target gene and mapped cancer context, incorporates relevant Open Targets publication seeds, then retrieves PMID-level records using NCBI E-utilities.\n\n",
  "The node writes exact query strings, retrieval dates, query-level results, gene-theme coverage, seed provenance, deduplicated gene-PMID records, and a complete abstract table for the downstream literature extraction-packet node.\n\n",
  "Cancer search terms are constrained to disease-specific labels and synonyms. Generic terms such as standalone adenocarcinoma are removed to avoid off-context PubMed retrieval.\n\n",
  "This node does not score targets and does not interpret literature. Ranking and scoring are performed by downstream deterministic code nodes.\n"
)

writeLines(adapter_notes, con = OUT_ADAPTER_NOTES)

theme_preview <- ""
if (nrow(theme_coverage) > 0) {
  theme_counts <- aggregate(
    retrieved_unique_pmids ~ evidence_theme,
    data = theme_coverage,
    FUN = sum
  )
  theme_counts <- theme_counts[order(theme_counts$evidence_theme), , drop = FALSE]

  theme_preview <- paste0(
    "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
    "<tr><th>Evidence theme</th><th>Retrieved unique PMID assignments</th></tr>\n",
    paste(
      vapply(
        seq_len(nrow(theme_counts)),
        function(i) {
          paste0(
            "<tr><td>",
            html_escape(theme_counts$evidence_theme[i]),
            "</td><td>",
            html_escape(theme_counts$retrieved_unique_pmids[i]),
            "</td></tr>"
          )
        },
        character(1)
      ),
      collapse = "\n"
    ),
    "\n</table>\n"
  )
}

issue_preview <- ""
if (nrow(issues) > 0) {
  issue_preview <- paste0(
    "<h2>Issues</h2>\n",
    "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
    "<tr><th>Severity</th><th>Source</th><th>Item</th><th>Issue</th><th>Recommendation</th></tr>\n",
    paste(
      vapply(
        seq_len(nrow(issues)),
        function(i) {
          paste0(
            "<tr><td>",
            html_escape(issues$severity[i]),
            "</td><td>",
            html_escape(issues$source[i]),
            "</td><td>",
            html_escape(issues$item[i]),
            "</td><td>",
            html_escape(issues$issue[i]),
            "</td><td>",
            html_escape(issues$recommendation[i]),
            "</td></tr>"
          )
        },
        character(1)
      ),
      collapse = "\n"
    ),
    "\n</table>\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>PubMed literature retrieval</title></head><body>\n",
  "<h1>PubMed literature retrieval</h1>\n",
  "<p>Programmatic PubMed retrieval for validated cancer target candidates.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>\n",
  "<li>Status: <code>", html_escape(summary$status), "</code></li>\n",
  "<li>Targets searched: <code>", html_escape(summary$target_count), "</code></li>\n",
  "<li>Cancer type: <code>", html_escape(summary$cancer_type), "</code></li>\n",
  "<li>Planned queries: <code>", html_escape(summary$planned_queries), "</code></li>\n",
  "<li>Query-derived unique PMIDs: <code>", html_escape(summary$query_derived_unique_pmids), "</code></li>\n",
  "<li>Open Targets seed PMIDs: <code>", html_escape(summary$open_targets_publication_seed_unique_pmids), "</code></li>\n",
  "<li>Unique PMIDs found: <code>", html_escape(summary$unique_pmids_found), "</code></li>\n",
  "<li>Gene-PMID record rows: <code>", html_escape(summary$pubmed_record_rows), "</code></li>\n",
  "<li>Genes with PubMed records: <code>", html_escape(summary$genes_with_pubmed_records), "</code></li>\n",
  "<li>Unretrieved PMIDs after retry: <code>", html_escape(summary$unretrieved_pmid_count), "</code></li>\n",
  "<li>Retrieval date: <code>", html_escape(summary$retrieval_date), "</code></li>\n",
  "<li>Info messages: <code>", html_escape(summary$info_count), "</code></li>\n",
  "<li>Warnings: <code>", html_escape(summary$warning_count), "</code></li>\n",
  "<li>Errors: <code>", html_escape(summary$error_count), "</code></li>\n",
  "</ul>\n",
  "<h2>Cancer Search Terms</h2>\n",
  "<p><code>", html_escape(paste(cancer_terms, collapse = "; ")), "</code></p>\n",
  "<h2>Evidence Themes</h2>\n",
  theme_preview,
  issue_preview,
  "<h2>Output Files</h2>\n",
  "<ul>\n",
  "<li><a href=\"../data/processed/pubmed_query_plan.tsv\">pubmed_query_plan.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_query_results.tsv\">pubmed_query_results.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_gene_theme_coverage.tsv\">pubmed_gene_theme_coverage.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_records.tsv\">pubmed_records.tsv</a></li>\n",
  "<li><a href=\"../data/processed/literature_evidence_extraction_input.tsv\">literature_evidence_extraction_input.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_publication_seeds_used.tsv\">pubmed_publication_seeds_used.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_literature_retrieval_provenance.tsv\">pubmed_literature_retrieval_provenance.tsv</a></li>\n",
  "<li><a href=\"../data/processed/pubmed_literature_retrieval_summary.json\">pubmed_literature_retrieval_summary.json</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = OUT_REPORT)

message("PubMed literature retrieval complete.")
message("Status: ", summary$status)
message("Targets searched: ", summary$target_count)
message("Planned queries: ", summary$planned_queries)
message("Open Targets seed PMIDs: ", summary$open_targets_publication_seed_unique_pmids)
message("Unique PMIDs found: ", summary$unique_pmids_found)
message("Gene-PMID record rows: ", summary$pubmed_record_rows)
message("Unretrieved PMIDs after retry: ", summary$unretrieved_pmid_count)
message("Outputs written to data/processed/, data/cached/literature/pubmed/, and outputs/.")

if (summary$status == "FAIL") {
  stop("PubMed literature retrieval failed. See ", OUT_ISSUES, call. = FALSE)
}
