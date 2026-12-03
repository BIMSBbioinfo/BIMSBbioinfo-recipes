#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "prepare_background_gene_universe_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

trim <- function(x) trimws(as.character(x))

is_blank <- function(x) {
  is.null(x) || length(x) == 0 || is.na(x[1]) || trim(x[1]) == ""
}

path_value <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) return(path_value(x[[key]]))
    }
    if (length(x) == 1) return(path_value(x[[1]]))
    return("")
  }
  if (length(x) > 1) return(paste(as.character(x), collapse = ","))
  gsub("\\\\", "/", trim(x[1]))
}

read_input_value <- function(config, key, default = "") {
  value <- config[[key]]
  if (is.null(value)) return(default)
  out <- path_value(value)
  if (is_blank(out)) default else out
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      na.strings = c("", "NA")
    )
  } else {
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      quote = "",
      na.strings = c("", "NA")
    )
  }
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

standardize_symbol <- function(x, gene_id_type) {
  y <- trim(x)
  if (tolower(gene_id_type) %in% c("hgnc_symbol", "gene_symbol", "symbol", "approved_symbol")) {
    y <- toupper(y)
  }
  y
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

issues <- list()

add_issue <- function(severity, check_name, gene_id = "", message = "") {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    gene_id = gene_id,
    message = message,
    stringsAsFactors = FALSE
  )
}

issue_table <- function() {
  if (length(issues) == 0) {
    return(data.frame(
      severity = character(),
      check_name = character(),
      gene_id = character(),
      message = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, issues)
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

df_to_html <- function(df, max_rows = 80) {
  if (is.null(df) || nrow(df) == 0) return("<p>No rows.</p>")
  df <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table><thead>", header, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

normalize_rule <- function(rule) {
  rule <- gsub("\\band\\b", "&", rule, ignore.case = TRUE, perl = TRUE)
  rule <- gsub("\\bor\\b", "|", rule, ignore.case = TRUE, perl = TRUE)
  rule
}

evaluate_background_rule <- function(df, rule) {
  if (is_blank(rule)) {
    return(rep(TRUE, nrow(df)))
  }

  rule_lower <- tolower(trim(rule))
  if (rule_lower %in% c("tested genes", "tested genes after expression/filtering", "all tested genes")) {
    return(rep(TRUE, nrow(df)))
  }

  rule_eval <- normalize_rule(rule)
  env <- list2env(as.list(df), parent = baseenv())
  out <- eval(parse(text = rule_eval), envir = env)

  if (!is.logical(out) || length(out) != nrow(df)) {
    stop("DE_BACKGROUND_RULE must evaluate to one TRUE/FALSE value per DE row, or be a descriptive all-tested-genes rule.", call. = FALSE)
  }

  out[is.na(out)] <- FALSE
  out
}

make_alias_map <- function(gene_id_type) {
  if (!tolower(gene_id_type) %in% c("hgnc_symbol", "gene_symbol", "symbol", "approved_symbol")) {
    return(data.frame(alias_symbol = character(), approved_symbol = character(), stringsAsFactors = FALSE))
  }

  built_in <- data.frame(
    alias_symbol = c(
      "P53", "HER2", "HER-2", "ERBB-2", "NEU",
      "HER1", "ERBB-1",
      "C-MYC", "CMYC",
      "C-MET", "HGFR",
      "PKB", "PKBA",
      "P110ALPHA", "P110-ALPHA",
      "PDL1", "PD-L1",
      "B7H1", "B7-H1"
    ),
    approved_symbol = c(
      "TP53", "ERBB2", "ERBB2", "ERBB2", "ERBB2",
      "EGFR", "EGFR",
      "MYC", "MYC",
      "MET", "MET",
      "AKT1", "AKT1",
      "PIK3CA", "PIK3CA",
      "CD274", "CD274",
      "CD274", "CD274"
    ),
    stringsAsFactors = FALSE
  )

  built_in$alias_symbol <- standardize_symbol(built_in$alias_symbol, gene_id_type)
  built_in$approved_symbol <- standardize_symbol(built_in$approved_symbol, gene_id_type)

  optional_file <- "input/gene_alias_map.tsv"
  if (file.exists(optional_file)) {
    custom <- read_table_auto(optional_file)
    if (all(c("alias_symbol", "approved_symbol") %in% colnames(custom))) {
      custom <- custom[, c("alias_symbol", "approved_symbol"), drop = FALSE]
      custom$alias_symbol <- standardize_symbol(custom$alias_symbol, gene_id_type)
      custom$approved_symbol <- standardize_symbol(custom$approved_symbol, gene_id_type)
      built_in <- rbind(built_in, custom)
    } else {
      add_issue(
        "WARNING",
        "alias_map_columns",
        optional_file,
        "input/gene_alias_map.tsv exists but does not contain alias_symbol and approved_symbol columns; file ignored."
      )
    }
  }

  built_in <- built_in[!is.na(built_in$alias_symbol) & built_in$alias_symbol != "" &
                         !is.na(built_in$approved_symbol) & built_in$approved_symbol != "", , drop = FALSE]
  built_in <- built_in[!duplicated(built_in$alias_symbol), , drop = FALSE]
  built_in
}

apply_aliases <- function(symbols, alias_map) {
  resolved <- symbols
  alias_applied <- rep(FALSE, length(symbols))

  if (nrow(alias_map) > 0) {
    idx <- match(symbols, alias_map$alias_symbol)
    hit <- !is.na(idx)
    resolved[hit] <- alias_map$approved_symbol[idx[hit]]
    alias_applied[hit] <- TRUE
  }

  list(resolved_symbol = resolved, alias_applied = alias_applied)
}

make_background_rows <- function(df, gene_col, source_label, source_file, gene_id_type, keep_mask = NULL) {
  if (!(gene_col %in% colnames(df))) {
    stop(paste("Required gene column is missing:", gene_col), call. = FALSE)
  }

  original_rows <- seq_len(nrow(df))
  if (!is.null(keep_mask)) {
    df <- df[keep_mask, , drop = FALSE]
    original_rows <- original_rows[keep_mask]
  }

  raw_gene <- as.character(df[[gene_col]])
  clean_gene <- trim(raw_gene)
  match_gene <- standardize_symbol(raw_gene, gene_id_type)

  data.frame(
    input_source = source_label,
    source_file = source_file,
    source_row_number = original_rows,
    original_gene_id = raw_gene,
    clean_gene_id = clean_gene,
    match_gene_id = match_gene,
    base_mean = if ("base_mean" %in% colnames(df)) as.character(df$base_mean) else "",
    background_reason = if ("background_reason" %in% colnames(df)) as.character(df$background_reason) else source_label,
    stringsAsFactors = FALSE
  )
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

background_file <- read_input_value(config, "BACKGROUND_GENES_FILE")
background_gene_col <- read_input_value(config, "BACKGROUND_GENE_COLUMN", "gene_symbol")
species <- read_input_value(config, "SPECIES", "Homo sapiens")
gene_id_type <- read_input_value(config, "GENE_ID_TYPE", "hgnc_symbol")
de_results_file <- read_input_value(config, "DE_RESULTS_FILE")
de_gene_col <- read_input_value(config, "DE_GENE_COLUMN", "gene_symbol")
de_background_rule <- read_input_value(config, "DE_BACKGROUND_RULE")

explicit_mode <- !is_blank(background_file)
de_mode <- !explicit_mode && !is_blank(de_results_file)

if (!explicit_mode && !de_mode) {
  stop("Provide BACKGROUND_GENES_FILE or DE_RESULTS_FILE.", call. = FALSE)
}

alias_map <- make_alias_map(gene_id_type)

if (explicit_mode) {
  if (!file.exists(background_file)) {
    stop(paste("Background-gene file does not exist:", background_file), call. = FALSE)
  }
  background_raw <- read_table_auto(background_file)
  rows <- make_background_rows(
    background_raw,
    background_gene_col,
    "background_genes",
    background_file,
    gene_id_type
  )
  input_mode <- "explicit_background_gene_universe"
} else {
  if (!file.exists(de_results_file)) {
    stop(paste("DE-results file does not exist:", de_results_file), call. = FALSE)
  }
  de_raw <- read_table_auto(de_results_file)
  background_mask <- tryCatch(
    evaluate_background_rule(de_raw, de_background_rule),
    error = function(e) stop(paste("Could not evaluate DE_BACKGROUND_RULE:", conditionMessage(e)), call. = FALSE)
  )
  rows <- make_background_rows(
    de_raw,
    de_gene_col,
    "de_results_background",
    de_results_file,
    gene_id_type,
    background_mask
  )
  input_mode <- "derived_from_de_results"
}

alias <- apply_aliases(rows$match_gene_id, alias_map)
rows$background_gene_symbol <- alias$resolved_symbol
rows$alias_applied <- alias$alias_applied

rows$is_missing_gene_id <- is.na(rows$original_gene_id) | rows$clean_gene_id == ""
rows$has_surrounding_whitespace <- !is.na(rows$original_gene_id) & rows$original_gene_id != rows$clean_gene_id
rows$contains_multiple_gene_separator <- !is.na(rows$clean_gene_id) & grepl("[,;|]", rows$clean_gene_id)

rows$pre_dedup_exclusion_reason <- ""
rows$pre_dedup_exclusion_reason[rows$is_missing_gene_id] <- "missing_gene_identifier"
rows$pre_dedup_exclusion_reason[rows$contains_multiple_gene_separator] <- "multiple_gene_ids_in_one_cell"
rows$pre_dedup_exclusion_reason[
  rows$pre_dedup_exclusion_reason == "" &
    (is.na(rows$background_gene_symbol) | rows$background_gene_symbol == "")
] <- "empty_background_gene_symbol_after_cleaning"

rows$mapping_status <- "accepted_background_symbol"
rows$mapping_status[rows$alias_applied] <- "alias_resolved"
rows$mapping_status[rows$is_missing_gene_id] <- "missing_gene_identifier"
rows$mapping_status[rows$contains_multiple_gene_separator] <- "multiple_gene_ids_in_one_cell"

rows$mapping_warning <- ""
rows$mapping_warning[rows$has_surrounding_whitespace] <- "Whitespace was trimmed."
rows$mapping_warning[rows$alias_applied] <- ifelse(
  rows$mapping_warning[rows$alias_applied] == "",
  paste0("Alias resolved to ", rows$background_gene_symbol[rows$alias_applied], "."),
  paste0(rows$mapping_warning[rows$alias_applied], " Alias resolved to ", rows$background_gene_symbol[rows$alias_applied], ".")
)

row_order <- order(
  rows$pre_dedup_exclusion_reason != "",
  rows$background_gene_symbol,
  rows$source_row_number
)
rows <- rows[row_order, , drop = FALSE]

valid_for_dedup <- rows$pre_dedup_exclusion_reason == ""
rows$is_duplicate_after_cleaning_or_alias <- FALSE
rows$is_duplicate_after_cleaning_or_alias[valid_for_dedup] <- duplicated(rows$background_gene_symbol[valid_for_dedup]) |
  duplicated(rows$background_gene_symbol[valid_for_dedup], fromLast = TRUE)

rows$kept_after_deduplication <- valid_for_dedup & !duplicated(ifelse(valid_for_dedup, rows$background_gene_symbol, paste0("excluded_", seq_len(nrow(rows)))))

rows$final_exclusion_reason <- rows$pre_dedup_exclusion_reason
rows$final_exclusion_reason[
  rows$pre_dedup_exclusion_reason == "" & !rows$kept_after_deduplication
] <- "duplicate_background_gene_after_cleaning_or_alias_resolution"

background_final <- rows[rows$kept_after_deduplication, , drop = FALSE]
background_final <- background_final[order(background_final$background_gene_symbol), , drop = FALSE]
background_final$background_gene_order <- seq_len(nrow(background_final))
background_final$in_background_universe <- TRUE

background_final_out <- data.frame(
  background_gene_order = background_final$background_gene_order,
  gene_symbol = background_final$background_gene_symbol,
  original_gene_id = background_final$original_gene_id,
  clean_gene_id = background_final$clean_gene_id,
  match_gene_id = background_final$match_gene_id,
  mapping_status = background_final$mapping_status,
  mapping_warning = background_final$mapping_warning,
  alias_applied = background_final$alias_applied,
  base_mean = background_final$base_mean,
  background_reason = background_final$background_reason,
  source_file = background_final$source_file,
  source_row_number = background_final$source_row_number,
  species = species,
  gene_id_type = gene_id_type,
  in_background_universe = background_final$in_background_universe,
  stringsAsFactors = FALSE
)

exclusions <- rows[!rows$kept_after_deduplication, , drop = FALSE]

background_exclusions_out <- data.frame(
  original_gene_id = exclusions$original_gene_id,
  clean_gene_id = exclusions$clean_gene_id,
  match_gene_id = exclusions$match_gene_id,
  resolved_gene_symbol = exclusions$background_gene_symbol,
  mapping_status = exclusions$mapping_status,
  mapping_warning = exclusions$mapping_warning,
  alias_applied = exclusions$alias_applied,
  source_file = exclusions$source_file,
  source_row_number = exclusions$source_row_number,
  is_duplicate_after_cleaning_or_alias = exclusions$is_duplicate_after_cleaning_or_alias,
  final_exclusion_reason = exclusions$final_exclusion_reason,
  stringsAsFactors = FALSE
)

alias_audit <- rows[rows$alias_applied, c(
  "original_gene_id",
  "clean_gene_id",
  "match_gene_id",
  "background_gene_symbol",
  "mapping_status",
  "mapping_warning",
  "source_file",
  "source_row_number"
), drop = FALSE]

write_tsv(rows, file.path(processed_dir, "background_gene_universe_candidates.tsv"))
write_tsv(background_final_out, file.path(processed_dir, "background_gene_universe.tsv"))
write_tsv(background_exclusions_out, file.path(processed_dir, "background_gene_universe_exclusions.tsv"))
write_tsv(alias_audit, file.path(processed_dir, "background_gene_universe_alias_audit.tsv"))

if (nrow(background_final_out) == 0) {
  add_issue("ERROR", "no_background_genes_retained", "", "No background genes remain after cleaning, alias handling, and deduplication.")
}

whitespace_count <- sum(rows$has_surrounding_whitespace)
alias_count <- sum(rows$alias_applied)
duplicates_removed <- sum(background_exclusions_out$final_exclusion_reason == "duplicate_background_gene_after_cleaning_or_alias_resolution")
invalid_rows_removed <- sum(background_exclusions_out$final_exclusion_reason %in% c(
  "missing_gene_identifier",
  "multiple_gene_ids_in_one_cell",
  "empty_background_gene_symbol_after_cleaning"
))

if (whitespace_count > 0) {
  add_issue("WARNING", "whitespace_trimmed", "", paste(whitespace_count, "background-gene rows had surrounding whitespace and were trimmed."))
}
if (alias_count > 0) {
  add_issue("WARNING", "aliases_resolved", "", paste(alias_count, "background-gene rows were resolved through the alias table."))
}
if (duplicates_removed > 0) {
  add_issue("WARNING", "duplicates_collapsed", "", paste(duplicates_removed, "duplicate background-gene rows were removed after cleaning or alias resolution."))
}
if (invalid_rows_removed > 0) {
  add_issue("WARNING", "invalid_background_gene_rows_removed", "", paste(invalid_rows_removed, "background-gene rows were removed because identifiers were missing or malformed."))
}

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "background_gene_universe_preparation_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "input_mode",
    "species",
    "gene_id_type",
    "candidate_background_rows",
    "final_background_genes",
    "excluded_rows",
    "aliases_resolved",
    "duplicates_removed",
    "invalid_rows_removed",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    input_mode,
    species,
    gene_id_type,
    nrow(rows),
    nrow(background_final_out),
    nrow(background_exclusions_out),
    alias_count,
    duplicates_removed,
    invalid_rows_removed,
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "background_gene_universe_preparation_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "background_gene_universe_preparation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Background gene universe preparation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Background gene universe preparation</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Prepared background genes</h2>", df_to_html(background_final_out),
  "<h2>Alias audit</h2>", df_to_html(alias_audit),
  "<h2>Excluded background rows</h2>", df_to_html(background_exclusions_out),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "background_gene_universe_preparation_report.html"))

message("Background gene universe preparation complete.")
message("Status: ", status)
message("Candidate background rows: ", nrow(rows))
message("Final background genes: ", nrow(background_final_out))
message("Aliases resolved: ", alias_count)
message("Excluded rows: ", nrow(background_exclusions_out))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Background gene universe preparation failed. See data/processed/background_gene_universe_preparation_issues.csv", call. = FALSE)
}