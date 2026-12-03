#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "prepare_selected_gene_list_v1.1"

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

normalize_rule <- function(rule) {
  rule <- gsub("\\band\\b", "&", rule, ignore.case = TRUE, perl = TRUE)
  rule <- gsub("\\bor\\b", "|", rule, ignore.case = TRUE, perl = TRUE)
  rule
}

evaluate_selection_rule <- function(df, rule) {
  if (is_blank(rule)) {
    stop("DE_SELECTION_RULE is required when selected genes are derived from a DE table.", call. = FALSE)
  }

  rule <- normalize_rule(rule)
  env <- list2env(as.list(df), parent = baseenv())
  out <- eval(parse(text = rule), envir = env)

  if (!is.logical(out) || length(out) != nrow(df)) {
    stop("DE_SELECTION_RULE must evaluate to one TRUE/FALSE value per DE row.", call. = FALSE)
  }

  out[is.na(out)] <- FALSE
  out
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

make_gene_rows <- function(df, gene_col, source_label, source_file, gene_id_type, selected_mask = NULL) {
  if (!(gene_col %in% colnames(df))) {
    stop(paste("Required gene column is missing:", gene_col), call. = FALSE)
  }

  original_rows <- seq_len(nrow(df))
  if (!is.null(selected_mask)) {
    df <- df[selected_mask, , drop = FALSE]
    original_rows <- original_rows[selected_mask]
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
    selection_source = if ("selection_source" %in% colnames(df)) as.character(df$selection_source) else source_label,
    selection_rank = if ("selection_rank" %in% colnames(df)) as.character(df$selection_rank) else as.character(seq_len(nrow(df))),
    log2_fold_change = if ("log2_fold_change" %in% colnames(df)) as.character(df$log2_fold_change) else "",
    adjusted_p_value = if ("adjusted_p_value" %in% colnames(df)) as.character(df$adjusted_p_value) else "",
    selection_reason = if ("selection_reason" %in% colnames(df)) as.character(df$selection_reason) else "",
    stringsAsFactors = FALSE
  )
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

selected_file <- read_input_value(config, "SELECTED_GENES_FILE")
background_file <- read_input_value(config, "BACKGROUND_GENES_FILE")
species <- read_input_value(config, "SPECIES", "Homo sapiens")
gene_id_type <- read_input_value(config, "GENE_ID_TYPE", "hgnc_symbol")
selected_gene_col <- read_input_value(config, "SELECTED_GENE_COLUMN", "gene_symbol")
background_gene_col <- read_input_value(config, "BACKGROUND_GENE_COLUMN", "gene_symbol")
de_results_file <- read_input_value(config, "DE_RESULTS_FILE")
de_gene_col <- read_input_value(config, "DE_GENE_COLUMN", "gene_symbol")
de_selection_rule <- read_input_value(config, "DE_SELECTION_RULE")
de_background_rule <- read_input_value(config, "DE_BACKGROUND_RULE")

explicit_mode <- !is_blank(selected_file) && !is_blank(background_file)
de_mode <- !explicit_mode && !is_blank(de_results_file)

if (!explicit_mode && !de_mode) {
  stop("Provide SELECTED_GENES_FILE plus BACKGROUND_GENES_FILE, or provide DE_RESULTS_FILE.", call. = FALSE)
}

alias_map <- make_alias_map(gene_id_type)

if (explicit_mode) {
  if (!file.exists(selected_file)) {
    stop(paste("Selected-gene file does not exist:", selected_file), call. = FALSE)
  }
  if (!file.exists(background_file)) {
    stop(paste("Background-gene file does not exist:", background_file), call. = FALSE)
  }

  selected_raw <- read_table_auto(selected_file)
  background_raw <- read_table_auto(background_file)

  candidates <- make_gene_rows(
    selected_raw,
    selected_gene_col,
    "selected_genes",
    selected_file,
    gene_id_type
  )

  background_rows <- make_gene_rows(
    background_raw,
    background_gene_col,
    "background_genes",
    background_file,
    gene_id_type
  )

  input_mode <- "explicit_selected_gene_list"
} else {
  if (!file.exists(de_results_file)) {
    stop(paste("DE-results file does not exist:", de_results_file), call. = FALSE)
  }

  de_raw <- read_table_auto(de_results_file)

  selected_mask <- tryCatch(
    evaluate_selection_rule(de_raw, de_selection_rule),
    error = function(e) stop(paste("Could not evaluate DE_SELECTION_RULE:", conditionMessage(e)), call. = FALSE)
  )

  candidates <- make_gene_rows(
    de_raw,
    de_gene_col,
    "de_results_selected",
    de_results_file,
    gene_id_type,
    selected_mask
  )

  background_rows <- make_gene_rows(
    de_raw,
    de_gene_col,
    "de_results_background",
    de_results_file,
    gene_id_type
  )

  input_mode <- "derived_from_de_results"
}

candidate_alias <- apply_aliases(candidates$match_gene_id, alias_map)
candidates$resolved_gene_symbol <- candidate_alias$resolved_symbol
candidates$alias_applied <- candidate_alias$alias_applied

background_alias <- apply_aliases(background_rows$match_gene_id, alias_map)
background_rows$resolved_gene_symbol <- background_alias$resolved_symbol
background_rows$alias_applied <- background_alias$alias_applied

candidates$is_missing_gene_id <- is.na(candidates$original_gene_id) | candidates$clean_gene_id == ""
candidates$has_surrounding_whitespace <- !is.na(candidates$original_gene_id) & candidates$original_gene_id != candidates$clean_gene_id
candidates$contains_multiple_gene_separator <- !is.na(candidates$clean_gene_id) & grepl("[,;|]", candidates$clean_gene_id)

background_rows$is_missing_gene_id <- is.na(background_rows$original_gene_id) | background_rows$clean_gene_id == ""
background_rows$contains_multiple_gene_separator <- !is.na(background_rows$clean_gene_id) & grepl("[,;|]", background_rows$clean_gene_id)

background_valid <- background_rows[
  !background_rows$is_missing_gene_id &
    !background_rows$contains_multiple_gene_separator &
    !is.na(background_rows$resolved_gene_symbol) &
    background_rows$resolved_gene_symbol != "",
  ,
  drop = FALSE
]

background_symbols <- unique(background_valid$resolved_gene_symbol)

if (length(background_symbols) == 0) {
  stop("Could not establish a tested background gene universe.", call. = FALSE)
}

candidates$in_tested_background <- candidates$resolved_gene_symbol %in% background_symbols

candidates$mapping_status <- "exact_symbol_in_background"
candidates$mapping_status[candidates$alias_applied & candidates$in_tested_background] <- "alias_resolved_in_background"
candidates$mapping_status[!candidates$in_tested_background] <- "not_in_tested_background"
candidates$mapping_status[candidates$is_missing_gene_id] <- "missing_gene_identifier"
candidates$mapping_status[candidates$contains_multiple_gene_separator] <- "multiple_gene_ids_in_one_cell"

candidates$mapping_warning <- ""
candidates$mapping_warning[candidates$has_surrounding_whitespace] <- "Whitespace was trimmed."
candidates$mapping_warning[candidates$alias_applied] <- ifelse(
  candidates$mapping_warning[candidates$alias_applied] == "",
  paste0("Alias resolved to ", candidates$resolved_gene_symbol[candidates$alias_applied], "."),
  paste0(candidates$mapping_warning[candidates$alias_applied], " Alias resolved to ", candidates$resolved_gene_symbol[candidates$alias_applied], ".")
)
candidates$mapping_warning[!candidates$in_tested_background & candidates$mapping_warning == ""] <- "Gene is not present in the tested background universe."

candidates$pre_dedup_exclusion_reason <- ""
candidates$pre_dedup_exclusion_reason[candidates$is_missing_gene_id] <- "missing_gene_identifier"
candidates$pre_dedup_exclusion_reason[candidates$contains_multiple_gene_separator] <- "multiple_gene_ids_in_one_cell"
candidates$pre_dedup_exclusion_reason[
  candidates$pre_dedup_exclusion_reason == "" & !candidates$in_tested_background
] <- "selected_gene_not_in_tested_background"

rank_numeric <- safe_numeric(candidates$selection_rank)
rank_numeric[is.na(rank_numeric)] <- seq_len(nrow(candidates))[is.na(rank_numeric)] + 1000000
candidates$selection_rank_numeric <- rank_numeric

candidate_order <- order(
  candidates$pre_dedup_exclusion_reason != "",
  candidates$selection_rank_numeric,
  candidates$source_row_number,
  candidates$resolved_gene_symbol
)
candidates <- candidates[candidate_order, , drop = FALSE]

candidates$dedupe_key <- candidates$resolved_gene_symbol
candidates$dedupe_key[is.na(candidates$dedupe_key) | candidates$dedupe_key == ""] <- candidates$match_gene_id[
  is.na(candidates$dedupe_key) | candidates$dedupe_key == ""
]

valid_for_dedup <- candidates$pre_dedup_exclusion_reason == ""
candidates$is_duplicate_after_cleaning_or_alias <- FALSE
candidates$is_duplicate_after_cleaning_or_alias[valid_for_dedup] <- duplicated(candidates$dedupe_key[valid_for_dedup]) |
  duplicated(candidates$dedupe_key[valid_for_dedup], fromLast = TRUE)

candidates$kept_after_deduplication <- valid_for_dedup & !duplicated(ifelse(valid_for_dedup, candidates$dedupe_key, paste0("excluded_", seq_len(nrow(candidates)))))

candidates$final_exclusion_reason <- candidates$pre_dedup_exclusion_reason
candidates$final_exclusion_reason[
  candidates$pre_dedup_exclusion_reason == "" & !candidates$kept_after_deduplication
] <- "duplicate_selected_gene_after_cleaning_or_alias_resolution"

selected_final <- candidates[candidates$kept_after_deduplication, , drop = FALSE]
selected_final <- selected_final[order(selected_final$selection_rank_numeric, selected_final$resolved_gene_symbol), , drop = FALSE]
selected_final$selected_gene_order <- seq_len(nrow(selected_final))
selected_final$selected_for_enrichment <- TRUE

selected_final_out <- data.frame(
  selected_gene_order = selected_final$selected_gene_order,
  gene_symbol = selected_final$resolved_gene_symbol,
  original_gene_id = selected_final$original_gene_id,
  clean_gene_id = selected_final$clean_gene_id,
  match_gene_id = selected_final$match_gene_id,
  mapping_status = selected_final$mapping_status,
  mapping_warning = selected_final$mapping_warning,
  alias_applied = selected_final$alias_applied,
  selection_source = selected_final$selection_source,
  selection_rank = selected_final$selection_rank,
  log2_fold_change = selected_final$log2_fold_change,
  adjusted_p_value = selected_final$adjusted_p_value,
  selection_reason = selected_final$selection_reason,
  source_file = selected_final$source_file,
  source_row_number = selected_final$source_row_number,
  species = species,
  gene_id_type = gene_id_type,
  selected_for_enrichment = selected_final$selected_for_enrichment,
  stringsAsFactors = FALSE
)

exclusions <- candidates[!candidates$kept_after_deduplication, , drop = FALSE]

exclusions_out <- data.frame(
  original_gene_id = exclusions$original_gene_id,
  clean_gene_id = exclusions$clean_gene_id,
  match_gene_id = exclusions$match_gene_id,
  resolved_gene_symbol = exclusions$resolved_gene_symbol,
  mapping_status = exclusions$mapping_status,
  mapping_warning = exclusions$mapping_warning,
  alias_applied = exclusions$alias_applied,
  selection_source = exclusions$selection_source,
  selection_rank = exclusions$selection_rank,
  source_file = exclusions$source_file,
  source_row_number = exclusions$source_row_number,
  in_tested_background = exclusions$in_tested_background,
  is_duplicate_after_cleaning_or_alias = exclusions$is_duplicate_after_cleaning_or_alias,
  final_exclusion_reason = exclusions$final_exclusion_reason,
  stringsAsFactors = FALSE
)

alias_audit <- candidates[candidates$alias_applied, c(
  "original_gene_id",
  "clean_gene_id",
  "match_gene_id",
  "resolved_gene_symbol",
  "mapping_status",
  "mapping_warning",
  "source_file",
  "source_row_number"
), drop = FALSE]

background_manifest <- data.frame(
  background_gene_symbol = sort(background_symbols),
  species = species,
  gene_id_type = gene_id_type,
  stringsAsFactors = FALSE
)

write_tsv(candidates, file.path(processed_dir, "selected_gene_list_candidates.tsv"))
write_tsv(selected_final_out, file.path(processed_dir, "selected_gene_list.tsv"))
write_tsv(exclusions_out, file.path(processed_dir, "selected_gene_list_exclusions.tsv"))
write_tsv(alias_audit, file.path(processed_dir, "selected_gene_list_alias_audit.tsv"))
write_tsv(background_manifest, file.path(processed_dir, "selected_gene_background_seen_by_selected_list_node.tsv"))

if (nrow(selected_final_out) == 0) {
  add_issue("ERROR", "no_selected_genes_retained", "", "No selected genes remain after cleaning, alias handling, background filtering, and deduplication.")
}

whitespace_count <- sum(candidates$has_surrounding_whitespace)
alias_count <- sum(candidates$alias_applied)
duplicates_removed <- sum(exclusions_out$final_exclusion_reason == "duplicate_selected_gene_after_cleaning_or_alias_resolution")
outside_background <- sum(exclusions_out$final_exclusion_reason == "selected_gene_not_in_tested_background")
invalid_rows_removed <- sum(exclusions_out$final_exclusion_reason %in% c("missing_gene_identifier", "multiple_gene_ids_in_one_cell"))

if (whitespace_count > 0) {
  add_issue("WARNING", "whitespace_trimmed", "", paste(whitespace_count, "selected-gene rows had surrounding whitespace and were trimmed."))
}
if (alias_count > 0) {
  add_issue("WARNING", "aliases_resolved", "", paste(alias_count, "selected-gene rows were resolved through the alias table."))
}
if (duplicates_removed > 0) {
  add_issue("WARNING", "duplicates_collapsed", "", paste(duplicates_removed, "duplicate selected-gene rows were removed after cleaning or alias resolution."))
}
if (outside_background > 0) {
  add_issue("WARNING", "selected_genes_outside_background_removed", "", paste(outside_background, "selected-gene rows were removed because they are not in the tested background."))
}
if (invalid_rows_removed > 0) {
  add_issue("WARNING", "invalid_selected_gene_rows_removed", "", paste(invalid_rows_removed, "selected-gene rows were removed because identifiers were missing or malformed."))
}

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "selected_gene_list_preparation_issues.csv"), row.names = FALSE)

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
    "candidate_selected_rows",
    "final_selected_genes",
    "excluded_rows",
    "aliases_resolved",
    "duplicates_removed",
    "outside_background_removed",
    "invalid_rows_removed",
    "background_genes_available",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    input_mode,
    species,
    gene_id_type,
    nrow(candidates),
    nrow(selected_final_out),
    nrow(exclusions_out),
    alias_count,
    duplicates_removed,
    outside_background,
    invalid_rows_removed,
    length(background_symbols),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "selected_gene_list_preparation_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "selected_gene_list_preparation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Selected gene list preparation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Selected gene list preparation</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Prepared selected genes</h2>", df_to_html(selected_final_out),
  "<h2>Alias audit</h2>", df_to_html(alias_audit),
  "<h2>Excluded selected-gene rows</h2>", df_to_html(exclusions_out),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "selected_gene_list_preparation_report.html"))

message("Selected gene list preparation complete.")
message("Status: ", status)
message("Candidate selected rows: ", nrow(candidates))
message("Final selected genes: ", nrow(selected_final_out))
message("Aliases resolved: ", alias_count)
message("Excluded rows: ", nrow(exclusions_out))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Selected gene list preparation failed. See data/processed/selected_gene_list_preparation_issues.csv", call. = FALSE)
}