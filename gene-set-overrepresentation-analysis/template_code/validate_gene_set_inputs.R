#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "validate_gene_set_inputs_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

trim <- function(x) trimws(as.character(x))
is_blank <- function(x) is.null(x) || length(x) == 0 || is.na(x[1]) || trim(x[1]) == ""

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

as_int <- function(x, default) {
  y <- suppressWarnings(as.integer(x))
  if (length(y) == 0 || is.na(y)) default else y
}

as_num <- function(x, default) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y)) default else y
}

issues <- list()

add_issue <- function(severity, check_name, file = "", field = "", message = "") {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    file = file,
    field = field,
    message = message,
    stringsAsFactors = FALSE
  )
}

issue_table <- function() {
  if (length(issues) == 0) {
    return(data.frame(
      severity = character(),
      check_name = character(),
      file = character(),
      field = character(),
      message = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, issues)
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

standardize_for_match <- function(x, gene_id_type) {
  y <- trim(x)
  if (tolower(gene_id_type) %in% c("hgnc_symbol", "gene_symbol", "symbol", "approved_symbol")) {
    y <- toupper(y)
  }
  y
}

make_gene_clean_table <- function(df, gene_col, source_label, gene_id_type) {
  raw <- as.character(df[[gene_col]])
  trimmed <- trim(raw)
  match_id <- standardize_for_match(raw, gene_id_type)
  missing <- is.na(raw) | trimmed == ""
  duplicated_clean <- !missing & (duplicated(match_id) | duplicated(match_id, fromLast = TRUE))
  data.frame(
    input_source = source_label,
    row_number = seq_len(nrow(df)),
    original_gene_id = raw,
    clean_gene_id = trimmed,
    match_gene_id = match_id,
    is_missing_gene_id = missing,
    has_surrounding_whitespace = !is.na(raw) & raw != trimmed,
    contains_multiple_gene_separator = !is.na(trimmed) & grepl("[,;|]", trimmed),
    duplicated_after_cleaning = duplicated_clean,
    stringsAsFactors = FALSE
  )
}

validate_required_column <- function(df, col, file_label) {
  if (is.null(df)) return(FALSE)
  if (!(col %in% colnames(df))) {
    add_issue("ERROR", "required_column_present", file_label, col, "Required column is missing.")
    return(FALSE)
  }
  TRUE
}

validate_rule_columns <- function(rule, available_cols, file_label) {
  if (is_blank(rule)) return(invisible(NULL))
  matches <- gregexpr("[A-Za-z_][A-Za-z0-9_\\.]*", rule, perl = TRUE)
  tokens <- unique(regmatches(rule, matches)[[1]])
  reserved <- c(
    "abs", "log", "log2", "log10", "sqrt", "exp", "and", "or", "not",
    "TRUE", "FALSE", "true", "false", "is", "na", "NA", "ifelse",
    "pmax", "pmin", "e"
  )
  unknown <- setdiff(tokens, c(available_cols, reserved))
  if (length(unknown) > 0) {
    add_issue(
      "WARNING",
      "de_selection_rule_columns",
      file_label,
      "DE_SELECTION_RULE",
      paste("Selection rule mentions names not found as DE-result columns:", paste(unknown, collapse = ", "))
    )
  }
}

parse_gmt <- function(path, gene_id_type) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trim(lines))]
  rows <- list()

  if (length(lines) == 0) {
    add_issue("ERROR", "gmt_nonempty", path, "", "GMT file is empty.")
    return(data.frame())
  }

  for (i in seq_along(lines)) {
    parts <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) {
      add_issue("ERROR", "gmt_format", path, paste0("line_", i), "GMT line must contain set name, description, and at least one gene.")
      next
    }

    set_name <- trim(parts[1])
    description <- parts[2]
    members <- trim(parts[-c(1, 2)])
    members <- members[!is.na(members) & members != ""]
    match_members <- unique(standardize_for_match(members, gene_id_type))

    if (set_name == "") {
      add_issue("ERROR", "gmt_set_name", path, paste0("line_", i), "Gene-set name is empty.")
    }
    if (length(match_members) == 0) {
      add_issue("ERROR", "gmt_members", path, set_name, "Gene set has no usable members.")
    }

    rows[[length(rows) + 1]] <- data.frame(
      gene_set_name = set_name,
      description = description,
      raw_member_count = length(members),
      unique_member_count = length(match_members),
      member_ids_for_audit = paste(match_members, collapse = ";"),
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0) return(data.frame())
  out <- do.call(rbind, rows)

  duplicated_sets <- unique(out$gene_set_name[duplicated(out$gene_set_name)])
  if (length(duplicated_sets) > 0) {
    add_issue(
      "WARNING",
      "gmt_duplicate_set_names",
      path,
      "gene_set_name",
      paste("Duplicate gene-set names:", paste(duplicated_sets, collapse = ", "))
    )
  }

  out
}

if (!file.exists("input.json")) {
  add_issue("ERROR", "input_json_present", "input.json", "", "input.json was not found.")
  config <- list()
} else {
  config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)
}

selected_file <- read_input_value(config, "SELECTED_GENES_FILE")
background_file <- read_input_value(config, "BACKGROUND_GENES_FILE")
species <- read_input_value(config, "SPECIES", "Homo sapiens")
gene_id_type <- read_input_value(config, "GENE_ID_TYPE", "hgnc_symbol")
selected_gene_col <- read_input_value(config, "SELECTED_GENE_COLUMN", "gene_symbol")
background_gene_col <- read_input_value(config, "BACKGROUND_GENE_COLUMN", "gene_symbol")
gene_set_source <- tolower(read_input_value(config, "GENE_SET_SOURCE", "custom_gmt"))
custom_gmt <- read_input_value(config, "CUSTOM_GENE_SETS_GMT")
msigdb_collections <- read_input_value(config, "MSIGDB_COLLECTIONS", "")
min_gene_set_size <- as_int(read_input_value(config, "MIN_GENE_SET_SIZE", "5"), 5)
max_gene_set_size <- as_int(read_input_value(config, "MAX_GENE_SET_SIZE", "500"), 500)
multiple_test_method <- read_input_value(config, "MULTIPLE_TEST_METHOD", "BH")
significance_fdr <- as_num(read_input_value(config, "SIGNIFICANCE_FDR", "0.05"), 0.05)
top_terms_to_plot <- as_int(read_input_value(config, "TOP_TERMS_TO_PLOT", "20"), 20)
de_results_file <- read_input_value(config, "DE_RESULTS_FILE")
de_gene_col <- read_input_value(config, "DE_GENE_COLUMN", "gene_symbol")
de_selection_rule <- read_input_value(config, "DE_SELECTION_RULE")
de_background_rule <- read_input_value(config, "DE_BACKGROUND_RULE")

allowed_gene_id_types <- c("hgnc_symbol", "gene_symbol", "symbol", "ensembl_gene_id", "entrez_gene_id")
allowed_sources <- c("custom_gmt", "msigdbr", "gseapy")
allowed_adjust <- c("BH", "BY", "bonferroni", "holm", "hochberg", "hommel", "fdr", "none")

if (!(tolower(gene_id_type) %in% allowed_gene_id_types)) {
  add_issue("ERROR", "gene_id_type_allowed", "", "GENE_ID_TYPE", paste("Unsupported gene ID type:", gene_id_type))
}
if (!(gene_set_source %in% allowed_sources)) {
  add_issue("ERROR", "gene_set_source_allowed", "", "GENE_SET_SOURCE", paste("Unsupported gene-set source:", gene_set_source))
}
if (!(multiple_test_method %in% allowed_adjust)) {
  add_issue("ERROR", "multiple_test_method_allowed", "", "MULTIPLE_TEST_METHOD", paste("Unsupported correction method:", multiple_test_method))
}
if (min_gene_set_size < 1) {
  add_issue("ERROR", "min_gene_set_size_valid", "", "MIN_GENE_SET_SIZE", "Minimum gene-set size must be at least 1.")
}
if (max_gene_set_size < min_gene_set_size) {
  add_issue("ERROR", "max_gene_set_size_valid", "", "MAX_GENE_SET_SIZE", "Maximum gene-set size must be greater than or equal to minimum gene-set size.")
}
if (significance_fdr <= 0 || significance_fdr > 1) {
  add_issue("ERROR", "significance_fdr_valid", "", "SIGNIFICANCE_FDR", "FDR threshold must be greater than 0 and less than or equal to 1.")
}
if (top_terms_to_plot < 1) {
  add_issue("ERROR", "top_terms_to_plot_valid", "", "TOP_TERMS_TO_PLOT", "TOP_TERMS_TO_PLOT must be at least 1.")
}

explicit_mode <- !is_blank(selected_file) || !is_blank(background_file)
de_mode <- !is_blank(de_results_file)

if (!explicit_mode && !de_mode) {
  add_issue("ERROR", "input_mode_present", "", "", "Provide selected/background gene files or a differential-expression result file.")
}
if (explicit_mode && (is_blank(selected_file) || is_blank(background_file))) {
  add_issue("ERROR", "explicit_input_pair_complete", "", "", "Selected-gene and background-gene files must be provided together.")
}

selected_df <- NULL
background_df <- NULL
de_df <- NULL
selected_clean <- NULL
background_clean <- NULL
de_clean <- NULL
gmt_manifest <- data.frame()

if (!is_blank(selected_file)) {
  if (!file.exists(selected_file)) {
    add_issue("ERROR", "selected_file_exists", selected_file, "SELECTED_GENES_FILE", "Selected-gene file does not exist.")
  } else {
    selected_df <- tryCatch(read_table_auto(selected_file), error = function(e) {
      add_issue("ERROR", "selected_file_readable", selected_file, "", conditionMessage(e))
      NULL
    })
    if (!is.null(selected_df) && validate_required_column(selected_df, selected_gene_col, selected_file)) {
      selected_clean <- make_gene_clean_table(selected_df, selected_gene_col, "selected_genes", gene_id_type)
      write_tsv(selected_clean, file.path(processed_dir, "selected_genes_input_clean.tsv"))
    }
  }
}

if (!is_blank(background_file)) {
  if (!file.exists(background_file)) {
    add_issue("ERROR", "background_file_exists", background_file, "BACKGROUND_GENES_FILE", "Background-gene file does not exist.")
  } else {
    background_df <- tryCatch(read_table_auto(background_file), error = function(e) {
      add_issue("ERROR", "background_file_readable", background_file, "", conditionMessage(e))
      NULL
    })
    if (!is.null(background_df) && validate_required_column(background_df, background_gene_col, background_file)) {
      background_clean <- make_gene_clean_table(background_df, background_gene_col, "background_genes", gene_id_type)
      write_tsv(background_clean, file.path(processed_dir, "background_genes_input_clean.tsv"))
    }
  }
}

if (!is.null(selected_clean)) {
  if (any(selected_clean$is_missing_gene_id)) {
    add_issue("WARNING", "selected_missing_gene_ids", selected_file, selected_gene_col, paste(sum(selected_clean$is_missing_gene_id), "selected rows have missing gene IDs."))
  }
  if (any(selected_clean$has_surrounding_whitespace)) {
    add_issue("WARNING", "selected_whitespace", selected_file, selected_gene_col, paste(sum(selected_clean$has_surrounding_whitespace), "selected rows have surrounding whitespace."))
  }
  if (any(selected_clean$duplicated_after_cleaning)) {
    add_issue("WARNING", "selected_duplicates", selected_file, selected_gene_col, paste(sum(selected_clean$duplicated_after_cleaning), "selected rows are duplicated after trimming/case normalization."))
  }
  if (any(selected_clean$contains_multiple_gene_separator)) {
    add_issue("WARNING", "selected_possible_multi_gene_cells", selected_file, selected_gene_col, "Some selected-gene cells contain comma, semicolon, or pipe separators.")
  }
}

if (!is.null(background_clean)) {
  if (any(background_clean$is_missing_gene_id)) {
    add_issue("WARNING", "background_missing_gene_ids", background_file, background_gene_col, paste(sum(background_clean$is_missing_gene_id), "background rows have missing gene IDs."))
  }
  if (any(background_clean$duplicated_after_cleaning)) {
    add_issue("WARNING", "background_duplicates", background_file, background_gene_col, paste(sum(background_clean$duplicated_after_cleaning), "background rows are duplicated after trimming/case normalization."))
  }
}

selected_unique <- character()
background_unique <- character()
selected_in_background <- character()
selected_not_background <- character()

if (!is.null(selected_clean)) {
  selected_unique <- unique(selected_clean$match_gene_id[!selected_clean$is_missing_gene_id & !selected_clean$contains_multiple_gene_separator])
}
if (!is.null(background_clean)) {
  background_unique <- unique(background_clean$match_gene_id[!background_clean$is_missing_gene_id & !background_clean$contains_multiple_gene_separator])
}
if (length(selected_unique) > 0 && length(background_unique) > 0) {
  selected_in_background <- intersect(selected_unique, background_unique)
  selected_not_background <- setdiff(selected_unique, background_unique)

  if (length(selected_in_background) == 0) {
    add_issue("ERROR", "selected_background_overlap", selected_file, selected_gene_col, "No selected genes overlap the background after trimming/case normalization.")
  }
  if (length(selected_not_background) > 0) {
    add_issue(
      "WARNING",
      "selected_genes_outside_background",
      selected_file,
      selected_gene_col,
      paste("Selected genes outside background:", paste(head(selected_not_background, 20), collapse = ", "))
    )
  }
}

if (de_mode) {
  if (!file.exists(de_results_file)) {
    add_issue("ERROR", "de_file_exists", de_results_file, "DE_RESULTS_FILE", "Differential-expression result file does not exist.")
  } else {
    de_df <- tryCatch(read_table_auto(de_results_file), error = function(e) {
      add_issue("ERROR", "de_file_readable", de_results_file, "", conditionMessage(e))
      NULL
    })
    if (!is.null(de_df) && validate_required_column(de_df, de_gene_col, de_results_file)) {
      de_clean <- make_gene_clean_table(de_df, de_gene_col, "de_results", gene_id_type)
      write_tsv(de_clean, file.path(processed_dir, "de_results_input_clean.tsv"))
      validate_rule_columns(de_selection_rule, colnames(de_df), de_results_file)
    }
    if (is_blank(de_selection_rule)) {
      add_issue("WARNING", "de_selection_rule_present", de_results_file, "DE_SELECTION_RULE", "DE result file was provided but no selection rule was specified.")
    }
    if (is_blank(de_background_rule)) {
      add_issue("WARNING", "de_background_rule_present", de_results_file, "DE_BACKGROUND_RULE", "DE result file was provided but no background rule was specified.")
    }
  }
}

if (gene_set_source == "custom_gmt") {
  if (is_blank(custom_gmt)) {
    add_issue("ERROR", "custom_gmt_present", "", "CUSTOM_GENE_SETS_GMT", "CUSTOM_GENE_SETS_GMT is required when GENE_SET_SOURCE is custom_gmt.")
  } else if (!file.exists(custom_gmt)) {
    add_issue("ERROR", "custom_gmt_exists", custom_gmt, "CUSTOM_GENE_SETS_GMT", "Custom GMT file does not exist.")
  } else {
    gmt_manifest <- parse_gmt(custom_gmt, gene_id_type)
    if (nrow(gmt_manifest) > 0) {
      gmt_manifest$passes_size_filter <- gmt_manifest$unique_member_count >= min_gene_set_size &
        gmt_manifest$unique_member_count <= max_gene_set_size

      if (length(background_unique) > 0) {
        overlap_counts <- vapply(strsplit(gmt_manifest$member_ids_for_audit, ";", fixed = TRUE), function(members) {
          length(intersect(members, background_unique))
        }, integer(1))
        gmt_manifest$background_overlap_count <- overlap_counts
        gmt_manifest$passes_background_size_filter <- overlap_counts >= min_gene_set_size &
          overlap_counts <= max_gene_set_size
      } else {
        gmt_manifest$background_overlap_count <- NA_integer_
        gmt_manifest$passes_background_size_filter <- NA
      }

      write_tsv(gmt_manifest, file.path(processed_dir, "gene_set_collection_manifest.tsv"))

      if (!any(gmt_manifest$passes_size_filter)) {
        add_issue("ERROR", "gmt_size_filters", custom_gmt, "", "No gene sets pass the configured raw size filters.")
      } else if (any(!gmt_manifest$passes_size_filter)) {
        add_issue("WARNING", "gmt_size_filters", custom_gmt, "", paste(sum(!gmt_manifest$passes_size_filter), "gene sets do not pass raw size filters."))
      }

      if (length(background_unique) > 0 && !any(gmt_manifest$passes_background_size_filter, na.rm = TRUE)) {
        add_issue("ERROR", "gmt_background_overlap_filters", custom_gmt, "", "No gene sets pass size filters after overlap with the tested background.")
      }
    }
  }
} else {
  if (is_blank(msigdb_collections)) {
    add_issue("WARNING", "msigdb_collections_present", "", "MSIGDB_COLLECTIONS", "External gene-set source selected but no collection names were provided.")
  }
}

parameters <- data.frame(
  parameter = c(
    "SELECTED_GENES_FILE", "BACKGROUND_GENES_FILE", "SPECIES", "GENE_ID_TYPE",
    "SELECTED_GENE_COLUMN", "BACKGROUND_GENE_COLUMN", "GENE_SET_SOURCE",
    "CUSTOM_GENE_SETS_GMT", "MSIGDB_COLLECTIONS", "MIN_GENE_SET_SIZE",
    "MAX_GENE_SET_SIZE", "MULTIPLE_TEST_METHOD", "SIGNIFICANCE_FDR",
    "TOP_TERMS_TO_PLOT", "DE_RESULTS_FILE", "DE_GENE_COLUMN",
    "DE_SELECTION_RULE", "DE_BACKGROUND_RULE"
  ),
  value = c(
    selected_file, background_file, species, gene_id_type,
    selected_gene_col, background_gene_col, gene_set_source,
    custom_gmt, msigdb_collections, min_gene_set_size,
    max_gene_set_size, multiple_test_method, significance_fdr,
    top_terms_to_plot, de_results_file, de_gene_col,
    de_selection_rule, de_background_rule
  ),
  stringsAsFactors = FALSE
)
write_tsv(parameters, file.path(processed_dir, "input_parameter_validation.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "gene_set_input_validation_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status", "node_version", "input_mode", "selected_rows", "selected_unique_clean_genes",
    "background_rows", "background_unique_clean_genes", "selected_genes_in_background",
    "selected_genes_outside_background", "de_rows", "gene_sets_loaded",
    "gene_sets_passing_size_filter", "warnings", "errors"
  ),
  value = c(
    status,
    node_version,
    if (explicit_mode && de_mode) "explicit_gene_lists_with_de_results_available" else if (explicit_mode) "explicit_gene_lists" else "de_results",
    if (is.null(selected_clean)) 0 else nrow(selected_clean),
    length(selected_unique),
    if (is.null(background_clean)) 0 else nrow(background_clean),
    length(background_unique),
    length(selected_in_background),
    length(selected_not_background),
    if (is.null(de_df)) 0 else nrow(de_df),
    if (nrow(gmt_manifest) == 0) 0 else nrow(gmt_manifest),
    if (nrow(gmt_manifest) == 0 || !("passes_size_filter" %in% colnames(gmt_manifest))) 0 else sum(gmt_manifest$passes_size_filter),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(processed_dir, "gene_set_input_validation_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "gene_set_input_validation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

df_to_html <- function(df) {
  if (nrow(df) == 0) return("<p>No issues detected.</p>")
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table><thead>", header, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Gene-set input validation</title>",
  "<style>body{font-family:Arial,sans-serif;margin:28px;line-height:1.4}table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top}th{background:#f3f4f6}code{background:#f3f4f6;padding:1px 4px}</style>",
  "</head><body>",
  "<h1>Gene-set input validation</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)
writeLines(html, file.path(outputs_dir, "gene_set_input_validation_report.html"))

message("Gene-set input validation complete.")
message("Status: ", status)
message("Selected rows: ", if (is.null(selected_clean)) 0 else nrow(selected_clean))
message("Background rows: ", if (is.null(background_clean)) 0 else nrow(background_clean))
message("Gene sets loaded: ", if (nrow(gmt_manifest) == 0) 0 else nrow(gmt_manifest))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Gene-set input validation failed. See data/processed/gene_set_input_validation_issues.csv", call. = FALSE)
}