#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The jsonlite package is required.", call. = FALSE)
}

node_version <- "validate_query_compound_input_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

as_number <- function(x, default = NA_real_) {
  out <- suppressWarnings(as.numeric(clean(x)))
  out[is.na(out)] <- default
  out
}

as_integer_value <- function(x, default = NA_integer_) {
  out <- suppressWarnings(as.integer(as_number(x)))
  ifelse(is.na(out), default, out)
}

as_bool <- function(x, default = FALSE) {
  x <- tolower(clean(x))
  out <- x %in% c("true", "t", "yes", "y", "1")
  out[is_blank(x)] <- default
  out
}

path_value <- function(x) {
  if (is.null(x)) {
    return("")
  }
  if (is.list(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) {
        return(path_value(x[[key]]))
      }
    }
    return("")
  }
  gsub("\\\\", "/", clean(x))
}

read_input_value <- function(config, key, default = "") {
  value <- path_value(config[[key]])
  if (is_blank(value)) default else value
}

read_tsv <- function(path) {
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

issue_rows <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issue_rows <<- rbind(
    issue_rows,
    data.frame(
      severity = severity,
      check_name = check_name,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

load_parameters <- function(path) {
  if (!file.exists(path)) {
    return(list())
  }

  rows <- read_tsv(path)
  if (!all(c("parameter", "value") %in% colnames(rows))) {
    return(list())
  }

  out <- as.list(clean(rows$value))
  names(out) <- clean(rows$parameter)
  out[names(out) != ""]
}

get_setting <- function(config, params, key, default = "") {
  from_input <- read_input_value(config, key, "")
  if (!is_blank(from_input)) {
    return(from_input)
  }

  if (!is.null(params[[key]]) && !is_blank(params[[key]])) {
    return(clean(params[[key]]))
  }

  default
}

validate_threshold <- function(name, value, min_value = 0, max_value = 1) {
  numeric <- as_number(value)
  if (is.na(numeric)) {
    add_issue("ERROR", paste0(tolower(name), "_numeric"), name, paste(name, "must be numeric."))
    return(NA_real_)
  }

  if (numeric < min_value || numeric > max_value) {
    add_issue(
      "ERROR",
      paste0(tolower(name), "_range"),
      name,
      paste(name, "must be between", min_value, "and", max_value)
    )
  }

  numeric
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

parameter_file <- read_input_value(config, "ANALOG_SEARCH_PARAMETERS_FILE", "input/analog_search_parameters.tsv")
params <- load_parameters(parameter_file)

query_file <- get_setting(config, params, "QUERY_COMPOUND_FILE", "input/query_compound.tsv")
query_id_col <- get_setting(config, params, "QUERY_ID_COLUMN", "query_id")
query_name_col <- get_setting(config, params, "QUERY_NAME_COLUMN", "query_name")
query_input_type_col <- get_setting(config, params, "QUERY_INPUT_TYPE_COLUMN", "query_input_type")
query_value_col <- get_setting(config, params, "QUERY_VALUE_COLUMN", "query_value")
query_smiles_col <- get_setting(config, params, "QUERY_SMILES_COLUMN", "query_smiles")
pubchem_cid_col <- get_setting(config, params, "PUBCHEM_CID_COLUMN", "pubchem_cid")
chembl_id_col <- get_setting(config, params, "CHEMBL_ID_COLUMN", "chembl_id")

bioactivity_filters_file <- get_setting(config, params, "BIOACTIVITY_FILTERS_FILE", "input/bioactivity_retrieval_filters.tsv")
ranking_rules_file <- get_setting(config, params, "ANALOG_RANKING_RULES_FILE", "input/analog_ranking_rules.tsv")

similarity_threshold <- validate_threshold(
  "SIMILARITY_THRESHOLD",
  get_setting(config, params, "SIMILARITY_THRESHOLD", "0.70")
)
local_similarity_threshold <- validate_threshold(
  "LOCAL_RDKIT_SIMILARITY_THRESHOLD",
  get_setting(config, params, "LOCAL_RDKIT_SIMILARITY_THRESHOLD", "0.55")
)

max_analogs_per_source <- as_integer_value(get_setting(config, params, "MAX_ANALOGS_PER_SOURCE", "100"))
max_total_candidates <- as_integer_value(get_setting(config, params, "MAX_TOTAL_ANALOG_CANDIDATES", "250"))
fingerprint_method <- tolower(get_setting(config, params, "FINGERPRINT_METHOD", "morgan"))
fingerprint_radius <- as_integer_value(get_setting(config, params, "FINGERPRINT_RADIUS", "2"))
fingerprint_n_bits <- as_integer_value(get_setting(config, params, "FINGERPRINT_N_BITS", "2048"))
fingerprint_use_chirality <- as_bool(get_setting(config, params, "FINGERPRINT_USE_CHIRALITY", "TRUE"), TRUE)

if (!file.exists(query_file)) {
  add_issue("ERROR", "query_file_available", query_file, "Query compound file is missing.")
}
if (!file.exists(parameter_file)) {
  add_issue("ERROR", "parameter_file_available", parameter_file, "Analog search parameter file is missing.")
}
if (!file.exists(bioactivity_filters_file)) {
  add_issue("ERROR", "bioactivity_filters_file_available", bioactivity_filters_file, "Bioactivity filter file is missing.")
}
if (!file.exists(ranking_rules_file)) {
  add_issue("ERROR", "ranking_rules_file_available", ranking_rules_file, "Analog ranking-rule file is missing.")
}

if (!is.na(max_analogs_per_source) && max_analogs_per_source <= 0) {
  add_issue("ERROR", "max_analogs_per_source_positive", "MAX_ANALOGS_PER_SOURCE", "Must be greater than zero.")
}
if (!is.na(max_total_candidates) && max_total_candidates <= 0) {
  add_issue("ERROR", "max_total_candidates_positive", "MAX_TOTAL_ANALOG_CANDIDATES", "Must be greater than zero.")
}
if (!is.na(max_analogs_per_source) && !is.na(max_total_candidates) && max_total_candidates < max_analogs_per_source) {
  add_issue("WARNING", "candidate_cap_smaller_than_source_cap", "MAX_TOTAL_ANALOG_CANDIDATES", "Total candidate cap is smaller than per-source cap.")
}

if (!fingerprint_method %in% c("morgan", "ecfp")) {
  add_issue("ERROR", "fingerprint_method_supported", "FINGERPRINT_METHOD", "Only morgan/ecfp is supported.")
}
if (is.na(fingerprint_radius) || fingerprint_radius < 1) {
  add_issue("ERROR", "fingerprint_radius_valid", "FINGERPRINT_RADIUS", "Must be an integer >= 1.")
}
if (is.na(fingerprint_n_bits) || fingerprint_n_bits < 128) {
  add_issue("ERROR", "fingerprint_n_bits_valid", "FINGERPRINT_N_BITS", "Must be an integer >= 128.")
}

query_df <- data.frame()
if (file.exists(query_file)) {
  query_df <- read_tsv(query_file)

  if (nrow(query_df) != 1) {
    add_issue("ERROR", "one_query_row", query_file, paste("Expected exactly one query row; observed", nrow(query_df)))
  }

  required_query_cols <- c(query_id_col, query_name_col, query_input_type_col, query_value_col)
  missing_query_cols <- setdiff(required_query_cols, colnames(query_df))
  if (length(missing_query_cols) > 0) {
    add_issue(
      "ERROR",
      "query_required_columns",
      query_file,
      paste("Missing columns:", paste(missing_query_cols, collapse = ", "))
    )
  }

  optional_identifier_cols <- intersect(c(query_smiles_col, pubchem_cid_col, chembl_id_col), colnames(query_df))

  if (nrow(query_df) >= 1 && length(missing_query_cols) == 0) {
    query_type <- tolower(clean(query_df[[query_input_type_col]][1]))
    query_value <- clean(query_df[[query_value_col]][1])

    if (!query_type %in% c("smiles", "pubchem_cid", "chembl_id")) {
      add_issue("ERROR", "query_input_type_supported", query_type, "Allowed values are smiles, pubchem_cid, and chembl_id.")
    }

    if (is_blank(query_value)) {
      add_issue("ERROR", "query_value_present", query_value_col, "Primary query value is missing.")
    }

    identifiers_present <- FALSE

    if (!is_blank(query_value)) {
      identifiers_present <- TRUE
    }

    for (col in optional_identifier_cols) {
      if (!is_blank(query_df[[col]][1])) {
        identifiers_present <- TRUE
      }
    }

    if (!identifiers_present) {
      add_issue("ERROR", "query_identifier_present", query_file, "At least one usable SMILES, PubChem CID, or ChEMBL ID must be present.")
    }

    if (query_type == "pubchem_cid" && !grepl("^[0-9]+$", query_value)) {
      add_issue("ERROR", "pubchem_cid_format", query_value, "PubChem CID must be numeric.")
    }

    if (query_type == "chembl_id" && !grepl("^CHEMBL[0-9]+$", toupper(query_value))) {
      add_issue("ERROR", "chembl_id_format", query_value, "ChEMBL ID should look like CHEMBL123.")
    }
  }
}

bioactivity_df <- data.frame()
if (file.exists(bioactivity_filters_file)) {
  bioactivity_df <- read_tsv(bioactivity_filters_file)
  required_cols <- c("filter_name", "field", "operator", "value", "required")
  missing_cols <- setdiff(required_cols, colnames(bioactivity_df))
  if (length(missing_cols) > 0) {
    add_issue(
      "ERROR",
      "bioactivity_filter_columns",
      bioactivity_filters_file,
      paste("Missing columns:", paste(missing_cols, collapse = ", "))
    )
  }
}

ranking_df <- data.frame()
if (file.exists(ranking_rules_file)) {
  ranking_df <- read_tsv(ranking_rules_file)
  required_cols <- c("rule_name", "field", "direction", "weight", "required")
  missing_cols <- setdiff(required_cols, colnames(ranking_df))
  if (length(missing_cols) > 0) {
    add_issue(
      "ERROR",
      "ranking_rule_columns",
      ranking_rules_file,
      paste("Missing columns:", paste(missing_cols, collapse = ", "))
    )
  }

  if (nrow(ranking_df) > 0 && all(c("weight", "direction") %in% colnames(ranking_df))) {
    weights <- as_number(ranking_df$weight)
    if (any(is.na(weights))) {
      add_issue("ERROR", "ranking_rule_weights_numeric", ranking_rules_file, "All ranking-rule weights must be numeric.")
    } else {
      total_weight <- sum(weights)
      if (abs(total_weight - 1) > 0.0001) {
        add_issue("WARNING", "ranking_rule_weight_sum", ranking_rules_file, paste("Ranking-rule weights sum to", total_weight, "not 1."))
      }
    }

    bad_direction <- !tolower(clean(ranking_df$direction)) %in% c("ascending", "descending")
    if (any(bad_direction)) {
      add_issue("ERROR", "ranking_rule_direction_valid", ranking_rules_file, "Direction must be ascending or descending.")
    }
  }
}

effective_params <- data.frame(
  parameter = c(
    "QUERY_COMPOUND_FILE",
    "QUERY_ID_COLUMN",
    "QUERY_NAME_COLUMN",
    "QUERY_INPUT_TYPE_COLUMN",
    "QUERY_VALUE_COLUMN",
    "QUERY_SMILES_COLUMN",
    "PUBCHEM_CID_COLUMN",
    "CHEMBL_ID_COLUMN",
    "ANALOG_SEARCH_PARAMETERS_FILE",
    "BIOACTIVITY_FILTERS_FILE",
    "ANALOG_RANKING_RULES_FILE",
    "SIMILARITY_THRESHOLD",
    "LOCAL_RDKIT_SIMILARITY_THRESHOLD",
    "MAX_ANALOGS_PER_SOURCE",
    "MAX_TOTAL_ANALOG_CANDIDATES",
    "FINGERPRINT_METHOD",
    "FINGERPRINT_RADIUS",
    "FINGERPRINT_N_BITS",
    "FINGERPRINT_USE_CHIRALITY"
  ),
  value = c(
    query_file,
    query_id_col,
    query_name_col,
    query_input_type_col,
    query_value_col,
    query_smiles_col,
    pubchem_cid_col,
    chembl_id_col,
    parameter_file,
    bioactivity_filters_file,
    ranking_rules_file,
    similarity_threshold,
    local_similarity_threshold,
    max_analogs_per_source,
    max_total_candidates,
    fingerprint_method,
    fingerprint_radius,
    fingerprint_n_bits,
    toupper(as.character(fingerprint_use_chirality))
  ),
  stringsAsFactors = FALSE
)

if (nrow(query_df) > 0) {
  query_df$query_id_normalized <- clean(query_df[[query_id_col]])
  query_df$query_name_normalized <- clean(query_df[[query_name_col]])
  query_df$query_input_type_normalized <- tolower(clean(query_df[[query_input_type_col]]))
  query_df$query_value_normalized <- clean(query_df[[query_value_col]])
}

write_tsv(query_df, file.path(processed_dir, "query_compound_input.tsv"))
write_tsv(effective_params, file.path(processed_dir, "analog_discovery_effective_parameters.tsv"))
write_tsv(bioactivity_df, file.path(processed_dir, "bioactivity_filters_validated.tsv"))
write_tsv(ranking_df, file.path(processed_dir, "analog_ranking_rules_validated.tsv"))
write_tsv(issue_rows, file.path(processed_dir, "query_compound_input_validation_issues.csv"))

error_count <- sum(issue_rows$severity == "ERROR")
warning_count <- sum(issue_rows$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "query_rows",
    "query_input_type",
    "query_name",
    "similarity_threshold",
    "local_rdkit_similarity_threshold",
    "max_analogs_per_source",
    "max_total_analog_candidates",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "fingerprint_use_chirality",
    "bioactivity_filter_rows",
    "ranking_rule_rows",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(query_df),
    ifelse(nrow(query_df) > 0 && query_input_type_col %in% colnames(query_df), tolower(clean(query_df[[query_input_type_col]][1])), ""),
    ifelse(nrow(query_df) > 0 && query_name_col %in% colnames(query_df), clean(query_df[[query_name_col]][1]), ""),
    similarity_threshold,
    local_similarity_threshold,
    max_analogs_per_source,
    max_total_candidates,
    fingerprint_method,
    fingerprint_radius,
    fingerprint_n_bits,
    toupper(as.character(fingerprint_use_chirality)),
    nrow(bioactivity_df),
    nrow(ranking_df),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "query_compound_input_validation_summary.tsv"))

jsonlite::write_json(
  list(
    status = status,
    node_version = node_version,
    query_rows = nrow(query_df),
    query_input_type = ifelse(nrow(query_df) > 0 && query_input_type_col %in% colnames(query_df), tolower(clean(query_df[[query_input_type_col]][1])), ""),
    query_name = ifelse(nrow(query_df) > 0 && query_name_col %in% colnames(query_df), clean(query_df[[query_name_col]][1]), ""),
    similarity_threshold = similarity_threshold,
    local_rdkit_similarity_threshold = local_similarity_threshold,
    max_analogs_per_source = max_analogs_per_source,
    max_total_analog_candidates = max_total_candidates,
    fingerprint_method = fingerprint_method,
    fingerprint_radius = fingerprint_radius,
    fingerprint_n_bits = fingerprint_n_bits,
    fingerprint_use_chirality = fingerprint_use_chirality,
    bioactivity_filter_rows = nrow(bioactivity_df),
    ranking_rule_rows = nrow(ranking_df),
    warnings = warning_count,
    errors = error_count
  ),
  path = file.path(processed_dir, "query_compound_input_validation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Query compound input validation</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Query compound input validation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Query compound</h2>\n",
  table_html(query_df),
  "<h2>Effective parameters</h2>\n",
  table_html(effective_params),
  "<h2>Issues</h2>\n",
  table_html(issue_rows),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "query_compound_input_validation_report.html"))

message("Query compound input validation complete.")
message("Status: ", status)
message("Query rows: ", nrow(query_df))
message("Query compound: ", ifelse(nrow(query_df) > 0 && query_name_col %in% colnames(query_df), clean(query_df[[query_name_col]][1]), ""))
message("Similarity threshold: ", similarity_threshold)
message("Local RDKit similarity threshold: ", local_similarity_threshold)
message("Bioactivity filter rows: ", nrow(bioactivity_df))
message("Ranking rule rows: ", nrow(ranking_df))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Query compound input validation failed. See data/processed/query_compound_input_validation_issues.csv", call. = FALSE)
}