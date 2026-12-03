#!/usr/bin/env Rscript
# language: R

node_version <- "validate_target_to_compound_inputs_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = as.character(severity),
      check_name = as.character(check_name),
      item = as.character(item),
      message = as.character(message),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("^\ufeff", "", x)
  trimws(x)
}

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

as_num <- function(x) {
  suppressWarnings(as.numeric(clean(x)))
}

normalize_bool <- function(x, default = "FALSE") {
  value <- tolower(clean(x))
  if (value %in% c("true", "t", "yes", "y", "1")) {
    return("TRUE")
  }
  if (value %in% c("false", "f", "no", "n", "0")) {
    return("FALSE")
  }
  default
}

split_values <- function(x) {
  value <- clean(x)
  if (is_blank(value)) {
    return(character())
  }
  value <- gsub("[;,|]", "\n", value)
  trimws(unlist(strsplit(value, "\n", fixed = TRUE)))
}

read_input_value <- function(key, default) {
  input_path <- "input.json"
  if (!file.exists(input_path) || !requireNamespace("jsonlite", quietly = TRUE)) {
    return(default)
  }

  inputs <- jsonlite::fromJSON(input_path, simplifyVector = FALSE)
  value <- inputs[[key]]

  if (is.null(value)) {
    return(default)
  }

  if (is.list(value)) {
    for (nested_key in c("value", "path", "input", "default")) {
      if (!is.null(value[[nested_key]])) {
        return(clean(value[[nested_key]]))
      }
    }
    return(default)
  }

  clean(value)
}

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  df <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(df) <- clean(colnames(df))
  for (col in colnames(df)) {
    df[[col]] <- clean(df[[col]])
  }

  df
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, file = path, row.names = FALSE, na = "")
}

write_json_simple <- function(obj, path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(obj, path = path, pretty = TRUE, auto_unbox = TRUE, null = "null")
  } else {
    writeLines("{\"jsonlite_available\":false}", path)
  }
}

file_md5 <- function(path) {
  if (!file.exists(path)) {
    return("")
  }
  unname(tools::md5sum(path))
}

file_size <- function(path) {
  if (!file.exists(path)) {
    return("")
  }
  as.character(file.info(path)$size)
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

require_columns <- function(df, required_cols, label) {
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    add_issue(
      "ERROR",
      "required_columns_available",
      label,
      paste("Missing columns:", paste(missing_cols, collapse = "; "))
    )
  }
}

target_query_path <- read_input_value("TARGET_QUERY_FILE", "input/target_query.tsv")
activity_filters_path <- read_input_value("ACTIVITY_FILTERS_FILE", "input/activity_filters.tsv")
mechanism_terms_path <- read_input_value("MECHANISM_TERMS_FILE", "input/mechanism_terms.tsv")
selectivity_settings_path <- read_input_value("SELECTIVITY_SETTINGS_FILE", "input/selectivity_settings.tsv")
ranking_rules_path <- read_input_value("RANKING_RULES_FILE", "input/ranking_rules.tsv")
report_settings_path <- read_input_value("REPORT_SETTINGS_FILE", "input/report_settings.tsv")

input_files <- data.frame(
  input_name = c(
    "TARGET_QUERY_FILE",
    "ACTIVITY_FILTERS_FILE",
    "MECHANISM_TERMS_FILE",
    "SELECTIVITY_SETTINGS_FILE",
    "RANKING_RULES_FILE",
    "REPORT_SETTINGS_FILE"
  ),
  path = c(
    target_query_path,
    activity_filters_path,
    mechanism_terms_path,
    selectivity_settings_path,
    ranking_rules_path,
    report_settings_path
  ),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(input_files))) {
  if (!file.exists(input_files$path[i])) {
    add_issue("ERROR", "input_file_available", input_files$input_name[i], paste("Missing:", input_files$path[i]))
  }
}

target_query <- read_tsv(target_query_path)
activity_filters <- read_tsv(activity_filters_path)
mechanism_terms <- read_tsv(mechanism_terms_path)
selectivity_settings <- read_tsv(selectivity_settings_path)
ranking_rules <- read_tsv(ranking_rules_path)
report_settings <- read_tsv(report_settings_path)

require_columns(
  target_query,
  c(
    "query_id",
    "target_identifier",
    "identifier_type",
    "species",
    "desired_mechanism",
    "desired_action_type",
    "therapeutic_context",
    "require_mechanism_match",
    "max_compounds",
    "notes"
  ),
  "target_query"
)

require_columns(
  activity_filters,
  c("filter_name", "field", "operator", "value", "required", "description"),
  "activity_filters"
)

require_columns(
  mechanism_terms,
  c(
    "desired_mechanism",
    "preferred_action_terms",
    "compatible_action_terms",
    "cautionary_action_terms",
    "excluded_action_terms",
    "description"
  ),
  "mechanism_terms"
)

require_columns(
  selectivity_settings,
  c("setting", "value", "description"),
  "selectivity_settings"
)

require_columns(
  ranking_rules,
  c("component", "weight", "direction", "primary_field", "good_value", "bad_value", "description"),
  "ranking_rules"
)

require_columns(
  report_settings,
  c("setting", "value", "description"),
  "report_settings"
)

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "target_to_compound_input_validation_issues.csv"))
  stop("Target-to-compound input validation failed before row-level checks.", call. = FALSE)
}

if (nrow(target_query) == 0) {
  add_issue("ERROR", "target_query_nonempty", target_query_path, "The target query file has no rows.")
}

if (nrow(target_query) > 1) {
  add_issue("ERROR", "single_target_query", target_query_path, paste("This first version expects exactly one target row; observed", nrow(target_query)))
}

valid_identifier_types <- c(
  "gene_symbol",
  "hgnc_symbol",
  "uniprot",
  "uniprot_accession",
  "chembl_target_id",
  "target_chembl_id",
  "ensembl_gene_id"
)

if (nrow(target_query) > 0) {
  if (any(is_blank(target_query$target_identifier))) {
    add_issue("ERROR", "target_identifier_present", "target_query", "target_identifier must not be blank.")
  }

  if (any(is_blank(target_query$species))) {
    add_issue("ERROR", "species_present", "target_query", "species must not be blank.")
  }

  invalid_identifier_type <- target_query$identifier_type[!tolower(target_query$identifier_type) %in% valid_identifier_types]
  if (length(invalid_identifier_type) > 0) {
    add_issue(
      "ERROR",
      "identifier_type_valid",
      "target_query",
      paste("Invalid identifier_type:", paste(unique(invalid_identifier_type), collapse = "; "))
    )
  }

  target_query$identifier_type <- tolower(target_query$identifier_type)
  target_query$require_mechanism_match <- vapply(target_query$require_mechanism_match, normalize_bool, character(1))

  max_compounds <- as_num(target_query$max_compounds)
  if (any(is.na(max_compounds) | max_compounds <= 0)) {
    add_issue("ERROR", "max_compounds_positive", "target_query", "max_compounds must be a positive number.")
  }

  if (any(is_blank(target_query$desired_mechanism))) {
    add_issue("WARNING", "desired_mechanism_present", "target_query", "desired_mechanism is blank; mechanism-specific ranking will be limited.")
  }
}

activity_filters$required <- vapply(activity_filters$required, normalize_bool, character(1))

valid_filter_operators <- c("in", ">=", "<=", ">", "<", "=", "==", "contains")
invalid_filter_operators <- activity_filters$operator[!activity_filters$operator %in% valid_filter_operators]
if (length(invalid_filter_operators) > 0) {
  add_issue(
    "ERROR",
    "activity_filter_operator_valid",
    "activity_filters",
    paste("Invalid operators:", paste(unique(invalid_filter_operators), collapse = "; "))
  )
}

if (any(is_blank(activity_filters$field)) || any(is_blank(activity_filters$filter_name))) {
  add_issue("ERROR", "activity_filter_names_present", "activity_filters", "filter_name and field must not be blank.")
}

if (any(duplicated(activity_filters$filter_name))) {
  add_issue("WARNING", "activity_filter_names_unique", "activity_filters", "Duplicate filter_name values were found.")
}

mechanism_terms$desired_mechanism <- tolower(mechanism_terms$desired_mechanism)
if (any(is_blank(mechanism_terms$desired_mechanism))) {
  add_issue("ERROR", "mechanism_names_present", "mechanism_terms", "desired_mechanism must not be blank.")
}

if (any(duplicated(mechanism_terms$desired_mechanism))) {
  add_issue("ERROR", "mechanism_names_unique", "mechanism_terms", "Each desired_mechanism must appear once.")
}

if (nrow(target_query) > 0 && !is_blank(target_query$desired_mechanism[1])) {
  requested_mechanism <- tolower(clean(target_query$desired_mechanism[1]))
  if (!requested_mechanism %in% mechanism_terms$desired_mechanism) {
    add_issue(
      "WARNING",
      "requested_mechanism_has_vocabulary",
      requested_mechanism,
      "The requested mechanism is not present in mechanism_terms.tsv; mechanism matching will be weaker."
    )
  }
}

required_selectivity_settings <- c(
  "selectivity_potent_offtarget_nM",
  "selectivity_fold_margin",
  "unknown_selectivity_label",
  "max_offtarget_rows_per_compound"
)

missing_selectivity_settings <- setdiff(required_selectivity_settings, selectivity_settings$setting)
if (length(missing_selectivity_settings) > 0) {
  add_issue(
    "ERROR",
    "selectivity_settings_required_keys",
    "selectivity_settings",
    paste("Missing settings:", paste(missing_selectivity_settings, collapse = "; "))
  )
}

selectivity_lookup <- setNames(selectivity_settings$value, selectivity_settings$setting)

if ("selectivity_potent_offtarget_nM" %in% names(selectivity_lookup)) {
  value <- as_num(selectivity_lookup[["selectivity_potent_offtarget_nM"]])
  if (is.na(value) || value <= 0) {
    add_issue("ERROR", "selectivity_potent_offtarget_numeric", "selectivity_settings", "selectivity_potent_offtarget_nM must be positive.")
  }
}

if ("selectivity_fold_margin" %in% names(selectivity_lookup)) {
  value <- as_num(selectivity_lookup[["selectivity_fold_margin"]])
  if (is.na(value) || value <= 1) {
    add_issue("ERROR", "selectivity_fold_margin_numeric", "selectivity_settings", "selectivity_fold_margin must be greater than 1.")
  }
}

if ("unknown_selectivity_label" %in% names(selectivity_lookup)) {
  if (clean(selectivity_lookup[["unknown_selectivity_label"]]) != "unknown_selectivity") {
    add_issue("WARNING", "unknown_selectivity_label_standard", "selectivity_settings", "Recommended label is exactly unknown_selectivity.")
  }
}

if ("max_offtarget_rows_per_compound" %in% names(selectivity_lookup)) {
  value <- as_num(selectivity_lookup[["max_offtarget_rows_per_compound"]])
  if (is.na(value) || value <= 0) {
    add_issue("ERROR", "max_offtarget_rows_numeric", "selectivity_settings", "max_offtarget_rows_per_compound must be positive.")
  }
}

ranking_rules$weight_numeric <- as_num(ranking_rules$weight)

if (any(is.na(ranking_rules$weight_numeric) | ranking_rules$weight_numeric < 0)) {
  add_issue("ERROR", "ranking_rule_weights_valid", "ranking_rules", "All ranking-rule weights must be numeric and non-negative.")
}

weight_sum <- sum(ranking_rules$weight_numeric, na.rm = TRUE)
if (!is.na(weight_sum) && abs(weight_sum - 1) > 0.001) {
  add_issue(
    "WARNING",
    "ranking_rule_weights_sum_to_one",
    "ranking_rules",
    paste("Ranking weights sum to", round(weight_sum, 6), "instead of 1.0.")
  )
}

if (any(is_blank(ranking_rules$component)) || any(is_blank(ranking_rules$primary_field))) {
  add_issue("ERROR", "ranking_rule_fields_present", "ranking_rules", "component and primary_field must not be blank.")
}

if (any(duplicated(ranking_rules$component))) {
  add_issue("ERROR", "ranking_rule_components_unique", "ranking_rules", "Each ranking component must appear once.")
}

valid_directions <- c(
  "higher_is_better",
  "lower_is_better",
  "higher_is_better_after_normalization",
  "lower_is_better_after_normalization"
)

invalid_directions <- ranking_rules$direction[!ranking_rules$direction %in% valid_directions]
if (length(invalid_directions) > 0) {
  add_issue(
    "WARNING",
    "ranking_rule_direction_known",
    "ranking_rules",
    paste("Unrecognized directions:", paste(unique(invalid_directions), collapse = "; "))
  )
}

report_lookup <- setNames(report_settings$value, report_settings$setting)
for (numeric_key in c("output_top_n", "plot_top_n")) {
  if (numeric_key %in% names(report_lookup)) {
    value <- as_num(report_lookup[[numeric_key]])
    if (is.na(value) || value <= 0) {
      add_issue("ERROR", "report_numeric_setting_valid", numeric_key, paste(numeric_key, "must be positive."))
    }
  }
}

for (logical_key in c("include_raw_activity_tables", "include_offtarget_tables", "include_pubchem_properties")) {
  if (logical_key %in% report_settings$setting) {
    idx <- which(report_settings$setting == logical_key)
    report_settings$value[idx] <- vapply(report_settings$value[idx], normalize_bool, character(1))
  }
}

target_query_validated_path <- file.path(processed_dir, "target_query_validated.tsv")
activity_filters_validated_path <- file.path(processed_dir, "activity_filters_validated.tsv")
mechanism_terms_validated_path <- file.path(processed_dir, "mechanism_terms_validated.tsv")
selectivity_settings_validated_path <- file.path(processed_dir, "selectivity_settings_validated.tsv")
ranking_rules_validated_path <- file.path(processed_dir, "ranking_rules_validated.tsv")
report_settings_validated_path <- file.path(processed_dir, "report_settings_validated.tsv")

write_tsv(target_query, target_query_validated_path)
write_tsv(activity_filters, activity_filters_validated_path)
write_tsv(mechanism_terms, mechanism_terms_validated_path)
write_tsv(selectivity_settings, selectivity_settings_validated_path)
write_tsv(ranking_rules, ranking_rules_validated_path)
write_tsv(report_settings, report_settings_validated_path)

validated_paths <- c(
  target_query_validated_path,
  activity_filters_validated_path,
  mechanism_terms_validated_path,
  selectivity_settings_validated_path,
  ranking_rules_validated_path,
  report_settings_validated_path
)

input_manifest <- data.frame(
  input_name = input_files$input_name,
  source_path = input_files$path,
  source_exists = file.exists(input_files$path),
  source_size_bytes = vapply(input_files$path, file_size, character(1)),
  source_md5 = vapply(input_files$path, file_md5, character(1)),
  validated_path = validated_paths,
  validated_exists = file.exists(validated_paths),
  validated_size_bytes = vapply(validated_paths, file_size, character(1)),
  validated_md5 = vapply(validated_paths, file_md5, character(1)),
  stringsAsFactors = FALSE
)

write_tsv(input_manifest, file.path(processed_dir, "target_to_compound_input_manifest.tsv"))

effective_parameters <- data.frame(
  parameter = c(
    "node_version",
    "target_identifier",
    "identifier_type",
    "species",
    "desired_mechanism",
    "desired_action_type",
    "require_mechanism_match",
    "max_compounds",
    "ranking_weight_sum",
    "unknown_selectivity_label"
  ),
  value = c(
    node_version,
    if (nrow(target_query) > 0) target_query$target_identifier[1] else "",
    if (nrow(target_query) > 0) target_query$identifier_type[1] else "",
    if (nrow(target_query) > 0) target_query$species[1] else "",
    if (nrow(target_query) > 0) target_query$desired_mechanism[1] else "",
    if (nrow(target_query) > 0) target_query$desired_action_type[1] else "",
    if (nrow(target_query) > 0) target_query$require_mechanism_match[1] else "",
    if (nrow(target_query) > 0) target_query$max_compounds[1] else "",
    round(weight_sum, 6),
    if ("unknown_selectivity_label" %in% names(selectivity_lookup)) selectivity_lookup[["unknown_selectivity_label"]] else ""
  ),
  stringsAsFactors = FALSE
)

write_tsv(effective_parameters, file.path(processed_dir, "target_to_compound_effective_parameters.tsv"))

error_count <- sum(issues$severity == "ERROR")
warning_count <- sum(issues$severity == "WARNING")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

write_csv(issues, file.path(processed_dir, "target_to_compound_input_validation_issues.csv"))

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "target_queries",
    "target_identifier",
    "species",
    "desired_mechanism",
    "activity_filter_rows",
    "mechanism_rows",
    "selectivity_setting_rows",
    "ranking_rule_rows",
    "ranking_weight_sum",
    "report_setting_rows",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(target_query),
    if (nrow(target_query) > 0) target_query$target_identifier[1] else "",
    if (nrow(target_query) > 0) target_query$species[1] else "",
    if (nrow(target_query) > 0) target_query$desired_mechanism[1] else "",
    nrow(activity_filters),
    nrow(mechanism_terms),
    nrow(selectivity_settings),
    nrow(ranking_rules),
    round(weight_sum, 6),
    nrow(report_settings),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "target_to_compound_input_validation_summary.tsv"))

write_json_simple(
  list(
    status = status,
    node_version = node_version,
    target_queries = nrow(target_query),
    target_identifier = if (nrow(target_query) > 0) target_query$target_identifier[1] else "",
    species = if (nrow(target_query) > 0) target_query$species[1] else "",
    desired_mechanism = if (nrow(target_query) > 0) target_query$desired_mechanism[1] else "",
    warnings = warning_count,
    errors = error_count
  ),
  file.path(processed_dir, "target_to_compound_input_validation_summary.json")
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Target-to-compound input validation</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin:12px 0 24px 0}",
  "th,td{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Target-to-compound input validation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Input manifest</h2>\n",
  table_html(input_manifest),
  "<h2>Effective parameters</h2>\n",
  table_html(effective_parameters),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "target_to_compound_input_validation_report.html"))

message("Target-to-compound input validation complete.")
message("Status: ", status)
message("Target queries: ", nrow(target_query))
message("Target: ", if (nrow(target_query) > 0) target_query$target_identifier[1] else "")
message("Species: ", if (nrow(target_query) > 0) target_query$species[1] else "")
message("Desired mechanism: ", if (nrow(target_query) > 0) target_query$desired_mechanism[1] else "")
message("Activity filter rows: ", nrow(activity_filters))
message("Ranking rule rows: ", nrow(ranking_rules))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Target-to-compound input validation failed. See data/processed/target_to_compound_input_validation_issues.csv", call. = FALSE)
}