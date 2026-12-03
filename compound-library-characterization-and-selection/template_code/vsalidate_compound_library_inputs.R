#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "validate_compound_library_inputs_v1.0"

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

as_int <- function(x, default = NA_integer_) {
  y <- suppressWarnings(as.integer(x))
  if (length(y) == 0 || is.na(y)) default else y
}

as_num <- function(x, default = NA_real_) {
  y <- suppressWarnings(as.numeric(x))
  if (length(y) == 0 || is.na(y)) default else y
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "", na.strings = c("", "NA"))
  } else {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "", quote = "", na.strings = c("", "NA"))
  }
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

issues <- list()

add_issue <- function(severity, check_name, item = "", message = "") {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    item = item,
    message = message,
    stringsAsFactors = FALSE
  )
}

issue_table <- function() {
  if (length(issues) == 0) {
    return(data.frame(
      severity = character(),
      check_name = character(),
      item = character(),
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

df_to_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) return("<p>No rows.</p>")
  df <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table><thead>", header, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

required_columns_present <- function(df, cols, file_label) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    add_issue("ERROR", "required_columns_present", file_label, paste("Missing columns:", paste(missing, collapse = ", ")))
    return(FALSE)
  }
  TRUE
}

parse_bool <- function(x) {
  y <- tolower(trim(x))
  y %in% c("true", "t", "yes", "y", "1")
}

load_parameter_file <- function(path) {
  if (is_blank(path) || !file.exists(path)) {
    return(data.frame(parameter = character(), value = character(), description = character(), stringsAsFactors = FALSE))
  }

  df <- read_table_auto(path)
  if (!all(c("parameter", "value") %in% colnames(df))) {
    add_issue("ERROR", "parameter_file_columns", path, "selection_parameters.tsv must contain parameter and value columns.")
    return(data.frame(parameter = character(), value = character(), description = character(), stringsAsFactors = FALSE))
  }

  if (!("description" %in% colnames(df))) {
    df$description <- ""
  }

  df$parameter <- trim(df$parameter)
  df$value <- trim(df$value)
  df$description <- trim(df$description)

  duplicated_parameters <- unique(df$parameter[duplicated(df$parameter)])
  if (length(duplicated_parameters) > 0) {
    add_issue("ERROR", "duplicate_parameters", path, paste("Duplicate parameters:", paste(duplicated_parameters, collapse = ", ")))
  }

  df
}

parameter_lookup <- function(parameter_df, key, default = "") {
  if (nrow(parameter_df) == 0) return(default)
  idx <- match(key, parameter_df$parameter)
  if (is.na(idx) || is_blank(parameter_df$value[idx])) default else parameter_df$value[idx]
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

library_input_mode <- tolower(read_input_value(config, "LIBRARY_INPUT_MODE", "compound_file"))
compound_library_file <- read_input_value(config, "COMPOUND_LIBRARY_FILE", "input/compound_library.tsv")
compound_id_col <- read_input_value(config, "COMPOUND_ID_COLUMN", "compound_id")
compound_name_col <- read_input_value(config, "COMPOUND_NAME_COLUMN", "compound_name")
smiles_col <- read_input_value(config, "SMILES_COLUMN", "smiles")
pubchem_col <- read_input_value(config, "PUBCHEM_CID_COLUMN", "pubchem_cid")
chembl_col <- read_input_value(config, "CHEMBL_ID_COLUMN", "chembl_id")
inventory_status_col <- read_input_value(config, "INVENTORY_STATUS_COLUMN", "inventory_status")
selection_parameters_file <- read_input_value(config, "SELECTION_PARAMETERS_FILE", "input/selection_parameters.tsv")
selection_constraints_file <- read_input_value(config, "SELECTION_CONSTRAINTS_FILE", "input/selection_constraints.tsv")
substructure_filters_file <- read_input_value(config, "SUBSTRUCTURE_FILTERS_FILE", "input/substructure_filters.tsv")
public_library_query_file <- read_input_value(config, "PUBLIC_LIBRARY_QUERY_FILE", "input/public_library_query.tsv")
desired_subset_size_input <- read_input_value(config, "DESIRED_SUBSET_SIZE", "")

allowed_modes <- c("compound_file", "public_query")
if (!(library_input_mode %in% allowed_modes)) {
  add_issue("ERROR", "library_input_mode_allowed", "LIBRARY_INPUT_MODE", paste("Unsupported mode:", library_input_mode))
}

parameter_df <- load_parameter_file(selection_parameters_file)

desired_subset_size <- if (!is_blank(desired_subset_size_input)) {
  as_int(desired_subset_size_input)
} else {
  as_int(parameter_lookup(parameter_df, "DESIRED_SUBSET_SIZE", ""))
}

fingerprint_method <- tolower(parameter_lookup(parameter_df, "FINGERPRINT_METHOD", "morgan"))
fingerprint_radius <- as_int(parameter_lookup(parameter_df, "FINGERPRINT_RADIUS", "2"))
fingerprint_n_bits <- as_int(parameter_lookup(parameter_df, "FINGERPRINT_N_BITS", "2048"))
similarity_metric <- tolower(parameter_lookup(parameter_df, "SIMILARITY_METRIC", "tanimoto"))
clustering_method <- tolower(parameter_lookup(parameter_df, "CLUSTERING_METHOD", "butina"))
cluster_distance_threshold <- as_num(parameter_lookup(parameter_df, "CLUSTER_DISTANCE_THRESHOLD", "0.35"))
random_seed <- as_int(parameter_lookup(parameter_df, "RANDOM_SEED", "7319"))
max_missing_structure_fraction <- as_num(parameter_lookup(parameter_df, "MAX_MISSING_STRUCTURE_FRACTION", "0.20"))
plot_top_n <- as_int(parameter_lookup(parameter_df, "PLOT_TOP_N", "50"))

if (is.na(desired_subset_size) || desired_subset_size < 1) {
  add_issue("ERROR", "desired_subset_size_valid", "DESIRED_SUBSET_SIZE", "Desired subset size must be a positive integer.")
}
if (!(fingerprint_method %in% c("morgan", "rdkit", "maccs"))) {
  add_issue("ERROR", "fingerprint_method_allowed", "FINGERPRINT_METHOD", paste("Unsupported fingerprint method:", fingerprint_method))
}
if (is.na(fingerprint_radius) || fingerprint_radius < 0) {
  add_issue("ERROR", "fingerprint_radius_valid", "FINGERPRINT_RADIUS", "Fingerprint radius must be zero or greater.")
}
if (is.na(fingerprint_n_bits) || fingerprint_n_bits < 128) {
  add_issue("ERROR", "fingerprint_n_bits_valid", "FINGERPRINT_N_BITS", "Fingerprint bit length must be at least 128.")
}
if (!(similarity_metric %in% c("tanimoto", "dice", "cosine"))) {
  add_issue("ERROR", "similarity_metric_allowed", "SIMILARITY_METRIC", paste("Unsupported similarity metric:", similarity_metric))
}
if (!(clustering_method %in% c("butina", "hierarchical", "kmeans"))) {
  add_issue("ERROR", "clustering_method_allowed", "CLUSTERING_METHOD", paste("Unsupported clustering method:", clustering_method))
}
if (is.na(cluster_distance_threshold) || cluster_distance_threshold <= 0 || cluster_distance_threshold >= 1) {
  add_issue("ERROR", "cluster_distance_threshold_valid", "CLUSTER_DISTANCE_THRESHOLD", "Cluster distance threshold must be > 0 and < 1.")
}
if (is.na(max_missing_structure_fraction) || max_missing_structure_fraction < 0 || max_missing_structure_fraction > 1) {
  add_issue("ERROR", "max_missing_structure_fraction_valid", "MAX_MISSING_STRUCTURE_FRACTION", "Maximum missing-structure fraction must be between 0 and 1.")
}
if (is.na(plot_top_n) || plot_top_n < 1) {
  add_issue("ERROR", "plot_top_n_valid", "PLOT_TOP_N", "PLOT_TOP_N must be a positive integer.")
}

effective_parameters <- data.frame(
  parameter = c(
    "LIBRARY_INPUT_MODE",
    "COMPOUND_LIBRARY_FILE",
    "COMPOUND_ID_COLUMN",
    "COMPOUND_NAME_COLUMN",
    "SMILES_COLUMN",
    "PUBCHEM_CID_COLUMN",
    "CHEMBL_ID_COLUMN",
    "INVENTORY_STATUS_COLUMN",
    "SELECTION_PARAMETERS_FILE",
    "SELECTION_CONSTRAINTS_FILE",
    "SUBSTRUCTURE_FILTERS_FILE",
    "PUBLIC_LIBRARY_QUERY_FILE",
    "DESIRED_SUBSET_SIZE",
    "FINGERPRINT_METHOD",
    "FINGERPRINT_RADIUS",
    "FINGERPRINT_N_BITS",
    "SIMILARITY_METRIC",
    "CLUSTERING_METHOD",
    "CLUSTER_DISTANCE_THRESHOLD",
    "RANDOM_SEED",
    "MAX_MISSING_STRUCTURE_FRACTION",
    "PLOT_TOP_N"
  ),
  value = c(
    library_input_mode,
    compound_library_file,
    compound_id_col,
    compound_name_col,
    smiles_col,
    pubchem_col,
    chembl_col,
    inventory_status_col,
    selection_parameters_file,
    selection_constraints_file,
    substructure_filters_file,
    public_library_query_file,
    desired_subset_size,
    fingerprint_method,
    fingerprint_radius,
    fingerprint_n_bits,
    similarity_metric,
    clustering_method,
    cluster_distance_threshold,
    random_seed,
    max_missing_structure_fraction,
    plot_top_n
  ),
  stringsAsFactors = FALSE
)

compound_df <- data.frame()
compound_audit <- data.frame()
public_query_df <- data.frame()

if (library_input_mode == "compound_file") {
  if (!file.exists(compound_library_file)) {
    add_issue("ERROR", "compound_library_file_exists", compound_library_file, "Compound library file does not exist.")
  } else {
    compound_df <- read_table_auto(compound_library_file)

    required_cols <- c(compound_id_col, compound_name_col, smiles_col, pubchem_col, chembl_col, inventory_status_col)
    if (required_columns_present(compound_df, required_cols, compound_library_file)) {
      compound_df[[compound_id_col]] <- trim(compound_df[[compound_id_col]])
      compound_df[[compound_name_col]] <- trim(compound_df[[compound_name_col]])
      compound_df[[smiles_col]] <- trim(compound_df[[smiles_col]])
      compound_df[[pubchem_col]] <- trim(compound_df[[pubchem_col]])
      compound_df[[chembl_col]] <- trim(compound_df[[chembl_col]])
      compound_df[[inventory_status_col]] <- tolower(trim(compound_df[[inventory_status_col]]))

      has_id <- !is.na(compound_df[[compound_id_col]]) & compound_df[[compound_id_col]] != ""
      has_smiles <- !is.na(compound_df[[smiles_col]]) & compound_df[[smiles_col]] != ""
      has_pubchem <- !is.na(compound_df[[pubchem_col]]) & compound_df[[pubchem_col]] != ""
      has_chembl <- !is.na(compound_df[[chembl_col]]) & compound_df[[chembl_col]] != ""
      has_any_structure_identifier <- has_smiles | has_pubchem | has_chembl

      duplicate_ids <- has_id & (duplicated(compound_df[[compound_id_col]]) | duplicated(compound_df[[compound_id_col]], fromLast = TRUE))
      pubchem_bad <- has_pubchem & !grepl("^[0-9]+$", compound_df[[pubchem_col]])
      chembl_bad <- has_chembl & !grepl("^CHEMBL[0-9]+$", toupper(compound_df[[chembl_col]]))

      allowed_inventory_status <- c("available", "limited", "depleted", "unavailable", "unknown")
      inventory_bad <- !compound_df[[inventory_status_col]] %in% allowed_inventory_status
      inventory_usable <- compound_df[[inventory_status_col]] %in% c("available", "limited")

      row_messages <- rep("", nrow(compound_df))
      append_msg <- function(flag, msg) {
        row_messages[flag] <<- ifelse(row_messages[flag] == "", msg, paste(row_messages[flag], msg, sep = "; "))
      }

      append_msg(!has_id, "missing compound ID")
      append_msg(duplicate_ids, "duplicate compound ID")
      append_msg(!has_any_structure_identifier, "missing SMILES, PubChem CID, and ChEMBL ID")
      append_msg(pubchem_bad, "invalid PubChem CID format")
      append_msg(chembl_bad, "invalid ChEMBL ID format")
      append_msg(inventory_bad, "unrecognized inventory status")
      append_msg(!inventory_usable, "not selectable under default inventory availability rule")

      row_status <- rep("PASS", nrow(compound_df))
      row_status[!has_any_structure_identifier | pubchem_bad | chembl_bad | inventory_bad | !inventory_usable] <- "WARNING"
      row_status[!has_id | duplicate_ids] <- "ERROR"

      compound_audit <- data.frame(
        row_number = seq_len(nrow(compound_df)),
        compound_id = compound_df[[compound_id_col]],
        compound_name = compound_df[[compound_name_col]],
        has_user_smiles = has_smiles,
        has_pubchem_cid = has_pubchem,
        has_chembl_id = has_chembl,
        has_any_structure_identifier = has_any_structure_identifier,
        inventory_status = compound_df[[inventory_status_col]],
        inventory_usable = inventory_usable,
        row_validation_status = row_status,
        row_validation_messages = row_messages,
        stringsAsFactors = FALSE
      )

      if (any(!has_id)) {
        add_issue("ERROR", "compound_id_present", compound_library_file, paste(sum(!has_id), "rows have missing compound IDs."))
      }
      if (any(duplicate_ids)) {
        add_issue("ERROR", "compound_id_unique", compound_library_file, paste(sum(duplicate_ids), "rows have duplicate compound IDs."))
      }
      if (any(!has_any_structure_identifier)) {
        add_issue("WARNING", "structure_identifier_available", compound_library_file, paste(sum(!has_any_structure_identifier), "rows lack SMILES, PubChem CID, and ChEMBL ID."))
      }
      if (any(pubchem_bad)) {
        add_issue("WARNING", "pubchem_cid_format", compound_library_file, paste(sum(pubchem_bad), "rows have non-numeric PubChem CIDs."))
      }
      if (any(chembl_bad)) {
        add_issue("WARNING", "chembl_id_format", compound_library_file, paste(sum(chembl_bad), "rows have invalid ChEMBL ID format."))
      }
      if (any(inventory_bad)) {
        add_issue("WARNING", "inventory_status_allowed", compound_library_file, paste(sum(inventory_bad), "rows have unrecognized inventory status."))
      }

      usable_rows <- compound_audit$row_validation_status != "ERROR" & compound_audit$inventory_usable
      if (!is.na(desired_subset_size) && sum(usable_rows) < desired_subset_size) {
        add_issue(
          "ERROR",
          "enough_compounds_for_subset",
          "DESIRED_SUBSET_SIZE",
          paste("Desired subset size is", desired_subset_size, "but only", sum(usable_rows), "non-error inventory-usable compounds are available.")
        )
      }

      missing_structure_fraction <- mean(!has_any_structure_identifier)
      if (!is.na(max_missing_structure_fraction) && missing_structure_fraction > max_missing_structure_fraction) {
        add_issue(
          "ERROR",
          "missing_structure_fraction",
          compound_library_file,
          paste("Missing-structure fraction", round(missing_structure_fraction, 4), "exceeds configured maximum", max_missing_structure_fraction)
        )
      }

      write_tsv(compound_df, file.path(processed_dir, "compound_library_input.tsv"))
      write_tsv(compound_audit, file.path(processed_dir, "compound_library_input_audit.tsv"))
    }
  }
}

if (library_input_mode == "public_query") {
  if (!file.exists(public_library_query_file)) {
    add_issue("ERROR", "public_query_file_exists", public_library_query_file, "Public-library query file does not exist.")
  } else {
    public_query_df <- read_table_auto(public_library_query_file)
    required_query_cols <- c("query_id", "source", "query_type", "query_value", "max_records", "require_structure", "notes")

    if (required_columns_present(public_query_df, required_query_cols, public_library_query_file)) {
      public_query_df$query_id <- trim(public_query_df$query_id)
      public_query_df$source <- trim(public_query_df$source)
      public_query_df$query_type <- trim(public_query_df$query_type)
      public_query_df$query_value <- trim(public_query_df$query_value)
      public_query_df$max_records <- suppressWarnings(as.integer(public_query_df$max_records))
      public_query_df$require_structure <- parse_bool(public_query_df$require_structure)

      if (any(is.na(public_query_df$query_id) | public_query_df$query_id == "")) {
        add_issue("ERROR", "public_query_id_present", public_library_query_file, "Some public-query rows have missing query IDs.")
      }
      if (any(duplicated(public_query_df$query_id))) {
        add_issue("ERROR", "public_query_id_unique", public_library_query_file, "Duplicate public-query IDs detected.")
      }
      if (any(!tolower(public_query_df$source) %in% c("pubchem", "chembl"))) {
        add_issue("ERROR", "public_query_source_allowed", public_library_query_file, "Public-query source must be PubChem or ChEMBL.")
      }
      if (any(is.na(public_query_df$query_value) | public_query_df$query_value == "")) {
        add_issue("ERROR", "public_query_value_present", public_library_query_file, "Some public-query rows have missing query values.")
      }
      if (any(is.na(public_query_df$max_records) | public_query_df$max_records < 1)) {
        add_issue("ERROR", "public_query_max_records_valid", public_library_query_file, "max_records must be a positive integer.")
      }

      add_issue(
        "WARNING",
        "public_query_not_inventory",
        public_library_query_file,
        "Public-query mode retrieves candidate records but does not establish physical library availability."
      )

      write_tsv(public_query_df, file.path(processed_dir, "public_library_query_input.tsv"))
    }
  }
}

constraints_df <- data.frame()
if (!is_blank(selection_constraints_file)) {
  if (!file.exists(selection_constraints_file)) {
    add_issue("ERROR", "selection_constraints_file_exists", selection_constraints_file, "Selection constraints file does not exist.")
  } else {
    constraints_df <- read_table_auto(selection_constraints_file)
    required_constraint_cols <- c("constraint_id", "field", "operator", "value", "units", "enabled", "action", "description")

    if (required_columns_present(constraints_df, required_constraint_cols, selection_constraints_file)) {
      constraints_df$constraint_id <- trim(constraints_df$constraint_id)
      constraints_df$field <- trim(constraints_df$field)
      constraints_df$operator <- trim(constraints_df$operator)
      constraints_df$value <- trim(constraints_df$value)
      constraints_df$enabled <- parse_bool(constraints_df$enabled)
      constraints_df$action <- tolower(trim(constraints_df$action))

      allowed_operators <- c("<=", ">=", "<", ">", "==", "!=", "in", "not_in", "between")
      allowed_actions <- c("filter", "flag", "exclude")

      if (any(is.na(constraints_df$constraint_id) | constraints_df$constraint_id == "")) {
        add_issue("ERROR", "constraint_id_present", selection_constraints_file, "Some constraints have missing IDs.")
      }
      if (any(duplicated(constraints_df$constraint_id))) {
        add_issue("ERROR", "constraint_id_unique", selection_constraints_file, "Duplicate constraint IDs detected.")
      }
      if (any(!constraints_df$operator %in% allowed_operators)) {
        add_issue("ERROR", "constraint_operator_allowed", selection_constraints_file, "Unsupported constraint operator detected.")
      }
      if (any(!constraints_df$action %in% allowed_actions)) {
        add_issue("ERROR", "constraint_action_allowed", selection_constraints_file, "Constraint action must be filter, flag, or exclude.")
      }
      if (any(constraints_df$enabled & (is.na(constraints_df$field) | constraints_df$field == ""))) {
        add_issue("ERROR", "enabled_constraint_field_present", selection_constraints_file, "Enabled constraints must specify a field.")
      }
      if (any(constraints_df$enabled & (is.na(constraints_df$value) | constraints_df$value == ""))) {
        add_issue("ERROR", "enabled_constraint_value_present", selection_constraints_file, "Enabled constraints must specify a value.")
      }

      write_tsv(constraints_df, file.path(processed_dir, "selection_constraints_validated.tsv"))
    }
  }
}

substructure_df <- data.frame()
if (!is_blank(substructure_filters_file)) {
  if (!file.exists(substructure_filters_file)) {
    add_issue("ERROR", "substructure_filters_file_exists", substructure_filters_file, "Substructure filters file does not exist.")
  } else {
    substructure_df <- read_table_auto(substructure_filters_file)
    required_filter_cols <- c("filter_name", "smarts", "action", "enabled", "description")

    if (required_columns_present(substructure_df, required_filter_cols, substructure_filters_file)) {
      substructure_df$filter_name <- trim(substructure_df$filter_name)
      substructure_df$smarts <- trim(substructure_df$smarts)
      substructure_df$action <- tolower(trim(substructure_df$action))
      substructure_df$enabled <- parse_bool(substructure_df$enabled)

      if (any(is.na(substructure_df$filter_name) | substructure_df$filter_name == "")) {
        add_issue("ERROR", "substructure_filter_name_present", substructure_filters_file, "Some substructure filters have missing names.")
      }
      if (any(duplicated(substructure_df$filter_name))) {
        add_issue("ERROR", "substructure_filter_name_unique", substructure_filters_file, "Duplicate substructure filter names detected.")
      }
      if (any(!substructure_df$action %in% c("flag", "exclude"))) {
        add_issue("ERROR", "substructure_filter_action_allowed", substructure_filters_file, "Substructure filter action must be flag or exclude.")
      }
      if (any(substructure_df$enabled & (is.na(substructure_df$smarts) | substructure_df$smarts == ""))) {
        add_issue("ERROR", "enabled_substructure_smarts_present", substructure_filters_file, "Enabled substructure filters must specify SMARTS.")
      }

      write_tsv(substructure_df, file.path(processed_dir, "substructure_filters_validated.tsv"))
    }
  }
}

write_tsv(effective_parameters, file.path(processed_dir, "compound_library_effective_parameters.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "compound_library_input_validation_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

compound_rows <- if (nrow(compound_df) == 0) 0 else nrow(compound_df)
compound_rows_with_smiles <- if (nrow(compound_audit) == 0) 0 else sum(compound_audit$has_user_smiles)
compound_rows_with_any_structure_id <- if (nrow(compound_audit) == 0) 0 else sum(compound_audit$has_any_structure_identifier)
inventory_usable_rows <- if (nrow(compound_audit) == 0) 0 else sum(compound_audit$inventory_usable)
compound_error_rows <- if (nrow(compound_audit) == 0) 0 else sum(compound_audit$row_validation_status == "ERROR")
compound_warning_rows <- if (nrow(compound_audit) == 0) 0 else sum(compound_audit$row_validation_status == "WARNING")

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "library_input_mode",
    "compound_rows",
    "compound_rows_with_smiles",
    "compound_rows_with_any_structure_identifier",
    "inventory_usable_rows",
    "compound_error_rows",
    "compound_warning_rows",
    "desired_subset_size",
    "selection_constraints",
    "enabled_selection_constraints",
    "substructure_filters",
    "enabled_substructure_filters",
    "public_query_rows",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    library_input_mode,
    compound_rows,
    compound_rows_with_smiles,
    compound_rows_with_any_structure_id,
    inventory_usable_rows,
    compound_error_rows,
    compound_warning_rows,
    desired_subset_size,
    if (nrow(constraints_df) == 0) 0 else nrow(constraints_df),
    if (nrow(constraints_df) == 0 || !("enabled" %in% colnames(constraints_df))) 0 else sum(constraints_df$enabled),
    if (nrow(substructure_df) == 0) 0 else nrow(substructure_df),
    if (nrow(substructure_df) == 0 || !("enabled" %in% colnames(substructure_df))) 0 else sum(substructure_df$enabled),
    if (nrow(public_query_df) == 0) 0 else nrow(public_query_df),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "compound_library_input_validation_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "compound_library_input_validation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Compound library input validation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Compound library input validation</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Effective parameters</h2>", df_to_html(effective_parameters),
  "<h2>Compound audit</h2>", df_to_html(compound_audit),
  "<h2>Selection constraints</h2>", df_to_html(constraints_df),
  "<h2>Substructure filters</h2>", df_to_html(substructure_df),
  "<h2>Public query input</h2>", df_to_html(public_query_df),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "compound_library_input_validation_report.html"))

message("Compound library input validation complete.")
message("Status: ", status)
message("Library input mode: ", library_input_mode)
message("Compound rows: ", compound_rows)
message("Inventory-usable rows: ", inventory_usable_rows)
message("Desired subset size: ", desired_subset_size)
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Compound library input validation failed. See data/processed/compound_library_input_validation_issues.csv", call. = FALSE)
}