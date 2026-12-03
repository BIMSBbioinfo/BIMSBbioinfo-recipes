#!/usr/bin/env Rscript
# language: R

node_version <- "validate_activity_inference_inputs_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  source_file = character(),
  row = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "", source_file = "", row = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      source_file = source_file,
      row = as.character(row),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

read_input_value <- function(key, default) {
  input_path <- "input.json"

  if (!file.exists(input_path)) {
    return(default)
  }

  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    return(default)
  }

  inputs <- tryCatch(
    jsonlite::fromJSON(input_path, simplifyVector = FALSE),
    error = function(e) NULL
  )

  if (is.null(inputs) || is.null(inputs[[key]])) {
    return(default)
  }

  value <- inputs[[key]]

  if (is.list(value)) {
    for (nested_key in c("value", "path", "input", "default")) {
      if (!is.null(value[[nested_key]])) {
        return(as.character(value[[nested_key]]))
      }
    }
    return(default)
  }

  as.character(value)
}

read_tsv <- function(path, required = TRUE) {
  if (is.null(path) || clean(path) == "") {
    if (required) {
      add_issue("ERROR", "Required input path is empty.", "", path)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "Required input file is missing.", path, path)
    } else {
      add_issue("WARNING", "Optional input file is missing.", path, path)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  tryCatch(
    read.delim(
      path,
      sep = "\t",
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) {
      add_issue(
        if (required) "ERROR" else "WARNING",
        "Could not read TSV input.",
        conditionMessage(e),
        path
      )
      data.frame(stringsAsFactors = FALSE)
    }
  )
}

require_cols <- function(df, cols, label, source_file) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    add_issue(
      "ERROR",
      paste("Missing required columns in", label),
      paste(missing, collapse = ";"),
      source_file
    )
  }
}

optional_cols_warning <- function(df, cols, label, source_file) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    add_issue(
      "WARNING",
      paste("Missing optional columns in", label),
      paste(missing, collapse = ";"),
      source_file
    )
  }
}

write_tsv <- function(df, path) {
  if (length(colnames(df)) == 0) {
    return(FALSE)
  }

  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  TRUE
}

signed_stats_path <- read_input_value(
  "SIGNED_GENE_STATISTICS_FILE",
  "input/signed_gene_statistics.tsv"
)

parameters_path <- read_input_value(
  "ACTIVITY_INFERENCE_PARAMETERS_FILE",
  "input/activity_inference_parameters.tsv"
)

network_sources_path <- read_input_value(
  "NETWORK_SOURCES_FILE",
  "input/network_sources.tsv"
)

contrasts_path <- read_input_value(
  "CONTRASTS_FILE",
  "input/contrasts.tsv"
)

expression_path <- read_input_value(
  "EXPRESSION_MATRIX_FILE",
  "input/expression_matrix.tsv"
)

sample_metadata_path <- read_input_value(
  "SAMPLE_METADATA_FILE",
  "input/sample_metadata.tsv"
)

signed_stats <- read_tsv(signed_stats_path, required = TRUE)
parameters <- read_tsv(parameters_path, required = TRUE)
network_sources <- read_tsv(network_sources_path, required = TRUE)
contrasts <- read_tsv(contrasts_path, required = TRUE)
expression <- read_tsv(expression_path, required = FALSE)
sample_metadata <- read_tsv(sample_metadata_path, required = FALSE)

input_manifest <- data.frame(
  input_name = c(
    "SIGNED_GENE_STATISTICS_FILE",
    "ACTIVITY_INFERENCE_PARAMETERS_FILE",
    "NETWORK_SOURCES_FILE",
    "CONTRASTS_FILE",
    "EXPRESSION_MATRIX_FILE",
    "SAMPLE_METADATA_FILE"
  ),
  path = c(
    signed_stats_path,
    parameters_path,
    network_sources_path,
    contrasts_path,
    expression_path,
    sample_metadata_path
  ),
  required = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
  exists = file.exists(c(
    signed_stats_path,
    parameters_path,
    network_sources_path,
    contrasts_path,
    expression_path,
    sample_metadata_path
  )),
  stringsAsFactors = FALSE
)

write.table(
  input_manifest,
  file = file.path(processed_dir, "activity_inference_input_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (nrow(parameters) > 0) {
  require_cols(
    parameters,
    c("parameter", "value", "description"),
    "activity_inference_parameters.tsv",
    parameters_path
  )
}

get_param <- function(key, default = "") {
  if (!all(c("parameter", "value") %in% colnames(parameters))) {
    return(default)
  }

  idx <- which(clean(parameters$parameter) == key)
  if (length(idx) == 0) {
    return(default)
  }

  value <- clean(parameters$value[idx[1]])
  if (value == "") {
    return(default)
  }

  value
}

species <- get_param("species", "Homo sapiens")
gene_col <- get_param("gene_column", "gene_symbol")
contrast_col <- get_param("contrast_column", "contrast_id")
effect_col <- get_param("effect_column", "log2_fold_change")
stat_col <- get_param("statistic_column", "statistic")
p_col <- get_param("p_value_column", "p_value")
padj_col <- get_param("adjusted_p_value_column", "adjusted_p_value")
duplicate_policy <- get_param("duplicate_gene_policy", "keep_largest_abs_statistic")
missing_gene_policy <- get_param("missing_gene_policy", "drop_with_report")
sample_level_enabled <- toupper(get_param("sample_level_activity_enabled", "TRUE")) %in% c("TRUE", "YES", "1")

if (nrow(signed_stats) > 0) {
  require_cols(
    signed_stats,
    c(gene_col, contrast_col, effect_col, stat_col),
    "signed_gene_statistics.tsv",
    signed_stats_path
  )

  optional_cols_warning(
    signed_stats,
    c(p_col, padj_col, "base_mean", "gene_biotype"),
    "signed_gene_statistics.tsv",
    signed_stats_path
  )

  if (gene_col %in% colnames(signed_stats)) {
    genes <- clean(signed_stats[[gene_col]])

    blank_rows <- which(genes == "")
    if (length(blank_rows) > 0) {
      add_issue(
        "ERROR",
        "Blank gene identifiers found.",
        paste(blank_rows, collapse = ";"),
        signed_stats_path
      )
    }

    dup_genes <- unique(genes[duplicated(genes) & genes != ""])
    if (length(dup_genes) > 0) {
      add_issue(
        "WARNING",
        "Duplicate gene identifiers found; downstream node must apply duplicate policy.",
        paste0("policy=", duplicate_policy, "; genes=", paste(dup_genes, collapse = ";")),
        signed_stats_path
      )
    }

    unresolved_like <- grep("^LOC[0-9]+$|^MT-|^MIR|^SNORD|^LINC", genes, value = TRUE)
    unresolved_like <- unique(unresolved_like[unresolved_like != ""])
    if (length(unresolved_like) > 0) {
      add_issue(
        "WARNING",
        "Some gene symbols may not map cleanly to TF/pathway networks.",
        paste(unresolved_like, collapse = ";"),
        signed_stats_path
      )
    }
  }

  for (col in c(effect_col, stat_col)) {
    if (col %in% colnames(signed_stats)) {
      vals <- num(signed_stats[[col]])
      bad <- which(!is.finite(vals))
      if (length(bad) > 0) {
        add_issue(
          "ERROR",
          paste("Non-numeric or missing signed statistic column:", col),
          paste(bad, collapse = ";"),
          signed_stats_path
        )
      }
    }
  }

  for (col in c(p_col, padj_col)) {
    if (col %in% colnames(signed_stats)) {
      vals <- num(signed_stats[[col]])
      bad <- which(!is.na(vals) & (!is.finite(vals) | vals < 0 | vals > 1))
      if (length(bad) > 0) {
        add_issue(
          "ERROR",
          paste("P-value column has values outside [0,1]:", col),
          paste(bad, collapse = ";"),
          signed_stats_path
        )
      }
    }
  }

  if ("gene_biotype" %in% colnames(signed_stats)) {
    non_pc <- sum(clean(signed_stats$gene_biotype) != "" & clean(signed_stats$gene_biotype) != "protein_coding")
    if (non_pc > 0) {
      add_issue(
        "WARNING",
        "Non-protein-coding or unknown biotypes are present.",
        paste(non_pc, "rows may have poor prior-network coverage."),
        signed_stats_path
      )
    }
  }
}

if (nrow(contrasts) > 0) {
  require_cols(
    contrasts,
    c("contrast_id", "condition_column", "test_group", "reference_group"),
    "contrasts.tsv",
    contrasts_path
  )

  if (contrast_col %in% colnames(signed_stats) && "contrast_id" %in% colnames(contrasts)) {
    missing_contrasts <- setdiff(unique(clean(signed_stats[[contrast_col]])), clean(contrasts$contrast_id))
    missing_contrasts <- missing_contrasts[missing_contrasts != ""]
    if (length(missing_contrasts) > 0) {
      add_issue(
        "ERROR",
        "Signed-statistic table contains contrasts absent from contrasts.tsv.",
        paste(missing_contrasts, collapse = ";"),
        contrasts_path
      )
    }
  }
}

if (nrow(network_sources) > 0) {
  require_cols(
    network_sources,
    c("network_id", "network_type", "source", "organism", "collection", "min_targets_required", "enabled"),
    "network_sources.tsv",
    network_sources_path
  )

  if ("network_type" %in% colnames(network_sources)) {
    valid_types <- c("tf_targets", "pathway_signatures")
    bad_types <- setdiff(unique(clean(network_sources$network_type)), valid_types)
    bad_types <- bad_types[bad_types != ""]
    if (length(bad_types) > 0) {
      add_issue(
        "ERROR",
        "Unsupported network_type values.",
        paste(bad_types, collapse = ";"),
        network_sources_path
      )
    }
  }

  if ("min_targets_required" %in% colnames(network_sources)) {
    mins <- num(network_sources$min_targets_required)
    bad <- which(!is.finite(mins) | mins < 1)
    if (length(bad) > 0) {
      add_issue(
        "ERROR",
        "Network min_targets_required must be numeric and >= 1.",
        paste(bad, collapse = ";"),
        network_sources_path
      )
    }
  }

  enabled <- toupper(clean(network_sources$enabled)) %in% c("TRUE", "YES", "1")
  if (!any(enabled)) {
    add_issue(
      "ERROR",
      "No enabled network sources are configured.",
      "",
      network_sources_path
    )
  }

  if ("organism" %in% colnames(network_sources)) {
    organisms <- unique(tolower(clean(network_sources$organism[enabled])))
    species_lower <- tolower(species)
    if (length(organisms) > 0 && !any(grepl("human|homo sapiens", organisms)) && grepl("homo sapiens", species_lower)) {
      add_issue(
        "WARNING",
        "Configured network organism does not appear to be human.",
        paste(organisms, collapse = ";"),
        network_sources_path
      )
    }
  }
}

expression_available <- nrow(expression) > 0 && length(colnames(expression)) > 1
metadata_available <- nrow(sample_metadata) > 0 && "sample_id" %in% colnames(sample_metadata)

if (sample_level_enabled) {
  if (!expression_available || !metadata_available) {
    add_issue(
      "WARNING",
      "Sample-level activity is enabled but expression matrix or sample metadata is unavailable.",
      paste("expression_available=", expression_available, "; metadata_available=", metadata_available),
      ""
    )
  }
}

if (expression_available) {
  expr_gene_col <- colnames(expression)[1]
  expr_samples <- colnames(expression)[-1]

  if (expr_gene_col != gene_col) {
    add_issue(
      "WARNING",
      "Expression matrix first column differs from configured gene column.",
      paste("configured=", gene_col, "; expression_first_column=", expr_gene_col),
      expression_path
    )
  }

  expr_genes <- clean(expression[[expr_gene_col]])
  if (any(expr_genes == "")) {
    add_issue(
      "ERROR",
      "Expression matrix contains blank gene identifiers.",
      "",
      expression_path
    )
  }

  dup_expr <- unique(expr_genes[duplicated(expr_genes) & expr_genes != ""])
  if (length(dup_expr) > 0) {
    add_issue(
      "WARNING",
      "Expression matrix contains duplicate gene identifiers.",
      paste(dup_expr, collapse = ";"),
      expression_path
    )
  }

  numeric_bad_cols <- character()
  for (sample_col in expr_samples) {
    vals <- num(expression[[sample_col]])
    if (any(!is.finite(vals))) {
      numeric_bad_cols <- c(numeric_bad_cols, sample_col)
    }
  }

  if (length(numeric_bad_cols) > 0) {
    add_issue(
      "ERROR",
      "Expression matrix has non-numeric or missing sample values.",
      paste(unique(numeric_bad_cols), collapse = ";"),
      expression_path
    )
  }
}

if (metadata_available) {
  sample_ids <- clean(sample_metadata$sample_id)

  if (any(sample_ids == "")) {
    add_issue(
      "ERROR",
      "Sample metadata contains blank sample_id values.",
      "",
      sample_metadata_path
    )
  }

  duplicated_samples <- unique(sample_ids[duplicated(sample_ids) & sample_ids != ""])
  if (length(duplicated_samples) > 0) {
    add_issue(
      "ERROR",
      "Sample metadata contains duplicate sample_id values.",
      paste(duplicated_samples, collapse = ";"),
      sample_metadata_path
    )
  }

  if (expression_available) {
    expr_samples <- colnames(expression)[-1]
    missing_in_metadata <- setdiff(expr_samples, sample_ids)
    missing_in_expression <- setdiff(sample_ids, expr_samples)

    if (length(missing_in_metadata) > 0) {
      add_issue(
        "ERROR",
        "Expression matrix has sample columns absent from sample metadata.",
        paste(missing_in_metadata, collapse = ";"),
        sample_metadata_path
      )
    }

    if (length(missing_in_expression) > 0) {
      add_issue(
        "ERROR",
        "Sample metadata has samples absent from expression matrix.",
        paste(missing_in_expression, collapse = ";"),
        expression_path
      )
    }
  }

  if (nrow(contrasts) > 0 && all(c("condition_column", "test_group", "reference_group") %in% colnames(contrasts))) {
    for (i in seq_len(nrow(contrasts))) {
      condition_col <- clean(contrasts$condition_column[i])
      test_group <- clean(contrasts$test_group[i])
      reference_group <- clean(contrasts$reference_group[i])

      if (!condition_col %in% colnames(sample_metadata)) {
        add_issue(
          "ERROR",
          "Contrast condition column is absent from sample metadata.",
          condition_col,
          contrasts_path,
          i
        )
        next
      }

      groups <- clean(sample_metadata[[condition_col]])
      if (!test_group %in% groups) {
        add_issue(
          "ERROR",
          "Contrast test group is absent from sample metadata.",
          paste(condition_col, test_group, sep = "="),
          contrasts_path,
          i
        )
      }

      if (!reference_group %in% groups) {
        add_issue(
          "ERROR",
          "Contrast reference group is absent from sample metadata.",
          paste(condition_col, reference_group, sep = "="),
          contrasts_path,
          i
        )
      }
    }
  }
}

write_tsv(signed_stats, file.path(processed_dir, "signed_gene_statistics_validated.tsv"))
write_tsv(parameters, file.path(processed_dir, "activity_inference_parameters_validated.tsv"))
write_tsv(network_sources, file.path(processed_dir, "network_sources_validated.tsv"))
write_tsv(contrasts, file.path(processed_dir, "contrasts_validated.tsv"))

if (expression_available) {
  write_tsv(expression, file.path(processed_dir, "expression_matrix_validated.tsv"))
}

if (metadata_available) {
  write_tsv(sample_metadata, file.path(processed_dir, "sample_metadata_validated.tsv"))
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "node_version",
    "status",
    "species",
    "signed_statistic_rows",
    "unique_signed_genes",
    "contrasts",
    "network_sources",
    "enabled_network_sources",
    "expression_matrix_available",
    "expression_genes",
    "expression_samples",
    "sample_metadata_available",
    "sample_metadata_rows",
    "sample_level_activity_enabled",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    species,
    nrow(signed_stats),
    if (gene_col %in% colnames(signed_stats)) length(unique(clean(signed_stats[[gene_col]]))) else 0,
    if ("contrast_id" %in% colnames(contrasts)) length(unique(clean(contrasts$contrast_id))) else 0,
    nrow(network_sources),
    if ("enabled" %in% colnames(network_sources)) sum(toupper(clean(network_sources$enabled)) %in% c("TRUE", "YES", "1")) else 0,
    expression_available,
    if (expression_available) nrow(expression) else 0,
    if (expression_available) ncol(expression) - 1 else 0,
    metadata_available,
    if (metadata_available) nrow(sample_metadata) else 0,
    sample_level_enabled,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write.csv(
  issues,
  file = file.path(processed_dir, "activity_inference_input_validation_issues.csv"),
  row.names = FALSE,
  na = ""
)

write.table(
  summary,
  file = file.path(processed_dir, "activity_inference_input_validation_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      species = species,
      signed_statistic_rows = nrow(signed_stats),
      unique_signed_genes = if (gene_col %in% colnames(signed_stats)) length(unique(clean(signed_stats[[gene_col]]))) else 0,
      contrasts = if ("contrast_id" %in% colnames(contrasts)) length(unique(clean(contrasts$contrast_id))) else 0,
      network_sources = nrow(network_sources),
      enabled_network_sources = if ("enabled" %in% colnames(network_sources)) sum(toupper(clean(network_sources$enabled)) %in% c("TRUE", "YES", "1")) else 0,
      expression_matrix_available = expression_available,
      expression_genes = if (expression_available) nrow(expression) else 0,
      expression_samples = if (expression_available) ncol(expression) - 1 else 0,
      sample_metadata_available = metadata_available,
      sample_metadata_rows = if (metadata_available) nrow(sample_metadata) else 0,
      sample_level_activity_enabled = sample_level_enabled,
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "activity_inference_input_validation_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

issue_rows <- if (nrow(issues) > 0) {
  paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "<td><code>", html_escape(row[["source_file"]]), "</code></td>",
        "<td>", html_escape(row[["row"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"5\">No validation issues.</td></tr>"
}

summary_rows <- paste(
  apply(summary, 1, function(row) {
    paste0(
      "<tr><td>", html_escape(row[["metric"]]), "</td><td>", html_escape(row[["value"]]), "</td></tr>"
    )
  }),
  collapse = "\n"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Activity-inference input validation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}code{font-size:12px;}",
  "</style></head><body>\n",
  "<h1>Activity-inference input validation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Validation issues</h2><table><tr><th>Severity</th><th>Issue</th><th>Detail</th><th>Source</th><th>Row</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "activity_inference_input_validation_report.html"))

message("Activity-inference input validation complete.")
message("Status: ", status)
message("Signed statistic rows: ", nrow(signed_stats))
message("Unique signed genes: ", if (gene_col %in% colnames(signed_stats)) length(unique(clean(signed_stats[[gene_col]]))) else 0)
message("Network sources: ", nrow(network_sources))
message("Expression matrix available: ", expression_available)
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Activity-inference input validation failed. See data/processed/activity_inference_input_validation_issues.csv", call. = FALSE)
}