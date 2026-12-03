#!/usr/bin/env Rscript
# language: R

node_version <- "prepare_optional_expression_matrix_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  gene_symbol = character(),
  sample_id = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "", gene_symbol = "", sample_id = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      gene_symbol = as.character(gene_symbol),
      sample_id = as.character(sample_id),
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

read_tsv <- function(path, required = FALSE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "Required input file is missing.", path)
    } else {
      add_issue("WARNING", "Optional input file is missing.", path)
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
        paste(path, conditionMessage(e))
      )
      data.frame(stringsAsFactors = FALSE)
    }
  )
}

write_tsv <- function(df, path) {
  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

get_param <- function(parameters, key, default = "") {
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

expression <- read_tsv(file.path(processed_dir, "expression_matrix_validated.tsv"), required = FALSE)
sample_metadata <- read_tsv(file.path(processed_dir, "sample_metadata_validated.tsv"), required = FALSE)
contrasts <- read_tsv(file.path(processed_dir, "contrasts_validated.tsv"), required = TRUE)
parameters <- read_tsv(file.path(processed_dir, "activity_inference_parameters_validated.tsv"), required = TRUE)

gene_col <- get_param(parameters, "gene_column", "gene_symbol")
duplicate_policy <- get_param(parameters, "duplicate_gene_policy", "keep_largest_abs_statistic")
sample_level_enabled <- toupper(get_param(parameters, "sample_level_activity_enabled", "TRUE")) %in% c("TRUE", "YES", "1")
expression_units <- get_param(parameters, "expression_units", "log2_normalized")

prepared_expression <- data.frame(stringsAsFactors = FALSE)
prepared_metadata <- data.frame(stringsAsFactors = FALSE)
gene_qc <- data.frame(stringsAsFactors = FALSE)
sample_qc <- data.frame(stringsAsFactors = FALSE)
skipped <- FALSE
skip_reason <- ""

expression_available <- nrow(expression) > 0 && ncol(expression) > 1
metadata_available <- nrow(sample_metadata) > 0 && "sample_id" %in% colnames(sample_metadata)

if (!sample_level_enabled) {
  skipped <- TRUE
  skip_reason <- "sample_level_activity_enabled is FALSE"
} else if (!expression_available) {
  skipped <- TRUE
  skip_reason <- "validated expression matrix is not available"
} else if (!metadata_available) {
  skipped <- TRUE
  skip_reason <- "validated sample metadata is not available"
}

if (!skipped) {
  expr_gene_col <- colnames(expression)[1]
  expr_sample_cols <- colnames(expression)[-1]
  metadata_samples <- clean(sample_metadata$sample_id)

  if (expr_gene_col != gene_col) {
    add_issue(
      "WARNING",
      "Expression gene column differs from configured gene column.",
      paste("configured=", gene_col, "; expression=", expr_gene_col)
    )
  }

  missing_in_metadata <- setdiff(expr_sample_cols, metadata_samples)
  missing_in_expression <- setdiff(metadata_samples, expr_sample_cols)

  if (length(missing_in_metadata) > 0) {
    add_issue(
      "ERROR",
      "Expression sample columns absent from metadata.",
      paste(missing_in_metadata, collapse = ";")
    )
  }

  if (length(missing_in_expression) > 0) {
    add_issue(
      "ERROR",
      "Metadata samples absent from expression matrix.",
      paste(missing_in_expression, collapse = ";")
    )
  }

  if (!any(issues$severity == "ERROR")) {
    sample_metadata$sample_id <- clean(sample_metadata$sample_id)
    prepared_metadata <- sample_metadata[match(expr_sample_cols, sample_metadata$sample_id), , drop = FALSE]

    expr_genes <- toupper(clean(expression[[expr_gene_col]]))
    expr_values <- data.frame(lapply(expression[expr_sample_cols], num), check.names = FALSE)
    colnames(expr_values) <- expr_sample_cols

    valid_gene <- expr_genes != ""
    valid_numeric <- apply(expr_values, 1, function(row) all(is.finite(row)))
    valid_variable <- apply(expr_values, 1, function(row) sd(row) > 0)

    for (i in which(!valid_gene)) {
      add_issue("ERROR", "Blank expression gene identifier.", "", "", "")
    }

    for (i in which(!valid_numeric)) {
      add_issue("ERROR", "Expression row contains non-numeric or missing values.", "", expr_genes[i], "")
    }

    zero_variance <- which(valid_gene & valid_numeric & !valid_variable)
    if (length(zero_variance) > 0) {
      add_issue(
        "WARNING",
        "Zero-variance expression rows removed from sample-level activity branch.",
        paste(expr_genes[zero_variance], collapse = ";")
      )
    }

    keep <- valid_gene & valid_numeric & valid_variable
    expr_work <- data.frame(
      gene_symbol = expr_genes[keep],
      expr_values[keep, , drop = FALSE],
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    duplicate_genes <- unique(expr_work$gene_symbol[duplicated(expr_work$gene_symbol)])
    if (length(duplicate_genes) > 0) {
      add_issue(
        "WARNING",
        "Duplicate expression genes were resolved.",
        paste("policy=", duplicate_policy, "; genes=", paste(duplicate_genes, collapse = ";"))
      )

      deduped <- list()
      for (gene in unique(expr_work$gene_symbol)) {
        rows <- expr_work[expr_work$gene_symbol == gene, , drop = FALSE]
        if (nrow(rows) == 1) {
          deduped[[length(deduped) + 1]] <- rows
        } else {
          matrix_rows <- as.matrix(rows[, expr_sample_cols, drop = FALSE])
          row_var <- apply(matrix_rows, 1, var)
          deduped[[length(deduped) + 1]] <- rows[which.max(row_var), , drop = FALSE]
        }
      }
      expr_work <- do.call(rbind, deduped)
    }

    row_means <- rowMeans(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]))
    row_sds <- apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 1, sd)

    gene_qc <- data.frame(
      gene_symbol = expr_work$gene_symbol,
      mean_expression = row_means,
      sd_expression = row_sds,
      min_expression = apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 1, min),
      max_expression = apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 1, max),
      stringsAsFactors = FALSE
    )

    sample_qc <- data.frame(
      sample_id = expr_sample_cols,
      mean_expression = colMeans(as.matrix(expr_work[, expr_sample_cols, drop = FALSE])),
      sd_expression = apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 2, sd),
      min_expression = apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 2, min),
      max_expression = apply(as.matrix(expr_work[, expr_sample_cols, drop = FALSE]), 2, max),
      stringsAsFactors = FALSE
    )

    if ("condition" %in% colnames(prepared_metadata)) {
      sample_qc$condition <- clean(prepared_metadata$condition)
    }

    if ("batch" %in% colnames(prepared_metadata)) {
      sample_qc$batch <- clean(prepared_metadata$batch)
    }

    prepared_expression <- expr_work
  }
}

if (skipped) {
  add_issue("WARNING", "Sample-level expression branch skipped.", skip_reason)
}

write_tsv(prepared_expression, file.path(processed_dir, "prepared_expression_matrix.tsv"))
write_tsv(prepared_metadata, file.path(processed_dir, "prepared_sample_metadata.tsv"))
write_tsv(gene_qc, file.path(processed_dir, "prepared_expression_gene_qc.tsv"))
write_tsv(sample_qc, file.path(processed_dir, "prepared_expression_sample_qc.tsv"))
write.csv(issues, file.path(processed_dir, "expression_matrix_preparation_issues.csv"), row.names = FALSE, na = "")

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
    "sample_level_activity_enabled",
    "skipped",
    "skip_reason",
    "expression_units",
    "input_expression_rows",
    "prepared_expression_rows",
    "input_samples",
    "prepared_samples",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    sample_level_enabled,
    skipped,
    skip_reason,
    expression_units,
    if (expression_available) nrow(expression) else 0,
    nrow(prepared_expression),
    if (expression_available) ncol(expression) - 1 else 0,
    nrow(prepared_metadata),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "expression_matrix_preparation_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      sample_level_activity_enabled = sample_level_enabled,
      skipped = skipped,
      skip_reason = skip_reason,
      expression_units = expression_units,
      input_expression_rows = if (expression_available) nrow(expression) else 0,
      prepared_expression_rows = nrow(prepared_expression),
      input_samples = if (expression_available) ncol(expression) - 1 else 0,
      prepared_samples = nrow(prepared_metadata),
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "expression_matrix_preparation_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

summary_rows <- paste(
  apply(summary, 1, function(row) {
    paste0("<tr><td>", html_escape(row[["metric"]]), "</td><td>", html_escape(row[["value"]]), "</td></tr>")
  }),
  collapse = "\n"
)

sample_rows <- if (nrow(sample_qc) > 0) {
  paste(
    apply(sample_qc, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["sample_id"]]), "</td>",
        "<td>", html_escape(if ("condition" %in% names(row)) row[["condition"]] else ""), "</td>",
        "<td>", html_escape(round(as.numeric(row[["mean_expression"]]), 3)), "</td>",
        "<td>", html_escape(round(as.numeric(row[["sd_expression"]]), 3)), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"4\">No sample-level expression rows prepared.</td></tr>"
}

issue_rows <- if (nrow(issues) > 0) {
  paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "<td>", html_escape(row[["gene_symbol"]]), "</td>",
        "<td>", html_escape(row[["sample_id"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"5\">No preparation issues.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Expression matrix preparation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}",
  "</style></head><body>\n",
  "<h1>Expression matrix preparation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Prepared sample QC</h2>",
  "<table><tr><th>Sample</th><th>Condition</th><th>Mean expression</th><th>SD expression</th></tr>",
  sample_rows,
  "</table>\n",
  "<h2>Preparation issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th><th>Gene</th><th>Sample</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "expression_matrix_preparation_report.html"))

message("Expression matrix preparation complete.")
message("Status: ", status)
message("Sample-level activity enabled: ", sample_level_enabled)
message("Skipped: ", skipped)
message("Prepared genes: ", nrow(prepared_expression))
message("Prepared samples: ", nrow(prepared_metadata))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Expression matrix preparation failed. See data/processed/expression_matrix_preparation_issues.csv", call. = FALSE)
}