#!/usr/bin/env Rscript
# language: R

node_version <- "prepare_signed_gene_statistics_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  gene_symbol = character(),
  contrast_id = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "", gene_symbol = "", contrast_id = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      gene_symbol = as.character(gene_symbol),
      contrast_id = as.character(contrast_id),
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

read_tsv <- function(path, required = TRUE) {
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

require_cols <- function(df, cols, label) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    add_issue(
      "ERROR",
      paste("Missing required columns in", label),
      paste(missing, collapse = ";")
    )
  }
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

signed_stats <- read_tsv(file.path(processed_dir, "signed_gene_statistics_validated.tsv"), required = TRUE)
parameters <- read_tsv(file.path(processed_dir, "activity_inference_parameters_validated.tsv"), required = TRUE)
contrasts <- read_tsv(file.path(processed_dir, "contrasts_validated.tsv"), required = TRUE)

gene_col <- get_param(parameters, "gene_column", "gene_symbol")
contrast_col <- get_param(parameters, "contrast_column", "contrast_id")
effect_col <- get_param(parameters, "effect_column", "log2_fold_change")
stat_col <- get_param(parameters, "statistic_column", "statistic")
p_col <- get_param(parameters, "p_value_column", "p_value")
padj_col <- get_param(parameters, "adjusted_p_value_column", "adjusted_p_value")
primary_input <- get_param(parameters, "primary_activity_input", "statistic")
fallback_input <- get_param(parameters, "fallback_activity_input", "log2_fold_change")
duplicate_policy <- get_param(parameters, "duplicate_gene_policy", "keep_largest_abs_statistic")
missing_gene_policy <- get_param(parameters, "missing_gene_policy", "drop_with_report")

required_cols <- c(gene_col, contrast_col, effect_col, stat_col)
require_cols(signed_stats, required_cols, "signed_gene_statistics_validated.tsv")
require_cols(contrasts, c("contrast_id", "condition_column", "test_group", "reference_group"), "contrasts_validated.tsv")

excluded_rows <- data.frame(
  original_row = integer(),
  gene_symbol = character(),
  contrast_id = character(),
  exclusion_reason = character(),
  stringsAsFactors = FALSE
)

add_excluded <- function(original_row, gene_symbol, contrast_id, reason) {
  excluded_rows <<- rbind(
    excluded_rows,
    data.frame(
      original_row = original_row,
      gene_symbol = gene_symbol,
      contrast_id = contrast_id,
      exclusion_reason = reason,
      stringsAsFactors = FALSE
    )
  )
}

prepared <- data.frame(stringsAsFactors = FALSE)

if (nrow(signed_stats) > 0 && !any(issues$severity == "ERROR")) {
  primary_col <- if (primary_input %in% colnames(signed_stats)) {
    primary_input
  } else if (primary_input == "statistic" && stat_col %in% colnames(signed_stats)) {
    stat_col
  } else if (primary_input == "log2_fold_change" && effect_col %in% colnames(signed_stats)) {
    effect_col
  } else {
    ""
  }

  fallback_col <- if (fallback_input %in% colnames(signed_stats)) {
    fallback_input
  } else if (fallback_input == "statistic" && stat_col %in% colnames(signed_stats)) {
    stat_col
  } else if (fallback_input == "log2_fold_change" && effect_col %in% colnames(signed_stats)) {
    effect_col
  } else {
    ""
  }

  if (primary_col == "") {
    add_issue(
      "ERROR",
      "Primary activity input column is unavailable.",
      paste("primary_activity_input=", primary_input)
    )
  }

  if (!any(issues$severity == "ERROR")) {
    raw <- signed_stats
    raw$original_row <- seq_len(nrow(raw))

    gene_raw <- clean(raw[[gene_col]])
    contrast_raw <- clean(raw[[contrast_col]])
    effect_value <- num(raw[[effect_col]])
    statistic_value <- num(raw[[stat_col]])

    primary_value <- num(raw[[primary_col]])
    fallback_value <- if (fallback_col != "") num(raw[[fallback_col]]) else rep(NA_real_, nrow(raw))
    activity_value <- primary_value

    use_fallback <- !is.finite(activity_value) & is.finite(fallback_value)
    activity_value[use_fallback] <- fallback_value[use_fallback]

    activity_source <- rep(primary_col, nrow(raw))
    activity_source[use_fallback] <- fallback_col

    p_value <- if (p_col %in% colnames(raw)) num(raw[[p_col]]) else rep(NA_real_, nrow(raw))
    adjusted_p_value <- if (padj_col %in% colnames(raw)) num(raw[[padj_col]]) else rep(NA_real_, nrow(raw))
    base_mean <- if ("base_mean" %in% colnames(raw)) num(raw$base_mean) else rep(NA_real_, nrow(raw))
    gene_biotype <- if ("gene_biotype" %in% colnames(raw)) clean(raw$gene_biotype) else rep("", nrow(raw))
    input_note <- if ("input_note" %in% colnames(raw)) clean(raw$input_note) else rep("", nrow(raw))

    valid <- rep(TRUE, nrow(raw))

    bad_gene <- which(gene_raw == "")
    if (length(bad_gene) > 0) {
      valid[bad_gene] <- FALSE
      for (i in bad_gene) {
        add_excluded(raw$original_row[i], gene_raw[i], contrast_raw[i], "blank_gene_symbol")
      }
    }

    bad_contrast <- which(contrast_raw == "")
    if (length(bad_contrast) > 0) {
      valid[bad_contrast] <- FALSE
      for (i in bad_contrast) {
        add_excluded(raw$original_row[i], gene_raw[i], contrast_raw[i], "blank_contrast_id")
      }
    }

    bad_activity <- which(!is.finite(activity_value))
    if (length(bad_activity) > 0) {
      valid[bad_activity] <- FALSE
      for (i in bad_activity) {
        add_excluded(raw$original_row[i], gene_raw[i], contrast_raw[i], "missing_or_non_numeric_activity_value")
      }
    }

    bad_effect <- which(!is.finite(effect_value))
    if (length(bad_effect) > 0) {
      valid[bad_effect] <- FALSE
      for (i in bad_effect) {
        add_excluded(raw$original_row[i], gene_raw[i], contrast_raw[i], "missing_or_non_numeric_log2_fold_change")
      }
    }

    valid_contrasts <- if ("contrast_id" %in% colnames(contrasts)) clean(contrasts$contrast_id) else character()
    bad_contrast_ref <- which(valid & !contrast_raw %in% valid_contrasts)
    if (length(bad_contrast_ref) > 0) {
      valid[bad_contrast_ref] <- FALSE
      for (i in bad_contrast_ref) {
        add_excluded(raw$original_row[i], gene_raw[i], contrast_raw[i], "contrast_not_defined")
      }
    }

    prepared <- data.frame(
      gene_symbol = toupper(gene_raw[valid]),
      original_gene_symbol = gene_raw[valid],
      contrast_id = contrast_raw[valid],
      log2_fold_change = effect_value[valid],
      statistic = statistic_value[valid],
      activity_value = activity_value[valid],
      activity_source = activity_source[valid],
      p_value = p_value[valid],
      adjusted_p_value = adjusted_p_value[valid],
      base_mean = base_mean[valid],
      gene_biotype = gene_biotype[valid],
      input_note = input_note[valid],
      original_row = raw$original_row[valid],
      stringsAsFactors = FALSE
    )

    prepared$activity_direction <- ifelse(
      prepared$activity_value > 0,
      "up",
      ifelse(prepared$activity_value < 0, "down", "zero")
    )

    prepared$effect_direction <- ifelse(
      prepared$log2_fold_change > 0,
      "up",
      ifelse(prepared$log2_fold_change < 0, "down", "zero")
    )

    prepared$significance_class <- ifelse(
      is.finite(prepared$adjusted_p_value) & prepared$adjusted_p_value <= 0.05,
      "adjusted_p_le_0.05",
      ifelse(
        is.finite(prepared$p_value) & prepared$p_value <= 0.05,
        "nominal_p_le_0.05",
        "not_significant"
      )
    )

    prepared$absolute_activity_value <- abs(prepared$activity_value)
    prepared$absolute_log2_fold_change <- abs(prepared$log2_fold_change)
    prepared$rank_within_contrast <- NA_integer_

    if (nrow(prepared) > 0) {
      deduped <- list()
      duplicate_count <- 0

      for (contrast_id in unique(prepared$contrast_id)) {
        contrast_rows <- prepared[prepared$contrast_id == contrast_id, , drop = FALSE]
        genes <- unique(contrast_rows$gene_symbol)

        kept_rows <- list()

        for (gene in genes) {
          gene_rows <- contrast_rows[contrast_rows$gene_symbol == gene, , drop = FALSE]

          if (nrow(gene_rows) > 1) {
            duplicate_count <- duplicate_count + nrow(gene_rows) - 1
            add_issue(
              "WARNING",
              "Duplicate gene/contrast rows were resolved.",
              paste("policy=", duplicate_policy, "; rows=", paste(gene_rows$original_row, collapse = ";")),
              gene,
              contrast_id
            )
          }

          if (duplicate_policy == "keep_largest_abs_statistic") {
            order_idx <- order(
              -gene_rows$absolute_activity_value,
              gene_rows$adjusted_p_value,
              gene_rows$p_value,
              na.last = TRUE
            )
            kept_rows[[length(kept_rows) + 1]] <- gene_rows[order_idx[1], , drop = FALSE]
          } else {
            kept_rows[[length(kept_rows) + 1]] <- gene_rows[1, , drop = FALSE]
          }
        }

        contrast_prepared <- do.call(rbind, kept_rows)
        contrast_prepared <- contrast_prepared[
          order(-contrast_prepared$absolute_activity_value, contrast_prepared$adjusted_p_value, na.last = TRUE),
          ,
          drop = FALSE
        ]
        contrast_prepared$rank_within_contrast <- seq_len(nrow(contrast_prepared))
        deduped[[length(deduped) + 1]] <- contrast_prepared
      }

      prepared <- do.call(rbind, deduped)

      if (duplicate_count > 0) {
        add_issue(
          "WARNING",
          "Duplicate rows were removed during signed-statistic preparation.",
          paste("duplicate_rows_removed=", duplicate_count)
        )
      }
    }

    low_signal <- which(
      prepared$activity_direction == "zero" |
        (!is.na(prepared$adjusted_p_value) & prepared$adjusted_p_value > 0.5 & prepared$absolute_activity_value < 1)
    )

    if (length(low_signal) > 0) {
      add_issue(
        "WARNING",
        "Low-signal genes retained for background/coverage but unlikely to drive activity inference.",
        paste(prepared$gene_symbol[low_signal], collapse = ";")
      )
    }

    non_pc <- which(prepared$gene_biotype != "" & prepared$gene_biotype != "protein_coding")
    if (length(non_pc) > 0) {
      add_issue(
        "WARNING",
        "Non-protein-coding or unknown-biotype rows retained; network matching may drop them later.",
        paste(prepared$gene_symbol[non_pc], collapse = ";")
      )
    }
  }
}

write_tsv(prepared, file.path(processed_dir, "prepared_signed_gene_statistics.tsv"))
write_tsv(excluded_rows, file.path(processed_dir, "prepared_signed_gene_statistics_excluded.tsv"))
write.csv(issues, file.path(processed_dir, "signed_gene_statistics_preparation_issues.csv"), row.names = FALSE, na = "")

metadata <- data.frame(
  field = c(
    "node_version",
    "gene_column_used",
    "contrast_column_used",
    "effect_column_used",
    "statistic_column_used",
    "primary_activity_input",
    "fallback_activity_input",
    "duplicate_gene_policy",
    "missing_gene_policy",
    "activity_value_definition",
    "causality_caveat"
  ),
  value = c(
    node_version,
    gene_col,
    contrast_col,
    effect_col,
    stat_col,
    primary_input,
    fallback_input,
    duplicate_policy,
    missing_gene_policy,
    "Signed numeric value used for TF/pathway activity inference, usually the test statistic.",
    "Activity scores inferred downstream from prior target/signature patterns are not direct measurements or proof of causality."
  ),
  stringsAsFactors = FALSE
)

write_tsv(metadata, file.path(processed_dir, "activity_statistic_metadata.tsv"))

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
    "input_rows",
    "prepared_rows",
    "excluded_rows",
    "contrasts",
    "unique_genes",
    "up_genes",
    "down_genes",
    "zero_genes",
    "adjusted_significant_genes",
    "nominal_only_genes",
    "not_significant_genes",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    nrow(signed_stats),
    nrow(prepared),
    nrow(excluded_rows),
    if ("contrast_id" %in% colnames(prepared)) length(unique(prepared$contrast_id)) else 0,
    if ("gene_symbol" %in% colnames(prepared)) length(unique(prepared$gene_symbol)) else 0,
    if ("activity_direction" %in% colnames(prepared)) sum(prepared$activity_direction == "up") else 0,
    if ("activity_direction" %in% colnames(prepared)) sum(prepared$activity_direction == "down") else 0,
    if ("activity_direction" %in% colnames(prepared)) sum(prepared$activity_direction == "zero") else 0,
    if ("significance_class" %in% colnames(prepared)) sum(prepared$significance_class == "adjusted_p_le_0.05") else 0,
    if ("significance_class" %in% colnames(prepared)) sum(prepared$significance_class == "nominal_p_le_0.05") else 0,
    if ("significance_class" %in% colnames(prepared)) sum(prepared$significance_class == "not_significant") else 0,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "signed_gene_statistics_preparation_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      input_rows = nrow(signed_stats),
      prepared_rows = nrow(prepared),
      excluded_rows = nrow(excluded_rows),
      unique_genes = if ("gene_symbol" %in% colnames(prepared)) length(unique(prepared$gene_symbol)) else 0,
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "signed_gene_statistics_preparation_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

top_rows <- if (nrow(prepared) > 0) {
  top <- prepared[order(prepared$rank_within_contrast), , drop = FALSE]
  top <- top[seq_len(min(20, nrow(top))), , drop = FALSE]

  paste(
    apply(top, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["rank_within_contrast"]]), "</td>",
        "<td>", html_escape(row[["gene_symbol"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["activity_value"]]), "</td>",
        "<td>", html_escape(row[["log2_fold_change"]]), "</td>",
        "<td>", html_escape(row[["significance_class"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"6\">No prepared rows available.</td></tr>"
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
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"5\">No preparation issues.</td></tr>"
}

summary_rows <- paste(
  apply(summary, 1, function(row) {
    paste0("<tr><td>", html_escape(row[["metric"]]), "</td><td>", html_escape(row[["value"]]), "</td></tr>")
  }),
  collapse = "\n"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Signed gene-statistic preparation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}",
  "</style></head><body>\n",
  "<h1>Signed gene-statistic preparation</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Top prepared signed statistics</h2>",
  "<table><tr><th>Rank</th><th>Gene</th><th>Contrast</th><th>Activity value</th><th>log2FC</th><th>Significance</th></tr>",
  top_rows,
  "</table>\n",
  "<h2>Preparation issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th><th>Gene</th><th>Contrast</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "signed_gene_statistics_preparation_report.html"))

message("Signed gene-statistic preparation complete.")
message("Status: ", status)
message("Input rows: ", nrow(signed_stats))
message("Prepared rows: ", nrow(prepared))
message("Excluded rows: ", nrow(excluded_rows))
message("Unique prepared genes: ", if ("gene_symbol" %in% colnames(prepared)) length(unique(prepared$gene_symbol)) else 0)
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Signed gene-statistic preparation failed. See data/processed/signed_gene_statistics_preparation_issues.csv", call. = FALSE)
}