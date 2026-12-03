#!/usr/bin/env Rscript
# language: R

node_version <- "check_regulator_and_pathway_coverage_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

invisible(dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Required R package not available: jsonlite", call. = FALSE)
}

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop(paste0("Required input file not found: ", path), call. = FALSE)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

write_tsv <- function(x, path) {
  invisible(dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

write_csv <- function(x, path) {
  invisible(dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
  write.csv(x, file = path, row.names = FALSE, na = "")
}

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

as_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

as_int_default <- function(x, default) {
  value <- suppressWarnings(as.integer(as.character(x)[1]))
  if (length(value) == 0 || is.na(value)) {
    return(default)
  }
  value
}

as_num_default <- function(x, default) {
  value <- suppressWarnings(as.numeric(as.character(x)[1]))
  if (length(value) == 0 || is.na(value)) {
    return(default)
  }
  value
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

fmt_num <- function(x, digits = 3) {
  x <- suppressWarnings(as.numeric(x))
  out <- rep("", length(x))
  ok <- !is.na(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
}

pick_col <- function(df, candidates) {
  original <- names(df)
  lower <- tolower(original)

  for (candidate in candidates) {
    hit <- which(lower == tolower(candidate))
    if (length(hit) > 0) {
      return(original[hit[1]])
    }
  }

  NA_character_
}

param_value <- function(params, key, default) {
  if (nrow(params) == 0) {
    return(default)
  }

  key_col <- pick_col(params, c("parameter", "param", "name", "key"))
  value_col <- pick_col(params, c("value", "setting"))

  if (is.na(key_col) || is.na(value_col)) {
    return(default)
  }

  idx <- which(tolower(clean_text(params[[key_col]])) == tolower(key))
  if (length(idx) == 0) {
    return(default)
  }

  value <- clean_text(params[[value_col]][idx[1]])
  if (!nzchar(value)) {
    return(default)
  }

  value
}

ensure_col <- function(df, col, default) {
  if (!col %in% names(df)) {
    df[[col]] <- rep(default, nrow(df))
  }
  df
}

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      stringsAsFactors = FALSE
    )
  )
}

coverage_path <- file.path(processed_dir, "activity_network_gene_match_summary.tsv")
matched_path <- file.path(processed_dir, "activity_network_matched_target_features.tsv")
unmatched_path <- file.path(processed_dir, "activity_network_unmatched_genes.tsv")
params_path <- file.path(processed_dir, "activity_inference_parameters_validated.tsv")

coverage <- read_tsv(coverage_path)
matched <- read_tsv(matched_path)
unmatched <- read_tsv(unmatched_path, required = FALSE)
params <- read_tsv(params_path, required = FALSE)

required_coverage_cols <- c(
  "network_type",
  "regulator",
  "contrast_id",
  "measured_targets",
  "network_targets_total"
)

missing_coverage_cols <- setdiff(required_coverage_cols, names(coverage))
if (length(missing_coverage_cols) > 0) {
  add_issue(
    "ERROR",
    "missing_coverage_columns",
    paste(missing_coverage_cols, collapse = ";")
  )
}

required_matched_cols <- c(
  "network_type",
  "regulator",
  "contrast_id",
  "target_gene",
  "activity_value",
  "interaction_weight",
  "signed_target_contribution"
)

missing_matched_cols <- setdiff(required_matched_cols, names(matched))
if (length(missing_matched_cols) > 0) {
  add_issue(
    "ERROR",
    "missing_matched_feature_columns",
    paste(missing_matched_cols, collapse = ";")
  )
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "activity_coverage_issues.csv"))
  stop("Coverage check failed before applying gates.", call. = FALSE)
}

coverage <- ensure_col(coverage, "coverage_fraction", NA_real_)
coverage <- ensure_col(coverage, "positive_weight_targets", NA_integer_)
coverage <- ensure_col(coverage, "negative_weight_targets", NA_integer_)
coverage <- ensure_col(coverage, "agreement_targets", NA_integer_)
coverage <- ensure_col(coverage, "opposition_targets", NA_integer_)
coverage <- ensure_col(coverage, "mean_abs_activity_value", NA_real_)
coverage <- ensure_col(coverage, "sum_signed_target_contribution", NA_real_)

coverage$network_type <- clean_text(coverage$network_type)
coverage$regulator <- clean_text(coverage$regulator)
coverage$contrast_id <- clean_text(coverage$contrast_id)
coverage$measured_targets <- as_num(coverage$measured_targets)
coverage$network_targets_total <- as_num(coverage$network_targets_total)
coverage$coverage_fraction <- as_num(coverage$coverage_fraction)

missing_fraction <- is.na(coverage$coverage_fraction) &
  !is.na(coverage$measured_targets) &
  !is.na(coverage$network_targets_total) &
  coverage$network_targets_total > 0

coverage$coverage_fraction[missing_fraction] <-
  coverage$measured_targets[missing_fraction] /
  coverage$network_targets_total[missing_fraction]

min_tf_targets <- as_int_default(param_value(params, "min_regulator_targets", "5"), 5)
min_pathway_targets <- as_int_default(param_value(params, "min_pathway_targets", "10"), 10)
min_coverage_fraction <- as_num_default(param_value(params, "min_coverage_fraction", "0"), 0)

coverage$activity_class <- ifelse(
  coverage$network_type == "tf_target",
  "transcription_factor",
  ifelse(coverage$network_type == "pathway_signature", "pathway", "unknown")
)

coverage$minimum_targets_required <- ifelse(
  coverage$network_type == "tf_target",
  min_tf_targets,
  min_pathway_targets
)

coverage$minimum_coverage_fraction_required <- min_coverage_fraction

coverage$coverage_status <- ifelse(
  !is.na(coverage$measured_targets) &
    coverage$measured_targets >= coverage$minimum_targets_required &
    !is.na(coverage$coverage_fraction) &
    coverage$coverage_fraction >= coverage$minimum_coverage_fraction_required,
  "sufficient_for_inference",
  "low_coverage_exclude"
)

coverage$coverage_confidence <- ifelse(
  coverage$coverage_status != "sufficient_for_inference",
  "low",
  ifelse(
    coverage$measured_targets >= pmax(15, coverage$minimum_targets_required * 2),
    "high",
    "medium"
  )
)

coverage$coverage_note <- ifelse(
  coverage$coverage_status == "sufficient_for_inference",
  "Passed configured measured-target coverage gate.",
  "Excluded from activity inference because measured target coverage is below the configured gate."
)

matched$network_type <- clean_text(matched$network_type)
matched$regulator <- clean_text(matched$regulator)
matched$contrast_id <- clean_text(matched$contrast_id)
matched$target_gene <- clean_text(matched$target_gene)
matched$activity_value <- as_num(matched$activity_value)
matched$interaction_weight <- as_num(matched$interaction_weight)
matched$signed_target_contribution <- as_num(matched$signed_target_contribution)

coverage$key <- paste(
  coverage$network_type,
  coverage$regulator,
  coverage$contrast_id,
  sep = "\r"
)

matched$key <- paste(
  matched$network_type,
  matched$regulator,
  matched$contrast_id,
  sep = "\r"
)

gate_map <- coverage[, c(
  "key",
  "coverage_status",
  "coverage_confidence",
  "minimum_targets_required",
  "coverage_fraction"
), drop = FALSE]

matched_with_gates <- merge(
  matched,
  gate_map,
  by = "key",
  all.x = TRUE
)

matched_with_gates$key <- NULL

support_rows <- list()
coverage_keys <- unique(coverage$key)

for (i in seq_along(coverage_keys)) {
  key <- coverage_keys[i]
  sub <- matched[matched$key == key, , drop = FALSE]

  cov_row <- coverage[coverage$key == key, , drop = FALSE]
  if (nrow(cov_row) == 0) {
    next
  }

  if (nrow(sub) == 0) {
    top_genes <- ""
    top_detail <- ""
  } else {
    sub <- sub[order(-abs(sub$signed_target_contribution), sub$target_gene), , drop = FALSE]
    sub <- sub[!duplicated(sub$target_gene), , drop = FALSE]
    sub <- head(sub, 10)

    top_genes <- paste(sub$target_gene, collapse = ";")

    top_detail <- paste0(
      sub$target_gene,
      " weight=",
      fmt_num(sub$interaction_weight, 2),
      " stat=",
      fmt_num(sub$activity_value, 2),
      " contribution=",
      fmt_num(sub$signed_target_contribution, 2),
      collapse = "; "
    )
  }

  support_rows[[length(support_rows) + 1]] <- data.frame(
    network_type = cov_row$network_type[1],
    activity_class = cov_row$activity_class[1],
    regulator = cov_row$regulator[1],
    contrast_id = cov_row$contrast_id[1],
    coverage_status = cov_row$coverage_status[1],
    top_supporting_genes = top_genes,
    top_supporting_gene_details = top_detail,
    stringsAsFactors = FALSE
  )
}

supporting_gene_summary <- if (length(support_rows) > 0) {
  do.call(rbind, support_rows)
} else {
  data.frame(
    network_type = character(),
    activity_class = character(),
    regulator = character(),
    contrast_id = character(),
    coverage_status = character(),
    top_supporting_genes = character(),
    top_supporting_gene_details = character(),
    stringsAsFactors = FALSE
  )
}

coverage$key <- NULL

coverage <- merge(
  coverage,
  supporting_gene_summary,
  by = c("network_type", "activity_class", "regulator", "contrast_id", "coverage_status"),
  all.x = TRUE
)

eligible <- coverage[
  coverage$coverage_status == "sufficient_for_inference",
  ,
  drop = FALSE
]

low_coverage <- coverage[
  coverage$coverage_status != "sufficient_for_inference",
  ,
  drop = FALSE
]

eligible_tf <- eligible[eligible$network_type == "tf_target", , drop = FALSE]
eligible_pathway <- eligible[eligible$network_type == "pathway_signature", , drop = FALSE]

if (nrow(eligible_tf) == 0) {
  add_issue(
    "ERROR",
    "no_tf_regulators_pass_coverage",
    "No TF regulators passed the configured coverage gate."
  )
}

if (nrow(eligible_pathway) == 0) {
  add_issue(
    "ERROR",
    "no_pathways_pass_coverage",
    "No pathways passed the configured coverage gate."
  )
}

if (nrow(low_coverage) > 0) {
  add_issue(
    "WARNING",
    "low_coverage_regulators_or_pathways",
    paste0(nrow(low_coverage), " regulator/pathway contrast rows were excluded by coverage gates.")
  )
}

unmatched_count <- 0
if (nrow(unmatched) > 0 && "match_status" %in% names(unmatched)) {
  unmatched_count <- sum(clean_text(unmatched$match_status) == "not_represented_in_networks")
  if (unmatched_count > 0) {
    add_issue(
      "WARNING",
      "measured_genes_absent_from_networks",
      paste0(unmatched_count, " measured genes are absent from both TF and pathway networks.")
    )
  }
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

write_tsv(coverage, file.path(processed_dir, "activity_network_coverage_gates.tsv"))
write_tsv(eligible, file.path(processed_dir, "activity_inference_eligible_regulators.tsv"))
write_tsv(low_coverage, file.path(processed_dir, "activity_inference_low_coverage_regulators.tsv"))
write_tsv(matched_with_gates, file.path(processed_dir, "activity_network_matched_features_with_coverage.tsv"))
write_tsv(supporting_gene_summary, file.path(processed_dir, "activity_network_coverage_supporting_genes.tsv"))
write_csv(issues, file.path(processed_dir, "activity_coverage_issues.csv"))

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "network_coverage_rows",
    "eligible_regulator_pathway_rows",
    "low_coverage_rows",
    "eligible_tf_regulators",
    "eligible_pathways",
    "min_tf_targets",
    "min_pathway_targets",
    "min_coverage_fraction",
    "measured_genes_absent_from_networks",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(coverage),
    nrow(eligible),
    nrow(low_coverage),
    length(unique(eligible_tf$regulator)),
    length(unique(eligible_pathway$regulator)),
    min_tf_targets,
    min_pathway_targets,
    min_coverage_fraction,
    unmatched_count,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "activity_coverage_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "activity_coverage_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

top_eligible <- eligible[order(
  eligible$activity_class,
  -eligible$measured_targets,
  eligible$regulator
), , drop = FALSE]

top_eligible <- head(top_eligible, 40)

eligible_rows <- if (nrow(top_eligible) == 0) {
  "<tr><td colspan=\"7\">No regulators or pathways passed coverage gates.</td></tr>"
} else {
  paste(
    apply(top_eligible, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["activity_class"]]), "</td>",
        "<td>", html_escape(row[["regulator"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["measured_targets"]]), "</td>",
        "<td>", html_escape(row[["network_targets_total"]]), "</td>",
        "<td>", html_escape(fmt_num(row[["coverage_fraction"]], 3)), "</td>",
        "<td>", html_escape(row[["top_supporting_genes"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows <- if (nrow(issues) == 0) {
  "<tr><td colspan=\"3\">No issues.</td></tr>"
} else {
  paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Regulator and pathway coverage</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;vertical-align:top;}",
  "th{background:#f3f4f6;text-align:left;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  "</style></head><body>\n",
  "<h1>Regulator and pathway coverage</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>This node applies measured-target coverage gates before activity inference. ",
  "It does not infer regulator or pathway activity.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Coverage rows: ", nrow(coverage), "</li>",
  "<li>Rows passing coverage: ", nrow(eligible), "</li>",
  "<li>Low-coverage rows excluded: ", nrow(low_coverage), "</li>",
  "<li>Eligible TF regulators: ", length(unique(eligible_tf$regulator)), "</li>",
  "<li>Eligible pathways: ", length(unique(eligible_pathway$regulator)), "</li>",
  "</ul>",
  "<h2>Top eligible regulators and pathways</h2>\n",
  "<table><tr><th>Class</th><th>Regulator/pathway</th><th>Contrast</th><th>Measured targets</th><th>Total network targets</th><th>Coverage fraction</th><th>Top supporting genes</th></tr>",
  eligible_rows,
  "</table>\n",
  "<h2>Issues</h2>\n",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "activity_coverage_report.html"))

message("Regulator and pathway coverage check complete.")
message("Status: ", status)
message("Coverage rows: ", nrow(coverage))
message("Rows passing coverage: ", nrow(eligible))
message("Low-coverage rows excluded: ", nrow(low_coverage))
message("Eligible TF regulators: ", length(unique(eligible_tf$regulator)))
message("Eligible pathways: ", length(unique(eligible_pathway$regulator)))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "Regulator/pathway coverage check failed. See data/processed/activity_coverage_issues.csv",
    call. = FALSE
  )
}