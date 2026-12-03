#!/usr/bin/env Rscript
# language: R

node_version <- "infer_tf_activities_v1.0"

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

fmt_num <- function(x, digits = 3) {
  x <- suppressWarnings(as.numeric(x))
  out <- rep("", length(x))
  ok <- !is.na(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
  out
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

collapse_unique <- function(x, max_items = 8) {
  x <- unique(clean_text(x))
  x <- x[nzchar(x)]
  if (length(x) == 0) {
    return("")
  }
  if (length(x) > max_items) {
    x <- c(x[seq_len(max_items)], paste0("plus_", length(x) - max_items, "_more"))
  }
  paste(x, collapse = ";")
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

matched_path <- file.path(processed_dir, "activity_network_matched_features_with_coverage.tsv")
coverage_path <- file.path(processed_dir, "activity_network_coverage_gates.tsv")

matched <- read_tsv(matched_path)
coverage <- read_tsv(coverage_path)

required_matched_cols <- c(
  "network_type",
  "regulator",
  "contrast_id",
  "target_gene",
  "activity_value",
  "interaction_weight",
  "signed_target_contribution",
  "coverage_status"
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
  write_csv(issues, file.path(processed_dir, "tf_activity_inference_issues.csv"))
  stop("TF activity inference failed before scoring.", call. = FALSE)
}

matched$network_type <- clean_text(matched$network_type)
matched$regulator <- clean_text(matched$regulator)
matched$contrast_id <- clean_text(matched$contrast_id)
matched$target_gene <- clean_text(matched$target_gene)
matched$coverage_status <- clean_text(matched$coverage_status)
matched$activity_value <- as_num(matched$activity_value)
matched$interaction_weight <- as_num(matched$interaction_weight)
matched$signed_target_contribution <- as_num(matched$signed_target_contribution)

tf <- matched[
  matched$network_type == "tf_target" &
    matched$coverage_status == "sufficient_for_inference" &
    nzchar(matched$regulator) &
    nzchar(matched$target_gene) &
    !is.na(matched$activity_value) &
    !is.na(matched$interaction_weight),
  ,
  drop = FALSE
]

if (nrow(tf) == 0) {
  add_issue(
    "ERROR",
    "no_eligible_tf_target_rows",
    "No TF-target matched rows passed coverage gates."
  )
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "tf_activity_inference_issues.csv"))
  stop("TF activity inference failed. See data/processed/tf_activity_inference_issues.csv", call. = FALSE)
}

tf$edge_key <- paste(tf$regulator, tf$contrast_id, tf$target_gene, sep = "\r")
edge_keys <- unique(tf$edge_key)

collapsed_edges <- vector("list", length(edge_keys))

for (i in seq_along(edge_keys)) {
  sub <- tf[tf$edge_key == edge_keys[i], , drop = FALSE]

  weight <- mean(sub$interaction_weight, na.rm = TRUE)
  if (is.nan(weight) || is.na(weight) || weight == 0) {
    weight <- 1
  }

  activity_value <- mean(sub$activity_value, na.rm = TRUE)
  effect_size <- if ("effect_size" %in% names(sub)) mean(as_num(sub$effect_size), na.rm = TRUE) else NA_real_
  if (is.nan(effect_size)) {
    effect_size <- NA_real_
  }

  p_value <- if ("p_value" %in% names(sub)) min(as_num(sub$p_value), na.rm = TRUE) else NA_real_
  if (is.infinite(p_value)) {
    p_value <- NA_real_
  }

  adjusted_p_value <- if ("adjusted_p_value" %in% names(sub)) min(as_num(sub$adjusted_p_value), na.rm = TRUE) else NA_real_
  if (is.infinite(adjusted_p_value)) {
    adjusted_p_value <- NA_real_
  }

  collapsed_edges[[i]] <- data.frame(
    regulator = sub$regulator[1],
    contrast_id = sub$contrast_id[1],
    target_gene = sub$target_gene[1],
    activity_value = activity_value,
    effect_size = effect_size,
    p_value = p_value,
    adjusted_p_value = adjusted_p_value,
    interaction_weight = weight,
    signed_target_contribution = weight * activity_value,
    edge_records_collapsed = nrow(sub),
    evidence_source = if ("evidence_source" %in% names(sub)) collapse_unique(sub$evidence_source) else "",
    reference = if ("reference" %in% names(sub)) collapse_unique(sub$reference) else "",
    confidence_annotation = if ("confidence_annotation" %in% names(sub)) collapse_unique(sub$confidence_annotation) else "",
    stringsAsFactors = FALSE
  )
}

tf_edges <- do.call(rbind, collapsed_edges)

duplicate_edges_collapsed <- sum(tf_edges$edge_records_collapsed > 1)
duplicate_source_rows_collapsed <- sum(tf_edges$edge_records_collapsed - 1)

tf_edges$target_observed_direction <- ifelse(
  tf_edges$activity_value > 0,
  "up",
  ifelse(tf_edges$activity_value < 0, "down", "neutral")
)

tf_edges$network_expected_direction <- ifelse(
  tf_edges$interaction_weight > 0,
  "up",
  ifelse(tf_edges$interaction_weight < 0, "down", "neutral")
)

tf_edges$direction_agreement <- ifelse(
  tf_edges$target_observed_direction == "neutral" |
    tf_edges$network_expected_direction == "neutral",
  "neutral_or_unknown",
  ifelse(
    tf_edges$target_observed_direction == tf_edges$network_expected_direction,
    "agreement",
    "opposition"
  )
)

groups <- unique(tf_edges[, c("regulator", "contrast_id"), drop = FALSE])
activity_rows <- vector("list", nrow(groups))
support_rows <- vector("list", nrow(groups))

for (i in seq_len(nrow(groups))) {
  sub <- tf_edges[
    tf_edges$regulator == groups$regulator[i] &
      tf_edges$contrast_id == groups$contrast_id[i],
    ,
    drop = FALSE
  ]

  weights <- sub$interaction_weight
  stats <- sub$activity_value
  contributions <- sub$signed_target_contribution

  denominator <- sqrt(sum(weights^2, na.rm = TRUE))
  activity_score <- if (denominator > 0) {
    sum(weights * stats, na.rm = TRUE) / denominator
  } else {
    NA_real_
  }

  weighted_mean <- if (sum(abs(weights), na.rm = TRUE) > 0) {
    sum(weights * stats, na.rm = TRUE) / sum(abs(weights), na.rm = TRUE)
  } else {
    NA_real_
  }

  ordered_support <- sub[order(-abs(sub$signed_target_contribution), sub$target_gene), , drop = FALSE]
  ordered_support <- ordered_support[!duplicated(ordered_support$target_gene), , drop = FALSE]
  top_support <- head(ordered_support, 10)

  activity_rows[[i]] <- data.frame(
    regulator = groups$regulator[i],
    contrast_id = groups$contrast_id[i],
    source_network = "CollecTRI",
    measured_targets = length(unique(sub$target_gene)),
    positive_weight_targets = sum(sub$interaction_weight > 0, na.rm = TRUE),
    negative_weight_targets = sum(sub$interaction_weight < 0, na.rm = TRUE),
    agreement_targets = sum(sub$direction_agreement == "agreement", na.rm = TRUE),
    opposition_targets = sum(sub$direction_agreement == "opposition", na.rm = TRUE),
    activity_score = activity_score,
    weighted_mean_target_statistic = weighted_mean,
    mean_signed_target_contribution = mean(contributions, na.rm = TRUE),
    median_abs_target_statistic = median(abs(stats), na.rm = TRUE),
    max_abs_target_statistic = max(abs(stats), na.rm = TRUE),
    duplicate_edge_records_collapsed = sum(sub$edge_records_collapsed - 1),
    top_supporting_genes = paste(top_support$target_gene, collapse = ";"),
    activity_score_method = "sum(interaction_weight * signed_gene_statistic) / sqrt(sum(interaction_weight^2)); duplicate regulator-target edges collapsed before scoring",
    interpretation_caveat = "Inferred transcription-factor activity from target-gene expression pattern; not a direct measurement or proof of causality.",
    stringsAsFactors = FALSE
  )

  support_rows[[i]] <- data.frame(
    regulator = groups$regulator[i],
    contrast_id = groups$contrast_id[i],
    target_gene = ordered_support$target_gene,
    activity_value = ordered_support$activity_value,
    interaction_weight = ordered_support$interaction_weight,
    signed_target_contribution = ordered_support$signed_target_contribution,
    target_observed_direction = ordered_support$target_observed_direction,
    network_expected_direction = ordered_support$network_expected_direction,
    direction_agreement = ordered_support$direction_agreement,
    evidence_source = ordered_support$evidence_source,
    reference = ordered_support$reference,
    stringsAsFactors = FALSE
  )
}

tf_activity <- do.call(rbind, activity_rows)
tf_supporting <- do.call(rbind, support_rows)

tf_activity$p_value <- 2 * pnorm(-abs(tf_activity$activity_score))
tf_activity$adjusted_p_value <- p.adjust(tf_activity$p_value, method = "BH")

tf_activity$inferred_activity <- ifelse(
  is.na(tf_activity$activity_score),
  "not_scored",
  ifelse(tf_activity$activity_score > 0, "activated", "inhibited")
)

tf_activity$activity_call <- ifelse(
  !is.na(tf_activity$adjusted_p_value) &
    tf_activity$adjusted_p_value <= 0.05 &
    abs(tf_activity$activity_score) >= 2,
  paste0("significant_", tf_activity$inferred_activity),
  ifelse(
    !is.na(tf_activity$p_value) &
      tf_activity$p_value <= 0.05 &
      abs(tf_activity$activity_score) >= 1.5,
    paste0("nominal_", tf_activity$inferred_activity),
    "weak_or_uncertain"
  )
)

tf_activity$inference_confidence <- ifelse(
  tf_activity$activity_call == "weak_or_uncertain",
  "low",
  ifelse(
    tf_activity$measured_targets >= 15 &
      tf_activity$adjusted_p_value <= 0.05,
    "high",
    "medium"
  )
)

tf_activity <- tf_activity[order(
  tf_activity$adjusted_p_value,
  -abs(tf_activity$activity_score),
  tf_activity$regulator
), , drop = FALSE]

tf_activity$tf_activity_rank <- seq_len(nrow(tf_activity))

tf_activity <- tf_activity[, c(
  "tf_activity_rank",
  "regulator",
  "contrast_id",
  "source_network",
  "inferred_activity",
  "activity_call",
  "activity_score",
  "p_value",
  "adjusted_p_value",
  "inference_confidence",
  "measured_targets",
  "positive_weight_targets",
  "negative_weight_targets",
  "agreement_targets",
  "opposition_targets",
  "weighted_mean_target_statistic",
  "mean_signed_target_contribution",
  "median_abs_target_statistic",
  "max_abs_target_statistic",
  "duplicate_edge_records_collapsed",
  "top_supporting_genes",
  "activity_score_method",
  "interpretation_caveat"
)]

if (!any(tf_activity$activity_call != "weak_or_uncertain")) {
  add_issue(
    "WARNING",
    "no_significant_tf_activity_calls",
    "No TF activity calls passed the default significance thresholds."
  )
}

if (duplicate_edges_collapsed > 0) {
  add_issue(
    "INFO",
    "duplicate_tf_edges_collapsed",
    paste0(
      duplicate_edges_collapsed,
      " regulator-target pairs had duplicate source rows; ",
      duplicate_source_rows_collapsed,
      " extra rows were collapsed before scoring."
    )
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

write_tsv(tf_activity, file.path(processed_dir, "tf_activity_scores.tsv"))
write_tsv(tf_edges, file.path(processed_dir, "tf_activity_target_contributions.tsv"))
write_tsv(tf_supporting, file.path(processed_dir, "tf_activity_supporting_genes.tsv"))

write_csv(tf_activity, file.path(outputs_dir, "tf_activity_scores.csv"))
write_csv(tf_edges, file.path(outputs_dir, "tf_activity_target_contributions.csv"))
write_csv(issues, file.path(processed_dir, "tf_activity_inference_issues.csv"))

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "eligible_tf_matched_rows",
    "unique_tf_target_edges",
    "tf_regulators_scored",
    "significant_tf_activity_calls",
    "nominal_tf_activity_calls",
    "duplicate_regulator_target_pairs_collapsed",
    "duplicate_source_rows_collapsed",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(tf),
    nrow(tf_edges),
    nrow(tf_activity),
    sum(grepl("^significant_", tf_activity$activity_call)),
    sum(grepl("^nominal_", tf_activity$activity_call)),
    duplicate_edges_collapsed,
    duplicate_source_rows_collapsed,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "tf_activity_inference_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "tf_activity_inference_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

top_rows <- head(tf_activity, 30)

activity_rows_html <- if (nrow(top_rows) == 0) {
  "<tr><td colspan=\"10\">No TF activity scores produced.</td></tr>"
} else {
  paste(
    apply(top_rows, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["tf_activity_rank"]]), "</td>",
        "<td>", html_escape(row[["regulator"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["inferred_activity"]]), "</td>",
        "<td>", html_escape(row[["activity_call"]]), "</td>",
        "<td>", html_escape(fmt_num(row[["activity_score"]], 3)), "</td>",
        "<td>", html_escape(fmt_num(row[["adjusted_p_value"]], 4)), "</td>",
        "<td>", html_escape(row[["inference_confidence"]]), "</td>",
        "<td>", html_escape(row[["measured_targets"]]), "</td>",
        "<td>", html_escape(row[["top_supporting_genes"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows_html <- if (nrow(issues) == 0) {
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
  "<html><head><meta charset=\"utf-8\"><title>TF activity inference</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;vertical-align:top;}",
  "th{background:#f3f4f6;text-align:left;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  "</style></head><body>\n",
  "<h1>TF activity inference</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>TF activities are inferred from signed target-gene statistics and CollecTRI regulatory direction. ",
  "They are not direct measurements and are not proof of causality.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>TF regulators scored: ", nrow(tf_activity), "</li>",
  "<li>Significant TF calls: ", sum(grepl("^significant_", tf_activity$activity_call)), "</li>",
  "<li>Nominal TF calls: ", sum(grepl("^nominal_", tf_activity$activity_call)), "</li>",
  "<li>Unique regulator-target edges used: ", nrow(tf_edges), "</li>",
  "</ul>",
  "<h2>Top TF activities</h2>\n",
  "<table><tr><th>Rank</th><th>TF</th><th>Contrast</th><th>Direction</th><th>Call</th><th>Score</th><th>Adjusted p</th><th>Confidence</th><th>Targets</th><th>Top supporting genes</th></tr>",
  activity_rows_html,
  "</table>\n",
  "<h2>Issues</h2>\n",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows_html,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "tf_activity_inference_report.html"))

message("TF activity inference complete.")
message("Status: ", status)
message("Eligible TF matched rows: ", nrow(tf))
message("Unique TF target edges: ", nrow(tf_edges))
message("TF regulators scored: ", nrow(tf_activity))
message("Significant TF activity calls: ", sum(grepl("^significant_", tf_activity$activity_call)))
message("Nominal TF activity calls: ", sum(grepl("^nominal_", tf_activity$activity_call)))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "TF activity inference failed. See data/processed/tf_activity_inference_issues.csv",
    call. = FALSE
  )
}