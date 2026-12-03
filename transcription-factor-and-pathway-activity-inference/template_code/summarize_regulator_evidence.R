#!/usr/bin/env Rscript
# language: R

node_version <- "summarize_regulator_evidence_v1.0"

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
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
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

col_text <- function(df, candidates, default = "") {
  col <- pick_col(df, candidates)
  if (!is.na(col) && col %in% names(df)) {
    return(clean_text(df[[col]]))
  }
  rep(default, nrow(df))
}

col_num <- function(df, candidates, default = NA_real_) {
  col <- pick_col(df, candidates)
  if (!is.na(col) && col %in% names(df)) {
    return(as_num(df[[col]]))
  }
  rep(default, nrow(df))
}

collapse_unique <- function(x, max_items = 10) {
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

call_order <- function(x) {
  x <- clean_text(x)
  ifelse(
    grepl("^significant_", x),
    1,
    ifelse(grepl("^nominal_", x), 2, ifelse(x == "weak_or_uncertain", 3, 4))
  )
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

tf_scores_path <- file.path(processed_dir, "tf_activity_scores.tsv")
pathway_scores_path <- file.path(processed_dir, "pathway_activity_scores.tsv")
sample_contrasts_path <- file.path(processed_dir, "sample_level_activity_contrasts.tsv")
coverage_path <- file.path(processed_dir, "activity_network_coverage_gates.tsv")
tf_support_path <- file.path(processed_dir, "tf_activity_supporting_genes.tsv")
pathway_support_path <- file.path(processed_dir, "pathway_activity_supporting_genes.tsv")

tf_scores_raw <- read_tsv(tf_scores_path)
pathway_scores_raw <- read_tsv(pathway_scores_path)
sample_contrasts_raw <- read_tsv(sample_contrasts_path, required = FALSE)
coverage_raw <- read_tsv(coverage_path, required = FALSE)
tf_support_raw <- read_tsv(tf_support_path, required = FALSE)
pathway_support_raw <- read_tsv(pathway_support_path, required = FALSE)

normalize_tf_scores <- function(df) {
  required <- c("regulator", "contrast_id", "activity_score")
  missing <- setdiff(required, names(df))

  if (length(missing) > 0) {
    add_issue("ERROR", "missing_tf_activity_columns", paste(missing, collapse = ";"))
    return(data.frame(stringsAsFactors = FALSE))
  }

  data.frame(
    activity_class = "transcription_factor",
    network_type = "tf_target",
    regulator_or_pathway = clean_text(df$regulator),
    contrast_id = clean_text(df$contrast_id),
    source_network = col_text(df, c("source_network"), "CollecTRI"),
    inferred_activity = col_text(df, c("inferred_activity"), "not_scored"),
    activity_call = col_text(df, c("activity_call"), "weak_or_uncertain"),
    activity_score = as_num(df$activity_score),
    p_value = col_num(df, c("p_value")),
    adjusted_p_value = col_num(df, c("adjusted_p_value")),
    inference_confidence = col_text(df, c("inference_confidence"), "low"),
    measured_targets = col_num(df, c("measured_targets")),
    agreement_targets = col_num(df, c("agreement_targets")),
    opposition_targets = col_num(df, c("opposition_targets")),
    top_supporting_genes = col_text(df, c("top_supporting_genes")),
    activity_score_method = col_text(df, c("activity_score_method")),
    interpretation_caveat = col_text(
      df,
      c("interpretation_caveat"),
      "Inferred transcription-factor activity from target-gene expression pattern; not direct measurement or causal proof."
    ),
    stringsAsFactors = FALSE
  )
}

normalize_pathway_scores <- function(df) {
  required <- c("pathway", "contrast_id", "activity_score")
  missing <- setdiff(required, names(df))

  if (length(missing) > 0) {
    add_issue("ERROR", "missing_pathway_activity_columns", paste(missing, collapse = ";"))
    return(data.frame(stringsAsFactors = FALSE))
  }

  data.frame(
    activity_class = "pathway",
    network_type = "pathway_signature",
    regulator_or_pathway = clean_text(df$pathway),
    contrast_id = clean_text(df$contrast_id),
    source_network = col_text(df, c("source_network"), "PROGENy"),
    inferred_activity = col_text(df, c("inferred_activity"), "not_scored"),
    activity_call = col_text(df, c("activity_call"), "weak_or_uncertain"),
    activity_score = as_num(df$activity_score),
    p_value = col_num(df, c("p_value")),
    adjusted_p_value = col_num(df, c("adjusted_p_value")),
    inference_confidence = col_text(df, c("inference_confidence"), "low"),
    measured_targets = col_num(df, c("measured_targets")),
    agreement_targets = col_num(df, c("agreement_targets")),
    opposition_targets = col_num(df, c("opposition_targets")),
    top_supporting_genes = col_text(df, c("top_supporting_genes")),
    activity_score_method = col_text(df, c("activity_score_method")),
    interpretation_caveat = col_text(
      df,
      c("interpretation_caveat"),
      "Inferred pathway activity from pathway-response gene pattern; not direct measurement or causal proof."
    ),
    stringsAsFactors = FALSE
  )
}

tf_scores <- normalize_tf_scores(tf_scores_raw)
pathway_scores <- normalize_pathway_scores(pathway_scores_raw)

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "activity_evidence_summary_issues.csv"))
  stop("Regulator evidence summarization failed before combining scores.", call. = FALSE)
}

activity_summary <- rbind(tf_scores, pathway_scores)

if (nrow(activity_summary) == 0) {
  add_issue("ERROR", "no_activity_scores", "No TF or pathway activity score rows were available.")
}

if (nrow(sample_contrasts_raw) > 0) {
  sample_required <- c("activity_class", "network_type", "regulator_or_pathway", "contrast_id")
  missing_sample <- setdiff(sample_required, names(sample_contrasts_raw))

  if (length(missing_sample) > 0) {
    add_issue("WARNING", "sample_level_contrast_columns_missing", paste(missing_sample, collapse = ";"))
  } else {
    sample_common <- data.frame(
      activity_class = clean_text(sample_contrasts_raw$activity_class),
      network_type = clean_text(sample_contrasts_raw$network_type),
      regulator_or_pathway = clean_text(sample_contrasts_raw$regulator_or_pathway),
      contrast_id = clean_text(sample_contrasts_raw$contrast_id),
      sample_level_call = col_text(sample_contrasts_raw, c("sample_level_call"), "weak_or_uncertain"),
      sample_activity_difference = col_num(sample_contrasts_raw, c("activity_difference")),
      sample_p_value = col_num(sample_contrasts_raw, c("p_value")),
      sample_adjusted_p_value = col_num(sample_contrasts_raw, c("adjusted_p_value")),
      mean_case_activity = col_num(sample_contrasts_raw, c("mean_case_activity")),
      mean_control_activity = col_num(sample_contrasts_raw, c("mean_control_activity")),
      case_value = col_text(sample_contrasts_raw, c("case_value")),
      control_value = col_text(sample_contrasts_raw, c("control_value")),
      case_samples = col_num(sample_contrasts_raw, c("case_samples")),
      control_samples = col_num(sample_contrasts_raw, c("control_samples")),
      stringsAsFactors = FALSE
    )

    activity_summary <- merge(
      activity_summary,
      sample_common,
      by = c("activity_class", "network_type", "regulator_or_pathway", "contrast_id"),
      all.x = TRUE
    )
  }
} else {
  add_issue(
    "WARNING",
    "sample_level_activity_contrasts_missing",
    "No sample-level activity contrast table was found; summary will contain contrast-signature evidence only."
  )
}

sample_cols <- c(
  "sample_level_call",
  "sample_activity_difference",
  "sample_p_value",
  "sample_adjusted_p_value",
  "mean_case_activity",
  "mean_control_activity",
  "case_value",
  "control_value",
  "case_samples",
  "control_samples"
)

for (col in sample_cols) {
  if (!col %in% names(activity_summary)) {
    activity_summary[[col]] <- if (grepl("p_value|difference|mean_|samples", col)) NA_real_ else ""
  }
}

activity_summary$has_sample_level_evidence <- nzchar(clean_text(activity_summary$sample_level_call))
activity_summary$sample_level_call[!activity_summary$has_sample_level_evidence] <- "not_available"

if (nrow(coverage_raw) > 0) {
  coverage_required <- c("network_type", "regulator", "contrast_id")
  missing_coverage <- setdiff(coverage_required, names(coverage_raw))

  if (length(missing_coverage) == 0) {
    coverage_common <- data.frame(
      network_type = clean_text(coverage_raw$network_type),
      regulator_or_pathway = clean_text(coverage_raw$regulator),
      contrast_id = clean_text(coverage_raw$contrast_id),
      coverage_status = col_text(coverage_raw, c("coverage_status"), ""),
      coverage_confidence = col_text(coverage_raw, c("coverage_confidence"), ""),
      coverage_fraction = col_num(coverage_raw, c("coverage_fraction")),
      network_targets_total = col_num(coverage_raw, c("network_targets_total")),
      minimum_targets_required = col_num(coverage_raw, c("minimum_targets_required")),
      coverage_note = col_text(coverage_raw, c("coverage_note")),
      stringsAsFactors = FALSE
    )

    activity_summary <- merge(
      activity_summary,
      coverage_common,
      by = c("network_type", "regulator_or_pathway", "contrast_id"),
      all.x = TRUE
    )
  } else {
    add_issue("WARNING", "coverage_columns_missing", paste(missing_coverage, collapse = ";"))
  }
}

coverage_cols <- c(
  "coverage_status",
  "coverage_confidence",
  "coverage_fraction",
  "network_targets_total",
  "minimum_targets_required",
  "coverage_note"
)

for (col in coverage_cols) {
  if (!col %in% names(activity_summary)) {
    activity_summary[[col]] <- if (grepl("fraction|total|required", col)) NA_real_ else ""
  }
}

activity_summary$absolute_activity_score <- abs(activity_summary$activity_score)
activity_summary$absolute_sample_activity_difference <- abs(activity_summary$sample_activity_difference)

activity_summary$overall_evidence_confidence <- ifelse(
  activity_summary$inference_confidence == "high" &
    grepl("^significant_", activity_summary$activity_call) &
    (
      activity_summary$sample_level_call == "not_available" |
        grepl("^significant_", activity_summary$sample_level_call)
    ),
  "high",
  ifelse(
    activity_summary$inference_confidence %in% c("high", "medium") &
      grepl("^(significant|nominal)_", activity_summary$activity_call),
    "medium",
    "low"
  )
)

activity_summary$evidence_summary <- paste0(
  activity_summary$regulator_or_pathway,
  " is inferred as ",
  activity_summary$inferred_activity,
  " in ",
  activity_summary$contrast_id,
  " from ",
  activity_summary$measured_targets,
  " measured network targets. Top supporting genes: ",
  activity_summary$top_supporting_genes,
  ". Caveat: inferred activity, not direct measurement or proof of causality."
)

activity_summary$ranking_basis <- paste0(
  "Ranked by direct activity-call strength, sample-level call strength when available, adjusted p-value, and absolute activity score."
)

activity_summary$direct_call_order <- call_order(activity_summary$activity_call)
activity_summary$sample_call_order <- call_order(activity_summary$sample_level_call)
activity_summary$adjusted_p_value_for_order <- activity_summary$adjusted_p_value
activity_summary$adjusted_p_value_for_order[is.na(activity_summary$adjusted_p_value_for_order)] <- 1
activity_summary$sample_adjusted_p_value_for_order <- activity_summary$sample_adjusted_p_value
activity_summary$sample_adjusted_p_value_for_order[is.na(activity_summary$sample_adjusted_p_value_for_order)] <- 1

activity_summary <- activity_summary[order(
  activity_summary$direct_call_order,
  activity_summary$sample_call_order,
  activity_summary$adjusted_p_value_for_order,
  -activity_summary$absolute_activity_score,
  -activity_summary$absolute_sample_activity_difference,
  activity_summary$activity_class,
  activity_summary$regulator_or_pathway
), , drop = FALSE]

activity_summary$activity_summary_rank <- seq_len(nrow(activity_summary))

activity_summary <- activity_summary[, c(
  "activity_summary_rank",
  "activity_class",
  "network_type",
  "regulator_or_pathway",
  "contrast_id",
  "source_network",
  "inferred_activity",
  "activity_call",
  "activity_score",
  "p_value",
  "adjusted_p_value",
  "inference_confidence",
  "overall_evidence_confidence",
  "measured_targets",
  "network_targets_total",
  "coverage_fraction",
  "coverage_status",
  "coverage_confidence",
  "agreement_targets",
  "opposition_targets",
  "top_supporting_genes",
  "has_sample_level_evidence",
  "sample_level_call",
  "sample_activity_difference",
  "sample_p_value",
  "sample_adjusted_p_value",
  "mean_case_activity",
  "mean_control_activity",
  "case_value",
  "control_value",
  "case_samples",
  "control_samples",
  "evidence_summary",
  "activity_score_method",
  "ranking_basis",
  "interpretation_caveat"
)]

regulator_summary <- activity_summary[
  activity_summary$activity_class == "transcription_factor",
  ,
  drop = FALSE
]

pathway_summary <- activity_summary[
  activity_summary$activity_class == "pathway",
  ,
  drop = FALSE
]

top_findings <- activity_summary[
  grepl("^(significant|nominal)_", activity_summary$activity_call),
  ,
  drop = FALSE
]

top_findings <- head(top_findings, 50)

normalize_support <- function(df, activity_class, name_col_candidates, weight_col_candidates) {
  if (nrow(df) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  name_col <- pick_col(df, name_col_candidates)
  contrast_col <- pick_col(df, c("contrast_id", "contrast"))
  target_col <- pick_col(df, c("target_gene", "gene"))
  weight_col <- pick_col(df, weight_col_candidates)

  if (is.na(name_col) || is.na(contrast_col) || is.na(target_col)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  data.frame(
    activity_class = activity_class,
    regulator_or_pathway = clean_text(df[[name_col]]),
    contrast_id = clean_text(df[[contrast_col]]),
    target_gene = clean_text(df[[target_col]]),
    network_weight = if (!is.na(weight_col)) as_num(df[[weight_col]]) else NA_real_,
    target_statistic = col_num(df, c("activity_value")),
    signed_target_contribution = col_num(df, c("signed_target_contribution")),
    direction_agreement = col_text(df, c("direction_agreement")),
    evidence_source = col_text(df, c("evidence_source")),
    reference = col_text(df, c("reference")),
    stringsAsFactors = FALSE
  )
}

supporting_evidence <- rbind(
  normalize_support(tf_support_raw, "transcription_factor", c("regulator"), c("interaction_weight")),
  normalize_support(pathway_support_raw, "pathway", c("pathway"), c("signature_weight", "interaction_weight"))
)

if (nrow(supporting_evidence) > 0) {
  supporting_evidence <- supporting_evidence[order(
    supporting_evidence$activity_class,
    supporting_evidence$regulator_or_pathway,
    supporting_evidence$contrast_id,
    -abs(supporting_evidence$signed_target_contribution),
    supporting_evidence$target_gene
  ), , drop = FALSE]
}

review_rows <- list()

weak <- activity_summary[
  activity_summary$overall_evidence_confidence == "low" |
    activity_summary$activity_call == "weak_or_uncertain",
  ,
  drop = FALSE
]

if (nrow(weak) > 0) {
  review_rows[[length(review_rows) + 1]] <- data.frame(
    review_reason = "low_confidence_or_weak_activity_call",
    activity_class = weak$activity_class,
    regulator_or_pathway = weak$regulator_or_pathway,
    contrast_id = weak$contrast_id,
    detail = weak$activity_call,
    stringsAsFactors = FALSE
  )
}

weak_sample <- activity_summary[
  activity_summary$has_sample_level_evidence &
    activity_summary$sample_level_call == "weak_or_uncertain",
  ,
  drop = FALSE
]

if (nrow(weak_sample) > 0) {
  review_rows[[length(review_rows) + 1]] <- data.frame(
    review_reason = "weak_sample_level_contrast",
    activity_class = weak_sample$activity_class,
    regulator_or_pathway = weak_sample$regulator_or_pathway,
    contrast_id = weak_sample$contrast_id,
    detail = weak_sample$sample_level_call,
    stringsAsFactors = FALSE
  )
}

manual_review <- if (length(review_rows) > 0) {
  do.call(rbind, review_rows)
} else {
  data.frame(
    review_reason = character(),
    activity_class = character(),
    regulator_or_pathway = character(),
    contrast_id = character(),
    detail = character(),
    stringsAsFactors = FALSE
  )
}

coverage_exclusions <- data.frame(stringsAsFactors = FALSE)

if (nrow(coverage_raw) > 0 &&
    all(c("network_type", "regulator", "contrast_id") %in% names(coverage_raw))) {
  coverage_status <- col_text(coverage_raw, c("coverage_status"))
  coverage_exclusions <- coverage_raw[
    coverage_status != "" & coverage_status != "sufficient_for_inference",
    ,
    drop = FALSE
  ]
}

if (nrow(activity_summary) == 0) {
  add_issue("ERROR", "empty_activity_summary", "No activity summary rows were created.")
}

if (nrow(top_findings) == 0) {
  add_issue("WARNING", "no_nominal_or_significant_findings", "No TF/pathway activity rows had nominal or significant calls.")
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

write_tsv(activity_summary, file.path(processed_dir, "activity_evidence_summary.tsv"))
write_tsv(regulator_summary, file.path(processed_dir, "regulator_activity_summary.tsv"))
write_tsv(pathway_summary, file.path(processed_dir, "pathway_activity_summary.tsv"))
write_tsv(top_findings, file.path(processed_dir, "top_activity_findings.tsv"))
write_tsv(supporting_evidence, file.path(processed_dir, "activity_supporting_gene_evidence.tsv"))
write_tsv(manual_review, file.path(processed_dir, "activity_inference_review_queue.tsv"))
write_tsv(coverage_exclusions, file.path(processed_dir, "activity_coverage_exclusions.tsv"))

write_csv(activity_summary, file.path(outputs_dir, "activity_evidence_summary.csv"))
write_csv(regulator_summary, file.path(outputs_dir, "regulator_activity_summary.csv"))
write_csv(pathway_summary, file.path(outputs_dir, "pathway_activity_summary.csv"))
write_csv(top_findings, file.path(outputs_dir, "top_activity_findings.csv"))
write_csv(manual_review, file.path(outputs_dir, "activity_inference_review_queue.csv"))
write_csv(issues, file.path(processed_dir, "activity_evidence_summary_issues.csv"))

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "activity_summary_rows",
    "tf_regulator_rows",
    "pathway_rows",
    "top_findings",
    "supporting_gene_rows",
    "manual_review_rows",
    "coverage_exclusion_rows",
    "high_confidence_rows",
    "medium_confidence_rows",
    "low_confidence_rows",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(activity_summary),
    nrow(regulator_summary),
    nrow(pathway_summary),
    nrow(top_findings),
    nrow(supporting_evidence),
    nrow(manual_review),
    nrow(coverage_exclusions),
    sum(activity_summary$overall_evidence_confidence == "high"),
    sum(activity_summary$overall_evidence_confidence == "medium"),
    sum(activity_summary$overall_evidence_confidence == "low"),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "activity_evidence_summary_metrics.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "activity_evidence_summary_metrics.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

top_rows <- head(activity_summary, 40)

top_rows_html <- if (nrow(top_rows) == 0) {
  "<tr><td colspan=\"10\">No activity summary rows.</td></tr>"
} else {
  paste(
    apply(top_rows, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["activity_summary_rank"]]), "</td>",
        "<td>", html_escape(row[["activity_class"]]), "</td>",
        "<td>", html_escape(row[["regulator_or_pathway"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["inferred_activity"]]), "</td>",
        "<td>", html_escape(row[["activity_call"]]), "</td>",
        "<td>", html_escape(fmt_num(row[["activity_score"]], 3)), "</td>",
        "<td>", html_escape(fmt_num(row[["adjusted_p_value"]], 4)), "</td>",
        "<td>", html_escape(row[["overall_evidence_confidence"]]), "</td>",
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
  "<html><head><meta charset=\"utf-8\"><title>Activity evidence summary</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;vertical-align:top;}",
  "th{background:#f3f4f6;text-align:left;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  "</style></head><body>\n",
  "<h1>Activity evidence summary</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>This report summarizes inferred TF and pathway activity evidence. ",
  "These activities are inferred from expression and network signatures, not direct measurements or proof of causality.</p>\n",
  "<h2>Summary</h2>",
  "<ul>",
  "<li>Activity rows: ", nrow(activity_summary), "</li>",
  "<li>TF rows: ", nrow(regulator_summary), "</li>",
  "<li>Pathway rows: ", nrow(pathway_summary), "</li>",
  "<li>Top findings: ", nrow(top_findings), "</li>",
  "<li>Supporting gene rows: ", nrow(supporting_evidence), "</li>",
  "<li>Manual-review rows: ", nrow(manual_review), "</li>",
  "</ul>",
  "<h2>Top inferred activities</h2>",
  "<table><tr><th>Rank</th><th>Class</th><th>Regulator/pathway</th><th>Contrast</th><th>Direction</th><th>Call</th><th>Score</th><th>Adjusted p</th><th>Confidence</th><th>Top supporting genes</th></tr>",
  top_rows_html,
  "</table>",
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows_html,
  "</table>",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "activity_evidence_summary_report.html"))

message("Regulator/pathway evidence summarization complete.")
message("Status: ", status)
message("Activity summary rows: ", nrow(activity_summary))
message("TF regulator rows: ", nrow(regulator_summary))
message("Pathway rows: ", nrow(pathway_summary))
message("Top findings: ", nrow(top_findings))
message("Supporting gene rows: ", nrow(supporting_evidence))
message("Manual-review rows: ", nrow(manual_review))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "Regulator/pathway evidence summarization failed. See data/processed/activity_evidence_summary_issues.csv",
    call. = FALSE
  )
}