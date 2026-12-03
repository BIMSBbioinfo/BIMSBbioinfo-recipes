#!/usr/bin/env Rscript
# language: R

node_version <- "final_tf_pathway_activity_report_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "activity_plots")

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

link_if_exists <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    return("")
  }
  paste0("<a href=\"", html_escape(path), "\">", html_escape(label), "</a>")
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

tracked_files <- data.frame(
  label = c(
    "activity_evidence_summary",
    "regulator_activity_summary",
    "pathway_activity_summary",
    "top_activity_findings",
    "activity_supporting_gene_evidence",
    "activity_inference_review_queue",
    "activity_coverage_exclusions",
    "tf_activity_scores",
    "pathway_activity_scores",
    "sample_level_activity_scores",
    "sample_level_activity_contrasts",
    "activity_network_coverage_gates",
    "activity_plot_manifest",
    "activity_plots_report"
  ),
  path = c(
    file.path(processed_dir, "activity_evidence_summary.tsv"),
    file.path(processed_dir, "regulator_activity_summary.tsv"),
    file.path(processed_dir, "pathway_activity_summary.tsv"),
    file.path(processed_dir, "top_activity_findings.tsv"),
    file.path(processed_dir, "activity_supporting_gene_evidence.tsv"),
    file.path(processed_dir, "activity_inference_review_queue.tsv"),
    file.path(processed_dir, "activity_coverage_exclusions.tsv"),
    file.path(processed_dir, "tf_activity_scores.tsv"),
    file.path(processed_dir, "pathway_activity_scores.tsv"),
    file.path(processed_dir, "sample_level_activity_scores.tsv"),
    file.path(processed_dir, "sample_level_activity_contrasts.tsv"),
    file.path(processed_dir, "activity_network_coverage_gates.tsv"),
    file.path(processed_dir, "activity_plot_manifest.tsv"),
    file.path(outputs_dir, "activity_plots_report.html")
  ),
  required = c(
    TRUE, TRUE, TRUE, TRUE,
    TRUE, TRUE, FALSE,
    TRUE, TRUE, FALSE, FALSE,
    TRUE, TRUE, FALSE
  ),
  stringsAsFactors = FALSE
)

tracked_files$exists <- file.exists(tracked_files$path)
tracked_files$status <- ifelse(
  tracked_files$exists,
  "present",
  ifelse(tracked_files$required, "missing_required", "missing_optional")
)

missing_required <- tracked_files[tracked_files$status == "missing_required", , drop = FALSE]
if (nrow(missing_required) > 0) {
  add_issue(
    "ERROR",
    "required_outputs_missing",
    paste(missing_required$path, collapse = "; ")
  )
}

activity <- read_tsv(file.path(processed_dir, "activity_evidence_summary.tsv"), required = TRUE)
regulator_summary <- read_tsv(file.path(processed_dir, "regulator_activity_summary.tsv"), required = TRUE)
pathway_summary <- read_tsv(file.path(processed_dir, "pathway_activity_summary.tsv"), required = TRUE)
top_findings <- read_tsv(file.path(processed_dir, "top_activity_findings.tsv"), required = TRUE)
review_queue <- read_tsv(file.path(processed_dir, "activity_inference_review_queue.tsv"), required = TRUE)
coverage <- read_tsv(file.path(processed_dir, "activity_network_coverage_gates.tsv"), required = TRUE)
plot_manifest <- read_tsv(file.path(processed_dir, "activity_plot_manifest.tsv"), required = TRUE)
sample_contrasts <- read_tsv(file.path(processed_dir, "sample_level_activity_contrasts.tsv"), required = FALSE)

required_activity_cols <- c(
  "activity_summary_rank",
  "activity_class",
  "regulator_or_pathway",
  "contrast_id",
  "inferred_activity",
  "activity_call",
  "activity_score",
  "adjusted_p_value",
  "overall_evidence_confidence",
  "measured_targets",
  "top_supporting_genes",
  "evidence_summary",
  "interpretation_caveat"
)

missing_activity_cols <- setdiff(required_activity_cols, names(activity))
if (length(missing_activity_cols) > 0) {
  add_issue(
    "ERROR",
    "activity_summary_missing_columns",
    paste(missing_activity_cols, collapse = ";")
  )
}

if (nrow(activity) == 0) {
  add_issue("ERROR", "empty_activity_summary", "Final activity summary has no rows.")
}

if (nrow(plot_manifest) == 0) {
  add_issue("WARNING", "plot_manifest_empty", "No plots are listed in the plot manifest.")
}

if (any(tracked_files$status == "missing_optional")) {
  add_issue(
    "WARNING",
    "optional_outputs_missing",
    paste(tracked_files$path[tracked_files$status == "missing_optional"], collapse = "; ")
  )
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "final_activity_report_issues.csv"))
  stop("Final activity report failed before report writing.", call. = FALSE)
}

activity$activity_class <- clean_text(activity$activity_class)
activity$regulator_or_pathway <- clean_text(activity$regulator_or_pathway)
activity$contrast_id <- clean_text(activity$contrast_id)
activity$inferred_activity <- clean_text(activity$inferred_activity)
activity$activity_call <- clean_text(activity$activity_call)
activity$overall_evidence_confidence <- clean_text(activity$overall_evidence_confidence)
activity$activity_score <- as_num(activity$activity_score)
activity$adjusted_p_value <- as_num(activity$adjusted_p_value)
activity$measured_targets <- as_num(activity$measured_targets)
activity$top_supporting_genes <- clean_text(activity$top_supporting_genes)
activity$evidence_summary <- clean_text(activity$evidence_summary)
activity$interpretation_caveat <- clean_text(activity$interpretation_caveat)

if ("sample_activity_difference" %in% names(activity)) {
  activity$sample_activity_difference <- as_num(activity$sample_activity_difference)
} else {
  activity$sample_activity_difference <- NA_real_
}

if ("sample_level_call" %in% names(activity)) {
  activity$sample_level_call <- clean_text(activity$sample_level_call)
} else {
  activity$sample_level_call <- "not_available"
}

top_report <- activity[order(
  activity$activity_summary_rank,
  -abs(activity$activity_score),
  activity$regulator_or_pathway
), , drop = FALSE]

top_report <- head(top_report, 50)

top_tf <- regulator_summary
if (nrow(top_tf) > 0 && "activity_summary_rank" %in% names(top_tf)) {
  top_tf <- top_tf[order(as_num(top_tf$activity_summary_rank)), , drop = FALSE]
}
top_tf <- head(top_tf, 25)

top_pathway <- pathway_summary
if (nrow(top_pathway) > 0 && "activity_summary_rank" %in% names(top_pathway)) {
  top_pathway <- top_pathway[order(as_num(top_pathway$activity_summary_rank)), , drop = FALSE]
}
top_pathway <- head(top_pathway, 25)

coverage_status <- if ("coverage_status" %in% names(coverage)) clean_text(coverage$coverage_status) else rep("", nrow(coverage))
coverage_class <- if ("activity_class" %in% names(coverage)) clean_text(coverage$activity_class) else rep("", nrow(coverage))

coverage_table <- as.data.frame(
  table(
    activity_class = coverage_class,
    coverage_status = coverage_status
  ),
  stringsAsFactors = FALSE
)
coverage_table <- coverage_table[coverage_table$Freq > 0, , drop = FALSE]

call_table <- as.data.frame(
  table(
    activity_class = activity$activity_class,
    activity_call = activity$activity_call
  ),
  stringsAsFactors = FALSE
)
call_table <- call_table[call_table$Freq > 0, , drop = FALSE]

confidence_table <- as.data.frame(
  table(
    activity_class = activity$activity_class,
    confidence = activity$overall_evidence_confidence
  ),
  stringsAsFactors = FALSE
)
confidence_table <- confidence_table[confidence_table$Freq > 0, , drop = FALSE]

sample_call_table <- data.frame(stringsAsFactors = FALSE)
if (nrow(sample_contrasts) > 0 &&
    "activity_class" %in% names(sample_contrasts) &&
    "sample_level_call" %in% names(sample_contrasts)) {
  sample_call_table <- as.data.frame(
    table(
      activity_class = clean_text(sample_contrasts$activity_class),
      sample_level_call = clean_text(sample_contrasts$sample_level_call)
    ),
    stringsAsFactors = FALSE
  )
  sample_call_table <- sample_call_table[sample_call_table$Freq > 0, , drop = FALSE]
}

review_table <- data.frame(stringsAsFactors = FALSE)
if (nrow(review_queue) > 0 && "review_reason" %in% names(review_queue)) {
  review_table <- as.data.frame(
    table(review_reason = clean_text(review_queue$review_reason)),
    stringsAsFactors = FALSE
  )
  review_table <- review_table[review_table$Freq > 0, , drop = FALSE]
}

write_csv(activity, file.path(outputs_dir, "final_activity_evidence_summary.csv"))
write_csv(regulator_summary, file.path(outputs_dir, "final_regulator_activity_summary.csv"))
write_csv(pathway_summary, file.path(outputs_dir, "final_pathway_activity_summary.csv"))
write_csv(top_findings, file.path(outputs_dir, "final_top_activity_findings.csv"))
write_csv(review_queue, file.path(outputs_dir, "final_activity_review_queue.csv"))

write_tsv(tracked_files, file.path(processed_dir, "final_activity_report_manifest.tsv"))
write_csv(tracked_files, file.path(outputs_dir, "final_activity_report_manifest.csv"))

write_tsv(call_table, file.path(processed_dir, "final_activity_call_summary.tsv"))
write_tsv(confidence_table, file.path(processed_dir, "final_activity_confidence_summary.tsv"))
write_tsv(coverage_table, file.path(processed_dir, "final_activity_coverage_summary.tsv"))
write_tsv(sample_call_table, file.path(processed_dir, "final_sample_level_activity_call_summary.tsv"))
write_tsv(review_table, file.path(processed_dir, "final_activity_review_summary.tsv"))

required_final_columns <- data.frame(
  column = required_activity_cols,
  present = required_activity_cols %in% names(activity),
  stringsAsFactors = FALSE
)

write_tsv(
  required_final_columns,
  file.path(processed_dir, "final_activity_required_column_check.tsv")
)

plot_manifest$file_exists <- file.exists(clean_text(plot_manifest$file))

if (any(!plot_manifest$file_exists)) {
  add_issue(
    "WARNING",
    "plot_files_missing",
    paste(plot_manifest$file[!plot_manifest$file_exists], collapse = "; ")
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "activity_rows",
    "tf_regulator_rows",
    "pathway_rows",
    "top_findings",
    "sample_level_contrast_rows",
    "manual_review_rows",
    "coverage_rows",
    "plots",
    "required_outputs_missing",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(activity),
    nrow(regulator_summary),
    nrow(pathway_summary),
    nrow(top_findings),
    nrow(sample_contrasts),
    nrow(review_queue),
    nrow(coverage),
    nrow(plot_manifest),
    nrow(missing_required),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "final_activity_report_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "final_activity_report_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

write_csv(issues, file.path(processed_dir, "final_activity_report_issues.csv"))

table_html <- function(df, max_rows = 25) {
  if (nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  df <- head(df, max_rows)
  headers <- paste0("<th>", html_escape(names(df)), "</th>", collapse = "")

  rows <- apply(df, 1, function(row) {
    paste0(
      "<tr>",
      paste0("<td>", html_escape(row), "</td>", collapse = ""),
      "</tr>"
    )
  })

  paste0(
    "<table><tr>",
    headers,
    "</tr>",
    paste(rows, collapse = "\n"),
    "</table>"
  )
}

top_report_html <- table_html(
  top_report[, intersect(c(
    "activity_summary_rank",
    "activity_class",
    "regulator_or_pathway",
    "contrast_id",
    "inferred_activity",
    "activity_call",
    "activity_score",
    "adjusted_p_value",
    "overall_evidence_confidence",
    "measured_targets",
    "top_supporting_genes"
  ), names(top_report)), drop = FALSE],
  max_rows = 50
)

top_tf_html <- table_html(
  top_tf[, intersect(c(
    "activity_summary_rank",
    "regulator_or_pathway",
    "inferred_activity",
    "activity_call",
    "activity_score",
    "adjusted_p_value",
    "overall_evidence_confidence",
    "measured_targets",
    "top_supporting_genes"
  ), names(top_tf)), drop = FALSE],
  max_rows = 25
)

top_pathway_html <- table_html(
  top_pathway[, intersect(c(
    "activity_summary_rank",
    "regulator_or_pathway",
    "inferred_activity",
    "activity_call",
    "activity_score",
    "adjusted_p_value",
    "overall_evidence_confidence",
    "measured_targets",
    "top_supporting_genes"
  ), names(top_pathway)), drop = FALSE],
  max_rows = 25
)

plot_cards <- if (nrow(plot_manifest) == 0) {
  "<p>No plot manifest rows.</p>"
} else {
  paste(
    apply(plot_manifest, 1, function(row) {
      path <- clean_text(row[["file"]])
      if (!file.exists(path)) {
        return("")
      }

      rel <- file.path("activity_plots", basename(path))
      paste0(
        "<section class=\"plot-card\">",
        "<h3>", html_escape(row[["title"]]), "</h3>",
        "<p>", html_escape(row[["description"]]), "</p>",
        "<img src=\"", html_escape(rel), "\" alt=\"", html_escape(row[["title"]]), "\">",
        "</section>"
      )
    }),
    collapse = "\n"
  )
}

manifest_links <- paste(
  apply(tracked_files, 1, function(row) {
    if (row[["exists"]] %in% c(TRUE, "TRUE", "true")) {
      paste0(
        "<li><code>",
        html_escape(row[["label"]]),
        "</code>: ",
        link_if_exists(row[["path"]], row[["path"]]),
        "</li>"
      )
    } else {
      paste0(
        "<li><code>",
        html_escape(row[["label"]]),
        "</code>: missing ",
        html_escape(row[["path"]]),
        "</li>"
      )
    }
  }),
  collapse = "\n"
)

issue_html <- table_html(issues, max_rows = 100)
call_html <- table_html(call_table, max_rows = 100)
confidence_html <- table_html(confidence_table, max_rows = 100)
coverage_html <- table_html(coverage_table, max_rows = 100)
sample_html <- table_html(sample_call_table, max_rows = 100)
review_html <- table_html(review_table, max_rows = 100)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>TF and pathway activity report</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;line-height:1.45;}",
  "h1,h2,h3{color:#111;}",
  "table{border-collapse:collapse;width:100%;margin:12px 0 24px 0;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;text-align:left;vertical-align:top;}",
  "th{background:#f3f4f6;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  ".summary{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;margin:18px 0 24px 0;}",
  ".metric{border:1px solid #ddd;padding:12px;background:#fafafa;}",
  ".metric strong{display:block;font-size:22px;margin-top:4px;}",
  ".caveat{border-left:4px solid #b7791f;background:#fff8e6;padding:10px 12px;margin:16px 0;}",
  ".plot-card{border-top:1px solid #ddd;padding-top:18px;margin-top:24px;}",
  ".plot-card img{max-width:100%;height:auto;border:1px solid #ddd;background:white;}",
  "</style></head><body>\n",
  "<h1>TF and pathway activity report</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>",
  "<div class=\"caveat\">These outputs are inferred activities from expression statistics and TF/pathway networks. ",
  "They are not direct regulator measurements and are not proof of causality.</div>",
  "<div class=\"summary\">",
  "<div class=\"metric\">Activity rows<strong>", nrow(activity), "</strong></div>",
  "<div class=\"metric\">TF rows<strong>", nrow(regulator_summary), "</strong></div>",
  "<div class=\"metric\">Pathway rows<strong>", nrow(pathway_summary), "</strong></div>",
  "<div class=\"metric\">Top findings<strong>", nrow(top_findings), "</strong></div>",
  "<div class=\"metric\">Sample-level contrasts<strong>", nrow(sample_contrasts), "</strong></div>",
  "<div class=\"metric\">Manual-review rows<strong>", nrow(review_queue), "</strong></div>",
  "<div class=\"metric\">Plots<strong>", nrow(plot_manifest), "</strong></div>",
  "</div>",
  "<h2>Top inferred activities</h2>",
  top_report_html,
  "<h2>Top transcription factors</h2>",
  top_tf_html,
  "<h2>Pathway activities</h2>",
  top_pathway_html,
  "<h2>Activity-call summary</h2>",
  call_html,
  "<h2>Confidence summary</h2>",
  confidence_html,
  "<h2>Coverage summary</h2>",
  coverage_html,
  "<h2>Sample-level summary</h2>",
  sample_html,
  "<h2>Manual-review summary</h2>",
  review_html,
  "<h2>Plots</h2>",
  plot_cards,
  "<h2>Tracked outputs</h2>",
  "<ul>",
  manifest_links,
  "</ul>",
  "<h2>Issues</h2>",
  issue_html,
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "report.html"))

message("Final TF/pathway activity report written to: outputs/report.html")
message("Status: ", status)
message("Activity rows: ", nrow(activity))
message("TF regulator rows: ", nrow(regulator_summary))
message("Pathway rows: ", nrow(pathway_summary))
message("Top findings: ", nrow(top_findings))
message("Sample-level contrast rows: ", nrow(sample_contrasts))
message("Manual-review rows: ", nrow(review_queue))
message("Plots: ", nrow(plot_manifest))
message("Required outputs missing: ", nrow(missing_required))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "Final TF/pathway activity report failed. See data/processed/final_activity_report_issues.csv",
    call. = FALSE
  )
}