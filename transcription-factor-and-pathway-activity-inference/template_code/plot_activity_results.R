#!/usr/bin/env Rscript
# language: R

node_version <- "plot_activity_results_v1.1"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "activity_plots")

invisible(dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Required R package not available: jsonlite", call. = FALSE)
}

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop(paste0("Required input file not found: ", path), call. = FALSE)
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

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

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

short_label <- function(x, max_chars = 30) {
  x <- clean_text(x)
  too_long <- nchar(x) > max_chars
  x[too_long] <- paste0(substr(x[too_long], 1, max_chars - 3), "...")
  x
}

safe_abs_order <- function(x) {
  x <- as_num(x)
  x[is.na(x)] <- -Inf
  order(-abs(x))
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

plots <- data.frame(
  plot_id = character(),
  title = character(),
  file = character(),
  status = character(),
  description = character(),
  stringsAsFactors = FALSE
)

add_plot_manifest <- function(plot_id, title, file, status, description) {
  plots <<- rbind(
    plots,
    data.frame(
      plot_id = plot_id,
      title = title,
      file = file,
      status = status,
      description = description,
      stringsAsFactors = FALSE
    )
  )
}

make_plot <- function(plot_id, title, filename, description, plot_fun) {
  path <- file.path(plot_dir, filename)
  plot_status <- "PASS"

  grDevices::png(path, width = 2200, height = 1400, res = 160)

  old_par <- par(no.readonly = TRUE)

  tryCatch(
    {
      plot_fun()
    },
    error = function(e) {
      plot_status <<- "WARNING"
      add_issue("WARNING", "plot_failed", paste0(plot_id, ": ", e$message))
      plot.new()
      title(main = title)
      text(0.5, 0.5, paste("Plot failed:", e$message), cex = 0.9)
    }
  )

  suppressWarnings(par(old_par))
  grDevices::dev.off()

  add_plot_manifest(plot_id, title, path, plot_status, description)
}

empty_plot <- function(title_text, message_text = "No data available for this plot.") {
  par(mar = c(5, 5, 4, 2), family = "sans")
  plot.new()
  title(main = title_text)
  text(0.5, 0.5, message_text, cex = 1)
}

draw_horizontal_count_table <- function(tab, title_text, xlab_text, fill_cols) {
  if (sum(tab) == 0) {
    empty_plot(title_text)
    return()
  }

  df <- as.data.frame(tab, stringsAsFactors = FALSE)
  names(df) <- c("category", "activity_class", "count")
  df <- df[df$count > 0, , drop = FALSE]

  if (nrow(df) == 0) {
    empty_plot(title_text)
    return()
  }

  df$label <- paste0(df$activity_class, " | ", df$category)
  df <- df[order(df$count, df$activity_class, df$category), , drop = FALSE]

  cols <- fill_cols[df$category]
  cols[is.na(cols)] <- "#777777"

  par(mar = c(5.5, 17, 4, 3), family = "sans")
  barplot(
    df$count,
    names.arg = short_label(df$label, 44),
    horiz = TRUE,
    las = 1,
    col = cols,
    border = NA,
    xlab = xlab_text,
    main = title_text,
    cex.names = 0.78
  )
  grid(nx = NA, ny = NULL, col = "#eeeeee")
}

activity_path <- file.path(processed_dir, "activity_evidence_summary.tsv")
review_path <- file.path(processed_dir, "activity_inference_review_queue.tsv")
coverage_path <- file.path(processed_dir, "activity_network_coverage_gates.tsv")

activity <- read_tsv(activity_path)
review_queue <- read_tsv(review_path, required = FALSE)
coverage <- read_tsv(coverage_path, required = FALSE)

required_cols <- c(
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
)

missing_cols <- setdiff(required_cols, names(activity))
if (length(missing_cols) > 0) {
  add_issue("ERROR", "missing_activity_summary_columns", paste(missing_cols, collapse = ";"))
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "activity_plot_issues.csv"))
  stop("Activity plotting failed before plot generation.", call. = FALSE)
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

activity$sample_activity_difference <- if ("sample_activity_difference" %in% names(activity)) {
  as_num(activity$sample_activity_difference)
} else {
  NA_real_
}

activity$sample_level_call <- if ("sample_level_call" %in% names(activity)) {
  clean_text(activity$sample_level_call)
} else {
  "not_available"
}

activity$coverage_fraction <- if ("coverage_fraction" %in% names(activity)) {
  as_num(activity$coverage_fraction)
} else {
  NA_real_
}

activity$plot_label <- paste0(activity$regulator_or_pathway, " (", activity$activity_class, ")")

class_cols <- c(
  transcription_factor = "#2f6fbb",
  pathway = "#b55d00"
)

direction_cols <- c(
  activated = "#c9332b",
  inhibited = "#2f6fbb",
  not_scored = "#777777"
)

call_cols <- c(
  significant_activated = "#c9332b",
  significant_inhibited = "#2f6fbb",
  nominal_activated = "#f09a36",
  nominal_inhibited = "#6aa4d8",
  weak_or_uncertain = "#999999",
  not_available = "#cccccc"
)

confidence_cols <- c(
  high = "#18794e",
  medium = "#b7791f",
  low = "#b42318"
)

make_plot(
  "top_activity_scores",
  "Top inferred TF and pathway activity scores",
  "top_activity_scores.png",
  "Horizontal bar plot of the strongest absolute inferred activity scores.",
  function() {
    top <- activity[safe_abs_order(activity$activity_score), , drop = FALSE]
    top <- head(top, 30)

    if (nrow(top) == 0) {
      empty_plot("Top inferred TF and pathway activity scores")
      return()
    }

    top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
    cols <- direction_cols[top$inferred_activity]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 16, 4, 4), family = "sans")
    barplot(
      top$activity_score,
      names.arg = short_label(top$plot_label, 38),
      horiz = TRUE,
      las = 1,
      col = cols,
      border = NA,
      xlab = "Inferred activity score",
      main = "Top inferred TF and pathway activity scores",
      cex.names = 0.75
    )
    abline(v = 0, col = "#333333", lwd = 1)
    grid(nx = NA, ny = NULL, col = "#eeeeee")
    legend(
      "bottomright",
      legend = c("Activated", "Inhibited"),
      fill = c(direction_cols["activated"], direction_cols["inhibited"]),
      bty = "n",
      cex = 0.85
    )
  }
)

make_plot(
  "top_tf_activity_scores",
  "Top inferred TF activities",
  "top_tf_activity_scores.png",
  "Horizontal bar plot of top transcription-factor activity scores.",
  function() {
    top <- activity[activity$activity_class == "transcription_factor", , drop = FALSE]
    top <- top[safe_abs_order(top$activity_score), , drop = FALSE]
    top <- head(top, 30)

    if (nrow(top) == 0) {
      empty_plot("Top inferred TF activities")
      return()
    }

    top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
    cols <- direction_cols[top$inferred_activity]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 12, 4, 4), family = "sans")
    barplot(
      top$activity_score,
      names.arg = short_label(top$regulator_or_pathway, 30),
      horiz = TRUE,
      las = 1,
      col = cols,
      border = NA,
      xlab = "Inferred TF activity score",
      main = "Top inferred TF activities",
      cex.names = 0.78
    )
    abline(v = 0, col = "#333333", lwd = 1)
    grid(nx = NA, ny = NULL, col = "#eeeeee")
    legend(
      "bottomright",
      legend = c("Activated", "Inhibited"),
      fill = c(direction_cols["activated"], direction_cols["inhibited"]),
      bty = "n",
      cex = 0.85
    )
  }
)

make_plot(
  "pathway_activity_scores",
  "Inferred pathway activities",
  "pathway_activity_scores.png",
  "Bar plot of inferred pathway activity scores.",
  function() {
    top <- activity[activity$activity_class == "pathway", , drop = FALSE]
    top <- top[order(-abs(top$activity_score), top$regulator_or_pathway), , drop = FALSE]

    if (nrow(top) == 0) {
      empty_plot("Inferred pathway activities")
      return()
    }

    top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
    cols <- direction_cols[top$inferred_activity]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 10, 4, 4), family = "sans")
    barplot(
      top$activity_score,
      names.arg = short_label(top$regulator_or_pathway, 34),
      horiz = TRUE,
      las = 1,
      col = cols,
      border = NA,
      xlab = "Inferred pathway activity score",
      main = "Inferred pathway activities",
      cex.names = 0.9
    )
    abline(v = 0, col = "#333333", lwd = 1)
    grid(nx = NA, ny = NULL, col = "#eeeeee")
  }
)

make_plot(
  "activity_call_counts",
  "Activity-call counts",
  "activity_call_counts.png",
  "Counts of significant, nominal, and weak activity calls by activity class.",
  function() {
    tab <- table(activity$activity_call, activity$activity_class)
    draw_horizontal_count_table(
      tab,
      "Activity-call counts",
      "Activity rows",
      call_cols
    )
  }
)

make_plot(
  "confidence_counts",
  "Evidence-confidence counts",
  "confidence_counts.png",
  "Counts of high, medium, and low evidence-confidence labels by activity class.",
  function() {
    tab <- table(activity$overall_evidence_confidence, activity$activity_class)
    draw_horizontal_count_table(
      tab,
      "Evidence-confidence counts",
      "Activity rows",
      confidence_cols
    )
  }
)

make_plot(
  "sample_level_activity_differences",
  "Top sample-level activity differences",
  "sample_level_activity_differences.png",
  "Horizontal bar plot of strongest inferred case-control sample-level activity differences.",
  function() {
    top <- activity[!is.na(activity$sample_activity_difference), , drop = FALSE]
    top <- top[order(-abs(top$sample_activity_difference), top$regulator_or_pathway), , drop = FALSE]
    top <- head(top, 30)

    if (nrow(top) == 0) {
      empty_plot("Top sample-level activity differences")
      return()
    }

    top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
    cols <- class_cols[top$activity_class]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 16, 4, 4), family = "sans")
    barplot(
      top$sample_activity_difference,
      names.arg = short_label(top$plot_label, 38),
      horiz = TRUE,
      las = 1,
      col = cols,
      border = NA,
      xlab = "Mean case-control inferred activity difference",
      main = "Top sample-level activity differences",
      cex.names = 0.75
    )
    abline(v = 0, col = "#333333", lwd = 1)
    grid(nx = NA, ny = NULL, col = "#eeeeee")
    legend(
      "bottomright",
      legend = c("TF", "Pathway"),
      fill = c(class_cols["transcription_factor"], class_cols["pathway"]),
      bty = "n",
      cex = 0.85
    )
  }
)

make_plot(
  "coverage_vs_activity_score",
  "Coverage versus inferred activity score",
  "coverage_vs_activity_score.png",
  "Scatter plot of coverage fraction against absolute inferred activity score.",
  function() {
    df <- activity[
      !is.na(activity$coverage_fraction) &
        !is.na(activity$activity_score),
      ,
      drop = FALSE
    ]

    if (nrow(df) == 0) {
      empty_plot("Coverage versus inferred activity score")
      return()
    }

    cols <- class_cols[df$activity_class]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 5.5, 4, 4), family = "sans")
    plot(
      df$coverage_fraction,
      abs(df$activity_score),
      pch = 19,
      col = adjustcolor(cols, alpha.f = 0.75),
      xlab = "Measured-target coverage fraction",
      ylab = "Absolute inferred activity score",
      main = "Coverage versus inferred activity score"
    )
    grid(col = "#eeeeee")
    legend(
      "topright",
      legend = c("TF", "Pathway"),
      col = c(class_cols["transcription_factor"], class_cols["pathway"]),
      pch = 19,
      bty = "n",
      cex = 0.85
    )
  }
)

make_plot(
  "measured_target_support",
  "Measured target support",
  "measured_target_support.png",
  "Horizontal bar plot of measured target counts supporting top inferred activities.",
  function() {
    top <- activity[order(-activity$measured_targets, -abs(activity$activity_score)), , drop = FALSE]
    top <- head(top, 30)

    if (nrow(top) == 0) {
      empty_plot("Measured target support")
      return()
    }

    top <- top[rev(seq_len(nrow(top))), , drop = FALSE]
    cols <- class_cols[top$activity_class]
    cols[is.na(cols)] <- "#777777"

    par(mar = c(5.5, 16, 4, 4), family = "sans")
    barplot(
      top$measured_targets,
      names.arg = short_label(top$plot_label, 38),
      horiz = TRUE,
      las = 1,
      col = cols,
      border = NA,
      xlab = "Measured network targets",
      main = "Measured target support",
      cex.names = 0.75
    )
    grid(nx = NA, ny = NULL, col = "#eeeeee")
    legend(
      "bottomright",
      legend = c("TF", "Pathway"),
      fill = c(class_cols["transcription_factor"], class_cols["pathway"]),
      bty = "n",
      cex = 0.85
    )
  }
)

make_plot(
  "manual_review_categories",
  "Manual-review categories",
  "manual_review_categories.png",
  "Counts of activity rows sent to manual review by review reason.",
  function() {
    if (nrow(review_queue) == 0 || !"review_reason" %in% names(review_queue)) {
      empty_plot("Manual-review categories", "No manual-review queue rows.")
      return()
    }

    reasons <- sort(table(clean_text(review_queue$review_reason)), decreasing = TRUE)
    reasons <- reasons[names(reasons) != ""]

    if (length(reasons) == 0) {
      empty_plot("Manual-review categories", "No manual-review reason values.")
      return()
    }

    par(mar = c(5.5, 17, 4, 4), family = "sans")
    barplot(
      rev(as.numeric(reasons)),
      names.arg = short_label(rev(names(reasons)), 44),
      horiz = TRUE,
      las = 1,
      col = "#b42318",
      border = NA,
      xlab = "Rows",
      main = "Manual-review categories",
      cex.names = 0.78
    )
    grid(nx = NA, ny = NULL, col = "#eeeeee")
  }
)

make_plot(
  "coverage_gate_summary",
  "Coverage gate summary",
  "coverage_gate_summary.png",
  "Counts of sufficient and low-coverage regulator/pathway rows.",
  function() {
    if (nrow(coverage) == 0 ||
        !"coverage_status" %in% names(coverage) ||
        !"activity_class" %in% names(coverage)) {
      empty_plot("Coverage gate summary", "Coverage gate table unavailable.")
      return()
    }

    tab <- table(clean_text(coverage$coverage_status), clean_text(coverage$activity_class))

    gate_cols <- c(
      sufficient_for_inference = "#18794e",
      low_coverage_exclude = "#b42318"
    )

    draw_horizontal_count_table(
      tab,
      "Coverage gate summary",
      "Regulator/pathway rows",
      gate_cols
    )
  }
)

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

write_tsv(plots, file.path(processed_dir, "activity_plot_manifest.tsv"))
write_csv(plots, file.path(outputs_dir, "activity_plot_manifest.csv"))
write_csv(issues, file.path(processed_dir, "activity_plot_issues.csv"))

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "activity_rows",
    "tf_rows",
    "pathway_rows",
    "plots_created",
    "manual_review_rows",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(activity),
    sum(activity$activity_class == "transcription_factor"),
    sum(activity$activity_class == "pathway"),
    nrow(plots),
    nrow(review_queue),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "activity_plot_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "activity_plot_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

plot_cards <- if (nrow(plots) == 0) {
  "<p>No plots were created.</p>"
} else {
  paste(
    apply(plots, 1, function(row) {
      rel <- file.path("activity_plots", basename(row[["file"]]))
      paste0(
        "<section>",
        "<h2>", html_escape(row[["title"]]), "</h2>",
        "<p>", html_escape(row[["description"]]), "</p>",
        "<p>Status: <strong>", html_escape(row[["status"]]), "</strong></p>",
        "<img src=\"", html_escape(rel), "\" alt=\"", html_escape(row[["title"]]), "\">",
        "</section>"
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
  "<html><head><meta charset=\"utf-8\"><title>Activity result plots</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "section{margin:0 0 36px 0;padding:0 0 24px 0;border-bottom:1px solid #ddd;}",
  "img{max-width:100%;height:auto;border:1px solid #ddd;background:white;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;text-align:left;vertical-align:top;}",
  "th{background:#f3f4f6;}",
  "</style></head><body>\n",
  "<h1>Activity result plots</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>These plots summarize inferred TF and pathway activities. The results are inferred from expression and network signatures, not direct measurements or proof of causality.</p>",
  plot_cards,
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows_html,
  "</table>",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "activity_plots_report.html"))

message("Activity result plotting complete.")
message("Status: ", status)
message("Activity rows: ", nrow(activity))
message("TF rows: ", sum(activity$activity_class == "transcription_factor"))
message("Pathway rows: ", sum(activity$activity_class == "pathway"))
message("Plots created: ", nrow(plots))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/activity_plots/.")

if (status == "FAIL") {
  stop(
    "Activity result plotting failed. See data/processed/activity_plot_issues.csv",
    call. = FALSE
  )
}