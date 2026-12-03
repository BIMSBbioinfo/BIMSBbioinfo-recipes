#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "plot_enrichment_results_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "enrichment_plots")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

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

as_int <- function(x, default) {
  y <- suppressWarnings(as.integer(x))
  if (length(y) == 0 || is.na(y)) default else y
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      na.strings = c("", "NA")
    )
  } else {
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      quote = "",
      na.strings = c("", "NA")
    )
  }
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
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

short_label <- function(x, max_chars = 48) {
  x <- gsub("_", " ", as.character(x))
  x <- tools::toTitleCase(tolower(x))
  too_long <- nchar(x) > max_chars
  x[too_long] <- paste0(substr(x[too_long], 1, max_chars - 3), "...")
  x
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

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

plot_horizontal_bar <- function(df, value_col, label_col, title, xlab, path, fill = "#2563eb", max_terms = 20) {
  if (is.null(df) || nrow(df) == 0) {
    return(FALSE)
  }

  df <- df[!is.na(df[[value_col]]), , drop = FALSE]
  if (nrow(df) == 0) {
    return(FALSE)
  }

  df <- head(df, max_terms)
  df <- df[rev(seq_len(nrow(df))), , drop = FALSE]

  values <- safe_num(df[[value_col]])
  labels <- short_label(df[[label_col]], max_chars = 54)

  png(path, width = 1500, height = max(900, 120 + 58 * nrow(df)), res = 150)
  old <- par(no.readonly = TRUE)
  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)

  par(
    mar = c(5.5, 17, 4.5, 2.5),
    family = "sans",
    las = 1,
    xaxs = "i"
  )

  xpos <- barplot(
    values,
    horiz = TRUE,
    names.arg = labels,
    col = fill,
    border = NA,
    xlab = xlab,
    main = title,
    cex.names = 0.82,
    cex.axis = 0.85,
    cex.lab = 0.9,
    cex.main = 1.05,
    xlim = c(0, max(values, na.rm = TRUE) * 1.12)
  )

  text(
    x = values,
    y = xpos,
    labels = ifelse(values >= 10, sprintf("%.1f", values), sprintf("%.2f", values)),
    pos = 4,
    cex = 0.75,
    col = "#111827"
  )

  TRUE
}

plot_overlap_scatter <- function(df, path, max_terms = 25) {
  if (is.null(df) || nrow(df) == 0) return(FALSE)

  df <- head(df, max_terms)
  x <- safe_num(df$gene_set_background_count)
  y <- safe_num(df$selected_overlap_count)
  size <- pmax(1, safe_num(df$fold_enrichment))
  sig <- as.character(df$enrichment_call) == "significant_overrepresentation"

  png(path, width = 1300, height = 900, res = 150)
  old <- par(no.readonly = TRUE)
  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)

  par(mar = c(5, 5, 4, 2), family = "sans")
  plot(
    x,
    y,
    pch = 21,
    bg = ifelse(sig, "#dc2626", "#94a3b8"),
    col = "#111827",
    cex = pmin(3.2, 0.8 + size / 2.5),
    xlab = "Gene-set genes in tested background",
    ylab = "Selected genes in gene set",
    main = "Selected-gene overlap by gene-set size"
  )
  grid(col = "#e5e7eb")
  legend(
    "topleft",
    legend = c("FDR significant", "Not significant"),
    pt.bg = c("#dc2626", "#94a3b8"),
    pch = 21,
    bty = "n",
    cex = 0.85
  )
  TRUE
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)
top_terms_to_plot <- as_int(read_input_value(config, "TOP_TERMS_TO_PLOT", "20"), 20)

summary_path <- file.path(processed_dir, "enriched_term_summary.tsv")
sig_path <- file.path(processed_dir, "significant_enriched_term_summary.tsv")
gene_summary_path <- file.path(processed_dir, "supporting_gene_enrichment_summary.tsv")

if (!file.exists(summary_path)) {
  stop("Enriched term summary not found: data/processed/enriched_term_summary.tsv", call. = FALSE)
}

terms <- read_table_auto(summary_path)
sig_terms <- if (file.exists(sig_path)) read_table_auto(sig_path) else terms[0, , drop = FALSE]
gene_summary <- if (file.exists(gene_summary_path)) read_table_auto(gene_summary_path) else data.frame()

required_cols <- c(
  "gene_set_name",
  "display_term",
  "enrichment_call",
  "selected_overlap_count",
  "gene_set_background_count",
  "fold_enrichment",
  "adjusted_p_value",
  "supporting_genes"
)

missing_cols <- setdiff(required_cols, colnames(terms))
if (length(missing_cols) > 0) {
  add_issue(
    "ERROR",
    "required_columns_present",
    summary_path,
    paste("Missing required columns:", paste(missing_cols, collapse = ", "))
  )
}

if (nrow(terms) == 0) {
  add_issue("ERROR", "summary_nonempty", summary_path, "Enriched term summary is empty.")
}

if (any(issue_table()$severity == "ERROR")) {
  issues_df <- issue_table()
  write.csv(issues_df, file.path(processed_dir, "enrichment_plot_issues.csv"), row.names = FALSE)
  stop("Cannot plot enrichment results. See data/processed/enrichment_plot_issues.csv", call. = FALSE)
}

terms$adjusted_p_value <- safe_num(terms$adjusted_p_value)
terms$minus_log10_adjusted_p_value <- -log10(pmax(terms$adjusted_p_value, .Machine$double.xmin))
terms$fold_enrichment <- safe_num(terms$fold_enrichment)
terms$selected_overlap_count <- safe_num(terms$selected_overlap_count)
terms$gene_set_background_count <- safe_num(terms$gene_set_background_count)

terms <- terms[order(
  terms$adjusted_p_value,
  -terms$selected_overlap_count,
  -terms$fold_enrichment,
  terms$display_term
), , drop = FALSE]

top_terms <- head(terms, top_terms_to_plot)
top_with_overlap <- top_terms[top_terms$selected_overlap_count > 0, , drop = FALSE]

plot_manifest_rows <- list()

add_plot <- function(file_name, title, description, created) {
  plot_manifest_rows[[length(plot_manifest_rows) + 1]] <<- data.frame(
    file = file.path("outputs/enrichment_plots", file_name),
    title = title,
    description = description,
    created = created,
    stringsAsFactors = FALSE
  )
}

p1 <- file.path(plot_dir, "top_terms_by_adjusted_p_value.png")
created <- plot_horizontal_bar(
  top_terms,
  "minus_log10_adjusted_p_value",
  "display_term",
  "Top enriched terms by adjusted p-value",
  "-log10 adjusted p-value",
  p1,
  fill = "#2563eb",
  max_terms = top_terms_to_plot
)
add_plot("top_terms_by_adjusted_p_value.png", "Top terms by adjusted p-value", "Horizontal bar plot of top tested terms ranked by adjusted significance.", created)

p2 <- file.path(plot_dir, "top_terms_by_fold_enrichment.png")
created <- plot_horizontal_bar(
  top_with_overlap,
  "fold_enrichment",
  "display_term",
  "Top enriched terms by fold enrichment",
  "Fold enrichment",
  p2,
  fill = "#059669",
  max_terms = top_terms_to_plot
)
add_plot("top_terms_by_fold_enrichment.png", "Top terms by fold enrichment", "Horizontal bar plot of terms with selected-gene overlap ranked by fold enrichment.", created)

p3 <- file.path(plot_dir, "top_terms_by_selected_overlap.png")
created <- plot_horizontal_bar(
  top_with_overlap,
  "selected_overlap_count",
  "display_term",
  "Selected-gene overlap per term",
  "Selected genes in term",
  p3,
  fill = "#7c3aed",
  max_terms = top_terms_to_plot
)
add_plot("top_terms_by_selected_overlap.png", "Selected-gene overlap", "Horizontal bar plot of selected genes overlapping each term.", created)

p4 <- file.path(plot_dir, "overlap_by_gene_set_size.png")
created <- plot_overlap_scatter(top_terms, p4, max_terms = top_terms_to_plot)
add_plot("overlap_by_gene_set_size.png", "Overlap by gene-set size", "Scatter plot of selected-gene overlap against gene-set background size.", created)

if (!is.null(gene_summary) && nrow(gene_summary) > 0 &&
    all(c("gene_symbol", "significant_term_count", "tested_term_count") %in% colnames(gene_summary))) {
  gene_summary$significant_term_count <- safe_num(gene_summary$significant_term_count)
  gene_summary$tested_term_count <- safe_num(gene_summary$tested_term_count)
  gene_plot <- gene_summary[order(-gene_summary$significant_term_count, -gene_summary$tested_term_count, gene_summary$gene_symbol), , drop = FALSE]
  gene_plot <- gene_plot[gene_plot$tested_term_count > 0, , drop = FALSE]

  p5 <- file.path(plot_dir, "supporting_gene_recurrence.png")
  created <- plot_horizontal_bar(
    head(gene_plot, top_terms_to_plot),
    "tested_term_count",
    "gene_symbol",
    "Selected genes recurring across tested terms",
    "Tested terms containing selected gene",
    p5,
    fill = "#ea580c",
    max_terms = top_terms_to_plot
  )
  add_plot("supporting_gene_recurrence.png", "Supporting-gene recurrence", "Selected genes ranked by the number of tested terms they support.", created)
} else {
  add_issue("WARNING", "supporting_gene_summary_missing", gene_summary_path, "Supporting-gene recurrence plot skipped because the supporting-gene summary is missing or incomplete.")
}

plot_manifest <- if (length(plot_manifest_rows) == 0) {
  data.frame(file = character(), title = character(), description = character(), created = logical(), stringsAsFactors = FALSE)
} else {
  do.call(rbind, plot_manifest_rows)
}

write_tsv(plot_manifest, file.path(processed_dir, "enrichment_plot_manifest.tsv"))

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "enrichment_plot_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "terms_available",
    "significant_terms",
    "top_terms_to_plot",
    "plots_requested",
    "plots_created",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(terms),
    nrow(sig_terms),
    top_terms_to_plot,
    nrow(plot_manifest),
    sum(plot_manifest$created),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "enrichment_plot_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "enrichment_plot_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

plot_links <- if (nrow(plot_manifest) == 0) {
  "<p>No plots were created.</p>"
} else {
  paste(apply(plot_manifest, 1, function(row) {
    if (!as.character(row[["created"]]) %in% c("TRUE", "true", "1")) {
      return(paste0("<li>", html_escape(row[["title"]]), " skipped.</li>"))
    }
    rel <- sub("^outputs/", "", row[["file"]])
    paste0(
      "<section><h2>", html_escape(row[["title"]]), "</h2>",
      "<p>", html_escape(row[["description"]]), "</p>",
      "<img src=\"", html_escape(rel), "\" style=\"max-width:100%;height:auto;border:1px solid #e5e7eb\">",
      "</section>"
    )
  }), collapse = "\n")
}

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Enrichment plots</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "section{margin-top:28px}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Enrichment plots</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  plot_links,
  "<h2>Plot manifest</h2>", df_to_html(plot_manifest),
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "enrichment_plots_report.html"))

message("Enrichment plotting complete.")
message("Status: ", status)
message("Terms available: ", nrow(terms))
message("Significant terms: ", nrow(sig_terms))
message("Plots created: ", sum(plot_manifest$created))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/enrichment_plots/.")

if (status == "FAIL") {
  stop("Enrichment plotting failed. See data/processed/enrichment_plot_issues.csv", call. = FALSE)
}