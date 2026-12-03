#!/usr/bin/env Rscript
# language: R

node_version <- "plot_analog_discovery_results_v1.1"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "analog_discovery_plots")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = as.character(severity),
      check_name = as.character(check_name),
      item = as.character(item),
      message = as.character(message),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

as_num <- function(x) {
  suppressWarnings(as.numeric(clean(x)))
}

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }
  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_json_simple <- function(obj, path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(obj, path = path, pretty = TRUE, auto_unbox = TRUE)
  } else {
    writeLines(c("{", '  "jsonlite_available": false', "}"), path)
  }
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

short_label <- function(rank, id) {
  paste0(clean(rank), " ", clean(id))
}

format_source_label <- function(x) {
  x <- clean(x)
  x <- gsub("chembl_similarity", "ChEMBL similarity", x, fixed = TRUE)
  x <- gsub("chembl_substructure", "ChEMBL substructure", x, fixed = TRUE)
  x <- gsub("pubchem_similarity", "PubChem similarity", x, fixed = TRUE)
  x <- gsub(";", " + ", x, fixed = TRUE)
  x
}

format_flag_label <- function(x) {
  x <- gsub("_", " ", clean(x), fixed = TRUE)
  substr(x, 1, 52)
}

horizontal_barplot <- function(values, labels, colors, xlab, main, value_digits = 0, left_margin = 12) {
  values <- as.numeric(values)
  labels <- clean(labels)
  colors <- clean(colors)

  keep <- !is.na(values)
  values <- values[keep]
  labels <- labels[keep]
  colors <- colors[keep]

  if (length(values) == 0) {
    plot.new()
    title(main = main)
    text(0.5, 0.5, "No values available")
    return(invisible(NULL))
  }

  max_value <- max(values, na.rm = TRUE)
  xlim <- c(0, max_value * 1.18)

  par(mar = c(5, left_margin, 4, 3), mgp = c(2.7, 0.8, 0), family = "sans")
  bars <- barplot(
    rev(values),
    names.arg = rev(labels),
    horiz = TRUE,
    las = 1,
    cex.names = 0.72,
    col = rev(colors),
    border = NA,
    xlim = xlim,
    xlab = xlab,
    main = main
  )

  label_values <- if (value_digits == 0) {
    as.character(round(rev(values), 0))
  } else {
    format(round(rev(values), value_digits), nsmall = value_digits, trim = TRUE)
  }

  text(
    x = rev(values),
    y = bars,
    labels = label_values,
    pos = 4,
    cex = 0.65,
    xpd = NA
  )
}

save_plot <- function(filename, title, description, width = 1200, height = 850, expr) {
  path <- file.path(plot_dir, filename)
  png(path, width = width, height = height, res = 130)

  ok <- TRUE
  msg <- ""

  tryCatch(
    {
      force(expr)
    },
    error = function(e) {
      ok <<- FALSE
      msg <<- conditionMessage(e)
      plot.new()
      title(main = paste("Plot failed:", title))
      text(0.5, 0.5, msg)
    }
  )

  invisible(dev.off())

  data.frame(
    plot_name = title,
    file = file.path("outputs", "analog_discovery_plots", filename),
    path = path,
    description = description,
    status = ifelse(ok, "PASS", "FAIL"),
    message = msg,
    stringsAsFactors = FALSE
  )
}

evidence_path <- file.path(processed_dir, "analog_evidence_summary.tsv")
cluster_path <- file.path(processed_dir, "analog_cluster_summary.tsv")
property_path <- file.path(processed_dir, "analog_property_summary.tsv")
activity_path <- file.path(processed_dir, "top_analog_activity_evidence.tsv")

if (!file.exists(evidence_path)) {
  add_issue("ERROR", "analog_evidence_summary_available", evidence_path, "Run Summarize Analog Evidence before this node.")
}

if (!file.exists(cluster_path)) {
  add_issue("ERROR", "analog_cluster_summary_available", cluster_path, "Run Cluster Analog Chemical Space before this node.")
}

if (any(issues$severity == "ERROR")) {
  write_tsv(issues, file.path(processed_dir, "analog_plotting_issues.csv"))
  stop("Analog plotting failed before reading inputs.", call. = FALSE)
}

analog_df <- read_tsv(evidence_path)
cluster_df <- read_tsv(cluster_path)
property_df <- read_tsv(property_path)
activity_df <- read_tsv(activity_path)

required_cols <- c(
  "analog_rank",
  "analog_candidate_id",
  "analog_pref_name",
  "analog_composite_rank_score",
  "local_tanimoto_similarity",
  "cluster_id",
  "chembl_activity_record_count"
)

missing_cols <- setdiff(required_cols, colnames(analog_df))
if (nrow(analog_df) == 0) {
  add_issue("ERROR", "analog_evidence_summary_nonempty", evidence_path, "Analog evidence summary is empty.")
}
if (length(missing_cols) > 0) {
  add_issue("ERROR", "analog_evidence_summary_columns", evidence_path, paste("Missing columns:", paste(missing_cols, collapse = "; ")))
}

if (any(issues$severity == "ERROR")) {
  write_tsv(issues, file.path(processed_dir, "analog_plotting_issues.csv"))
  stop("Analog plotting failed after reading inputs.", call. = FALSE)
}

analog_df$analog_rank_num <- as_num(analog_df$analog_rank)
analog_df$analog_composite_rank_score_num <- as_num(analog_df$analog_composite_rank_score)
analog_df$local_tanimoto_similarity_num <- as_num(analog_df$local_tanimoto_similarity)
analog_df$best_public_similarity_fraction_num <- as_num(analog_df$best_public_similarity_fraction)
analog_df$chembl_activity_record_count_num <- as_num(analog_df$chembl_activity_record_count)
analog_df$best_standard_potency_nM_num <- as_num(analog_df$best_standard_potency_nM)
analog_df$molecular_weight_num <- as_num(analog_df$molecular_weight)
analog_df$clogp_num <- as_num(analog_df$clogp)
analog_df$tpsa_num <- as_num(analog_df$tpsa)
analog_df$qed_num <- as_num(analog_df$qed)

analog_df <- analog_df[order(analog_df$analog_rank_num, analog_df$analog_candidate_id), , drop = FALSE]

cluster_ids <- unique(clean(analog_df$cluster_id))
cluster_ids <- cluster_ids[cluster_ids != ""]
palette <- c("#2563eb", "#16a34a", "#f59e0b", "#dc2626", "#7c3aed", "#0891b2", "#db2777", "#4b5563")
cluster_colors <- setNames(rep(palette, length.out = length(cluster_ids)), cluster_ids)
row_colors <- cluster_colors[clean(analog_df$cluster_id)]
row_colors[is.na(row_colors)] <- "#6b7280"

plot_manifest <- list()
top_n <- min(20, nrow(analog_df))
top_df <- head(analog_df, top_n)
top_colors <- row_colors[seq_len(top_n)]
top_labels <- short_label(top_df$analog_rank, top_df$analog_candidate_id)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "ranked_analog_scores.png",
  "Ranked analog scores",
  "Composite analog rank score for the top ranked analogs.",
  width = 1300,
  height = 1000,
  {
    horizontal_barplot(
      top_df$analog_composite_rank_score_num,
      top_labels,
      top_colors,
      xlab = "Composite rank score",
      main = "Ranked analog candidates",
      value_digits = 1,
      left_margin = 11
    )
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "similarity_vs_rank_score.png",
  "Similarity versus rank score",
  "Local Tanimoto similarity plotted against deterministic composite rank score.",
  width = 1100,
  height = 850,
  {
    par(mar = c(5, 5, 4, 2), mgp = c(2.7, 0.8, 0), family = "sans")
    plot(
      analog_df$local_tanimoto_similarity_num,
      analog_df$analog_composite_rank_score_num,
      pch = 19,
      col = row_colors,
      xlab = "Local RDKit Tanimoto similarity to query",
      ylab = "Composite rank score",
      main = "Similarity and rank score"
    )
    grid(col = "#e5e7eb")
    if (length(cluster_ids) > 0) {
      legend("bottomright", legend = cluster_ids, col = cluster_colors, pch = 19, cex = 0.8, bty = "n", title = "Cluster")
    }
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "cluster_size_summary.png",
  "Cluster size summary",
  "Number of ranked analogs assigned to each chemical-space cluster.",
  width = 1050,
  height = 800,
  {
    if (nrow(cluster_df) > 0 && "cluster_id" %in% colnames(cluster_df) && "cluster_size" %in% colnames(cluster_df)) {
      cluster_sizes <- as_num(cluster_df$cluster_size)
      names(cluster_sizes) <- clean(cluster_df$cluster_id)
    } else {
      cluster_sizes <- sort(table(clean(analog_df$cluster_id)), decreasing = TRUE)
    }

    horizontal_barplot(
      cluster_sizes,
      names(cluster_sizes),
      cluster_colors[names(cluster_sizes)],
      xlab = "Ranked analogs",
      main = "Analog cluster sizes",
      value_digits = 0,
      left_margin = 9
    )
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "query_similarity_by_cluster.png",
  "Query similarity by cluster",
  "Distribution of query-to-analog local Tanimoto similarity inside each cluster.",
  width = 1100,
  height = 850,
  {
    par(mar = c(8, 5, 4, 2), mgp = c(2.7, 0.8, 0), family = "sans")
    boxplot(
      local_tanimoto_similarity_num ~ cluster_id,
      data = analog_df,
      las = 2,
      col = cluster_colors[sort(unique(clean(analog_df$cluster_id)))],
      ylab = "Local Tanimoto similarity",
      xlab = "Cluster",
      main = "Query similarity by cluster"
    )
    grid(col = "#e5e7eb")
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "activity_evidence_by_analog.png",
  "Activity evidence by analog",
  "Number of retained ChEMBL activity records for each top analog.",
  width = 1300,
  height = 1000,
  {
    horizontal_barplot(
      top_df$chembl_activity_record_count_num,
      top_labels,
      top_colors,
      xlab = "Retained ChEMBL activity rows",
      main = "Activity evidence for top analogs",
      value_digits = 0,
      left_margin = 11
    )
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "property_distributions.png",
  "Property distributions",
  "Molecular-weight, cLogP, TPSA, and QED distributions among ranked analogs.",
  width = 1200,
  height = 950,
  {
    par(mfrow = c(2, 2), mar = c(5, 5, 4, 1), mgp = c(2.7, 0.8, 0), family = "sans")
    hist(analog_df$molecular_weight_num, col = "#2563eb", border = "white", main = "Molecular weight", xlab = "Da")
    hist(analog_df$clogp_num, col = "#16a34a", border = "white", main = "cLogP", xlab = "cLogP")
    hist(analog_df$tpsa_num, col = "#f59e0b", border = "white", main = "TPSA", xlab = "A^2")
    hist(analog_df$qed_num, col = "#7c3aed", border = "white", main = "QED", xlab = "QED")
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "potency_vs_similarity.png",
  "Potency versus similarity",
  "Best standardized ChEMBL potency plotted against local similarity where potency is available.",
  width = 1100,
  height = 850,
  {
    par(mar = c(5, 5, 4, 2), mgp = c(2.7, 0.8, 0), family = "sans")
    available <- !is.na(analog_df$best_standard_potency_nM_num) & analog_df$best_standard_potency_nM_num > 0
    plot(
      analog_df$local_tanimoto_similarity_num[available],
      -log10(analog_df$best_standard_potency_nM_num[available] / 1e9),
      pch = 19,
      col = row_colors[available],
      xlab = "Local RDKit Tanimoto similarity to query",
      ylab = "-log10(best potency in molar)",
      main = "Potency and structural similarity"
    )
    grid(col = "#e5e7eb")
    if (sum(available) == 0) {
      text(0.5, 0.5, "No standardized potency values available")
    }
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "source_support_summary.png",
  "Source support summary",
  "Counts of ranked analogs by candidate retrieval source pattern.",
  width = 1200,
  height = 850,
  {
    source_labels <- format_source_label(analog_df$analog_sources)
    source_counts <- sort(table(source_labels), decreasing = TRUE)
    horizontal_barplot(
      as.numeric(source_counts),
      names(source_counts),
      rep("#0891b2", length(source_counts)),
      xlab = "Ranked analogs",
      main = "Analog retrieval source support",
      value_digits = 0,
      left_margin = 18
    )
  }
)

plot_manifest[[length(plot_manifest) + 1]] <- save_plot(
  "review_flag_summary.png",
  "Review flag summary",
  "Frequency of review flags among ranked analogs.",
  width = 1200,
  height = 900,
  {
    flags <- unlist(strsplit(paste(clean(analog_df$review_flags), collapse = ";"), ";", fixed = TRUE))
    flags <- trimws(flags)
    flags <- flags[flags != ""]
    if (length(flags) == 0) {
      plot.new()
      title("Review flag summary")
      text(0.5, 0.5, "No review flags")
    } else {
      flag_counts <- sort(table(format_flag_label(flags)), decreasing = TRUE)
      horizontal_barplot(
        as.numeric(flag_counts),
        names(flag_counts),
        rep("#dc2626", length(flag_counts)),
        xlab = "Ranked analogs",
        main = "Review flag summary",
        value_digits = 0,
        left_margin = 18
      )
    }
  }
)

plot_manifest_df <- do.call(rbind, plot_manifest)

plot_failures <- sum(plot_manifest_df$status == "FAIL")
if (plot_failures > 0) {
  add_issue("WARNING", "plots_created", "plot_manifest", paste(plot_failures, "plot(s) failed; see manifest."))
}

error_count <- sum(issues$severity == "ERROR")
warning_count <- sum(issues$severity == "WARNING")
status <- if (error_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

write_tsv(plot_manifest_df, file.path(processed_dir, "analog_plot_manifest.tsv"))
write_tsv(plot_manifest_df, file.path(plot_dir, "plot_manifest.tsv"))
write_tsv(issues, file.path(processed_dir, "analog_plotting_issues.csv"))

summary <- list(
  status = status,
  node_version = node_version,
  ranked_analogs = nrow(analog_df),
  clusters = length(unique(clean(analog_df$cluster_id))),
  plots_created = sum(plot_manifest_df$status == "PASS"),
  plot_failures = plot_failures,
  activity_evidence_rows = nrow(activity_df),
  warnings = warning_count,
  errors = error_count
)

summary_df <- data.frame(
  metric = names(summary),
  value = unlist(summary, use.names = FALSE),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "analog_plotting_summary.tsv"))
write_json_simple(summary, file.path(processed_dir, "analog_plotting_summary.json"))

html_plot_items <- apply(plot_manifest_df, 1, function(row) {
  rel <- clean(row[["file"]])
  alt <- html_escape(row[["plot_name"]])
  desc <- html_escape(row[["description"]])
  paste0(
    "<section>",
    "<h2>", alt, "</h2>",
    "<p>", desc, "</p>",
    "<img src=\"", html_escape(file.path("analog_discovery_plots", basename(rel))), "\" alt=\"", alt, "\">",
    "</section>"
  )
})

html <- paste0(
  "<!doctype html>\n",
  "<html>\n",
  "<head>\n",
  "<meta charset=\"utf-8\">\n",
  "<title>Analog discovery plots</title>\n",
  "<style>\n",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}\n",
  "table{border-collapse:collapse;width:100%;margin-top:12px}\n",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}\n",
  "th{background:#f3f4f6}\n",
  "img{max-width:100%;height:auto;border:1px solid #e5e7eb;margin-top:8px}\n",
  "section{margin-top:28px}\n",
  "code{background:#f3f4f6;padding:1px 4px}\n",
  "</style>\n",
  "</head>\n",
  "<body>\n",
  "<h1>Analog discovery plots</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary_df),
  "<h2>Plot manifest</h2>\n",
  table_html(plot_manifest_df),
  paste(html_plot_items, collapse = "\n"),
  "<h2>Issues</h2>\n",
  table_html(issues),
  "\n</body>\n",
  "</html>\n"
)

writeLines(html, file.path(outputs_dir, "analog_discovery_plots_report.html"))

message("Analog discovery plotting complete.")
message("Status: ", status)
message("Ranked analogs: ", nrow(analog_df))
message("Clusters: ", length(unique(clean(analog_df$cluster_id))))
message("Plots created: ", sum(plot_manifest_df$status == "PASS"))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/analog_discovery_plots/.")

if (status == "FAIL") {
  stop("Analog plotting failed. See data/processed/analog_plotting_issues.csv", call. = FALSE)
}