#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The jsonlite package is required.", call. = FALSE)
}

node_version <- "plot_library_characterization_results_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plot_dir <- file.path(outputs_dir, "compound_library_plots")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

is_blank <- function(x) {
  x <- clean(x)
  x == "" | tolower(x) %in% c("nan", "none", "null", "na")
}

as_number <- function(x, default = NA_real_) {
  out <- suppressWarnings(as.numeric(clean(x)))
  out[is.na(out)] <- default
  out
}

read_tsv <- function(path) {
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

table_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = ""), "</tr>")
  body <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  paste0("<table><thead>", header, "</thead><tbody>", paste(body, collapse = "\n"), "</tbody></table>")
}

issue_rows <- data.frame(
  severity = character(),
  check_name = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, check_name, item = "", message = "") {
  issue_rows <<- rbind(
    issue_rows,
    data.frame(
      severity = severity,
      check_name = check_name,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

plot_manifest <- data.frame(
  plot_id = character(),
  title = character(),
  file = character(),
  description = character(),
  status = character(),
  stringsAsFactors = FALSE
)

add_plot <- function(plot_id, title, file, description, status = "created") {
  plot_manifest <<- rbind(
    plot_manifest,
    data.frame(
      plot_id = plot_id,
      title = title,
      file = file,
      description = description,
      status = status,
      stringsAsFactors = FALSE
    )
  )
}

safe_png <- function(path, width = 1200, height = 850) {
  png(path, width = width, height = height, res = 120)
  par(family = "sans", mar = c(7.5, 5, 4, 2), oma = c(0, 0, 0, 0))
}

safe_dev_off <- function() {
  invisible(dev.off())
}

save_barplot <- function(values, labels, title, ylab, file, color = "#4E79A7") {
  safe_png(file)
  barplot(
    values,
    names.arg = labels,
    las = 2,
    col = color,
    border = NA,
    main = title,
    ylab = ylab,
    cex.names = 0.75,
    cex.axis = 0.8,
    cex.main = 0.95
  )
  safe_dev_off()
}

save_histogram <- function(values, title, xlab, file, color = "#59A14F") {
  values <- values[!is.na(values)]
  safe_png(file)
  if (length(values) == 0) {
    plot.new()
    title(main = title)
    text(0.5, 0.5, "No numeric values available")
  } else {
    hist(
      values,
      breaks = max(8, min(20, ceiling(sqrt(length(values))) + 4)),
      col = color,
      border = "white",
      main = title,
      xlab = xlab,
      ylab = "Compounds",
      cex.main = 0.95
    )
  }
  safe_dev_off()
}

save_boxplot_by_status <- function(df, value_col, group_col, title, ylab, file) {
  safe_png(file)
  values <- as_number(df[[value_col]])
  groups <- clean(df[[group_col]])
  keep <- !is.na(values) & groups != ""
  if (sum(keep) == 0 || length(unique(groups[keep])) < 1) {
    plot.new()
    title(main = title)
    text(0.5, 0.5, "No grouped numeric values available")
  } else {
    boxplot(
      values[keep] ~ groups[keep],
      col = c("#4E79A7", "#E15759", "#59A14F", "#F28E2B"),
      border = "#333333",
      main = title,
      ylab = ylab,
      xlab = "",
      las = 2,
      cex.axis = 0.8,
      cex.main = 0.95
    )
  }
  safe_dev_off()
}

save_scatter <- function(x, y, label, selected, title, xlab, ylab, file) {
  safe_png(file)
  x <- as_number(x)
  y <- as_number(y)
  keep <- !is.na(x) & !is.na(y)
  if (sum(keep) == 0) {
    plot.new()
    title(main = title)
    text(0.5, 0.5, "No numeric values available")
  } else {
    point_col <- ifelse(selected[keep], "#E15759", "#4E79A7")
    point_pch <- ifelse(selected[keep], 19, 16)
    plot(
      x[keep],
      y[keep],
      col = point_col,
      pch = point_pch,
      xlab = xlab,
      ylab = ylab,
      main = title,
      cex = ifelse(selected[keep], 1.1, 0.8),
      cex.main = 0.95
    )
    legend(
      "topright",
      legend = c("candidate", "selected"),
      col = c("#4E79A7", "#E15759"),
      pch = c(16, 19),
      bty = "n",
      cex = 0.8
    )

    selected_labels <- label[keep][selected[keep]]
    selected_x <- x[keep][selected[keep]]
    selected_y <- y[keep][selected[keep]]

    if (length(selected_labels) > 0) {
      text(selected_x, selected_y, labels = selected_labels, pos = 3, cex = 0.55)
    }
  }
  safe_dev_off()
}

descriptor_path <- file.path(processed_dir, "compound_molecular_descriptors.tsv")
constraint_path <- file.path(processed_dir, "compound_constraint_audit.tsv")
selected_path <- file.path(processed_dir, "selected_diverse_compound_subset.tsv")
similarity_path <- file.path(processed_dir, "compound_pairwise_similarity.tsv")
nearest_path <- file.path(processed_dir, "compound_nearest_neighbor_summary.tsv")
cluster_assignment_path <- file.path(processed_dir, "compound_cluster_assignments.tsv")
cluster_summary_path <- file.path(processed_dir, "compound_cluster_summary.tsv")
selection_summary_path <- file.path(processed_dir, "compound_diverse_selection_summary.tsv")

required_files <- c(
  descriptor_path,
  constraint_path,
  selected_path,
  similarity_path,
  nearest_path,
  cluster_assignment_path,
  cluster_summary_path
)

for (path in required_files) {
  if (!file.exists(path)) {
    add_issue("ERROR", "required_file_available", path, "Required upstream output file is missing.")
  }
}

if (any(issue_rows$severity == "ERROR")) {
  write_tsv(issue_rows, file.path(processed_dir, "compound_library_plot_issues.csv"))
  stop("Compound-library plotting failed before reading inputs.", call. = FALSE)
}

descriptor_df <- read_tsv(descriptor_path)
constraint_df <- read_tsv(constraint_path)
selected_df <- read_tsv(selected_path)
similarity_df <- read_tsv(similarity_path)
nearest_df <- read_tsv(nearest_path)
cluster_assignment_df <- read_tsv(cluster_assignment_path)
cluster_summary_df <- read_tsv(cluster_summary_path)

selected_ids <- clean(selected_df$compound_id)
constraint_df$selected_for_subset <- clean(constraint_df$compound_id) %in% selected_ids
descriptor_df$selected_for_subset <- clean(descriptor_df$compound_id) %in% selected_ids
cluster_assignment_df$selected_for_subset <- clean(cluster_assignment_df$compound_id) %in% selected_ids

descriptor_cols <- intersect(
  c("molecular_weight", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds", "ring_count", "fraction_csp3", "qed"),
  colnames(descriptor_df)
)

for (col in descriptor_cols) {
  file <- file.path(plot_dir, paste0("descriptor_distribution_", col, ".png"))
  save_histogram(
    as_number(descriptor_df[[col]]),
    paste("Distribution:", col),
    col,
    file,
    color = "#59A14F"
  )
  add_plot(
    paste0("descriptor_distribution_", col),
    paste("Distribution:", col),
    file,
    paste("Histogram of", col, "across deduplicated compounds.")
  )
}

if ("constraint_status" %in% colnames(constraint_df)) {
  counts <- table(clean(constraint_df$constraint_status))
  file <- file.path(plot_dir, "constraint_status_counts.png")
  save_barplot(
    as.numeric(counts),
    names(counts),
    "Constraint-filtering status",
    "Compounds",
    file,
    color = "#4E79A7"
  )
  add_plot(
    "constraint_status_counts",
    "Constraint-filtering status",
    file,
    "Counts of compounds passing or failing configured selection constraints."
  )
}

if (nrow(similarity_df) > 0 && "tanimoto_similarity" %in% colnames(similarity_df)) {
  file <- file.path(plot_dir, "pairwise_tanimoto_similarity_distribution.png")
  save_histogram(
    as_number(similarity_df$tanimoto_similarity),
    "Pairwise Tanimoto similarity",
    "Tanimoto similarity",
    file,
    color = "#76B7B2"
  )
  add_plot(
    "pairwise_tanimoto_similarity_distribution",
    "Pairwise Tanimoto similarity",
    file,
    "Distribution of pairwise fingerprint similarities among constraint-passing compounds."
  )
}

if (nrow(nearest_df) > 0 && "nearest_neighbor_similarity" %in% colnames(nearest_df)) {
  file <- file.path(plot_dir, "nearest_neighbor_similarity_distribution.png")
  save_histogram(
    as_number(nearest_df$nearest_neighbor_similarity),
    "Nearest-neighbor similarity",
    "Nearest-neighbor Tanimoto similarity",
    file,
    color = "#F28E2B"
  )
  add_plot(
    "nearest_neighbor_similarity_distribution",
    "Nearest-neighbor similarity",
    file,
    "Distribution of each compound's highest similarity to another candidate."
  )
}

if (nrow(cluster_summary_df) > 0 && all(c("cluster_id", "cluster_size") %in% colnames(cluster_summary_df))) {
  cluster_summary_df$cluster_size_numeric <- as_number(cluster_summary_df$cluster_size)
  cluster_summary_df <- cluster_summary_df[order(-cluster_summary_df$cluster_size_numeric, cluster_summary_df$cluster_id), , drop = FALSE]

  file <- file.path(plot_dir, "cluster_size_summary.png")
  save_barplot(
    cluster_summary_df$cluster_size_numeric,
    cluster_summary_df$cluster_id,
    "Chemical-space cluster sizes",
    "Compounds",
    file,
    color = "#9C755F"
  )
  add_plot(
    "cluster_size_summary",
    "Chemical-space cluster sizes",
    file,
    "Number of constraint-passing compounds assigned to each chemical-space cluster."
  )
}

if (nrow(cluster_assignment_df) > 0 && all(c("cluster_id", "selected_for_subset") %in% colnames(cluster_assignment_df))) {
  cluster_ids <- sort(unique(clean(cluster_assignment_df$cluster_id)))
  total_counts <- vapply(cluster_ids, function(id) sum(clean(cluster_assignment_df$cluster_id) == id), numeric(1))
  selected_counts <- vapply(cluster_ids, function(id) {
    sum(clean(cluster_assignment_df$cluster_id) == id & cluster_assignment_df$selected_for_subset)
  }, numeric(1))

  file <- file.path(plot_dir, "cluster_selection_coverage.png")
  safe_png(file)
  barplot(
    rbind(total_counts, selected_counts),
    beside = TRUE,
    names.arg = cluster_ids,
    las = 2,
    col = c("#BAB0AC", "#E15759"),
    border = NA,
    main = "Selected compounds by cluster",
    ylab = "Compounds",
    cex.names = 0.75,
    cex.axis = 0.8,
    cex.main = 0.95
  )
  legend(
    "topright",
    legend = c("available", "selected"),
    fill = c("#BAB0AC", "#E15759"),
    bty = "n",
    cex = 0.8
  )
  safe_dev_off()

  add_plot(
    "cluster_selection_coverage",
    "Selected compounds by cluster",
    file,
    "Shows whether the selected subset covers the available chemical-space clusters."
  )
}

if (all(c("molecular_weight", "clogp", "compound_id") %in% colnames(constraint_df))) {
  file <- file.path(plot_dir, "chemical_property_space_mw_clogp.png")
  save_scatter(
    constraint_df$molecular_weight,
    constraint_df$clogp,
    clean(constraint_df$compound_id),
    constraint_df$selected_for_subset,
    "Chemical property space: molecular weight vs cLogP",
    "Molecular weight",
    "cLogP",
    file
  )
  add_plot(
    "chemical_property_space_mw_clogp",
    "Chemical property space: molecular weight vs cLogP",
    file,
    "Scatter plot of candidate and selected compounds in molecular-weight/cLogP space."
  )
}

if (all(c("tpsa", "rotatable_bonds", "compound_id") %in% colnames(constraint_df))) {
  file <- file.path(plot_dir, "chemical_property_space_tpsa_rotatable_bonds.png")
  save_scatter(
    constraint_df$tpsa,
    constraint_df$rotatable_bonds,
    clean(constraint_df$compound_id),
    constraint_df$selected_for_subset,
    "Chemical property space: TPSA vs rotatable bonds",
    "TPSA",
    "Rotatable bonds",
    file
  )
  add_plot(
    "chemical_property_space_tpsa_rotatable_bonds",
    "Chemical property space: TPSA vs rotatable bonds",
    file,
    "Scatter plot of candidate and selected compounds in TPSA/rotatable-bond space."
  )
}

if (all(c("qed", "fraction_csp3") %in% colnames(constraint_df))) {
  file <- file.path(plot_dir, "selected_vs_candidate_qed_boxplot.png")
  df <- constraint_df
  df$selection_group <- ifelse(df$selected_for_subset, "selected", "candidate_not_selected")
  save_boxplot_by_status(
    df,
    "qed",
    "selection_group",
    "QED by selection status",
    "QED",
    file
  )
  add_plot(
    "selected_vs_candidate_qed_boxplot",
    "QED by selection status",
    file,
    "Compares QED distributions between selected compounds and non-selected candidates."
  )
}

if (nrow(plot_manifest) == 0) {
  add_issue("ERROR", "plots_created", plot_dir, "No plots were created.")
}

error_count <- sum(issue_rows$severity == "ERROR")
warning_count <- sum(issue_rows$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

write_tsv(plot_manifest, file.path(processed_dir, "compound_library_plot_manifest.tsv"))
write_tsv(issue_rows, file.path(processed_dir, "compound_library_plot_issues.csv"))

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "deduplicated_compounds",
    "constraint_audit_compounds",
    "selected_compounds",
    "pairwise_similarity_rows",
    "clusters",
    "plots_created",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    nrow(descriptor_df),
    nrow(constraint_df),
    nrow(selected_df),
    nrow(similarity_df),
    nrow(cluster_summary_df),
    nrow(plot_manifest),
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "compound_library_plot_summary.tsv"))

jsonlite::write_json(
  list(
    status = status,
    node_version = node_version,
    deduplicated_compounds = nrow(descriptor_df),
    constraint_audit_compounds = nrow(constraint_df),
    selected_compounds = nrow(selected_df),
    pairwise_similarity_rows = nrow(similarity_df),
    clusters = nrow(cluster_summary_df),
    plots_created = nrow(plot_manifest),
    warnings = warning_count,
    errors = error_count
  ),
  path = file.path(processed_dir, "compound_library_plot_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

plot_cards <- if (nrow(plot_manifest) == 0) {
  "<p>No plots available.</p>"
} else {
  paste(
    apply(plot_manifest, 1, function(row) {
      rel <- gsub("\\\\", "/", row[["file"]])
      paste0(
        "<section>",
        "<h2>", html_escape(row[["title"]]), "</h2>",
        "<p>", html_escape(row[["description"]]), "</p>",
        "<img src=\"", html_escape(rel), "\" alt=\"", html_escape(row[["title"]]), "\">",
        "</section>"
      )
    }),
    collapse = "\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Compound library plots</title>\n",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "img{max-width:100%;height:auto;border:1px solid #ddd;margin:10px 0 24px 0}",
  "section{margin-bottom:28px}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style></head><body>\n",
  "<h1>Compound library characterization plots</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2>\n",
  table_html(summary),
  "<h2>Plot manifest</h2>\n",
  table_html(plot_manifest),
  plot_cards,
  "<h2>Issues</h2>\n",
  table_html(issue_rows),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "compound_library_plot_report.html"))

message("Compound-library plotting complete.")
message("Status: ", status)
message("Plots created: ", nrow(plot_manifest))
message("Selected compounds: ", nrow(selected_df))
message("Clusters: ", nrow(cluster_summary_df))
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/ and outputs/compound_library_plots/.")

if (status == "FAIL") {
  stop("Compound-library plotting failed. See data/processed/compound_library_plot_issues.csv", call. = FALSE)
}