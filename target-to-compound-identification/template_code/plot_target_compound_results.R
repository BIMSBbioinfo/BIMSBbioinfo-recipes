#!/usr/bin/env Rscript
# language: R

node_version <- "plot_target_compound_results_v1.1"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
plots_dir <- file.path(outputs_dir, "target_compound_plots")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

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
        "Could not read input file.",
        paste(path, conditionMessage(e))
      )
      data.frame(stringsAsFactors = FALSE)
    }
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

first_col <- function(df, candidates) {
  found <- intersect(candidates, colnames(df))
  if (length(found) == 0) {
    return(NA_character_)
  }
  found[1]
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

short_label <- function(x, max_chars = 34) {
  x <- clean(x)
  x[x == ""] <- "not_stated"
  too_long <- nchar(x) > max_chars
  x[too_long] <- paste0(substr(x[too_long], 1, max_chars - 3), "...")
  x
}

palette_for <- function(values, palette, default = "#4C78A8") {
  values <- clean(values)
  out <- unname(palette[values])
  out[is.na(out)] <- default
  out
}

draw_legend_panel <- function(labels, colors, ncol = 3, cex = 0.78) {
  par(mar = c(0, 1, 0, 1))
  plot.new()
  if (length(labels) > 0) {
    legend(
      "center",
      legend = labels,
      fill = colors,
      border = NA,
      bty = "n",
      horiz = FALSE,
      ncol = ncol,
      cex = cex
    )
  }
}

manifest_rows <- list()

record_plot <- function(plot_id, file_path, title, source_files, status, issue = "") {
  manifest_rows[[length(manifest_rows) + 1]] <<- data.frame(
    plot_id = plot_id,
    file = file_path,
    title = title,
    source_files = paste(source_files, collapse = ";"),
    status = status,
    issue = issue,
    stringsAsFactors = FALSE
  )
}

make_plot <- function(plot_id, filename, title, source_files, plot_fun, width = 1800, height = 1200) {
  out_path <- file.path(plots_dir, filename)
  opened <- FALSE
  err <- ""

  ok <- tryCatch(
    {
      png(out_path, width = width, height = height, res = 150)
      opened <- TRUE
      par(family = "sans")
      plot_fun()
      dev.off()
      opened <- FALSE
      TRUE
    },
    error = function(e) {
      err <<- conditionMessage(e)
      if (opened && dev.cur() > 1) {
        try(dev.off(), silent = TRUE)
      }
      FALSE
    }
  )

  if (ok && file.exists(out_path)) {
    record_plot(plot_id, out_path, title, source_files, "PASS", "")
  } else {
    add_issue("WARNING", paste("Plot was not created:", plot_id), err)
    record_plot(plot_id, out_path, title, source_files, "SKIP", err)
  }
}

ranked_path <- file.path(processed_dir, "ranked_test_compounds.tsv")
ranked_all_path <- file.path(processed_dir, "ranked_test_compounds_all.tsv")
components_path <- file.path(processed_dir, "compound_ranking_component_scores.tsv")
gaps_path <- file.path(processed_dir, "compound_evidence_gaps.tsv")
gap_summary_path <- file.path(processed_dir, "compound_evidence_gap_summary.tsv")
selectivity_path <- file.path(processed_dir, "compound_selectivity_summary.tsv")

ranked <- read_tsv(ranked_path, required = TRUE)
ranked_all <- read_tsv(ranked_all_path, required = FALSE)
components <- read_tsv(components_path, required = FALSE)
gaps <- read_tsv(gaps_path, required = FALSE)
gap_summary <- read_tsv(gap_summary_path, required = FALSE)
selectivity <- read_tsv(selectivity_path, required = FALSE)

required_ranked_cols <- c(
  "compound_rank",
  "compound_candidate_id",
  "molecule_chembl_id",
  "compound_pref_name",
  "best_potency_for_ranking_nM",
  "mechanism_match_class",
  "selectivity_label",
  "composite_rank_score"
)

missing_ranked_cols <- setdiff(required_ranked_cols, colnames(ranked))
if (length(missing_ranked_cols) > 0) {
  add_issue(
    "ERROR",
    "Ranked compound table is missing required columns.",
    paste(missing_ranked_cols, collapse = ";")
  )
}

selectivity_palette <- c(
  measured_selectivity_favorable = "#1B9E77",
  unknown_selectivity = "#D95F02",
  potent_offtarget_detected = "#D73027",
  mixed_selectivity = "#7570B3",
  no_potent_offtarget_detected = "#66A61E",
  offtarget_records_not_filterable = "#4C78A8",
  not_assessed = "#999999",
  not_stated = "#999999"
)

component_palette <- c(
  potency = "#4C78A8",
  target_confidence = "#F58518",
  assay_relevance = "#54A24B",
  mechanism_match = "#B279A2",
  evidence_depth = "#E45756",
  selectivity_support = "#72B7B2",
  property_penalty = "#BAB0AC"
)

if (nrow(ranked) > 0 && length(missing_ranked_cols) == 0) {
  ranked$compound_rank_num <- num(ranked$compound_rank)
  ranked$composite_rank_score_num <- num(ranked$composite_rank_score)
  ranked$best_potency_for_ranking_nM_num <- num(ranked$best_potency_for_ranking_nM)

  ranked <- ranked[
    order(ranked$compound_rank_num, -ranked$composite_rank_score_num, na.last = TRUE),
    ,
    drop = FALSE
  ]

  label_base <- clean(ranked$compound_pref_name)
  use_chembl <- label_base == "" | label_base == "not_stated"
  label_base[use_chembl] <- clean(ranked$molecule_chembl_id[use_chembl])
  use_candidate <- label_base == "" | label_base == "not_stated"
  label_base[use_candidate] <- clean(ranked$compound_candidate_id[use_candidate])
  ranked$plot_label <- paste0("#", ranked$compound_rank_num, " ", short_label(label_base, 30))

  top_n <- min(25, nrow(ranked))
  top_ranked <- ranked[seq_len(top_n), , drop = FALSE]

  make_plot(
    "top_compound_scores",
    "top_compound_scores.png",
    "Top ranked candidate compounds",
    ranked_path,
    function() {
      values <- rev(top_ranked$composite_rank_score_num)
      labels <- rev(top_ranked$plot_label)
      sel <- rev(clean(top_ranked$selectivity_label))
      sel[sel == ""] <- "not_stated"
      cols <- palette_for(sel, selectivity_palette, "#4C78A8")

      legend_labels <- names(sort(table(sel), decreasing = TRUE))
      legend_cols <- palette_for(legend_labels, selectivity_palette, "#4C78A8")

      layout(matrix(c(1, 2), ncol = 1), heights = c(7, 1.2))

      par(mar = c(5, 15, 5, 3))
      barplot(
        values,
        names.arg = labels,
        horiz = TRUE,
        las = 1,
        col = cols,
        border = "white",
        xlab = "Composite rank score",
        main = "Top ranked candidate compounds",
        cex.names = 0.72,
        xlim = c(0, max(values, na.rm = TRUE) * 1.08)
      )
      grid(col = "#DDDDDD")

      draw_legend_panel(
        labels = gsub("_", " ", legend_labels),
        colors = legend_cols,
        ncol = 3,
        cex = 0.76
      )
      layout(1)
    },
    width = 2200,
    height = 1550
  )

  make_plot(
    "potency_vs_score",
    "potency_vs_score.png",
    "Potency versus composite rank score",
    ranked_path,
    function() {
      keep <- is.finite(top_ranked$best_potency_for_ranking_nM_num) &
        top_ranked$best_potency_for_ranking_nM_num > 0 &
        is.finite(top_ranked$composite_rank_score_num)

      plot_df <- top_ranked[keep, , drop = FALSE]
      x <- log10(plot_df$best_potency_for_ranking_nM_num)
      y <- plot_df$composite_rank_score_num

      x_pad <- max(0.15, diff(range(x, na.rm = TRUE)) * 0.18)
      y_pad <- max(1.0, diff(range(y, na.rm = TRUE)) * 0.15)

      xlim <- c(min(x, na.rm = TRUE) - x_pad, max(x, na.rm = TRUE) + x_pad)
      ylim <- c(min(y, na.rm = TRUE) - y_pad, max(y, na.rm = TRUE) + y_pad)

      sel <- clean(plot_df$selectivity_label)
      sel[sel == ""] <- "not_stated"
      cols <- palette_for(sel, selectivity_palette, "#4C78A8")

      label_idx <- seq_len(min(12, nrow(plot_df)))
      labels <- short_label(plot_df$compound_pref_name, 18)
      missing_label <- labels == "" | labels == "not_stated"
      labels[missing_label] <- short_label(plot_df$molecule_chembl_id[missing_label], 18)

      par(mar = c(6, 6, 5, 5), xpd = FALSE)
      plot(
        x,
        y,
        pch = 19,
        col = cols,
        xlab = "log10 best potency used for ranking, nM",
        ylab = "Composite rank score",
        main = "Potency versus score",
        xlim = xlim,
        ylim = ylim
      )
      grid(col = "#DDDDDD")

      if (length(label_idx) > 0) {
        label_pos <- ifelse(x[label_idx] > mean(xlim), 2, 4)
        text(
          x[label_idx],
          y[label_idx],
          labels = labels[label_idx],
          pos = label_pos,
          cex = 0.62,
          col = "#333333",
          offset = 0.35
        )
      }

      legend_labels <- names(sort(table(sel), decreasing = TRUE))
      legend_cols <- palette_for(legend_labels, selectivity_palette, "#4C78A8")
      legend(
        "bottomleft",
        legend = gsub("_", " ", legend_labels),
        col = legend_cols,
        pch = 19,
        bty = "n",
        cex = 0.7
      )
    },
    width = 2000,
    height = 1350
  )

  make_plot(
    "potency_distribution",
    "potency_distribution.png",
    "Best potency distribution",
    ranked_path,
    function() {
      vals <- ranked$best_potency_for_ranking_nM_num
      vals <- vals[is.finite(vals) & vals > 0]

      par(mar = c(6, 6, 5, 3))
      hist(
        log10(vals),
        breaks = 18,
        col = "#4C78A8",
        border = "white",
        xlab = "log10 best potency used for ranking, nM",
        main = "Best potency distribution"
      )
      grid(col = "#DDDDDD")
    }
  )

  make_plot(
    "mechanism_match_summary",
    "mechanism_match_summary.png",
    "Mechanism match class summary",
    ranked_path,
    function() {
      values <- clean(ranked$mechanism_match_class)
      values[values == ""] <- "not_stated"
      tab <- sort(table(values), decreasing = TRUE)

      par(mar = c(6, 13, 5, 3))
      barplot(
        rev(tab),
        names.arg = short_label(rev(names(tab)), 42),
        horiz = TRUE,
        las = 1,
        col = "#59A14F",
        border = "white",
        xlab = "Compounds",
        main = "Mechanism match classes",
        cex.names = 0.8,
        xlim = c(0, max(tab) * 1.12)
      )
      grid(col = "#DDDDDD")
    }
  )

  make_plot(
    "selectivity_label_summary",
    "selectivity_label_summary.png",
    "Selectivity label summary",
    ranked_path,
    function() {
      values <- clean(ranked$selectivity_label)
      values[values == ""] <- "not_stated"
      tab <- sort(table(values), decreasing = TRUE)
      cols <- palette_for(rev(names(tab)), selectivity_palette, "#E15759")

      par(mar = c(6, 14, 5, 3))
      barplot(
        rev(tab),
        names.arg = short_label(rev(names(tab)), 44),
        horiz = TRUE,
        las = 1,
        col = cols,
        border = "white",
        xlab = "Compounds",
        main = "Selectivity evidence labels",
        cex.names = 0.8,
        xlim = c(0, max(tab) * 1.12)
      )
      grid(col = "#DDDDDD")
    }
  )
}

if (nrow(components) > 0) {
  needed_long_cols <- c("compound_candidate_id", "component", "weighted_points")
  if (all(needed_long_cols %in% colnames(components)) && nrow(ranked) > 0) {
    top_keys <- clean(top_ranked$compound_candidate_id)
    comp_rows <- components[clean(components$compound_candidate_id) %in% top_keys, , drop = FALSE]
    comp_names <- unique(clean(comp_rows$component))
    comp_names <- comp_names[comp_names != ""]

    if (nrow(comp_rows) > 0 && length(comp_names) > 0) {
      mat <- matrix(
        0,
        nrow = length(top_keys),
        ncol = length(comp_names),
        dimnames = list(top_ranked$plot_label, comp_names)
      )

      for (i in seq_len(nrow(comp_rows))) {
        row_key <- clean(comp_rows$compound_candidate_id[i])
        comp <- clean(comp_rows$component[i])
        value <- num(comp_rows$weighted_points[i])

        r <- match(row_key, top_keys)
        c <- match(comp, comp_names)

        if (!is.na(r) && !is.na(c) && is.finite(value)) {
          mat[r, c] <- mat[r, c] + value
        }
      }

      cols <- unname(component_palette[colnames(mat)])
      cols[is.na(cols)] <- rep(
        c("#4C78A8", "#F58518", "#54A24B", "#B279A2", "#E45756", "#72B7B2", "#EECA3B"),
        length.out = sum(is.na(cols))
      )

      make_plot(
        "ranking_component_breakdown",
        "ranking_component_breakdown.png",
        "Ranking component score breakdown",
        components_path,
        function() {
          layout(matrix(c(1, 2), ncol = 1), heights = c(7, 1.1))

          par(mar = c(5, 15, 5, 3))
          barplot(
            t(mat[nrow(mat):1, , drop = FALSE]),
            horiz = TRUE,
            names.arg = rownames(mat)[nrow(mat):1],
            las = 1,
            col = cols,
            border = "white",
            xlab = "Weighted rank-score points",
            main = "Ranking component breakdown",
            cex.names = 0.68,
            xlim = c(0, max(rowSums(mat), na.rm = TRUE) * 1.08)
          )
          grid(col = "#DDDDDD")

          draw_legend_panel(
            labels = gsub("_", " ", colnames(mat)),
            colors = cols,
            ncol = 4,
            cex = 0.74
          )
          layout(1)
        },
        width = 2300,
        height = 1600
      )
    } else {
      add_issue("WARNING", "Ranking component plot skipped.", "No component rows matched the ranked shortlist.")
    }
  } else {
    add_issue(
      "WARNING",
      "Ranking component plot skipped.",
      "Expected long-format columns compound_candidate_id, component, and weighted_points were not found."
    )
  }
} else {
  add_issue("WARNING", "Ranking component plot skipped.", "compound_ranking_component_scores.tsv was not available.")
}

if (nrow(gap_summary) > 0) {
  category_col <- first_col(
    gap_summary,
    c("evidence_gap", "gap_category", "evidence_gap_category", "category", "flag", "issue")
  )
  count_col <- first_col(
    gap_summary,
    c("compound_count", "compounds", "n_compounds", "count", "n")
  )

  if (!is.na(category_col) && !is.na(count_col)) {
    make_plot(
      "evidence_gap_summary",
      "evidence_gap_summary.png",
      "Evidence gap summary",
      gap_summary_path,
      function() {
        categories <- clean(gap_summary[[category_col]])
        counts <- num(gap_summary[[count_col]])
        keep <- categories != "" & is.finite(counts)
        categories <- categories[keep]
        counts <- counts[keep]

        ord <- order(counts, decreasing = TRUE)
        categories <- categories[ord]
        counts <- counts[ord]

        par(mar = c(6, 16, 5, 3))
        barplot(
          rev(counts),
          names.arg = short_label(rev(categories), 48),
          horiz = TRUE,
          las = 1,
          col = "#D62728",
          border = "white",
          xlab = "Compounds",
          main = "Evidence-gap categories",
          cex.names = 0.78,
          xlim = c(0, max(counts) * 1.12)
        )
        grid(col = "#DDDDDD")
      },
      width = 1800,
      height = 1100
    )
  } else {
    add_issue("WARNING", "Evidence-gap plot skipped.", "No usable category/count columns were found.")
  }
} else if (nrow(gaps) > 0) {
  category_col <- first_col(gaps, c("evidence_gap", "gap_category", "evidence_gap_category", "category", "flag", "issue"))

  if (!is.na(category_col)) {
    make_plot(
      "evidence_gap_summary",
      "evidence_gap_summary.png",
      "Evidence gap summary",
      gaps_path,
      function() {
        values <- clean(gaps[[category_col]])
        values[values == ""] <- "not_stated"
        tab <- sort(table(values), decreasing = TRUE)

        par(mar = c(6, 16, 5, 3))
        barplot(
          rev(tab),
          names.arg = short_label(rev(names(tab)), 48),
          horiz = TRUE,
          las = 1,
          col = "#D62728",
          border = "white",
          xlab = "Gap records",
          main = "Evidence-gap categories",
          cex.names = 0.78,
          xlim = c(0, max(tab) * 1.12)
        )
        grid(col = "#DDDDDD")
      },
      width = 1800,
      height = 1100
    )
  }
}

if (nrow(selectivity) > 0) {
  label_col <- first_col(selectivity, c("selectivity_label", "label", "selectivity_status"))

  if (!is.na(label_col)) {
    make_plot(
      "selectivity_all_candidates",
      "selectivity_all_candidates.png",
      "Selectivity summary for assessed candidates",
      selectivity_path,
      function() {
        values <- clean(selectivity[[label_col]])
        values[values == ""] <- "not_stated"
        tab <- sort(table(values), decreasing = TRUE)
        cols <- palette_for(rev(names(tab)), selectivity_palette, "#AF7AA1")

        par(mar = c(6, 14, 5, 3))
        barplot(
          rev(tab),
          names.arg = short_label(rev(names(tab)), 44),
          horiz = TRUE,
          las = 1,
          col = cols,
          border = "white",
          xlab = "Compounds",
          main = "Selectivity across assessed candidates",
          cex.names = 0.8,
          xlim = c(0, max(tab) * 1.12)
        )
        grid(col = "#DDDDDD")
      }
    )
  }
}

manifest <- if (length(manifest_rows) > 0) {
  do.call(rbind, manifest_rows)
} else {
  data.frame(
    plot_id = character(),
    file = character(),
    title = character(),
    source_files = character(),
    status = character(),
    issue = character(),
    stringsAsFactors = FALSE
  )
}

write.table(
  manifest,
  file = file.path(processed_dir, "target_compound_plot_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  issues,
  file = file.path(processed_dir, "target_compound_plotting_issues.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plots_created <- sum(manifest$status == "PASS")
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
    "ranked_compounds",
    "plots_created",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    nrow(ranked),
    plots_created,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary,
  file = file.path(processed_dir, "target_compound_plotting_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      ranked_compounds = nrow(ranked),
      plots_created = plots_created,
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR"),
      plots = manifest,
      issues = issues
    ),
    path = file.path(processed_dir, "target_compound_plotting_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

plot_cards <- if (nrow(manifest) > 0 && any(manifest$status == "PASS")) {
  paste(
    apply(manifest[manifest$status == "PASS", , drop = FALSE], 1, function(row) {
      rel <- sub(paste0("^", outputs_dir, "/"), "", gsub("\\\\", "/", row[["file"]]))
      paste0(
        "<section class=\"plot-card\">",
        "<h2>", html_escape(row[["title"]]), "</h2>",
        "<a href=\"", html_escape(rel), "\"><img src=\"", html_escape(rel), "\" alt=\"", html_escape(row[["title"]]), "\"></a>",
        "<p><code>", html_escape(row[["plot_id"]]), "</code></p>",
        "</section>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<p>No plots were created.</p>"
}

issue_rows <- if (nrow(issues) > 0) {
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
} else {
  "<tr><td colspan=\"3\">No plotting issues.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Target-compound plots</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;}",
  "h1{margin-bottom:6px;} h2{font-size:18px;margin-bottom:10px;}",
  ".plot-card{margin:24px 0 36px 0;padding-bottom:20px;border-bottom:1px solid #ddd;}",
  "img{max-width:100%;border:1px solid #ddd;background:#fff;}",
  "table{border-collapse:collapse;margin-top:16px;}",
  "td,th{border:1px solid #ddd;padding:6px 8px;text-align:left;}",
  "code{font-size:12px;}",
  "</style></head><body>\n",
  "<h1>Target-compound plots</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Plots created: ", plots_created, "</p>\n",
  plot_cards,
  "<h2>Plotting issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "target_compound_plots_report.html"))

message("Target-compound plotting complete.")
message("Status: ", status)
message("Ranked compounds: ", nrow(ranked))
message("Plots created: ", plots_created)
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/target_compound_plots/.")

if (status == "FAIL") {
  stop("Target-compound plotting failed. See data/processed/target_compound_plotting_issues.tsv", call. = FALSE)
}