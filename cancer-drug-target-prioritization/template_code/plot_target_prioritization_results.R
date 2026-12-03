#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

pd <- "data/processed"
od <- "outputs"
plotd <- file.path(od, "target_prioritization_plots")
srcd <- "src/reporting"
dir.create(pd, recursive = TRUE, showWarnings = FALSE)
dir.create(od, recursive = TRUE, showWarnings = FALSE)
dir.create(plotd, recursive = TRUE, showWarnings = FALSE)
dir.create(srcd, recursive = TRUE, showWarnings = FALSE)

node_version <- "plot_target_prioritization_results_v3.3"
plot_rule_version <- "target_prioritization_plot_rules_v2.3"

p <- function(...) file.path(pd, ...)
o <- function(...) file.path(od, ...)
pl <- function(x) file.path(plotd, x)

clean <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(gsub(" +", " ", gsub("[\r\n\t]+", " ", x)))
}

esc <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}

read_tsv <- function(path, required = character(), optional = FALSE) {
  if (!file.exists(path)) {
    if (optional) return(data.frame(stringsAsFactors = FALSE))
    stop("Required file does not exist: ", path, call. = FALSE)
  }
  x <- read.table(path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE,
                  colClasses = "character")
  miss <- setdiff(required, names(x))
  if (length(miss)) stop("File ", path, " is missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
  x
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

first_col <- function(x, cols) {
  hit <- intersect(cols, names(x))
  if (length(hit)) hit[1] else NA_character_
}

num <- function(x, default = NA_real_) {
  x <- gsub(",", ".", clean(x), fixed = TRUE)
  y <- suppressWarnings(as.numeric(x))
  if (length(default) == 1) y[is.na(y)] <- default else y[is.na(y)] <- default[is.na(y)]
  y
}

pick <- function(x, col, default = "") {
  if (length(col) == 0 || is.na(col) || nrow(x) == 0 || !col %in% names(x)) return(rep(default, nrow(x)))
  clean(x[[col]])
}

norm_gene <- function(x) {
  if (!nrow(x)) return(x)
  if (!"approved_symbol" %in% names(x)) {
    if ("gene" %in% names(x)) x$approved_symbol <- x$gene
    if ("Gene" %in% names(x)) x$approved_symbol <- x$Gene
  }
  if ("approved_symbol" %in% names(x)) x$approved_symbol <- toupper(clean(x$approved_symbol))
  x
}

wrap <- function(x, width = 28) {
  vapply(clean(x), function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1))
}

png_open <- function(path, w = 1200, h = 850) {
  png(path, width = w, height = h, bg = "white")
  par(family = "sans")
}

empty_plot <- function(path, title, msg) {
  png_open(path)
  plot.new()
  title(main = title)
  text(0.5, 0.55, msg, cex = 1.1)
  dev.off()
}

barh <- function(counts, path, title, color, xlab = "Targets", label_width = 34) {
  counts <- sort(counts, decreasing = FALSE)
  png_open(path, 1400, max(650, 260 + length(counts) * 90))
  par(mar = c(5, 18, 4, 3))
  m <- max(as.numeric(counts), 1)
  bp <- barplot(counts, horiz = TRUE, las = 1, names.arg = wrap(names(counts), label_width),
                col = color, border = "white", xlab = xlab, main = title,
                xlim = c(0, m * 1.25), cex.names = 0.8)
  text(as.numeric(counts) + m * 0.03, bp, labels = as.numeric(counts), cex = 0.85, xpd = TRUE)
  dev.off()
}

manifest_add <- function(m, section, label, path, notes = "") {
  rbind(m, data.frame(section = section, label = label, path = gsub("\\\\", "/", path),
                      exists = ifelse(file.exists(path), "yes", "no"),
                      size_bytes = ifelse(file.exists(path), file.info(path)$size, NA),
                      notes = notes, stringsAsFactors = FALSE))
}

scatter_labels <- function(x, y, labs) {
  pos <- ifelse(x > 0.92, 2, ifelse(x < 0.08, 4, rep(c(4, 2, 3, 1), length.out = length(x))))
  text(x, y, labels = labs, pos = pos, offset = 0.6, cex = 0.72, xpd = FALSE)
}

issues <- data.frame(severity = character(), field = character(), item = character(), message = character())
add_issue <- function(sev, field, item, msg) {
  issues <<- rbind(issues, data.frame(severity = sev, field = field, item = item, message = msg))
}

scores <- norm_gene(read_tsv(p("final_ranked_target_scores.tsv"), "approved_symbol"))
flags <- norm_gene(read_tsv(p("target_flags.tsv"), "approved_symbol", optional = TRUE))
literature <- norm_gene(read_tsv(p("literature_interpretation_for_target_cards.tsv"), "gene", optional = TRUE))
benchmark <- norm_gene(read_tsv(p("benchmark_target_scores.tsv"), "approved_symbol", optional = TRUE))

rank_col <- first_col(scores, c("final_rank", "rank"))
score_col <- first_col(scores, c("total_score_0_100", "total_score"))
if (is.na(score_col)) stop("Ranked score table must contain total_score_0_100 or total_score.", call. = FALSE)
if (is.na(rank_col)) {
  scores$rank <- seq_len(nrow(scores))
  rank_col <- "rank"
}

scores$rank_numeric <- num(scores[[rank_col]], seq_len(nrow(scores)))
scores$total_score_numeric <- num(scores[[score_col]])
scores <- scores[order(scores$rank_numeric, -scores$total_score_numeric, scores$approved_symbol, na.last = TRUE), ]

scores$eligibility_plot <- pick(scores, first_col(scores, c("eligibility_decision", "eligibility")), "not_stated")
scores$confidence_plot <- pick(scores, first_col(scores, c("confidence_level", "confidence_category")), "not_stated")
scores$modality_plot <- pick(scores, first_col(scores, c("assigned_best_modality", "suggested_modality")), "not_stated")
scores$patient_coverage_numeric <- num(pick(scores, "patient_coverage_score_0_1", NA))
scores$dependency_points_numeric <- num(pick(scores, "dependency_score_points", NA))
scores$safety_points_numeric <- num(pick(scores, "tumor_selectivity_and_normal_safety_points", NA))
scores$patient_points_numeric <- num(pick(scores, "patient_prevalence_and_genomics_points", NA))
scores$tractability_points_numeric <- num(pick(scores, "tractability_and_clinical_precedent_points", NA))
scores$literature_points_numeric <- num(pick(scores, "experimental_literature_points", NA))

plot_input <- scores

if (nrow(flags)) {
  keep <- intersect(c("approved_symbol", "common_essential_flag",
                      "broad_or_critical_normal_expression_flag",
                      "missing_or_weak_protein_safety_flag",
                      "known_safety_annotation_flag",
                      "active_cell_surface_hard_stop_flag",
                      "active_cell_surface_review_required_flag",
                      "cell_surface_safety_not_clear_for_alternative_modality_flag"), names(flags))
  plot_input <- merge(plot_input, flags[, keep, drop = FALSE], by = "approved_symbol", all.x = TRUE, sort = FALSE)
}

if (nrow(literature)) {
  keep <- intersect(c("approved_symbol", "interpretation_confidence", "needs_manual_review",
                      "strongest_supportive_pmid", "strongest_cautionary_pmid"), names(literature))
  plot_input <- merge(plot_input, literature[, keep, drop = FALSE], by = "approved_symbol", all.x = TRUE, sort = FALSE)
} else {
  add_issue("WARNING", "literature_interpretation", p("literature_interpretation_for_target_cards.tsv"),
            "Validated literature interpretation was not available for plotting.")
}

plot_input <- plot_input[match(scores$approved_symbol, plot_input$approved_symbol), ]
write_tsv(plot_input, p("plot_target_prioritization_input.tsv"))

manifest <- data.frame(section = character(), label = character(), path = character(),
                       exists = character(), size_bytes = numeric(), notes = character())

rank_plot <- pl("ranked_total_scores.png")
component_plot <- pl("score_component_breakdown.png")
confidence_plot <- pl("score_vs_confidence.png")
eligibility_plot <- pl("eligibility_category_counts.png")
modality_plot <- pl("suggested_modality_counts.png")
coverage_plot <- pl("patient_coverage_vs_score.png")
benchmark_plot <- pl("benchmark_category_scores.png")
lit_plot <- pl("literature_interpretation_review_status.png")
safety_plot <- pl("safety_flag_summary.png")

if (nrow(scores) && any(!is.na(scores$total_score_numeric))) {
  png_open(rank_plot, 1300, 900)
  par(mar = c(10, 5, 4, 2))
  top <- scores[seq_len(min(20, nrow(scores))), ]
  e <- tolower(top$eligibility_plot)
  cols <- ifelse(e == "eligible", "#2E7D32", ifelse(grepl("review", e), "#F9A825",
          ifelse(grepl("exclude|hard|ineligible", e), "#C62828", "#607D8B")))
  bp <- barplot(top$total_score_numeric, names.arg = top$approved_symbol, las = 2,
                col = cols, border = "white", ylim = c(0, 100),
                ylab = "Total score 0-100", main = "Ranked target scores", cex.names = 0.85)
  text(bp, top$total_score_numeric + 3, round(top$total_score_numeric, 1), cex = 0.75)
  legend("topright", c("Eligible", "Review", "Hard excluded/other", "Other"),
         fill = c("#2E7D32", "#F9A825", "#C62828", "#607D8B"), bty = "n", cex = 0.8)
  dev.off()
} else empty_plot(rank_plot, "Ranked target scores", "No numeric total scores available.")
manifest <- manifest_add(manifest, "Scores", "Ranked total scores", rank_plot)

mat <- as.matrix(scores[, c("dependency_points_numeric", "safety_points_numeric",
                            "patient_points_numeric", "tractability_points_numeric",
                            "literature_points_numeric"), drop = FALSE])
mat[is.na(mat)] <- 0
rownames(mat) <- scores$approved_symbol

if (nrow(mat) && sum(mat) > 0) {
  png_open(component_plot, 1500, 1000)
  par(mar = c(10, 5, 6, 2), xpd = FALSE)
  mat <- t(mat[seq_len(min(20, nrow(mat))), , drop = FALSE])
  ymax <- max(colSums(mat), na.rm = TRUE) * 1.30
  barplot(mat, las = 2, col = c("#3B82F6", "#10B981", "#F59E0B", "#8B5CF6", "#EF4444"),
          border = "white", ylab = "Score points", ylim = c(0, ymax),
          main = "Deterministic score-component breakdown", cex.names = 0.85)
  legend("top", inset = 0.01, horiz = TRUE,
         legend = c("Dependency /30", "Safety/selectivity /25", "Patient evidence /20",
                    "Tractability /15", "Literature /10"),
         fill = c("#3B82F6", "#10B981", "#F59E0B", "#8B5CF6", "#EF4444"),
         bty = "n", cex = 0.85)
  dev.off()
} else empty_plot(component_plot, "Score-component breakdown", "No component scores available.")
manifest <- manifest_add(manifest, "Scores", "Score-component breakdown", component_plot)

conf_col <- first_col(scores, c("final_confidence_score_0_1", "confidence_score_0_1", "raw_confidence_score_0_1"))
conf <- if (!is.na(conf_col)) num(scores[[conf_col]]) else rep(NA_real_, nrow(scores))

if (nrow(scores) && any(!is.na(scores$total_score_numeric)) && any(!is.na(conf))) {
  png_open(confidence_plot, 1100, 850)
  par(mar = c(5, 5, 4, 2))
  plot(conf, scores$total_score_numeric, pch = 19, cex = 1.2, col = "#2563EB",
       xlim = c(-0.05, 1.08), ylim = c(0, 100),
       xlab = "Confidence score 0-1", ylab = "Total score 0-100",
       main = "Total score versus confidence")
  grid(col = "#E5E7EB")
  scatter_labels(conf, scores$total_score_numeric, scores$approved_symbol)
  dev.off()
} else empty_plot(confidence_plot, "Total score versus confidence", "No numeric confidence score available.")
manifest <- manifest_add(manifest, "Confidence", "Total score versus confidence", confidence_plot)

elig_counts <- table(scores$eligibility_plot)
if (length(elig_counts)) barh(elig_counts, eligibility_plot, "Eligibility category counts", "#64748B", label_width = 28) else empty_plot(eligibility_plot, "Eligibility category counts", "No eligibility values available.")
manifest <- manifest_add(manifest, "Eligibility", "Eligibility category counts", eligibility_plot)

mod_counts <- table(scores$modality_plot)
if (length(mod_counts)) barh(mod_counts, modality_plot, "Suggested modality counts", "#7C3AED", label_width = 30) else empty_plot(modality_plot, "Suggested modality counts", "No modality values available.")
manifest <- manifest_add(manifest, "Modality", "Suggested modality counts", modality_plot)

if (nrow(scores) && any(!is.na(scores$patient_coverage_numeric)) && any(!is.na(scores$total_score_numeric))) {
  png_open(coverage_plot, 1100, 850)
  par(mar = c(5, 5, 4, 2))
  plot(scores$patient_coverage_numeric, scores$total_score_numeric, pch = 19, cex = 1.2,
       col = "#0F766E", xlim = c(-0.05, 1.08), ylim = c(0, 100),
       xlab = "Patient coverage score 0-1", ylab = "Total score 0-100",
       main = "Patient coverage versus total score")
  grid(col = "#E5E7EB")
  scatter_labels(scores$patient_coverage_numeric, scores$total_score_numeric, scores$approved_symbol)
  dev.off()
} else empty_plot(coverage_plot, "Patient coverage versus total score", "No patient coverage scores available.")
manifest <- manifest_add(manifest, "Patient evidence", "Patient coverage versus total score", coverage_plot)

if (nrow(benchmark)) {
  bscore <- first_col(benchmark, c("total_score_0_100", "total_score"))
  bcat <- first_col(benchmark, c("benchmark_category", "benchmark_reference_class"))
  if (!is.na(bscore) && !is.na(bcat)) {
    benchmark$score_numeric <- num(benchmark[[bscore]])
    benchmark$category <- clean(benchmark[[bcat]])
    b <- benchmark[!is.na(benchmark$score_numeric) & benchmark$category != "", ]
    if (nrow(b)) {
      groups <- split(b$score_numeric, b$category)
      groups <- groups[order(vapply(groups, median, numeric(1), na.rm = TRUE))]
      png_open(benchmark_plot, 1400, 1000)
      par(mar = c(5, 22, 4, 3))
      boxplot(groups, horizontal = TRUE, las = 1, names = wrap(names(groups), 38),
              col = "#93C5FD", border = "#1E3A8A",
              xlab = "Total score 0-100", main = "Benchmark category score distribution",
              cex.axis = 0.78)
      stripchart(groups, vertical = FALSE, method = "jitter", add = TRUE, pch = 19, col = "#111827")
      dev.off()
    } else empty_plot(benchmark_plot, "Benchmark category scores", "No scored benchmark targets available.")
  } else empty_plot(benchmark_plot, "Benchmark category scores", "Benchmark score or category columns are missing.")
} else empty_plot(benchmark_plot, "Benchmark category scores", "No benchmark table available.")
manifest <- manifest_add(manifest, "Benchmark", "Benchmark category score distribution", benchmark_plot)

if (nrow(literature) && "needs_manual_review" %in% names(literature)) {
  barh(table(clean(literature$needs_manual_review)), lit_plot,
       "Literature interpretation manual-review status", "#B45309", label_width = 24)
} else empty_plot(lit_plot, "Literature interpretation status", "No validated literature interpretation status available.")
manifest <- manifest_add(manifest, "Literature", "Literature interpretation manual-review status", lit_plot)

flag_cols <- intersect(c("common_essential_flag", "broad_or_critical_normal_expression_flag",
                         "missing_or_weak_protein_safety_flag", "known_safety_annotation_flag",
                         "active_cell_surface_hard_stop_flag", "active_cell_surface_review_required_flag",
                         "cell_surface_safety_not_clear_for_alternative_modality_flag"), names(plot_input))

if (length(flag_cols)) {
  counts <- vapply(flag_cols, function(z) sum(tolower(clean(plot_input[[z]])) %in% c("true", "yes", "1")), numeric(1))
  names(counts) <- gsub("_", " ", gsub("_flag$", "", flag_cols))
  barh(counts, safety_plot, "Safety and review flag summary", "#DC2626",
       xlab = "Flagged targets", label_width = 34)
} else empty_plot(safety_plot, "Safety and review flag summary", "No safety flag columns available.")
manifest <- manifest_add(manifest, "Safety", "Safety and review flag summary", safety_plot)

write_tsv(manifest, p("plot_target_prioritization_manifest.tsv"))

lit_review_n <- if (nrow(literature) && "needs_manual_review" %in% names(literature)) {
  sum(tolower(clean(literature$needs_manual_review)) %in% c("true", "yes", "1"))
} else "not_available"

status <- if (any(issues$severity == "ERROR")) "FAIL" else if (any(issues$severity == "WARNING") || any(manifest$exists != "yes")) "WARNING" else "PASS"

summary_df <- data.frame(
  metric = c("status", "targets_in_ranked_table", "normal_ranking_eligible_targets",
             "targets_with_scores", "median_total_score", "highest_total_score",
             "lowest_total_score", "validated_literature_rows",
             "literature_manual_review_rows", "plot_count", "warnings", "errors",
             "node_version", "plot_rule_version"),
  value = c(status, nrow(scores),
            if ("normal_ranking_eligible" %in% names(scores)) sum(tolower(clean(scores$normal_ranking_eligible)) %in% c("true", "yes", "1")) else "not_available",
            sum(!is.na(scores$total_score_numeric)),
            ifelse(any(!is.na(scores$total_score_numeric)), round(median(scores$total_score_numeric, na.rm = TRUE), 4), "not_available"),
            ifelse(any(!is.na(scores$total_score_numeric)), round(max(scores$total_score_numeric, na.rm = TRUE), 4), "not_available"),
            ifelse(any(!is.na(scores$total_score_numeric)), round(min(scores$total_score_numeric, na.rm = TRUE), 4), "not_available"),
            nrow(literature), lit_review_n, nrow(manifest),
            sum(issues$severity == "WARNING"), sum(issues$severity == "ERROR"),
            node_version, plot_rule_version),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, p("plot_target_prioritization_summary.tsv"))
jsonlite::write_json(list(status = status, node_version = node_version,
                          plot_rule_version = plot_rule_version,
                          targets_in_ranked_table = nrow(scores),
                          validated_literature_rows = nrow(literature),
                          plots = manifest,
                          warnings = sum(issues$severity == "WARNING"),
                          errors = sum(issues$severity == "ERROR")),
                     p("plot_target_prioritization_summary.json"), pretty = TRUE, auto_unbox = TRUE)
write.csv(issues, p("plot_target_prioritization_issues.csv"), row.names = FALSE, quote = TRUE)

link_out <- function(path) {
  path <- gsub("\\\\", "/", path)
  if (startsWith(path, "outputs/")) sub("^outputs/", "", path) else paste0("../", path)
}

summary_html <- paste(apply(summary_df, 1, function(r) {
  paste0("<tr><td>", esc(r[["metric"]]), "</td><td>", esc(r[["value"]]), "</td></tr>")
}), collapse = "\n")

plot_html <- paste(apply(manifest, 1, function(r) {
  if (r[["exists"]] == "yes") {
    paste0("<section><h2>", esc(r[["label"]]), "</h2><p>", esc(r[["section"]]),
           "</p><img src=\"", esc(link_out(r[["path"]])), "\" alt=\"", esc(r[["label"]]), "\"></section>")
  } else {
    paste0("<section><h2>", esc(r[["label"]]), "</h2><p>Missing: <code>", esc(r[["path"]]), "</code></p></section>")
  }
}), collapse = "\n")

css <- "body{font-family:Arial,Helvetica,sans-serif;color:#202124;margin:32px}h1,h2{color:#111827}table{border-collapse:collapse;width:100%;font-size:13px;margin:12px 0 24px}th,td{border:1px solid #d0d7de;padding:6px 8px;text-align:left;vertical-align:top}th{background:#f6f8fa}section{margin:28px 0;padding-bottom:20px;border-bottom:1px solid #d0d7de}img{max-width:100%;border:1px solid #d0d7de}p{color:#57606a;font-size:13px}"

html <- paste0(
  "<!doctype html><html><head><meta charset=\"utf-8\"><title>Target Prioritization Plots</title><style>",
  css, "</style></head><body><h1>Target Prioritization Plots</h1>",
  "<p>Visual summary of deterministic target scores, score components, eligibility, confidence, modality, benchmark behavior, and literature-review status.</p>",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>", summary_html,
  "</table>", plot_html,
  "<h2>Machine-readable Outputs</h2><ul>",
  "<li><a href=\"../data/processed/plot_target_prioritization_input.tsv\">plot_target_prioritization_input.tsv</a></li>",
  "<li><a href=\"../data/processed/plot_target_prioritization_manifest.tsv\">plot_target_prioritization_manifest.tsv</a></li>",
  "<li><a href=\"../data/processed/plot_target_prioritization_summary.tsv\">plot_target_prioritization_summary.tsv</a></li>",
  "<li><a href=\"../data/processed/plot_target_prioritization_issues.csv\">plot_target_prioritization_issues.csv</a></li>",
  "</ul></body></html>"
)

writeLines(html, o("plot_target_prioritization_results_report.html"))

writeLines(
  paste("# Plot target prioritization results adapter", "",
        paste0("Node version: ", node_version),
        "This node visualizes deterministic target-prioritization outputs.",
        "It does not calculate ranking scores and does not consume unvalidated LLM output.",
        sep = "\n"),
  file.path(srcd, "plot_target_prioritization_results_adapter_notes.md")
)

message("Target prioritization plots complete.")
message("Status: ", status)
message("Plots: ", nrow(manifest))
message("Targets: ", nrow(scores))
message("Outputs written to data/processed/, src/, and outputs/.")

if (status == "FAIL") {
  stop("Target prioritization plotting failed. See ", p("plot_target_prioritization_issues.csv"), call. = FALSE)
}