#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

P <- "data/processed"
O <- "outputs"
S <- "src/reporting"
V <- "final_cancer_target_prioritization_report_v3.2_compact"

dir.create(P, recursive = TRUE, showWarnings = FALSE)
dir.create(O, recursive = TRUE, showWarnings = FALSE)
dir.create(S, recursive = TRUE, showWarnings = FALSE)

rd <- function(f, req = FALSE) {
  if (!file.exists(f)) {
    if (req) stop("Missing required file: ", f, call. = FALSE)
    return(data.frame())
  }
  read.table(f, sep = "\t", header = TRUE, quote = "", comment.char = "",
             check.names = FALSE, stringsAsFactors = FALSE)
}

wt <- function(x, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

jr <- function(f) {
  if (!file.exists(f)) return(NULL)
  tryCatch(jsonlite::fromJSON(f, simplifyVector = FALSE), error = function(e) NULL)
}

cl <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

fs <- function(f) if (file.exists(f)) as.numeric(file.info(f)$size) else NA_real_
fm <- function(f) if (file.exists(f)) format(file.info(f)$mtime, "%Y-%m-%d %H:%M:%S") else ""

cp <- function(a, b) {
  if (!file.exists(a)) return(invisible(FALSE))
  if (normalizePath(a, "/", FALSE) != normalizePath(b, "/", FALSE)) {
    dir.create(dirname(b), recursive = TRUE, showWarnings = FALSE)
    file.copy(a, b, overwrite = TRUE)
  }
  invisible(TRUE)
}

esc <- function(x) {
  x <- cl(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}

link <- function(f, label = basename(f)) {
  h <- if (startsWith(f, "outputs/")) sub("^outputs/", "", f) else
    if (grepl("^(data|config|tests)/", f)) paste0("../", f) else f
  paste0("<a href=\"", esc(h), "\">", esc(label), "</a>")
}

htmltab <- function(d, n = 40) {
  if (is.null(d) || !nrow(d) || !ncol(d)) return("<p>No rows available.</p>")
  d <- d[seq_len(min(nrow(d), n)), , drop = FALSE]
  paste0(
    "<table><tr>",
    paste0("<th>", esc(names(d)), "</th>", collapse = ""),
    "</tr>",
    paste(apply(d, 1, function(r) {
      paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>")
    }), collapse = "\n"),
    "</table>"
  )
}

col1 <- function(d, nms) {
  z <- intersect(nms, names(d))
  if (length(z)) z[1] else NA_character_
}

val <- function(d, nm, default = "") {
  if (!is.na(nm) && nm %in% names(d)) cl(d[[nm]]) else rep(default, nrow(d))
}

issue <- list()

add_issue <- function(sev, item, msg) {
  issue[[length(issue) + 1]] <<- data.frame(
    severity = sev,
    item = item,
    message = msg,
    stringsAsFactors = FALSE
  )
}

paths <- list(
  scores = file.path(P, "final_ranked_target_scores.tsv"),
  flags = file.path(P, "target_flags.tsv"),
  ft = file.path(P, "target_features.tsv"),
  fp = file.path(P, "target_features.parquet"),
  lit = file.path(P, "literature_evidence.jsonl"),
  cfg = "config/scoring_config.yaml",
  cards = file.path(P, "target_card_table.tsv"),
  cards_idx = file.path(O, "target_cards_index.html"),
  cards_man = file.path(P, "target_cards_manifest.tsv"),
  plots = file.path(O, "plot_target_prioritization_results_report.html"),
  plotman = file.path(P, "plot_target_prioritization_manifest.tsv"),
  bench = file.path(P, "benchmark_known_and_poor_targets_summary.tsv"),
  benchscores = file.path(P, "benchmark_target_scores.tsv"),
  conf = file.path(P, "confidence_summary.tsv"),
  elig = file.path(P, "apply_eligibility_and_safety_gates_summary.tsv"),
  releases = file.path(P, "source_releases_validated.tsv"),
  synth = "literature_evidence_synthesis_node_output.json",
  interp = file.path(P, "literature_interpretation_validated.tsv"),
  interp_issues = file.path(P, "literature_interpretation_validation_issues.csv"),
  interpsum = file.path(P, "literature_interpretation_validation_summary.json"),
  chlog = "config/scoring_changelog.tsv",
  hist = "config/scoring_fingerprint_history.tsv",
  fp_rule = file.path(P, "scoring_rule_fingerprint.tsv"),
  chsum = file.path(P, "scoring_changelog_summary.tsv"),
  chsumj = file.path(P, "scoring_changelog_summary.json"),
  chiss = file.path(P, "scoring_changelog_issues.tsv")
)

scores <- rd(paths$scores, TRUE)
flags <- rd(paths$flags)
feats <- rd(paths$ft)
cards <- rd(paths$cards)

if (nrow(cards)) {
  final <- data.frame(
    Gene = cl(cards$approved_symbol),
    Cancer = cl(cards$cancer_type),
    Eligibility = cl(cards$eligibility),
    Rank = cl(cards$rank),
    `Total score` = cl(cards$total_score_0_100),
    `Dependency /30` = cl(cards$dependency_30),
    `Selectivity and safety /25` = cl(cards$selectivity_and_safety_25),
    `Patient evidence /20` = cl(cards$patient_evidence_20),
    `Tractability /15` = cl(cards$tractability_15),
    `Literature /10` = cl(cards$literature_10),
    Confidence = cl(cards$confidence),
    `Suggested modality` = cl(cards$suggested_modality),
    `Patient coverage` = cl(cards$patient_coverage),
    `Common-essential flag` = cl(cards$common_essential_flag),
    `Critical-tissue flag` = cl(cards$critical_tissue_flag),
    `Main supporting evidence` = cl(cards$main_supporting_evidence),
    `Main concern` = cl(cards$main_concern),
    `Short referenced explanation` = cl(cards$short_referenced_explanation),
    `Recommended validation experiments` = cl(cards$recommended_validation_experiments),
    check.names = FALSE
  )
} else {
  add_issue("WARNING", "target_card_table", "Missing target-card table; final table was built from score table.")
  final <- data.frame(
    Gene = val(scores, col1(scores, c("approved_symbol", "Gene", "gene"))),
    Cancer = val(scores, col1(scores, c("cancer_type", "Cancer", "cancer"))),
    Eligibility = val(scores, col1(scores, c("eligibility_decision", "Eligibility", "eligibility"))),
    Rank = seq_len(nrow(scores)),
    `Total score` = val(scores, col1(scores, c("total_score_0_100", "total_score", "Total score"))),
    `Dependency /30` = val(scores, "dependency_score_points"),
    `Selectivity and safety /25` = val(scores, "tumor_selectivity_and_normal_safety_points"),
    `Patient evidence /20` = val(scores, "patient_prevalence_and_genomics_points"),
    `Tractability /15` = val(scores, "tractability_and_clinical_precedent_points"),
    `Literature /10` = val(scores, "experimental_literature_points"),
    Confidence = val(scores, "confidence_category"),
    `Suggested modality` = val(scores, col1(scores, c("assigned_best_modality", "suggested_modality"))),
    `Patient coverage` = val(scores, "patient_coverage_score_0_1"),
    `Common-essential flag` = "",
    `Critical-tissue flag` = "",
    `Main supporting evidence` = "",
    `Main concern` = val(scores, "review_required_reasons"),
    `Short referenced explanation` = "",
    `Recommended validation experiments` = "",
    check.names = FALSE
  )
}

req_cols <- c(
  "Gene", "Cancer", "Eligibility", "Total score", "Dependency /30",
  "Selectivity and safety /25", "Patient evidence /20", "Tractability /15",
  "Literature /10", "Confidence", "Suggested modality", "Patient coverage",
  "Common-essential flag", "Critical-tissue flag", "Main supporting evidence",
  "Main concern"
)

miss <- setdiff(req_cols, names(final))
if (length(miss)) add_issue("ERROR", "target_scores", paste("Missing columns:", paste(miss, collapse = ", ")))

ord <- match(tolower(final$Eligibility), c("eligible", "review_required", "hard_exclude", "ineligible", "excluded"))
ord[is.na(ord)] <- 99

final <- final[order(
  ord,
  suppressWarnings(as.numeric(final$Rank)),
  -suppressWarnings(as.numeric(final$`Total score`)),
  final$Gene,
  na.last = TRUE
), , drop = FALSE]

write.csv(final, file.path(P, "target_scores.csv"), row.names = FALSE, quote = TRUE, na = "")
write.csv(final, file.path(O, "target_scores.csv"), row.names = FALSE, quote = TRUE, na = "")

manifest <- data.frame(
  section = character(),
  label = character(),
  source_path = character(),
  final_path = character(),
  required = logical(),
  present = logical(),
  size_bytes = numeric(),
  modified = character(),
  notes = character()
)

addm <- function(sec, lab, src, dst, req = FALSE, note = "") {
  manifest[nrow(manifest) + 1, ] <<- data.frame(
    section = sec,
    label = lab,
    source_path = src,
    final_path = dst,
    required = req,
    present = file.exists(dst),
    size_bytes = fs(dst),
    modified = fm(dst),
    notes = note
  )
}

addm(
  "Required machine-readable output",
  "Ranked target table",
  file.path(P, "target_scores.csv"),
  file.path(O, "target_scores.csv"),
  TRUE,
  "Final required score table."
)

if (nrow(flags)) {
  write.csv(flags, file.path(P, "target_flags.csv"), row.names = FALSE, quote = TRUE, na = "")
  write.csv(flags, file.path(O, "target_flags.csv"), row.names = FALSE, quote = TRUE, na = "")
} else {
  add_issue("ERROR", "target_flags", "Target flags are missing.")
}

addm(
  "Required machine-readable output",
  "Target flags",
  file.path(P, "target_flags.csv"),
  file.path(O, "target_flags.csv"),
  TRUE,
  "Eligibility and safety flags."
)

for (x in list(
  c(paths$lit, file.path(O, "literature_evidence.jsonl"), "Literature evidence JSONL", TRUE),
  c(paths$cfg, file.path(O, "scoring_config.yaml"), "Scoring configuration", TRUE),
  c(paths$ft, file.path(O, "target_features.tsv"), "Target features TSV", FALSE)
)) {
  cp(x[1], x[2])
  addm(
    ifelse(as.logical(x[4]), "Required machine-readable output", "Supporting machine-readable output"),
    x[3],
    x[1],
    x[2],
    as.logical(x[4]),
    ""
  )
}

if (!file.exists(paths$fp) && nrow(feats) && requireNamespace("arrow", quietly = TRUE)) {
  arrow::write_parquet(feats, paths$fp)
}

cp(paths$fp, file.path(O, "target_features.parquet"))

addm(
  "Required machine-readable output",
  "Target features Parquet",
  paths$fp,
  file.path(O, "target_features.parquet"),
  TRUE,
  "Traceable feature table."
)

if (!file.exists(file.path(O, "target_features.parquet"))) {
  add_issue("ERROR", "target_features.parquet", "Required target_features.parquet is missing.")
}

supp <- rbind(
  c("Target cards", "Target-card index", paths$cards_idx, "target_cards_index.html"),
  c("Target cards", "Target-card manifest", paths$cards_man, "target_cards_manifest.tsv"),
  c("Target cards", "Target-card explanations", file.path(P, "target_card_explanations.tsv"), "target_card_explanations.tsv"),
  c("Target cards", "Validation recommendations", file.path(P, "target_card_validation_recommendations.tsv"), "target_card_validation_recommendations.tsv"),
  c("Target cards", "Target-card data versions", file.path(P, "target_card_data_versions.tsv"), "target_card_data_versions.tsv"),
  c("Plots", "Plot report", paths$plots, "plot_target_prioritization_results_report.html"),
  c("Plots", "Plot manifest", paths$plotman, "plot_target_prioritization_manifest.tsv"),
  c("Benchmarking", "Benchmark summary", paths$bench, "benchmark_known_and_poor_targets_summary.tsv"),
  c("Benchmarking", "Benchmark target scores", paths$benchscores, "benchmark_target_scores.tsv"),
  c("Confidence", "Confidence summary", paths$conf, "confidence_summary.tsv"),
  c("Eligibility", "Eligibility summary", paths$elig, "apply_eligibility_and_safety_gates_summary.tsv"),
  c("Provenance", "Validated source releases", paths$releases, "source_releases_validated.tsv"),
  c("Literature synthesis", "Raw literature synthesis output", paths$synth, "literature_evidence_synthesis_node_output.json"),
  c("Literature synthesis", "Validated literature interpretation", paths$interp, "literature_interpretation_validated.tsv"),
  c("Literature synthesis", "Literature interpretation validation issues", paths$interp_issues, "literature_interpretation_validation_issues.csv"),
  c("Scoring audit", "Scoring changelog", paths$chlog, "scoring_changelog.tsv"),
  c("Scoring audit", "Scoring fingerprint history", paths$hist, "scoring_fingerprint_history.tsv"),
  c("Scoring audit", "Scoring rule fingerprint", paths$fp_rule, "scoring_rule_fingerprint.tsv"),
  c("Scoring audit", "Scoring changelog summary TSV", paths$chsum, "scoring_changelog_summary.tsv"),
  c("Scoring audit", "Scoring changelog summary JSON", paths$chsumj, "scoring_changelog_summary.json"),
  c("Scoring audit", "Scoring changelog issues", paths$chiss, "scoring_changelog_issues.tsv")
)

for (i in seq_len(nrow(supp))) {
  dst <- file.path(O, supp[i, 4])
  cp(supp[i, 3], dst)
  addm(supp[i, 1], supp[i, 2], supp[i, 3], dst, FALSE, "Supporting audit or report file.")
}

cs <- jr(paths$chsumj)
ls <- jr(paths$interpsum)
pending <- NA_integer_

if (!is.null(cs) && !is.null(cs$pending_review_rows)) {
  pending <- as.integer(cs$pending_review_rows)
  if (!is.na(pending) && pending > 0) {
    add_issue("WARNING", "scoring_changelog", paste(pending, "scoring changelog row(s) are pending review."))
  }
}

if (!file.exists(paths$chlog)) add_issue("WARNING", "scoring_changelog", "Scoring changelog file is missing.")

issues <- if (length(issue)) {
  do.call(rbind, issue)
} else {
  data.frame(severity = character(), item = character(), message = character())
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (nrow(issues)) {
  "WARNING"
} else {
  "PASS"
}

prov <- list(
  workflow = "cancer_drug_target_prioritization",
  node = "final_cancer_target_prioritization_report",
  node_version = V,
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  status = status,
  scoring_policy = list(
    transparent_rule_based = TRUE,
    machine_learning_used_for_ranking = FALSE,
    llm_numbers_used_for_ranking = FALSE,
    open_targets_aggregate_score_used_in_final_score = FALSE,
    eligibility_gates_applied_before_ranking = TRUE,
    missing_data_policy = "Missing required data is not scorable; missing optional positive evidence contributes zero; missing safety data is conservative and flagged; weights are not reallocated."
  ),
  required_machine_readable_outputs = c(
    "outputs/target_scores.csv",
    "outputs/target_features.parquet",
    "outputs/literature_evidence.jsonl",
    "outputs/target_flags.csv",
    "outputs/data_provenance.json",
    "outputs/scoring_config.yaml",
    "outputs/report.html"
  ),
  scoring_changelog_summary = cs,
  literature_interpretation_summary = ls,
  issues = issues
)

jsonlite::write_json(
  prov,
  file.path(P, "data_provenance.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

cp(file.path(P, "data_provenance.json"), file.path(O, "data_provenance.json"))

addm(
  "Required machine-readable output",
  "Data provenance",
  file.path(P, "data_provenance.json"),
  file.path(O, "data_provenance.json"),
  TRUE,
  "Provenance and scoring policy."
)

manifest$present <- file.exists(manifest$final_path)
manifest$size_bytes <- ifelse(manifest$present, sapply(manifest$final_path, fs), NA)
manifest$modified <- ifelse(manifest$present, sapply(manifest$final_path, fm), "")

if (any(manifest$required & !manifest$present)) {
  add_issue("ERROR", "required_outputs", "One or more required outputs are missing.")
}

issues <- if (length(issue)) {
  do.call(rbind, issue)
} else {
  data.frame(severity = character(), item = character(), message = character())
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (nrow(issues)) {
  "WARNING"
} else {
  "PASS"
}

if (nrow(issues)) {
  write.csv(issues, file.path(P, "final_report_issues.csv"), row.names = FALSE, quote = TRUE)
} else if (file.exists(file.path(P, "final_report_issues.csv"))) {
  unlink(file.path(P, "final_report_issues.csv"))
}

summary <- data.frame(
  metric = c(
    "status",
    "targets_in_report",
    "targets_with_rank_or_score",
    "eligible_targets",
    "review_required_targets",
    "excluded_or_ineligible_targets",
    "required_outputs_missing",
    "warnings",
    "errors",
    "top_gene",
    "top_score",
    "scoring_changelog_pending_review_rows"
  ),
  value = c(
    status,
    nrow(final),
    sum(cl(final$Rank) != "" & cl(final$Rank) != "not_ranked"),
    sum(tolower(final$Eligibility) == "eligible"),
    sum(grepl("review", tolower(final$Eligibility))),
    sum(grepl("exclude|ineligible", tolower(final$Eligibility))),
    sum(manifest$required & !manifest$present),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR"),
    if (nrow(final)) final$Gene[1] else "",
    if (nrow(final)) final$`Total score`[1] else "",
    ifelse(is.na(pending), "", pending)
  )
)

wt(summary, file.path(P, "final_cancer_target_prioritization_report_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  file.path(P, "final_cancer_target_prioritization_report_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

mk <- function(sec) {
  d <- manifest[manifest$section == sec, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  d[, intersect(c("label", "final_path", "present", "size_bytes", "notes"), names(d)), drop = FALSE]
}

score_cols <- intersect(
  c(
    "Rank", "Gene", "Cancer", "Eligibility", "Total score", "Dependency /30",
    "Selectivity and safety /25", "Patient evidence /20", "Tractability /15",
    "Literature /10", "Confidence", "Suggested modality", "Patient coverage",
    "Common-essential flag", "Critical-tissue flag", "Main supporting evidence",
    "Main concern"
  ),
  names(final)
)

expl_cols <- intersect(
  c("Gene", "Short referenced explanation", "Recommended validation experiments"),
  names(final)
)

css <- paste0(
  "body{font-family:Arial,Helvetica,sans-serif;margin:28px;color:#1f2933;line-height:1.42}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin:12px 0 24px}",
  "th,td{border:1px solid #d1d5db;padding:6px 8px;vertical-align:top}",
  "th{background:#f3f4f6;text-align:left}",
  "code{background:#f3f4f6;padding:1px 4px;border-radius:3px}",
  ".badge{display:inline-block;padding:3px 8px;border-radius:4px;background:#fef3c7}"
)

html <- paste0(
  "<!doctype html><html><head><meta charset='utf-8'>",
  "<title>Cancer Target Prioritization Report</title><style>", css, "</style></head><body>",
  "<h1>Cancer Target Prioritization Report</h1>",
  "<p>Status: <span class='badge'><strong>", esc(status), "</strong></span></p>",
  "<p>Generated at ", esc(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  ". Node version: <code>", V, "</code>.</p>",

  "<h2>Summary</h2>", htmltab(summary, 50),
  "<h2>Required Machine-readable Outputs</h2>", htmltab(mk("Required machine-readable output"), 50),
  "<h2>Ranked Target Table</h2>", htmltab(final[, score_cols, drop = FALSE], 40),
  "<h2>Short Referenced Explanations</h2>", htmltab(final[, expl_cols, drop = FALSE], 40),

  "<h2>Target Cards and Plots</h2><ul>",
  "<li>", if (file.exists(paths$cards_idx)) link(paths$cards_idx, "Target-card index") else "Target-card index not available", "</li>",
  "<li>", if (file.exists(paths$plots)) link(paths$plots, "Plot report") else "Plot report not available", "</li>",
  "<li>", if (file.exists("outputs/scoring_changelog_report.html")) link("outputs/scoring_changelog_report.html", "Scoring changelog report") else "Scoring changelog report not available", "</li>",
  "</ul>",

  "<h2>Scoring Changelog</h2>", htmltab(rd(paths$chsum), 30), htmltab(rd(paths$chlog), 30),
  "<h2>Eligibility Summary</h2>", htmltab(rd(paths$elig), 30),
  "<h2>Confidence Summary</h2>", htmltab(rd(paths$conf), 30),
  "<h2>Benchmark Summary</h2>", htmltab(rd(paths$bench), 30),
  "<h2>Supporting Outputs</h2>", htmltab(manifest[manifest$section != "Required machine-readable output", , drop = FALSE], 100),
  "<h2>Issues</h2>", if (nrow(issues)) htmltab(issues, 100) else "<p>No final-report issues detected.</p>",

  "<h2>Scoring Policy</h2><ul>",
  "<li>Ranking is deterministic and rule-based.</li>",
  "<li>No machine learning is used for ranking.</li>",
  "<li>No LLM-generated numeric value enters the ranking.</li>",
  "<li>Open Targets aggregate association scores are not directly added to the final score.</li>",
  "<li>Eligibility and safety gates are applied before normal ranking.</li>",
  "<li>Missing required data is visible and not reweighted into remaining buckets.</li>",
  "</ul></body></html>"
)

writeLines(html, file.path(O, "report.html"))
writeLines(html, file.path(O, "index.html"))

addm(
  "Required machine-readable output",
  "HTML report",
  file.path(O, "report.html"),
  file.path(O, "report.html"),
  TRUE,
  "Browsable final report."
)

addm(
  "Required machine-readable output",
  "HTML index",
  file.path(O, "index.html"),
  file.path(O, "index.html"),
  TRUE,
  "Report alias."
)

manifest$present <- file.exists(manifest$final_path)
manifest$size_bytes <- ifelse(manifest$present, sapply(manifest$final_path, fs), NA)
manifest$modified <- ifelse(manifest$present, sapply(manifest$final_path, fm), "")

wt(manifest, file.path(P, "final_report_output_manifest.tsv"))
wt(manifest, file.path(O, "output_manifest.tsv"))

message("Final cancer target prioritization report written to: outputs/report.html")
message("Status: ", status)
message("Targets in report: ", nrow(final))
message("Tracked outputs: ", nrow(manifest))
message("Required outputs missing: ", sum(manifest$required & !manifest$present))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/, src/, and outputs/.")

if (status == "FAIL") {
  stop("Final cancer target prioritization report failed. See data/processed/final_report_issues.csv", call. = FALSE)
}