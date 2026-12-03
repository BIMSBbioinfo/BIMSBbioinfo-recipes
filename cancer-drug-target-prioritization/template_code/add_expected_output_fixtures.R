#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "add_expected_output_fixtures_v3.1"

tests_dir <- "tests"
expected_dir <- "tests/expected"
processed_dir <- "data/processed"
outputs_dir <- "outputs"
src_dir <- "src/reporting"

for (d in c(tests_dir, expected_dir, processed_dir, outputs_dir, src_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cl <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  gsub("^\\./", "", gsub("\\\\", "/", x))
}

yn <- function(x) tolower(as.character(x)) %in% c("true", "t", "yes", "y", "1")
md5 <- function(path) if (file.exists(path)) unname(tools::md5sum(path)) else ""
fsize <- function(path) if (file.exists(path)) as.numeric(file.info(path)$size) else NA_real_
fmt_time <- function(path) if (file.exists(path)) format(file.info(path)$mtime, "%Y-%m-%d %H:%M:%S") else ""

rd <- function(path) {
  if (!file.exists(path)) return(data.frame())
  read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
             stringsAsFactors = FALSE, quote = "", comment.char = "")
}

wt <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

esc <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}

html_table <- function(x, n = 200) {
  if (!nrow(x) || !ncol(x)) return("<p>No rows available.</p>")
  x <- x[seq_len(min(nrow(x), n)), , drop = FALSE]
  h <- paste0("<tr>", paste0("<th>", esc(names(x)), "</th>", collapse = ""), "</tr>")
  b <- apply(x, 1, function(r) paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>"))
  paste0("<table>", h, paste(b, collapse = "\n"), "</table>")
}

fallback <- data.frame(
  section = c(rep("Required machine-readable output", 7), rep("Final report audit", 3), rep("Scoring audit", 5), "Testing"),
  label = c(
    "Ranked target table", "Target features Parquet", "Literature evidence JSONL",
    "Target flags", "Data provenance", "Scoring configuration", "HTML report",
    "Output manifest", "Final report processed manifest", "Final report summary",
    "Scoring changelog", "Scoring fingerprint history", "Scoring rule fingerprint",
    "Scoring changelog summary", "Scoring changelog issues",
    "Workflow validation test results"
  ),
  current_path = c(
    "outputs/target_scores.csv", "outputs/target_features.parquet",
    "outputs/literature_evidence.jsonl", "outputs/target_flags.csv",
    "outputs/data_provenance.json", "outputs/scoring_config.yaml",
    "outputs/report.html", "outputs/output_manifest.tsv",
    "data/processed/final_report_output_manifest.tsv",
    "data/processed/final_cancer_target_prioritization_report_summary.tsv",
    "outputs/scoring_changelog.tsv", "outputs/scoring_fingerprint_history.tsv",
    "outputs/scoring_rule_fingerprint.tsv", "outputs/scoring_changelog_summary.tsv",
    "outputs/scoring_changelog_issues.tsv", "tests/test_results.tsv"
  ),
  required = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
               FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  notes = c(
    "Required final ranked score table.",
    "Required feature table for machine-readable reconstruction.",
    "Required PMID-level literature evidence file.",
    "Required target flag table.",
    "Required provenance record.",
    "Required scoring configuration snapshot.",
    "Required browsable report.",
    "Final report output manifest.",
    "Processed final report manifest.",
    "Processed final report summary.",
    "Reviewed or pending scoring-rule changelog.",
    "Scoring fingerprint history.",
    "Current scoring-rule fingerprint.",
    "Scoring changelog audit summary.",
    "Scoring changelog audit issues.",
    "Validation results, if the validation node has already run."
  ),
  stringsAsFactors = FALSE
)

manifest <- rd(file.path(outputs_dir, "output_manifest.tsv"))

if (nrow(manifest) && "final_path" %in% names(manifest)) {
  specs <- data.frame(
    section = if ("section" %in% names(manifest)) manifest$section else "Final report output",
    label = if ("label" %in% names(manifest)) manifest$label else basename(manifest$final_path),
    current_path = cl(manifest$final_path),
    required = if ("required" %in% names(manifest)) yn(manifest$required) else FALSE,
    notes = if ("notes" %in% names(manifest)) manifest$notes else "",
    stringsAsFactors = FALSE
  )
  specs <- rbind(specs, fallback)
} else {
  specs <- fallback
}

specs$current_path <- cl(specs$current_path)
specs <- specs[!duplicated(specs$current_path), , drop = FALSE]

rows <- list()

for (i in seq_len(nrow(specs))) {
  cur <- specs$current_path[i]
  fix <- cl(file.path(expected_dir, cur))
  req <- isTRUE(specs$required[i])
  cur_exists <- file.exists(cur)
  fix_before <- file.exists(fix)
  old_md5 <- md5(fix)

  status <- "PASS"
  action <- "none"
  issue <- ""

  if (!cur_exists && req) {
    status <- "FAIL"
    issue <- "Required current output is missing."
  } else if (!cur_exists) {
    status <- "SKIP"
    issue <- "Optional current output is missing."
  } else {
    dir.create(dirname(fix), recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(cur, fix, overwrite = TRUE)

    if (!ok) {
      status <- "FAIL"
      issue <- "Could not write expected fixture."
    } else if (!fix_before) {
      status <- "BASELINE_CREATED"
      action <- "created_fixture"
      issue <- "Expected fixture created from current output."
    } else if (!identical(md5(cur), old_md5)) {
      status <- "BASELINE_RESET"
      action <- "reset_fixture"
      issue <- "Expected fixture reset from current output."
    }
  }

  rows[[length(rows) + 1]] <- data.frame(
    section = specs$section[i],
    label = specs$label[i],
    current_path = cur,
    fixture_path = fix,
    required = req,
    current_exists = cur_exists,
    fixture_exists = file.exists(fix),
    current_size_bytes = fsize(cur),
    fixture_size_bytes = fsize(fix),
    current_md5 = md5(cur),
    fixture_md5 = md5(fix),
    current_modified = fmt_time(cur),
    fixture_modified = fmt_time(fix),
    status = status,
    action = action,
    issue = issue,
    notes = specs$notes[i],
    stringsAsFactors = FALSE
  )
}

audit <- do.call(rbind, rows)

status <- if (any(audit$status == "FAIL")) {
  "FAIL"
} else if (any(audit$status %in% c("BASELINE_CREATED", "BASELINE_RESET", "SKIP"))) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "status", "node_version", "expected_dir", "tracked_outputs",
    "required_current_missing", "fixtures_created", "fixtures_reset",
    "optional_missing", "baseline_policy"
  ),
  value = c(
    status, node_version, expected_dir, nrow(audit),
    sum(audit$status == "FAIL"),
    sum(audit$status == "BASELINE_CREATED"),
    sum(audit$status == "BASELINE_RESET"),
    sum(audit$status == "SKIP"),
    "development_reset_current_outputs"
  ),
  stringsAsFactors = FALSE
)

for (path in c(
  file.path(expected_dir, "expected_output_fixture_audit.tsv"),
  file.path(tests_dir, "expected_output_fixture_audit.tsv"),
  file.path(processed_dir, "expected_output_fixture_audit.tsv"),
  file.path(outputs_dir, "expected_output_fixture_audit.tsv")
)) {
  wt(audit, path)
}

for (path in c(
  file.path(expected_dir, "expected_output_fixtures_summary.tsv"),
  file.path(tests_dir, "expected_output_fixtures_summary.tsv"),
  file.path(processed_dir, "expected_output_fixtures_summary.tsv"),
  file.path(outputs_dir, "expected_output_fixtures_summary.tsv")
)) {
  wt(summary, path)
}

jsonlite::write_json(
  list(
    status = status,
    node_version = node_version,
    expected_dir = expected_dir,
    tracked_outputs = nrow(audit),
    required_current_missing = sum(audit$status == "FAIL"),
    fixtures_created = sum(audit$status == "BASELINE_CREATED"),
    fixtures_reset = sum(audit$status == "BASELINE_RESET"),
    optional_missing = sum(audit$status == "SKIP"),
    baseline_policy = "development_reset_current_outputs"
  ),
  file.path(processed_dir, "expected_output_fixtures_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

jsonlite::write_json(
  list(
    status = status,
    node_version = node_version,
    expected_dir = expected_dir,
    tracked_outputs = nrow(audit),
    audit = audit
  ),
  file.path(expected_dir, "expected_output_manifest.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

writeLines(
  paste0(
    "# Expected-output fixtures\n\n",
    "This directory stores frozen expected outputs for regression testing.\n\n",
    "This development fixture node resets existing fixtures from the current workflow outputs when it runs. ",
    "Use it only after reviewing and accepting intentional output changes.\n\n",
    "Current audit status: ", status, "\n",
    "Tracked outputs: ", nrow(audit), "\n",
    "Fixtures created: ", sum(audit$status == "BASELINE_CREATED"), "\n",
    "Fixtures reset: ", sum(audit$status == "BASELINE_RESET"), "\n",
    "Optional outputs missing: ", sum(audit$status == "SKIP"), "\n"
  ),
  file.path(expected_dir, "README.md")
)

html <- paste0(
  "<!doctype html><html><head><meta charset=\"utf-8\"><title>Expected-output fixtures</title>",
  "<style>body{font-family:Arial,sans-serif;margin:28px;color:#1f2933;line-height:1.42}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin:12px 0 24px}",
  "th,td{border:1px solid #d1d5db;padding:6px 8px;vertical-align:top}",
  "th{background:#f3f4f6;text-align:left}</style></head><body>",
  "<h1>Expected-output fixtures</h1><p>Status: <strong>", esc(status), "</strong></p>",
  "<h2>Summary</h2>", html_table(summary, 50),
  "<h2>Fixture Audit</h2>", html_table(audit, 250),
  "</body></html>"
)

writeLines(html, file.path(outputs_dir, "expected_output_fixtures_report.html"))

message("Expected-output fixture audit complete.")
message("Status: ", status)
message("Tracked outputs: ", nrow(audit))
message("Expected fixture directory: ", expected_dir)
message("Required current outputs missing: ", sum(audit$status == "FAIL"))
message("Fixtures created: ", sum(audit$status == "BASELINE_CREATED"))
message("Fixtures reset: ", sum(audit$status == "BASELINE_RESET"))
message("Optional outputs missing: ", sum(audit$status == "SKIP"))
message("Outputs written to tests/, tests/expected/, data/processed/, and outputs/.")

if (status == "FAIL") {
  stop("Expected-output fixture audit failed. See tests/expected_output_fixture_audit.tsv", call. = FALSE)
}