#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
config_dir <- "config"
src_dir <- "src/scoring"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

node_version <- "add_scoring_changelog_v2.0"
audit_rule_version <- "scoring_changelog_audit_v2.0"

clean <- function(x, default = "") {
  if (is.null(x) || length(x) == 0) return(default)
  x <- as.character(x[1])
  if (is.na(x)) return(default)
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  x <- trimws(x)
  if (x == "") default else x
}

clean_vec <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub(" +", " ", x)
  trimws(x)
}

html_escape <- function(x) {
  x <- clean_vec(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

read_input_value <- function(key, default) {
  input_path <- "input.json"

  if (!file.exists(input_path)) {
    return(default)
  }

  inputs <- tryCatch(
    jsonlite::fromJSON(input_path, simplifyVector = FALSE),
    error = function(e) NULL
  )

  if (is.null(inputs) || is.null(inputs[[key]])) {
    return(default)
  }

  value <- inputs[[key]]

  if (is.list(value)) {
    for (nested_key in c("value", "path", "input", "default")) {
      if (!is.null(value[[nested_key]])) {
        return(clean(value[[nested_key]], default))
      }
    }
    return(default)
  }

  clean(value, default)
}

read_tsv <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.table(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fill = TRUE
  )
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

md5_or_missing <- function(path) {
  if (!file.exists(path)) {
    return("MISSING")
  }

  unname(tools::md5sum(path))
}

md5_text <- function(text_value) {
  tmp <- tempfile(pattern = "scoring_fingerprint_", fileext = ".txt")
  writeLines(text_value, tmp, useBytes = TRUE)
  value <- unname(tools::md5sum(tmp))
  unlink(tmp)
  value
}

row_count <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  max(length(readLines(path, warn = FALSE)) - 1L, 0L)
}

paste_nonempty <- function(x) {
  x <- unique(clean_vec(x))
  x <- x[x != ""]
  if (length(x) == 0) "none" else paste(x, collapse = ";")
}

changelog_path <- read_input_value("SCORING_CHANGELOG", file.path(config_dir, "scoring_changelog.tsv"))
fingerprint_history_path <- file.path(config_dir, "scoring_fingerprint_history.tsv")

required_changelog_cols <- c(
  "change_id",
  "change_date",
  "scoring_config_version",
  "scoring_rule_version",
  "changed_by",
  "change_type",
  "affected_component",
  "previous_value",
  "new_value",
  "reason",
  "expected_output_update_required",
  "review_status"
)

empty_changelog <- function() {
  as.data.frame(
    setNames(
      replicate(length(required_changelog_cols), character(0), simplify = FALSE),
      required_changelog_cols
    ),
    stringsAsFactors = FALSE
  )
}

initial_changelog_row <- function() {
  data.frame(
    change_id = "initial-baseline",
    change_date = as.character(Sys.Date()),
    scoring_config_version = "v1.0",
    scoring_rule_version = "scoring_rules_v1.0",
    changed_by = "workflow",
    change_type = "initial_baseline",
    affected_component = "all",
    previous_value = "NA",
    new_value = "initial deterministic scoring baseline",
    reason = "Initial reproducibility baseline for deterministic target prioritization.",
    expected_output_update_required = "yes",
    review_status = "accepted",
    stringsAsFactors = FALSE
  )
}

normalize_changelog <- function(changelog) {
  if (nrow(changelog) == 0 && ncol(changelog) == 0) {
    changelog <- empty_changelog()
  }

  for (col in required_changelog_cols) {
    if (!col %in% colnames(changelog)) {
      changelog[[col]] <- ""
    }
  }

  changelog <- changelog[, required_changelog_cols, drop = FALSE]

  for (col in colnames(changelog)) {
    changelog[[col]] <- clean_vec(changelog[[col]])
  }

  if (nrow(changelog) == 0) {
    changelog <- initial_changelog_row()
  }

  changelog
}

required_history_cols <- c(
  "fingerprint_id",
  "created_at",
  "scoring_fingerprint",
  "changelog_change_id",
  "status"
)

normalize_history <- function(history) {
  if (nrow(history) == 0 && ncol(history) == 0) {
    history <- as.data.frame(
      setNames(
        replicate(length(required_history_cols), character(0), simplify = FALSE),
        required_history_cols
      ),
      stringsAsFactors = FALSE
    )
  }

  for (col in required_history_cols) {
    if (!col %in% colnames(history)) {
      history[[col]] <- ""
    }
  }

  history <- history[, required_history_cols, drop = FALSE]

  for (col in colnames(history)) {
    history[[col]] <- clean_vec(history[[col]])
  }

  history
}

fingerprint_sources <- data.frame(
  component = c(
    "scoring_config",
    "mechanism_rules",
    "eligibility_gate_results",
    "target_flags",
    "score_formula",
    "bucket_scorability",
    "target_score_components",
    "deterministic_target_scores",
    "confidence_assessed_scores",
    "final_ranked_scores"
  ),
  path = c(
    file.path(config_dir, "scoring_config.yaml"),
    file.path(config_dir, "mechanism_rules.tsv"),
    file.path(processed_dir, "eligibility_gate_results.tsv"),
    file.path(processed_dir, "target_flags.csv"),
    file.path(processed_dir, "score_formula.tsv"),
    file.path(processed_dir, "bucket_scorability.tsv"),
    file.path(processed_dir, "target_score_components.tsv"),
    file.path(processed_dir, "deterministic_target_scores.tsv"),
    file.path(processed_dir, "confidence_assessed_target_scores.tsv"),
    file.path(processed_dir, "final_ranked_target_scores.tsv")
  ),
  required = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE
)

fingerprint_rows <- data.frame(
  component = fingerprint_sources$component,
  path = fingerprint_sources$path,
  required = fingerprint_sources$required,
  exists = file.exists(fingerprint_sources$path),
  row_count = vapply(fingerprint_sources$path, row_count, integer(1)),
  md5 = vapply(fingerprint_sources$path, md5_or_missing, character(1)),
  stringsAsFactors = FALSE
)

fingerprint_text <- paste(
  paste(
    fingerprint_rows$component,
    fingerprint_rows$path,
    fingerprint_rows$md5,
    sep = "\t"
  ),
  collapse = "\n"
)

combined_fingerprint <- md5_text(fingerprint_text)

changelog <- normalize_changelog(read_tsv(changelog_path))
history <- normalize_history(read_tsv(fingerprint_history_path))

issues <- data.frame(
  severity = character(),
  item = character(),
  issue = character(),
  action = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, item, issue, action) {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      item = item,
      issue = issue,
      action = action,
      stringsAsFactors = FALSE
    )
  )
}

missing_required_sources <- fingerprint_rows[
  fingerprint_rows$required & !fingerprint_rows$exists,
  ,
  drop = FALSE
]

if (nrow(missing_required_sources) > 0) {
  for (i in seq_len(nrow(missing_required_sources))) {
    add_issue(
      "ERROR",
      missing_required_sources$component[i],
      paste0("Required scoring fingerprint source is missing: ", missing_required_sources$path[i]),
      "Run upstream scoring and confidence nodes before the changelog audit."
    )
  }
}

if (any(duplicated(changelog$change_id))) {
  add_issue(
    "WARNING",
    "scoring_changelog",
    "Duplicate change_id values were found in the scoring changelog.",
    "Use unique change_id values."
  )
}

invalid_review_status <- changelog[
  !tolower(changelog$review_status) %in% c("accepted", "pending_review", "rejected"),
  ,
  drop = FALSE
]

if (nrow(invalid_review_status) > 0) {
  add_issue(
    "WARNING",
    "scoring_changelog",
    paste0(nrow(invalid_review_status), " changelog row(s) have invalid review_status values."),
    "Use accepted, pending_review, or rejected."
  )
}

history_changed <- FALSE
changelog_changed <- FALSE
fingerprint_status <- "PASS"
fingerprint_issue <- ""

if (nrow(history) == 0) {
  history <- rbind(
    history,
    data.frame(
      fingerprint_id = "initial-baseline",
      created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      scoring_fingerprint = combined_fingerprint,
      changelog_change_id = "initial-baseline",
      status = "accepted",
      stringsAsFactors = FALSE
    )
  )

  history_changed <- TRUE
  fingerprint_status <- "BASELINE_CREATED"
  fingerprint_issue <- "Scoring fingerprint history did not exist and was initialized."
  add_issue(
    "INFO",
    "scoring_fingerprint",
    fingerprint_issue,
    "Initial accepted fingerprint was recorded."
  )
} else {
  current_matches <- history$scoring_fingerprint == combined_fingerprint

  if (!any(current_matches)) {
    latest_accepted <- history[tolower(history$status) == "accepted", , drop = FALSE]

    previous_fingerprint <- if (nrow(latest_accepted) > 0) {
      latest_accepted$scoring_fingerprint[nrow(latest_accepted)]
    } else {
      history$scoring_fingerprint[nrow(history)]
    }

    change_id <- paste0("pending-scoring-change-", format(Sys.time(), "%Y%m%d%H%M%S"))

    changelog <- rbind(
      changelog,
      data.frame(
        change_id = change_id,
        change_date = as.character(Sys.Date()),
        scoring_config_version = "review_required",
        scoring_rule_version = "review_required",
        changed_by = "workflow",
        change_type = "detected_scoring_fingerprint_change",
        affected_component = "scoring_config_or_formula_or_gates_or_scores",
        previous_value = previous_fingerprint,
        new_value = combined_fingerprint,
        reason = "The scoring-rule fingerprint changed relative to the latest recorded accepted fingerprint. Review and document whether the change is intended.",
        expected_output_update_required = "yes",
        review_status = "pending_review",
        stringsAsFactors = FALSE
      )
    )

    history <- rbind(
      history,
      data.frame(
        fingerprint_id = change_id,
        created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        scoring_fingerprint = combined_fingerprint,
        changelog_change_id = change_id,
        status = "pending_review",
        stringsAsFactors = FALSE
      )
    )

    changelog_changed <- TRUE
    history_changed <- TRUE
    fingerprint_status <- "WARNING"
    fingerprint_issue <- "Current scoring fingerprint differs from recorded accepted fingerprints."

    add_issue(
      "WARNING",
      "scoring_fingerprint",
      fingerprint_issue,
      paste0("A pending changelog row was added: ", change_id)
    )
  } else {
    matched_history <- history[current_matches, , drop = FALSE]

    if (any(tolower(matched_history$status) == "accepted")) {
      fingerprint_status <- "PASS"
      fingerprint_issue <- ""
    } else {
      fingerprint_status <- "WARNING"
      fingerprint_issue <- "Current scoring fingerprint is recorded but still pending review."
      add_issue(
        "WARNING",
        "scoring_fingerprint",
        fingerprint_issue,
        "Mark the matching changelog/history row accepted after review, or keep it pending if expected outputs are not yet frozen."
      )
    }
  }
}

pending_rows <- changelog[tolower(changelog$review_status) == "pending_review", , drop = FALSE]

if (nrow(pending_rows) > 0) {
  add_issue(
    "WARNING",
    "scoring_changelog",
    paste0(nrow(pending_rows), " changelog row(s) are pending review."),
    "Review scoring changes and update review_status when accepted or rejected."
  )
}

if (nrow(issues) == 0) {
  issues <- data.frame(
    severity = "INFO",
    item = "scoring_changelog",
    issue = "No scoring changelog issues detected.",
    action = "No action required.",
    stringsAsFactors = FALSE
  )
}

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "audit_rule_version",
    "changelog_path",
    "fingerprint_history_path",
    "changelog_rows",
    "pending_review_rows",
    "scoring_fingerprint",
    "fingerprint_status",
    "fingerprint_sources",
    "missing_required_sources",
    "issue_count",
    "warning_count",
    "error_count"
  ),
  value = c(
    status,
    node_version,
    audit_rule_version,
    changelog_path,
    fingerprint_history_path,
    nrow(changelog),
    nrow(pending_rows),
    combined_fingerprint,
    fingerprint_status,
    nrow(fingerprint_rows),
    nrow(missing_required_sources),
    nrow(issues),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

summary_list <- list(
  status = status,
  node_version = node_version,
  audit_rule_version = audit_rule_version,
  changelog_path = changelog_path,
  fingerprint_history_path = fingerprint_history_path,
  changelog_rows = nrow(changelog),
  pending_review_rows = nrow(pending_rows),
  scoring_fingerprint = combined_fingerprint,
  fingerprint_status = fingerprint_status,
  fingerprint_issue = fingerprint_issue,
  fingerprint_sources = nrow(fingerprint_rows),
  missing_required_sources = nrow(missing_required_sources),
  issue_count = nrow(issues),
  warning_count = sum(issues$severity == "WARNING"),
  error_count = sum(issues$severity == "ERROR"),
  changelog_changed = changelog_changed,
  history_changed = history_changed,
  outputs = list(
    changelog = changelog_path,
    changelog_copy = file.path(outputs_dir, "scoring_changelog.tsv"),
    fingerprint_history = fingerprint_history_path,
    fingerprint_history_copy = file.path(outputs_dir, "scoring_fingerprint_history.tsv"),
    scoring_rule_fingerprint = file.path(processed_dir, "scoring_rule_fingerprint.tsv"),
    issues = file.path(processed_dir, "scoring_changelog_issues.tsv"),
    summary_tsv = file.path(processed_dir, "scoring_changelog_summary.tsv"),
    summary_json = file.path(processed_dir, "scoring_changelog_summary.json"),
    report = file.path(outputs_dir, "scoring_changelog_report.html")
  )
)

write_tsv(changelog, changelog_path)
write_tsv(changelog, file.path(outputs_dir, "scoring_changelog.tsv"))
write_tsv(history, fingerprint_history_path)
write_tsv(history, file.path(outputs_dir, "scoring_fingerprint_history.tsv"))
write_tsv(fingerprint_rows, file.path(processed_dir, "scoring_rule_fingerprint.tsv"))
write_tsv(issues, file.path(processed_dir, "scoring_changelog_issues.tsv"))
write_tsv(summary, file.path(processed_dir, "scoring_changelog_summary.tsv"))

jsonlite::write_json(
  summary_list,
  path = file.path(processed_dir, "scoring_changelog_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null"
)

adapter_notes <- c(
  "# Add Scoring Changelog",
  "",
  "This node records and audits scoring-rule fingerprints for deterministic target prioritization.",
  "",
  "It writes persistent files only under config/, data/processed/, src/, and outputs/.",
  "",
  "The fingerprint is based on scoring configuration, mechanism rules, eligibility gates, score formulas, bucket scorability, target score components, deterministic scores, confidence-assessed scores, and final ranked scores.",
  "",
  "A changed fingerprint is not accepted automatically. The node adds a pending changelog entry so scoring changes remain traceable before expected-output fixtures are updated."
)

writeLines(adapter_notes, con = file.path(src_dir, "add_scoring_changelog_adapter_notes.md"))

changelog_rows_html <- if (nrow(changelog) == 0) {
  "<tr><td colspan=\"7\">No changelog rows.</td></tr>"
} else {
  paste(
    apply(changelog, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["change_id"]]), "</td>",
        "<td>", html_escape(row[["change_date"]]), "</td>",
        "<td>", html_escape(row[["change_type"]]), "</td>",
        "<td>", html_escape(row[["affected_component"]]), "</td>",
        "<td>", html_escape(row[["expected_output_update_required"]]), "</td>",
        "<td>", html_escape(row[["review_status"]]), "</td>",
        "<td>", html_escape(row[["reason"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

fingerprint_rows_html <- paste(
  apply(fingerprint_rows, 1, function(row) {
    paste0(
      "<tr>",
      "<td>", html_escape(row[["component"]]), "</td>",
      "<td><code>", html_escape(row[["path"]]), "</code></td>",
      "<td>", html_escape(row[["required"]]), "</td>",
      "<td>", html_escape(row[["exists"]]), "</td>",
      "<td>", html_escape(row[["row_count"]]), "</td>",
      "<td><code>", html_escape(row[["md5"]]), "</code></td>",
      "</tr>"
    )
  }),
  collapse = "\n"
)

issue_rows_html <- paste(
  apply(issues, 1, function(row) {
    paste0(
      "<tr>",
      "<td>", html_escape(row[["severity"]]), "</td>",
      "<td>", html_escape(row[["item"]]), "</td>",
      "<td>", html_escape(row[["issue"]]), "</td>",
      "<td>", html_escape(row[["action"]]), "</td>",
      "</tr>"
    )
  }),
  collapse = "\n"
)

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Scoring changelog</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;line-height:1.4}",
  "table{border-collapse:collapse;width:100%;font-size:12px;margin-bottom:24px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top}",
  "th{background:#f2f2f2}",
  "code{background:#f6f6f6;padding:2px 4px}",
  "</style></head><body>\n",
  "<h1>Scoring changelog</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Current scoring fingerprint: <code>", html_escape(combined_fingerprint), "</code></p>\n",
  "<ul>\n",
  "<li>Changelog path: <code>", html_escape(changelog_path), "</code></li>\n",
  "<li>Fingerprint history path: <code>", html_escape(fingerprint_history_path), "</code></li>\n",
  "<li>Changelog rows: <code>", nrow(changelog), "</code></li>\n",
  "<li>Pending review rows: <code>", nrow(pending_rows), "</code></li>\n",
  "<li>Fingerprint status: <code>", html_escape(fingerprint_status), "</code></li>\n",
  "</ul>\n",
  "<h2>Changelog</h2>\n",
  "<table>\n",
  "<tr><th>Change ID</th><th>Date</th><th>Type</th><th>Component</th><th>Expected outputs update?</th><th>Review status</th><th>Reason</th></tr>\n",
  changelog_rows_html,
  "\n</table>\n",
  "<h2>Fingerprint Sources</h2>\n",
  "<table>\n",
  "<tr><th>Component</th><th>Path</th><th>Required</th><th>Exists</th><th>Rows</th><th>MD5</th></tr>\n",
  fingerprint_rows_html,
  "\n</table>\n",
  "<h2>Issues</h2>\n",
  "<table>\n",
  "<tr><th>Severity</th><th>Item</th><th>Issue</th><th>Action</th></tr>\n",
  issue_rows_html,
  "\n</table>\n",
  "</body></html>\n"
)

writeLines(html, con = file.path(outputs_dir, "scoring_changelog_report.html"))

message("Scoring changelog audit complete.")
message("Status: ", status)
message("Changelog rows: ", nrow(changelog))
message("Pending review rows: ", nrow(pending_rows))
message("Scoring fingerprint: ", combined_fingerprint)
message("Outputs written to config/, data/processed/, src/, and outputs/.")

if (status == "FAIL") {
  stop("Scoring changelog audit failed. See data/processed/scoring_changelog_issues.tsv", call. = FALSE)
}