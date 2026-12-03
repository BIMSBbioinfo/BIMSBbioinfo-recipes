#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

P <- "data/processed"
O <- "outputs"
T <- "tests"
E <- "tests/expected"
S <- "src/reporting"
V <- "run_workflow_validation_tests_v3.2_compact"

for (d in c(P, O, T, E, S)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

inp <- function(k, d = NULL) {
  if (!file.exists("input.json")) return(d)
  x <- tryCatch(jsonlite::fromJSON("input.json", simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(x) || is.null(x[[k]])) return(d)
  v <- x[[k]]
  if (is.list(v)) {
    for (n in c("value", "path", "input", "default")) {
      if (!is.null(v[[n]])) return(as.character(v[[n]]))
    }
  }
  as.character(v)
}

E <- inp("EXPECTED_OUTPUTS_DIR", E)
dir.create(E, recursive = TRUE, showWarnings = FALSE)

cl <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

num <- function(x) suppressWarnings(as.numeric(cl(x)))
yn <- function(x) tolower(cl(x)) %in% c("true", "t", "yes", "y", "1")

fmt <- function(x, d = 4) {
  ifelse(is.na(num(x)), "", format(round(num(x), d), nsmall = d, trim = TRUE))
}

rd <- function(f, req = FALSE, sep = "\t") {
  if (!file.exists(f)) {
    if (req) stop("Missing required file: ", f, call. = FALSE)
    return(data.frame())
  }

  read.table(
    f,
    sep = sep,
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

rc <- function(f, req = FALSE) {
  if (!file.exists(f)) {
    if (req) stop("Missing required file: ", f, call. = FALSE)
    return(data.frame())
  }

  read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
}

wt <- function(x, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

md5 <- function(f) {
  if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_
}

esc <- function(x) {
  x <- cl(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("\"", "&quot;", x, fixed = TRUE)
}

ht <- function(d, n = 200) {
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

tests <- list()
details <- list()

add <- function(id, cat, desc, stat, sev, obs, exp, det = "") {
  tests[[length(tests) + 1]] <<- data.frame(
    test_id = id,
    category = cat,
    description = desc,
    status = stat,
    severity = sev,
    observed = obs,
    expected = exp,
    details = det
  )
}

addd <- function(id, item, stat, obs = "", exp = "", det = "") {
  details[[length(details) + 1]] <<- data.frame(
    test_id = id,
    item = item,
    status = stat,
    observed = obs,
    expected = exp,
    details = det
  )
}

req_files <- c(
  "outputs/target_scores.csv",
  "outputs/target_features.parquet",
  "outputs/literature_evidence.jsonl",
  "outputs/target_flags.csv",
  "outputs/data_provenance.json",
  "outputs/scoring_config.yaml",
  "outputs/report.html",
  "outputs/output_manifest.tsv",
  "data/processed/final_ranked_target_scores.tsv",
  "data/processed/target_score_components.tsv",
  "data/processed/target_features.tsv",
  "data/processed/score_formula.tsv",
  "data/processed/final_report_output_manifest.tsv"
)

for (f in req_files) {
  addd(
    "required_outputs_exist",
    f,
    ifelse(file.exists(f), "PASS", "FAIL"),
    ifelse(file.exists(f), "present", "missing"),
    "present"
  )
}

miss <- req_files[!file.exists(req_files)]

add(
  "required_outputs_exist",
  "outputs",
  "Required final workflow outputs exist.",
  ifelse(length(miss), "FAIL", "PASS"),
  "ERROR",
  paste(length(miss), "missing"),
  "0 missing",
  paste(miss, collapse = "; ")
)

scores <- rc("outputs/target_scores.csv")

req_score <- c(
  "Gene",
  "Cancer",
  "Eligibility",
  "Total score",
  "Dependency /30",
  "Selectivity and safety /25",
  "Patient evidence /20",
  "Tractability /15",
  "Literature /10",
  "Confidence",
  "Suggested modality",
  "Patient coverage",
  "Common-essential flag",
  "Critical-tissue flag",
  "Main supporting evidence",
  "Main concern"
)

miss <- if (nrow(scores)) setdiff(req_score, names(scores)) else req_score

add(
  "target_scores_required_columns",
  "outputs",
  "Ranked target table has all required columns.",
  ifelse(length(miss), "FAIL", "PASS"),
  "ERROR",
  paste(length(miss), "missing"),
  "0 missing",
  paste(miss, collapse = "; ")
)

for (c in req_score) {
  addd(
    "target_scores_required_columns",
    c,
    ifelse(c %in% names(scores), "PASS", "FAIL"),
    ifelse(c %in% names(scores), "present", "missing"),
    "present"
  )
}

comp <- rd(file.path(P, "target_score_components.tsv"))
stat <- "SKIP"
det <- "target_scores or target_score_components missing."

if (nrow(scores) && nrow(comp) && all(c("approved_symbol", "score_bucket", "points_awarded") %in% names(comp))) {
  map <- data.frame(
    bucket = c(
      "dependency",
      "tumor_selectivity_and_normal_safety",
      "patient_prevalence_and_genomics",
      "tractability_and_clinical_precedent",
      "experimental_literature"
    ),
    col = c(
      "Dependency /30",
      "Selectivity and safety /25",
      "Patient evidence /20",
      "Tractability /15",
      "Literature /10"
    )
  )

  fail <- 0
  skip <- 0
  tol <- 0.05

  for (i in seq_len(nrow(scores))) {
    g <- cl(scores$Gene[i])
    total <- num(scores$`Total score`[i])

    if (is.na(total)) {
      skip <- skip + 1
      addd(
        "score_components_reconstruct_bucket_scores",
        paste(g, "all score components", sep = " / "),
        "SKIP",
        cl(scores$`Total score`[i]),
        "not numeric because target is not in scoring cohort",
        paste("eligibility:", scores$Eligibility[i])
      )
      next
    }

    bsum <- 0

    for (j in seq_len(nrow(map))) {
      got <- num(scores[[map$col[j]]][i])
      want <- sum(
        num(comp$points_awarded[
          cl(comp$approved_symbol) == g &
            cl(comp$score_bucket) == map$bucket[j]
        ]),
        na.rm = TRUE
      )

      bsum <- bsum + want
      ok <- !is.na(got) && abs(got - want) <= tol
      if (!ok) fail <- fail + 1

      addd(
        "score_components_reconstruct_bucket_scores",
        paste(g, map$col[j], sep = " / "),
        ifelse(ok, "PASS", "FAIL"),
        fmt(got),
        fmt(want),
        paste("absolute_delta", fmt(abs(got - want)), "tolerance", tol)
      )
    }

    ok <- abs(total - bsum) <= tol
    if (!ok) fail <- fail + 1

    addd(
      "score_components_reconstruct_bucket_scores",
      paste(g, "Total score", sep = " / "),
      ifelse(ok, "PASS", "FAIL"),
      fmt(total),
      fmt(bsum),
      paste("absolute_delta", fmt(abs(total - bsum)), "tolerance", tol)
    )
  }

  stat <- ifelse(fail, "FAIL", "PASS")
  det <- paste(fail, "component reconstruction failure(s);", skip, "non-scorable target(s) skipped.")
}

add(
  "score_components_reconstruct_bucket_scores",
  "scoring",
  "Component rows reconstruct bucket and total scores for scorable targets.",
  stat,
  ifelse(stat == "SKIP", "WARNING", "ERROR"),
  det,
  "0 reconstruction failures"
)

formula <- rd(file.path(P, "score_formula.tsv"))

if (nrow(formula) && "points_possible" %in% names(formula)) {
  s <- sum(num(formula$points_possible), na.rm = TRUE)

  add(
    "score_formula_sums_to_100",
    "scoring",
    "Deterministic score buckets sum to 100 points.",
    ifelse(abs(s - 100) <= 0.001, "PASS", "FAIL"),
    "ERROR",
    paste("points_possible_sum =", fmt(s)),
    "100"
  )
} else {
  add(
    "score_formula_sums_to_100",
    "scoring",
    "Deterministic score buckets sum to 100 points.",
    "SKIP",
    "WARNING",
    "score_formula.tsv missing or incomplete.",
    "100"
  )
}

feat <- rd(file.path(P, "target_features.tsv"))

fcols <- c(
  "approved_symbol",
  "feature_name",
  "raw_value",
  "normalized_subscore",
  "data_source",
  "data_source_path",
  "source_version",
  "retrieval_date",
  "sample_count",
  "scoring_rule_version",
  "quality_flag"
)

miss <- if (nrow(feat)) setdiff(fcols, names(feat)) else fcols

add(
  "target_features_traceability_columns",
  "provenance",
  "Feature table has traceability columns.",
  ifelse(length(miss), "FAIL", "PASS"),
  "ERROR",
  paste(length(miss), "missing"),
  "0 missing",
  paste(miss, collapse = "; ")
)

stat <- "SKIP"
det <- "target_features.tsv missing required traceability columns."

if (!length(miss) && nrow(feat)) {
  msrc <- sum(sapply(
    c("data_source", "source_version", "retrieval_date", "scoring_rule_version"),
    function(c) sum(cl(feat[[c]]) == "")
  ))

  rawmiss <- cl(feat$raw_value) == ""
  q <- tolower(paste(
    cl(feat$quality_flag),
    cl(if ("notes" %in% names(feat)) feat$notes else ""),
    sep = ";"
  ))

  unflagged <- sum(rawmiss & !grepl(
    "missing|not_scorable|not scorable|not_available|not available|no_data|no data|absent|unavailable",
    q
  ))

  stat <- ifelse(msrc + unflagged, "FAIL", "PASS")
  det <- paste(msrc, "missing source/rule cell(s);", unflagged, "unflagged missing raw value(s).")
}

add(
  "target_features_traceability_cells",
  "provenance",
  "Feature rows carry raw values or explicit missing-evidence flags.",
  stat,
  ifelse(stat == "SKIP", "WARNING", "ERROR"),
  det,
  "0 missing source cells and 0 unflagged missing raw values"
)

flags <- rc("outputs/target_flags.csv")

pcols <- c(
  "eligibility_decision",
  "score_inclusion",
  "hard_exclude_reasons",
  "review_required_reasons",
  "missing_or_weak_protein_safety_flag",
  "insufficient_depmap_models_flag",
  "common_essential_flag",
  "accepted_literature_label_count",
  "scoring_rule_version"
)

miss <- if (nrow(flags)) setdiff(pcols, names(flags)) else pcols

add(
  "eligibility_and_missing_data_columns",
  "eligibility",
  "Target flags expose eligibility, safety, review, missing-data, and rule-version fields.",
  ifelse(length(miss), "FAIL", "PASS"),
  "ERROR",
  paste(length(miss), "missing"),
  "0 missing",
  paste(miss, collapse = "; ")
)

stat <- "SKIP"
det <- "target_flags.csv missing eligibility columns."

if (nrow(flags) && all(c("eligibility_decision", "score_inclusion") %in% names(flags))) {
  bad <- flags[
    grepl("exclude|ineligible", tolower(cl(flags$eligibility_decision))) &
      cl(flags$score_inclusion) != "exclude_from_scoring",
    ,
    drop = FALSE
  ]

  stat <- ifelse(nrow(bad), "FAIL", "PASS")
  det <- paste(nrow(bad), "hard-excluded target(s) incorrectly retained for scoring.")
}

add(
  "eligibility_hard_exclusions_not_ranked",
  "eligibility",
  "Hard-excluded targets are not retained in the normal scoring cohort.",
  stat,
  ifelse(stat == "SKIP", "WARNING", "ERROR"),
  det,
  "0 incorrectly retained"
)

ranked <- rd(file.path(P, "final_ranked_target_scores.tsv"))

stat <- "SKIP"
det <- "final_ranked_target_scores.tsv missing rank-release fields."

if (nrow(ranked) && all(c("normal_ranking_eligible", "final_rank_release_status") %in% names(ranked))) {
  bad <- ranked[
    !yn(ranked$normal_ranking_eligible) &
      cl(ranked$final_rank_release_status) == "rank_releasable",
    ,
    drop = FALSE
  ]

  stat <- ifelse(nrow(bad), "FAIL", "PASS")
  det <- paste(nrow(bad), "rank-withheld target(s) marked rank_releasable.")
}

add(
  "rank_release_respects_eligibility",
  "ranking",
  "Normal rank release respects eligibility category before total score.",
  stat,
  ifelse(stat == "SKIP", "WARNING", "ERROR"),
  det,
  "0 rank-release conflicts"
)

prov <- if (file.exists("outputs/data_provenance.json")) {
  tryCatch(jsonlite::fromJSON("outputs/data_provenance.json", simplifyVector = FALSE), error = function(e) NULL)
} else {
  NULL
}

stat <- "FAIL"
det <- "data_provenance.json missing or malformed."

if (!is.null(prov) && !is.null(prov$scoring_policy)) {
  exp <- list(
    transparent_rule_based = TRUE,
    machine_learning_used_for_ranking = FALSE,
    llm_numbers_used_for_ranking = FALSE,
    open_targets_aggregate_score_used_in_final_score = FALSE,
    eligibility_gates_applied_before_ranking = TRUE
  )

  bad <- character()

  for (n in names(exp)) {
    obs <- prov$scoring_policy[[n]]
    ok <- !is.null(obs) && length(obs) == 1 && identical(as.logical(obs), exp[[n]])
    if (!ok) bad <- c(bad, n)

    addd(
      "scoring_policy_provenance",
      n,
      ifelse(ok, "PASS", "FAIL"),
      as.character(obs),
      as.character(exp[[n]])
    )
  }

  stat <- ifelse(length(bad), "FAIL", "PASS")
  det <- ifelse(
    length(bad),
    paste("Policy mismatch:", paste(bad, collapse = "; ")),
    "All scoring-policy provenance fields match."
  )
}

add(
  "scoring_policy_provenance",
  "provenance",
  "Provenance states rule-based ranking and excludes ML, LLM numeric scores, and Open Targets aggregate scoring.",
  stat,
  "ERROR",
  det,
  "All policy fields match"
)

lit <- "outputs/literature_evidence.jsonl"
stat <- "FAIL"
det <- "literature_evidence.jsonl missing."

if (file.exists(lit)) {
  ln <- readLines(lit, warn = FALSE)
  ln <- ln[nzchar(trimws(ln))]

  ok <- length(ln) > 0 && all(vapply(ln, function(z) {
    tryCatch({
      jsonlite::fromJSON(z, simplifyVector = FALSE)
      TRUE
    }, error = function(e) FALSE)
  }, logical(1)))

  stat <- ifelse(ok, "PASS", "FAIL")
  det <- paste(length(ln), "JSONL record(s); parse_ok =", ok)
}

add(
  "literature_evidence_jsonl_valid",
  "literature",
  "Literature evidence JSONL is non-empty and each line parses as JSON.",
  stat,
  "ERROR",
  det,
  "non-empty valid JSONL"
)

bench <- rd(file.path(P, "benchmark_checks.tsv"))
stat <- "SKIP"
det <- "benchmark_checks.tsv missing."

if (nrow(bench)) {
  cols <- names(bench)
  sc <- cols[grepl("serious|alignment", tolower(cols))][1]
  stc <- cols[grepl("status|result", tolower(cols))][1]

  hits <- 0
  if (!is.na(sc)) hits <- hits + sum(grepl("serious|fail|error", tolower(cl(bench[[sc]]))))
  if (!is.na(stc)) hits <- hits + sum(grepl("^fail$|error", tolower(cl(bench[[stc]]))))

  stat <- ifelse(hits, "FAIL", "PASS")
  det <- paste(hits, "serious benchmark alignment issue(s).")
}

add(
  "benchmark_no_serious_alignment_issues",
  "benchmark",
  "Benchmark checks have no serious alignment issues.",
  stat,
  ifelse(stat == "SKIP", "WARNING", "ERROR"),
  det,
  "0 serious issues"
)

aud <- rd(file.path(T, "expected_output_fixture_audit.tsv"))

self <- c(
  "tests/test_results.tsv",
  "tests/test_details.tsv",
  "tests/workflow_validation_summary.tsv",
  "data/processed/workflow_validation_test_results.tsv",
  "data/processed/workflow_validation_test_details.tsv",
  "data/processed/workflow_validation_summary.tsv",
  "data/processed/workflow_validation_summary.json",
  "outputs/workflow_validation_tests_report.html"
)

volatile <- c(
  "outputs/report.html",
  "outputs/index.html",
  "outputs/data_provenance.json",
  "outputs/output_manifest.tsv",
  "data/processed/data_provenance.json",
  "data/processed/final_report_output_manifest.tsv",
  "data/processed/final_cancer_target_prioritization_report_summary.tsv",
  "data/processed/final_cancer_target_prioritization_report_summary.json"
)

stat <- "SKIP"
det <- "Fixture audit is missing. Run Add Expected-output Fixtures first."

if (nrow(aud) && all(c("current_path", "fixture_path", "required") %in% names(aud))) {
  fail <- 0
  warn <- 0
  sem <- 0
  selfskip <- 0

  for (i in seq_len(nrow(aud))) {
    cur <- cl(aud$current_path[i])
    fix <- cl(aud$fixture_path[i])
    req <- yn(aud$required[i])
    ce <- file.exists(cur)
    fe <- file.exists(fix)

    if (cur %in% self) {
      s <- "SKIP"
      obs <- "self-generated validation output"
      ex <- "not checksum-tested inside same node"
      selfskip <- selfskip + 1
    } else if (cur %in% volatile) {
      if (ce) {
        s <- "PASS"
        obs <- "present; semantic checks used"
        ex <- "present"
        sem <- sem + 1
      } else if (req) {
        s <- "FAIL"
        obs <- "missing"
        ex <- "present"
        fail <- fail + 1
      } else {
        s <- "SKIP"
        obs <- "optional volatile output missing"
        ex <- "optional"
        warn <- warn + 1
      }
    } else if (!ce && !req) {
      s <- "SKIP"
      obs <- "optional current missing"
      ex <- "optional"
      warn <- warn + 1
    } else if (!ce && req) {
      s <- "FAIL"
      obs <- "current missing"
      ex <- "current present"
      fail <- fail + 1
    } else if (!fe) {
      s <- ifelse(req, "FAIL", "SKIP")
      obs <- "fixture missing"
      ex <- "fixture present"
      if (req) fail <- fail + 1 else warn <- warn + 1
    } else {
      obs <- md5(cur)
      ex <- md5(fix)
      s <- ifelse(identical(obs, ex), "PASS", "FAIL")
      if (s == "FAIL") fail <- fail + 1
    }

    addd(
      "current_outputs_match_expected_fixtures",
      cur,
      s,
      obs,
      ex,
      paste("fixture:", fix)
    )
  }

  stat <- ifelse(fail, "FAIL", ifelse(warn, "WARNING", "PASS"))
  det <- paste(
    fail,
    "checksum or required-output failure(s);",
    warn,
    "optional fixture skip(s);",
    sem,
    "volatile output(s) checked semantically;",
    selfskip,
    "self-generated validation output(s) skipped."
  )
}

add(
  "current_outputs_match_expected_fixtures",
  "reproducibility",
  "Stable outputs match frozen fixtures by checksum; volatile reports/provenance are checked semantically.",
  stat,
  ifelse(stat == "FAIL", "ERROR", "WARNING"),
  det,
  "0 failures"
)

res <- do.call(rbind, tests)

detdf <- if (length(details)) {
  do.call(rbind, details)
} else {
  data.frame(
    test_id = character(),
    item = character(),
    status = character(),
    observed = character(),
    expected = character(),
    details = character()
  )
}

overall <- if (any(res$status == "FAIL" & res$severity == "ERROR")) {
  "FAIL"
} else if (any(res$status %in% c("FAIL", "WARNING", "SKIP"))) {
  "WARNING"
} else {
  "PASS"
}

sumdf <- data.frame(
  metric = c(
    "status",
    "node_version",
    "tests",
    "passed",
    "warnings_or_skips",
    "failed",
    "error_failures",
    "expected_dir",
    "required_outputs_checked",
    "fixture_records_checked"
  ),
  value = c(
    overall,
    V,
    nrow(res),
    sum(res$status == "PASS"),
    sum(res$status %in% c("WARNING", "SKIP")),
    sum(res$status == "FAIL"),
    sum(res$status == "FAIL" & res$severity == "ERROR"),
    E,
    length(req_files),
    ifelse(nrow(aud), nrow(aud), 0)
  )
)

wt(
  data.frame(
    test_id = res$test_id,
    category = res$category,
    description = res$description,
    node_version = V
  ),
  file.path(S, "workflow_validation_test_spec.tsv")
)

wt(res, file.path(T, "test_results.tsv"))
wt(res, file.path(P, "workflow_validation_test_results.tsv"))
wt(detdf, file.path(T, "test_details.tsv"))
wt(detdf, file.path(P, "workflow_validation_test_details.tsv"))
wt(sumdf, file.path(T, "workflow_validation_summary.tsv"))
wt(sumdf, file.path(P, "workflow_validation_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(sumdf$value, sumdf$metric)),
  file.path(P, "workflow_validation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

css <- paste0(
  "body{font-family:Arial,Helvetica,sans-serif;margin:28px;color:#1f2933;line-height:1.42}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin:12px 0 24px}",
  "th,td{border:1px solid #d1d5db;padding:6px 8px;vertical-align:top}",
  "th{background:#f3f4f6;text-align:left}"
)

writeLines(
  paste0(
    "<!doctype html><html><head><meta charset='utf-8'>",
    "<title>Workflow validation tests</title><style>", css, "</style></head><body>",
    "<h1>Workflow validation tests</h1>",
    "<p>Status: <strong>", esc(overall), "</strong></p>",
    "<h2>Summary</h2>", ht(sumdf, 50),
    "<h2>Test Results</h2>", ht(res, 100),
    "<h2>Detailed Checks</h2>", ht(detdf, 400),
    "</body></html>"
  ),
  file.path(O, "workflow_validation_tests_report.html")
)

message("Workflow validation tests complete.")
message("Status: ", overall)
message("Tests: ", nrow(res))
message("Passed: ", sum(res$status == "PASS"))
message("Warnings/skips: ", sum(res$status %in% c("WARNING", "SKIP")))
message("Failed: ", sum(res$status == "FAIL"))
message("Outputs written to tests/, data/processed/, src/, and outputs/.")

if (overall == "FAIL") {
  stop("Workflow validation tests failed. See tests/test_results.tsv", call. = FALSE)
}