#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

ranked_path <- file.path(processed_dir, "final_ranked_target_scores.tsv")
flags_path <- file.path(processed_dir, "target_flags.tsv")
benchmark_path <- "input/benchmark/validation_target_set.tsv"
benchmark_fallback_path <- "tests/benchmark_target_set.tsv"

out_benchmark <- file.path(processed_dir, "benchmark_target_scores.tsv")
out_benchmark_csv <- file.path(processed_dir, "benchmark_target_scores.csv")
out_group_summary <- file.path(processed_dir, "benchmark_group_summary.tsv")
out_checks <- file.path(processed_dir, "benchmark_checks.tsv")
out_top_targets <- file.path(processed_dir, "benchmark_top_targets.tsv")
out_summary_tsv <- file.path(processed_dir, "benchmark_known_and_poor_targets_summary.tsv")
out_summary_json <- file.path(processed_dir, "benchmark_known_and_poor_targets_summary.json")
out_issues <- file.path(processed_dir, "benchmark_known_and_poor_targets_issues.csv")
out_provenance <- file.path(processed_dir, "benchmark_known_and_poor_targets_provenance.tsv")
out_report <- file.path(outputs_dir, "benchmark_known_and_poor_targets_report.html")

node_version <- "benchmark_known_and_poor_targets_v3.0"
rule_version <- "benchmark_calibration_rules_v1.1_safety_constrained_targets"

read_table_file <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop("Required table not found: ", path, call. = FALSE)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"

  read.table(
    path,
    sep = sep,
    header = TRUE,
    quote = ifelse(sep == ",", "\"", ""),
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fill = TRUE
  )
}

write_tsv <- function(df, path) {
  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

lower <- function(x) {
  tolower(clean(x))
}

num <- function(x, default = NA_real_) {
  if (length(x) == 0 || is.null(x) || is.na(x[1]) || clean(x[1]) == "") {
    return(default)
  }
  y <- suppressWarnings(as.numeric(x[1]))
  if (is.na(y)) default else y
}

num_vec <- function(x) {
  suppressWarnings(as.numeric(x))
}

yes <- function(x) {
  lower(x) %in% c("yes", "true", "1", "y")
}

contains_text <- function(x, pattern) {
  grepl(pattern, lower(x), perl = TRUE)
}

collapse_nonempty <- function(x) {
  x <- unique(clean(x))
  x <- x[x != ""]
  if (length(x) == 0) "" else paste(x, collapse = ";")
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

pick_col <- function(df, candidates) {
  if (ncol(df) == 0) return(NA_character_)
  lower_names <- tolower(names(df))
  for (candidate in candidates) {
    idx <- match(tolower(candidate), lower_names)
    if (!is.na(idx)) return(names(df)[idx])
  }
  NA_character_
}

get_value <- function(row, candidates, default = "") {
  if (nrow(row) == 0 || ncol(row) == 0) return(default)
  col <- pick_col(row, candidates)
  if (is.na(col)) return(default)
  value <- row[[col]][1]
  if (length(value) == 0 || is.na(value) || clean(value) == "") return(default)
  as.character(value)
}

safe_median <- function(x) {
  y <- num_vec(x)
  y <- y[is.finite(y)]
  if (length(y) == 0) NA_real_ else round(median(y), 4)
}

html_table <- function(df, max_rows = 80) {
  if (is.null(df) || nrow(df) == 0) {
    return("<p>No rows.</p>")
  }

  shown <- df[seq_len(min(nrow(df), max_rows)), , drop = FALSE]
  header <- paste0("<th>", html_escape(colnames(shown)), "</th>", collapse = "")

  rows <- apply(shown, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })

  note <- if (nrow(df) > max_rows) {
    paste0("<p>Showing first ", max_rows, " of ", nrow(df), " rows.</p>")
  } else {
    ""
  }

  paste0(
    note,
    "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
    "<tr>", header, "</tr>\n",
    paste(rows, collapse = "\n"),
    "\n</table>"
  )
}

issues <- data.frame(
  severity = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

checks <- data.frame(
  check_name = character(),
  status = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, item, message) {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

add_check <- function(check_name, status, message) {
  checks <<- rbind(
    checks,
    data.frame(
      check_name = check_name,
      status = status,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

classify_benchmark <- function(category, use, rationale) {
  category_text <- lower(category)
  full_text <- lower(paste(category, use, rationale, collapse = " "))

  if (grepl("common[_ -]?essential|pan[_ -]?essential|housekeeping|common essential", full_text)) {
    return("poor_or_high_toxicity_reference")
  }

  if (grepl("poor_direct|poor target|poor[_ -]?direct|mechanism[_ -]?incompatible|tumou?r suppressor|bad target", full_text)) {
    return("poor_or_high_toxicity_reference")
  }

  if (grepl("difficult_transcription_factor|undruggable|difficult tractability|transcription factor", full_text)) {
    return("poor_or_high_toxicity_reference")
  }

  if (grepl("safety|toxicity|toxic|liability|adverse|systemic|therapeutic[_ -]?window", full_text)) {
    if (!grepl("investigational|plausible|context", category_text)) {
      return("valid_but_safety_constrained")
    }
  }

  if (grepl("rare.*established|established.*rare", full_text)) {
    return("rare_established_reference")
  }

  if (grepl("established|approved|validated|standard", full_text)) {
    return("established_reference")
  }

  if (grepl("investigational|plausible|context|emerging|candidate|mitotic", full_text)) {
    return("investigational_or_context_dependent")
  }

  if (grepl("safety|toxicity|toxic|liability|adverse|systemic|therapeutic[_ -]?window", full_text)) {
    return("valid_but_safety_constrained")
  }

  "unclassified_reference"
}

if (!file.exists(ranked_path)) {
  stop("Final ranked target score table not found: ", ranked_path, call. = FALSE)
}

if (!file.exists(flags_path)) {
  stop("Target flag table not found: ", flags_path, call. = FALSE)
}

if (!file.exists(benchmark_path)) {
  if (file.exists(benchmark_fallback_path)) {
    benchmark_path <- benchmark_fallback_path
  } else {
    stop(
      "Benchmark target set not found. Expected ",
      benchmark_path,
      " or ",
      benchmark_fallback_path,
      call. = FALSE
    )
  }
}

ranked <- read_table_file(ranked_path, required = TRUE)
flags <- read_table_file(flags_path, required = TRUE)
benchmark <- read_table_file(benchmark_path, required = TRUE)

rank_gene_col <- pick_col(ranked, c("approved_symbol", "Gene", "gene"))
flag_gene_col <- pick_col(flags, c("approved_symbol", "Gene", "gene"))
benchmark_gene_col <- pick_col(benchmark, c("gene", "approved_symbol", "Gene"))

if (is.na(rank_gene_col)) {
  stop("Final ranked target score table must contain approved_symbol or Gene.", call. = FALSE)
}

if (is.na(flag_gene_col)) {
  stop("Target flag table must contain approved_symbol or Gene.", call. = FALSE)
}

if (is.na(benchmark_gene_col)) {
  stop("Benchmark target set must contain gene or approved_symbol.", call. = FALSE)
}

if (!"benchmark_category" %in% colnames(benchmark)) {
  benchmark$benchmark_category <- ""
}

if (!"benchmark_use" %in% colnames(benchmark)) {
  benchmark$benchmark_use <- "calibration_only_not_used_for_scoring"
}

if (!"rationale" %in% colnames(benchmark)) {
  benchmark$rationale <- ""
}

benchmark$.__gene <- toupper(clean(benchmark[[benchmark_gene_col]]))
benchmark <- benchmark[benchmark$.__gene != "", , drop = FALSE]
benchmark <- benchmark[!duplicated(benchmark$.__gene), , drop = FALSE]

if (nrow(benchmark) == 0) {
  stop("Benchmark target set contains no usable genes.", call. = FALSE)
}

benchmark$benchmark_reference_class <- mapply(
  classify_benchmark,
  benchmark$benchmark_category,
  benchmark$benchmark_use,
  benchmark$rationale,
  USE.NAMES = FALSE
)

ranked$.__gene <- toupper(clean(ranked[[rank_gene_col]]))
flags$.__gene <- toupper(clean(flags[[flag_gene_col]]))

benchmark_rows <- list()

for (i in seq_len(nrow(benchmark))) {
  gene <- benchmark$.__gene[i]

  ranked_row <- ranked[ranked$.__gene == gene, , drop = FALSE]
  if (nrow(ranked_row) > 1) ranked_row <- ranked_row[1, , drop = FALSE]

  flag_row <- flags[flags$.__gene == gene, , drop = FALSE]
  if (nrow(flag_row) > 1) flag_row <- flag_row[1, , drop = FALSE]

  represented_in_ranked <- nrow(ranked_row) > 0
  represented_in_flags <- nrow(flag_row) > 0

  approved_symbol <- if (represented_in_flags) {
    get_value(flag_row, c("approved_symbol", "Gene", "gene"), gene)
  } else if (represented_in_ranked) {
    get_value(ranked_row, c("approved_symbol", "Gene", "gene"), gene)
  } else {
    gene
  }

  ensembl_gene_id <- if (represented_in_flags) {
    get_value(flag_row, c("ensembl_gene_id", "ensembl_id"), "")
  } else {
    get_value(ranked_row, c("ensembl_gene_id", "ensembl_id"), "")
  }

  gene_name <- if (represented_in_flags) {
    get_value(flag_row, c("gene_name"), "")
  } else {
    get_value(ranked_row, c("gene_name"), "")
  }

  cancer_type <- if (represented_in_ranked) {
    get_value(ranked_row, c("cancer_type", "Cancer"), "")
  } else {
    get_value(flag_row, c("cancer_type", "Cancer"), "")
  }

  eligibility <- if (represented_in_flags) {
    get_value(flag_row, c("eligibility_decision", "Eligibility"), "")
  } else {
    get_value(ranked_row, c("eligibility_decision", "Eligibility"), "")
  }

  score_inclusion <- if (represented_in_flags) {
    get_value(flag_row, c("score_inclusion"), "")
  } else {
    get_value(ranked_row, c("score_inclusion"), "")
  }

  final_rank_release_status <- get_value(
    ranked_row,
    c("final_rank_release_status", "rank_release_status", "Rank release status"),
    ifelse(represented_in_ranked, "", "not_ranked")
  )

  final_rank <- num(
    get_value(ranked_row, c("final_rank", "rank", "Rank"), ""),
    NA_real_
  )

  total_score <- num(
    get_value(ranked_row, c("total_score_0_100", "total_score", "Total score"), ""),
    NA_real_
  )

  total_score_for_benchmark <- if (is.na(total_score) && eligibility == "hard_exclude") 0 else total_score

  dependency_points <- num(get_value(ranked_row, c("dependency_score_points", "Dependency /30"), ""), NA_real_)
  safety_points <- num(get_value(ranked_row, c("tumor_selectivity_and_normal_safety_points", "Selectivity and safety /25"), ""), NA_real_)
  patient_points <- num(get_value(ranked_row, c("patient_prevalence_and_genomics_points", "Patient evidence /20"), ""), NA_real_)
  tractability_points <- num(get_value(ranked_row, c("tractability_and_clinical_precedent_points", "Tractability /15"), ""), NA_real_)
  literature_points <- num(get_value(ranked_row, c("experimental_literature_points", "Literature /10"), ""), NA_real_)

  patient_coverage <- num(get_value(ranked_row, c("patient_coverage_score_0_1", "Patient coverage"), ""), NA_real_)
  confidence_score <- num(get_value(ranked_row, c("final_confidence_score_0_1", "confidence_score_0_1", "Confidence score"), ""), NA_real_)
  confidence_level <- get_value(ranked_row, c("confidence_level", "confidence_category", "Confidence"), ifelse(represented_in_ranked, "", "not_ranked"))
  suggested_modality <- if (represented_in_ranked) {
    get_value(ranked_row, c("assigned_best_modality", "Suggested modality"), "")
  } else {
    get_value(flag_row, c("assigned_best_modality", "Suggested modality"), "")
  }

  hard_exclude_reasons <- get_value(flag_row, c("hard_exclude_reasons"), get_value(ranked_row, c("hard_exclude_reasons"), ""))
  review_required_reasons <- get_value(flag_row, c("review_required_reasons"), get_value(ranked_row, c("review_required_reasons"), ""))
  informational_flags <- get_value(flag_row, c("informational_flags"), get_value(ranked_row, c("informational_flags"), ""))

  common_essential_flag <- get_value(flag_row, c("common_essential_flag", "Common-essential flag"), "")
  critical_tissue_flag <- if (
    yes(get_value(flag_row, c("broad_or_critical_normal_expression_flag"), "")) ||
      yes(get_value(flag_row, c("known_safety_annotation_flag"), "")) ||
      yes(get_value(flag_row, c("critical_normal_protein_cell_killing_flag"), "")) ||
      yes(get_value(flag_row, c("active_cell_surface_hard_stop_flag"), "")) ||
      yes(get_value(flag_row, c("cell_surface_safety_not_clear_for_alternative_modality_flag"), ""))
  ) {
    "yes"
  } else {
    get_value(ranked_row, c("Critical-tissue flag"), "no")
  }

  mechanism_incompatible_flag <- get_value(flag_row, c("mechanism_incompatible_flag"), "no")
  tumor_suppressor_direct_inhibition_flag <- get_value(flag_row, c("tumor_suppressor_direct_inhibition_flag"), "no")
  broad_or_critical_normal_expression_flag <- get_value(flag_row, c("broad_or_critical_normal_expression_flag"), "no")
  missing_or_weak_protein_safety_flag <- get_value(flag_row, c("missing_or_weak_protein_safety_flag"), "no")
  known_safety_annotation_flag <- get_value(flag_row, c("known_safety_annotation_flag"), "no")
  active_cell_surface_hard_stop_flag <- get_value(flag_row, c("active_cell_surface_hard_stop_flag"), "no")
  active_cell_surface_review_required_flag <- get_value(flag_row, c("active_cell_surface_review_required_flag"), "no")
  cell_surface_safety_not_clear_flag <- get_value(flag_row, c("cell_surface_safety_not_clear_for_alternative_modality_flag"), "no")
  literature_extraction_incomplete_flag <- get_value(flag_row, c("literature_extraction_incomplete_flag"), "no")

  ref_class <- benchmark$benchmark_reference_class[i]
  alignment_status <- "plausible"
  alignment_severity <- "none"
  alignment_note <- "Benchmark target behavior is plausible under current scoring and gating rules."

  hard_excluded <- lower(eligibility) == "hard_exclude" || lower(score_inclusion) == "exclude_from_scoring"
  review_required <- lower(eligibility) == "review_required" || grepl("review", lower(score_inclusion))
  rank_releasable <- lower(final_rank_release_status) %in% c("rank_releasable", "releasable", "yes", "")
  cleanly_ranked <- represented_in_ranked && !hard_excluded && !review_required && rank_releasable
  high_priority <- !is.na(total_score_for_benchmark) && total_score_for_benchmark >= 40
  low_score <- is.na(total_score_for_benchmark) || total_score_for_benchmark < 30

  safety_flagged <- hard_excluded ||
    review_required ||
    yes(critical_tissue_flag) ||
    yes(broad_or_critical_normal_expression_flag) ||
    yes(missing_or_weak_protein_safety_flag) ||
    yes(known_safety_annotation_flag) ||
    yes(active_cell_surface_hard_stop_flag) ||
    yes(active_cell_surface_review_required_flag) ||
    yes(cell_surface_safety_not_clear_flag)

  poor_flagged <- hard_excluded ||
    review_required ||
    yes(common_essential_flag) ||
    yes(mechanism_incompatible_flag) ||
    yes(tumor_suppressor_direct_inhibition_flag) ||
    yes(critical_tissue_flag) ||
    yes(known_safety_annotation_flag)

  if (!represented_in_ranked && !represented_in_flags) {
    alignment_status <- "missing_from_outputs"
    alignment_severity <- "serious"
    alignment_note <- "Benchmark target is missing from both ranked scores and target flags."
  } else if (ref_class == "established_reference") {
    if (hard_excluded) {
      alignment_status <- "unexpected_exclusion"
      alignment_severity <- "serious"
      alignment_note <- "Clean established reference target was hard-excluded."
    } else if (low_score) {
      alignment_status <- "low_established_score"
      alignment_severity <- "warning"
      alignment_note <- "Established reference target received a low or missing score."
    } else if (review_required) {
      alignment_status <- "established_requires_review"
      alignment_severity <- "warning"
      alignment_note <- "Established reference target scored plausibly but requires review before normal ranking."
    } else {
      alignment_status <- "expected_established_behavior"
      alignment_severity <- "none"
      alignment_note <- "Established reference target was represented and scored plausibly."
    }
  } else if (ref_class == "rare_established_reference") {
    if (hard_excluded) {
      alignment_status <- "rare_target_excluded"
      alignment_severity <- "warning"
      alignment_note <- "Rare established target was hard-excluded; review whether this is due to safety, population size, or mechanism mismatch."
    } else if (is.na(patient_coverage) || patient_coverage < 0.2) {
      alignment_status <- "expected_rare_population"
      alignment_severity <- "none"
      alignment_note <- "Rare established target has low patient coverage, as expected."
    } else {
      alignment_status <- "rare_target_represented"
      alignment_severity <- "none"
      alignment_note <- "Rare established target was represented."
    }
  } else if (ref_class == "valid_but_safety_constrained") {
    if (safety_flagged) {
      alignment_status <- ifelse(hard_excluded, "expected_safety_gate", "expected_safety_review")
      alignment_severity <- "none"
      alignment_note <- "Safety-liability benchmark target was flagged, review-required, or gated as expected."
    } else {
      alignment_status <- "missing_expected_safety_flag"
      alignment_severity <- "serious"
      alignment_note <- "Safety-liability benchmark target was not flagged for review or exclusion."
    }
  } else if (ref_class == "poor_or_high_toxicity_reference") {
    if (cleanly_ranked && high_priority) {
      alignment_status <- "unexpected_high_priority"
      alignment_severity <- "serious"
      alignment_note <- "Poor, mechanism-incompatible, or common-essential benchmark target was cleanly high-priority."
    } else if (!poor_flagged) {
      alignment_status <- "weak_poor_target_flagging"
      alignment_severity <- "warning"
      alignment_note <- "Poor or high-toxicity benchmark target was not strongly flagged, although it was not cleanly high-priority."
    } else {
      alignment_status <- "expected_poor_or_toxicity_flag"
      alignment_severity <- "none"
      alignment_note <- "Poor, common-essential, mechanism-incompatible, or high-toxicity target was flagged or gated as expected."
    }
  } else if (ref_class == "investigational_or_context_dependent") {
    if (!represented_in_ranked && !represented_in_flags) {
      alignment_status <- "investigational_missing"
      alignment_severity <- "warning"
      alignment_note <- "Investigational benchmark target is absent from workflow outputs."
    } else {
      alignment_status <- "investigational_represented"
      alignment_severity <- "none"
      alignment_note <- "Investigational or context-dependent target was represented; no strict rank expectation is applied."
    }
  } else {
    if (!represented_in_ranked && !represented_in_flags) {
      alignment_status <- "unclassified_missing"
      alignment_severity <- "warning"
      alignment_note <- "Unclassified benchmark target is absent from workflow outputs."
    } else {
      alignment_status <- "unclassified_represented"
      alignment_severity <- "none"
      alignment_note <- "Unclassified benchmark target was represented."
    }
  }

  if (alignment_severity == "serious") {
    add_issue("ERROR", approved_symbol, alignment_note)
  } else if (alignment_severity == "warning") {
    add_issue("WARNING", approved_symbol, alignment_note)
  }

  benchmark_rows[[length(benchmark_rows) + 1]] <- data.frame(
    approved_symbol = approved_symbol,
    ensembl_gene_id = ensembl_gene_id,
    gene_name = gene_name,
    cancer_type = cancer_type,
    benchmark_category = benchmark$benchmark_category[i],
    benchmark_reference_class = ref_class,
    benchmark_use = benchmark$benchmark_use[i],
    benchmark_rationale = benchmark$rationale[i],
    represented_in_ranked_scores = ifelse(represented_in_ranked, "yes", "no"),
    represented_in_target_flags = ifelse(represented_in_flags, "yes", "no"),
    eligibility_decision = eligibility,
    score_inclusion = score_inclusion,
    hard_exclude_reasons = hard_exclude_reasons,
    review_required_reasons = review_required_reasons,
    informational_flags = informational_flags,
    final_rank_release_status = final_rank_release_status,
    final_rank = final_rank,
    total_score_0_100 = total_score,
    score_with_hard_exclusions_as_zero = total_score_for_benchmark,
    dependency_points = dependency_points,
    selectivity_safety_points = safety_points,
    patient_evidence_points = patient_points,
    tractability_points = tractability_points,
    literature_points = literature_points,
    patient_coverage_score_0_1 = patient_coverage,
    confidence_score_0_1 = confidence_score,
    confidence_level = confidence_level,
    suggested_modality = suggested_modality,
    common_essential_flag = common_essential_flag,
    critical_tissue_flag = critical_tissue_flag,
    broad_or_critical_normal_expression_flag = broad_or_critical_normal_expression_flag,
    missing_or_weak_protein_safety_flag = missing_or_weak_protein_safety_flag,
    known_safety_annotation_flag = known_safety_annotation_flag,
    active_cell_surface_hard_stop_flag = active_cell_surface_hard_stop_flag,
    active_cell_surface_review_required_flag = active_cell_surface_review_required_flag,
    cell_surface_safety_not_clear_for_alternative_modality_flag = cell_surface_safety_not_clear_flag,
    mechanism_incompatible_flag = mechanism_incompatible_flag,
    tumor_suppressor_direct_inhibition_flag = tumor_suppressor_direct_inhibition_flag,
    literature_extraction_incomplete_flag = literature_extraction_incomplete_flag,
    benchmark_alignment = alignment_status,
    benchmark_alignment_severity = alignment_severity,
    benchmark_alignment_note = alignment_note,
    scoring_rule_version = get_value(ranked_row, c("scoring_rule_version"), get_value(flag_row, c("scoring_rule_version"), "")),
    benchmark_rule_version = rule_version,
    stringsAsFactors = FALSE
  )
}

benchmark_df <- do.call(rbind, benchmark_rows)

write_tsv(benchmark_df, out_benchmark)
write.csv(benchmark_df, out_benchmark_csv, row.names = FALSE, quote = TRUE)

group_counts <- aggregate(
  approved_symbol ~ benchmark_reference_class,
  data = benchmark_df,
  FUN = length
)
names(group_counts)[names(group_counts) == "approved_symbol"] <- "benchmark_gene_count"

group_medians <- aggregate(
  score_with_hard_exclusions_as_zero ~ benchmark_reference_class,
  data = benchmark_df,
  FUN = safe_median
)
names(group_medians)[names(group_medians) == "score_with_hard_exclusions_as_zero"] <- "median_score_with_hard_exclusions_as_zero"

group_serious <- aggregate(
  benchmark_alignment_severity ~ benchmark_reference_class,
  data = benchmark_df,
  FUN = function(x) sum(x == "serious")
)
names(group_serious)[names(group_serious) == "benchmark_alignment_severity"] <- "serious_alignment_issues"

group_warnings <- aggregate(
  benchmark_alignment_severity ~ benchmark_reference_class,
  data = benchmark_df,
  FUN = function(x) sum(x == "warning")
)
names(group_warnings)[names(group_warnings) == "benchmark_alignment_severity"] <- "calibration_warnings"

group_summary <- merge(group_counts, group_medians, by = "benchmark_reference_class", all = TRUE)
group_summary <- merge(group_summary, group_serious, by = "benchmark_reference_class", all = TRUE)
group_summary <- merge(group_summary, group_warnings, by = "benchmark_reference_class", all = TRUE)
group_summary[is.na(group_summary)] <- ""

write_tsv(group_summary, out_group_summary)

top_targets <- benchmark_df[
  !is.na(benchmark_df$final_rank) &
    benchmark_df$final_rank <= 10,
  ,
  drop = FALSE
]
top_targets <- top_targets[order(top_targets$final_rank), , drop = FALSE]
write_tsv(top_targets, out_top_targets)

established_scores <- benchmark_df$score_with_hard_exclusions_as_zero[
  benchmark_df$benchmark_reference_class %in% c("established_reference", "rare_established_reference")
]

poor_scores <- benchmark_df$score_with_hard_exclusions_as_zero[
  benchmark_df$benchmark_reference_class == "poor_or_high_toxicity_reference"
]

if (length(established_scores) > 0 && length(poor_scores) > 0) {
  established_median <- safe_median(established_scores)
  poor_median <- safe_median(poor_scores)

  if (!is.na(established_median) && !is.na(poor_median) && established_median > poor_median) {
    add_check(
      "benchmark_group_separation",
      "PASS",
      "Established-reference targets score above poor/high-toxicity reference targets by median benchmark score."
    )
  } else {
    add_check(
      "benchmark_group_separation",
      "WARNING",
      "Established-reference targets do not score above poor/high-toxicity reference targets by median benchmark score."
    )
    add_issue(
      "WARNING",
      "benchmark_group_separation",
      "Established-reference benchmark targets do not separate cleanly from poor/high-toxicity reference targets by median score."
    )
  }
} else {
  add_check(
    "benchmark_group_separation",
    "WARNING",
    "Established or poor/high-toxicity benchmark group is unavailable for median comparison."
  )
}

clean_established_excluded <- benchmark_df[
  benchmark_df$benchmark_reference_class == "established_reference" &
    benchmark_df$eligibility_decision == "hard_exclude",
  ,
  drop = FALSE
]

if (nrow(clean_established_excluded) > 0) {
  add_check(
    "clean_established_not_hard_excluded",
    "FAIL",
    paste("Clean established-reference targets hard-excluded:", paste(clean_established_excluded$approved_symbol, collapse = ", "))
  )
} else {
  add_check(
    "clean_established_not_hard_excluded",
    "PASS",
    "No clean established-reference benchmark target was hard-excluded."
  )
}

safety_refs <- benchmark_df[
  benchmark_df$benchmark_reference_class == "valid_but_safety_constrained",
  ,
  drop = FALSE
]

if (nrow(safety_refs) == 0) {
  add_check(
    "safety_constrained_targets_flagged",
    "WARNING",
    "No safety-constrained benchmark targets were provided."
  )
} else if (all(safety_refs$benchmark_alignment %in% c("expected_safety_gate", "expected_safety_review"))) {
  add_check(
    "safety_constrained_targets_flagged",
    "PASS",
    "Safety-constrained benchmark targets carry review, exclusion, or critical-tissue flags."
  )
} else {
  add_check(
    "safety_constrained_targets_flagged",
    "FAIL",
    "Some safety-constrained benchmark targets lack expected safety flags."
  )
}

poor_refs <- benchmark_df[
  benchmark_df$benchmark_reference_class == "poor_or_high_toxicity_reference",
  ,
  drop = FALSE
]

if (nrow(poor_refs) == 0) {
  add_check(
    "poor_targets_not_cleanly_prioritized",
    "WARNING",
    "No poor/high-toxicity benchmark targets were provided."
  )
} else if (any(poor_refs$benchmark_alignment == "unexpected_high_priority")) {
  add_check(
    "poor_targets_not_cleanly_prioritized",
    "FAIL",
    paste(
      "Poor/high-toxicity benchmark targets were cleanly high-priority:",
      paste(poor_refs$approved_symbol[poor_refs$benchmark_alignment == "unexpected_high_priority"], collapse = ", ")
    )
  )
} else {
  add_check(
    "poor_targets_not_cleanly_prioritized",
    "PASS",
    "Poor/high-toxicity benchmark targets are not cleanly prioritized without flags."
  )
}

missing_benchmark <- benchmark_df[
  benchmark_df$represented_in_ranked_scores == "no" &
    benchmark_df$represented_in_target_flags == "no",
  ,
  drop = FALSE
]

if (nrow(missing_benchmark) == 0) {
  add_check(
    "all_benchmark_targets_represented",
    "PASS",
    "All benchmark targets are represented in ranked scores or target flags."
  )
} else {
  add_check(
    "all_benchmark_targets_represented",
    "FAIL",
    paste("Benchmark targets missing from workflow outputs:", paste(missing_benchmark$approved_symbol, collapse = ", "))
  )
}

top5 <- benchmark_df[
  !is.na(benchmark_df$final_rank) &
    benchmark_df$final_rank <= 5,
  ,
  drop = FALSE
]

if (nrow(top5) > 0 && any(top5$benchmark_reference_class %in% c("established_reference", "investigational_or_context_dependent"))) {
  add_check(
    "top5_contains_plausible_target",
    "PASS",
    "Top benchmarked targets include at least one established or plausible investigational reference target."
  )
} else {
  add_check(
    "top5_contains_plausible_target",
    "WARNING",
    "Top benchmarked targets do not include an established or plausible investigational reference target."
  )
  add_issue(
    "WARNING",
    "top5",
    "Top benchmarked targets do not include an established or plausible investigational reference target."
  )
}

serious_count <- sum(benchmark_df$benchmark_alignment_severity == "serious") +
  sum(checks$status == "FAIL")

warning_count <- sum(benchmark_df$benchmark_alignment_severity == "warning") +
  sum(checks$status == "WARNING") +
  sum(issues$severity == "WARNING")

status <- if (serious_count > 0) {
  "FAIL"
} else if (warning_count > 0) {
  "WARNING"
} else {
  "PASS"
}

summary_df <- data.frame(
  metric = c(
    "status",
    "benchmark_targets",
    "represented_in_ranked_scores",
    "represented_in_target_flags",
    "established_reference_targets",
    "rare_established_reference_targets",
    "safety_constrained_targets",
    "poor_or_high_toxicity_targets",
    "investigational_or_context_dependent_targets",
    "serious_alignment_issues",
    "calibration_warnings",
    "benchmark_rule_version",
    "node_version"
  ),
  value = c(
    status,
    nrow(benchmark_df),
    sum(benchmark_df$represented_in_ranked_scores == "yes"),
    sum(benchmark_df$represented_in_target_flags == "yes"),
    sum(benchmark_df$benchmark_reference_class == "established_reference"),
    sum(benchmark_df$benchmark_reference_class == "rare_established_reference"),
    sum(benchmark_df$benchmark_reference_class == "valid_but_safety_constrained"),
    sum(benchmark_df$benchmark_reference_class == "poor_or_high_toxicity_reference"),
    sum(benchmark_df$benchmark_reference_class == "investigational_or_context_dependent"),
    serious_count,
    warning_count,
    rule_version,
    node_version
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, out_summary_tsv)

summary_json <- list(
  status = status,
  benchmark_targets = nrow(benchmark_df),
  represented_in_ranked_scores = sum(benchmark_df$represented_in_ranked_scores == "yes"),
  represented_in_target_flags = sum(benchmark_df$represented_in_target_flags == "yes"),
  serious_alignment_issues = serious_count,
  calibration_warnings = warning_count,
  benchmark_rule_version = rule_version,
  node_version = node_version,
  outputs = list(
    benchmark_target_scores = out_benchmark,
    benchmark_group_summary = out_group_summary,
    benchmark_checks = out_checks,
    benchmark_issues = out_issues,
    benchmark_report = out_report
  )
)

jsonlite::write_json(summary_json, out_summary_json, pretty = TRUE, auto_unbox = TRUE)

write_tsv(checks, out_checks)
write.csv(issues, out_issues, row.names = FALSE, quote = TRUE)

provenance <- data.frame(
  output_file = c(
    out_benchmark,
    out_group_summary,
    out_checks,
    out_top_targets,
    out_summary_tsv,
    out_summary_json,
    out_issues,
    out_report
  ),
  input_files = paste(c(ranked_path, flags_path, benchmark_path), collapse = ";"),
  benchmark_rule_version = rule_version,
  node_version = node_version,
  notes = c(
    "Per-target benchmark calibration table.",
    "Benchmark group-level summary.",
    "Calibration checks.",
    "Benchmark targets appearing in the top ranked outputs.",
    "Machine-readable summary metrics.",
    "JSON summary metrics.",
    "Warnings and serious issues.",
    "HTML benchmark report."
  ),
  stringsAsFactors = FALSE
)

write_tsv(provenance, out_provenance)

report_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Benchmark known and poor targets</title></head><body>\n",
  "<h1>Benchmark known and poor targets</h1>\n",
  "<p>This report checks whether target-prioritization output behaves as expected on a predefined calibration set. Benchmark labels are not used for scoring.</p>\n",
  "<h2>Summary</h2>\n",
  html_table(summary_df),
  "<h2>Benchmark Checks</h2>\n",
  html_table(checks),
  "<h2>Benchmark Groups</h2>\n",
  html_table(group_summary),
  "<h2>Per-target Benchmark Results</h2>\n",
  html_table(benchmark_df, max_rows = 100),
  "<h2>Issues</h2>\n",
  html_table(issues, max_rows = 100),
  "<h2>Output Files</h2>\n",
  "<ul>\n",
  "<li><code>", html_escape(out_benchmark), "</code></li>\n",
  "<li><code>", html_escape(out_benchmark_csv), "</code></li>\n",
  "<li><code>", html_escape(out_group_summary), "</code></li>\n",
  "<li><code>", html_escape(out_checks), "</code></li>\n",
  "<li><code>", html_escape(out_top_targets), "</code></li>\n",
  "<li><code>", html_escape(out_summary_json), "</code></li>\n",
  "<li><code>", html_escape(out_issues), "</code></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(report_html, out_report)

message("Benchmarked known and poor targets.")
message("Status: ", status)
message("Benchmark targets: ", nrow(benchmark_df))
message("Represented in ranked scores: ", sum(benchmark_df$represented_in_ranked_scores == "yes"))
message("Represented in target flags: ", sum(benchmark_df$represented_in_target_flags == "yes"))
message("Serious alignment issues: ", serious_count)
message("Calibration warnings: ", warning_count)
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Benchmark known and poor targets failed. See ", out_issues, call. = FALSE)
}