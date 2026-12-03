#!/usr/bin/env Rscript
# language: R

node_version <- "match_genes_to_networks_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

invisible(dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE))

required_package <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste0("Required R package not available: ", pkg), call. = FALSE)
  }
}

required_package("jsonlite")

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop(paste0("Required input file not found: ", path), call. = FALSE)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

write_tsv <- function(x, path) {
  invisible(dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

write_csv <- function(x, path) {
  invisible(dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
  write.csv(x, file = path, row.names = FALSE, na = "")
}

first_existing <- function(paths, label, required = TRUE) {
  hit <- paths[file.exists(paths)]
  if (length(hit) > 0) {
    return(hit[1])
  }
  if (required) {
    stop(
      paste0(
        "No input file found for ", label, ". Tried: ",
        paste(paths, collapse = "; ")
      ),
      call. = FALSE
    )
  }
  NA_character_
}

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

clean_symbol <- function(x) {
  toupper(clean_text(x))
}

pick_col <- function(df, candidates) {
  if (nrow(df) == 0 && ncol(df) == 0) {
    return(NA_character_)
  }

  original <- names(df)
  lower <- tolower(original)

  for (candidate in candidates) {
    hit <- which(lower == tolower(candidate))
    if (length(hit) > 0) {
      return(original[hit[1]])
    }
  }

  for (candidate in candidates) {
    hit <- grep(tolower(candidate), lower, fixed = TRUE)
    if (length(hit) > 0) {
      return(original[hit[1]])
    }
  }

  NA_character_
}

as_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

safe_divide <- function(a, b) {
  out <- rep(NA_real_, length(a))
  ok <- !is.na(a) & !is.na(b) & b != 0
  out[ok] <- a[ok] / b[ok]
  out
}

html_escape <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

param_value <- function(params, key, default) {
  if (nrow(params) == 0) {
    return(default)
  }

  key_col <- pick_col(params, c("parameter", "param", "name", "key"))
  value_col <- pick_col(params, c("value", "setting"))

  if (is.na(key_col) || is.na(value_col)) {
    return(default)
  }

  idx <- which(tolower(clean_text(params[[key_col]])) == tolower(key))
  if (length(idx) == 0) {
    return(default)
  }

  value <- clean_text(params[[value_col]][idx[1]])
  if (!nzchar(value)) {
    return(default)
  }

  value
}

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

signed_path <- first_existing(
  c(
    file.path(processed_dir, "prepared_signed_gene_statistics_resolved.tsv"),
    file.path(processed_dir, "resolved_signed_gene_statistics.tsv"),
    file.path(processed_dir, "prepared_signed_gene_statistics.tsv")
  ),
  "prepared signed gene statistics"
)

tf_network_path <- first_existing(
  c(
    file.path(processed_dir, "tf_target_network.tsv"),
    file.path(processed_dir, "collectri_tf_target_network.tsv")
  ),
  "TF-target network"
)

pathway_network_path <- first_existing(
  c(
    file.path(processed_dir, "pathway_response_signatures.tsv"),
    file.path(processed_dir, "progeny_pathway_response_signatures.tsv")
  ),
  "pathway-response signatures"
)

params_path <- first_existing(
  c(
    file.path(processed_dir, "activity_inference_parameters_validated.tsv"),
    file.path(processed_dir, "activity_inference_parameters.tsv")
  ),
  "activity inference parameters",
  required = FALSE
)

signed <- read_tsv(signed_path)
tf_network_raw <- read_tsv(tf_network_path)
pathway_network_raw <- read_tsv(pathway_network_path)
params <- if (!is.na(params_path)) read_tsv(params_path, required = FALSE) else data.frame(stringsAsFactors = FALSE)

gene_col <- pick_col(
  signed,
  c("resolved_gene_symbol", "approved_symbol", "gene_symbol", "gene", "input_gene_symbol")
)
contrast_col <- pick_col(signed, c("contrast_id", "contrast", "comparison"))
stat_col <- pick_col(signed, c("activity_value", "statistic", "signed_statistic", "score"))
effect_col <- pick_col(signed, c("log2_fold_change", "logFC", "estimate", "effect_size"))
padj_col <- pick_col(signed, c("adjusted_p_value", "padj", "fdr", "q_value"))
p_col <- pick_col(signed, c("p_value", "pvalue", "pval"))

if (is.na(gene_col)) {
  add_issue("ERROR", "missing_gene_column", "Prepared signed statistics has no gene-symbol column.")
}

if (is.na(stat_col) && is.na(effect_col)) {
  add_issue("ERROR", "missing_activity_value", "Prepared signed statistics has no statistic or effect-size column.")
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "activity_network_match_issues.csv"))
  stop("Network matching failed before feature construction.", call. = FALSE)
}

signed_std <- data.frame(
  gene = clean_symbol(signed[[gene_col]]),
  contrast_id = if (!is.na(contrast_col)) clean_text(signed[[contrast_col]]) else "contrast_1",
  activity_value = if (!is.na(stat_col)) as_num(signed[[stat_col]]) else as_num(signed[[effect_col]]),
  effect_size = if (!is.na(effect_col)) as_num(signed[[effect_col]]) else NA_real_,
  p_value = if (!is.na(p_col)) as_num(signed[[p_col]]) else NA_real_,
  adjusted_p_value = if (!is.na(padj_col)) as_num(signed[[padj_col]]) else NA_real_,
  stringsAsFactors = FALSE
)

signed_std <- signed_std[nzchar(signed_std$gene), , drop = FALSE]

if (any(is.na(signed_std$activity_value))) {
  add_issue(
    "WARNING",
    "missing_activity_values",
    paste0(sum(is.na(signed_std$activity_value)), " signed-statistic rows have missing activity values.")
  )
}

signed_std <- signed_std[!is.na(signed_std$activity_value), , drop = FALSE]

normalize_tf_network <- function(df) {
  regulator_col <- pick_col(df, c("regulator", "source", "tf", "transcription_factor"))
  target_col <- pick_col(df, c("target_gene", "target", "gene", "gene_symbol"))
  weight_col <- pick_col(df, c("weight", "mor", "mode_of_regulation", "interaction_weight"))
  source_col <- pick_col(df, c("source_network", "database", "sources", "resource"))
  reference_col <- pick_col(df, c("references", "pmid", "publication", "curation_reference"))
  confidence_col <- pick_col(df, c("confidence", "confidence_score", "curation_effort"))

  if (is.na(regulator_col) || is.na(target_col)) {
    add_issue("ERROR", "malformed_tf_network", "TF network lacks regulator/source or target column.")
    return(data.frame(stringsAsFactors = FALSE))
  }

  weight <- if (!is.na(weight_col)) as_num(df[[weight_col]]) else rep(NA_real_, nrow(df))

  stim_col <- pick_col(df, c("is_stimulation", "stimulation"))
  inhib_col <- pick_col(df, c("is_inhibition", "inhibition"))

  if (all(is.na(weight))) {
    stim <- if (!is.na(stim_col)) tolower(clean_text(df[[stim_col]])) %in% c("true", "1", "yes") else rep(FALSE, nrow(df))
    inhib <- if (!is.na(inhib_col)) tolower(clean_text(df[[inhib_col]])) %in% c("true", "1", "yes") else rep(FALSE, nrow(df))
    weight <- ifelse(inhib & !stim, -1, ifelse(stim & !inhib, 1, 1))
  }

  out <- data.frame(
    network_type = "tf_target",
    regulator = clean_symbol(df[[regulator_col]]),
    target_gene = clean_symbol(df[[target_col]]),
    interaction_weight = weight,
    evidence_source = if (!is.na(source_col)) clean_text(df[[source_col]]) else "CollecTRI",
    reference = if (!is.na(reference_col)) clean_text(df[[reference_col]]) else "",
    confidence_annotation = if (!is.na(confidence_col)) clean_text(df[[confidence_col]]) else "",
    stringsAsFactors = FALSE
  )

  out <- out[nzchar(out$regulator) & nzchar(out$target_gene), , drop = FALSE]
  out$interaction_weight[is.na(out$interaction_weight)] <- 1
  out
}

normalize_pathway_network <- function(df) {
  pathway_col <- pick_col(df, c("pathway", "source", "regulator", "term", "signature"))
  target_col <- pick_col(df, c("target_gene", "target", "gene", "gene_symbol"))
  weight_col <- pick_col(df, c("weight", "coefficient", "score", "mor"))
  source_col <- pick_col(df, c("source_network", "database", "resource"))

  if (is.na(pathway_col) || is.na(target_col)) {
    add_issue("ERROR", "malformed_pathway_network", "Pathway signature table lacks pathway/source or target column.")
    return(data.frame(stringsAsFactors = FALSE))
  }

  weight <- if (!is.na(weight_col)) as_num(df[[weight_col]]) else rep(1, nrow(df))
  weight[is.na(weight)] <- 1

  out <- data.frame(
    network_type = "pathway_signature",
    regulator = clean_text(df[[pathway_col]]),
    target_gene = clean_symbol(df[[target_col]]),
    interaction_weight = weight,
    evidence_source = if (!is.na(source_col)) clean_text(df[[source_col]]) else "PROGENy",
    reference = "",
    confidence_annotation = "",
    stringsAsFactors = FALSE
  )

  out <- out[nzchar(out$regulator) & nzchar(out$target_gene), , drop = FALSE]
  out
}

tf_network <- normalize_tf_network(tf_network_raw)
pathway_network <- normalize_pathway_network(pathway_network_raw)

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "activity_network_match_issues.csv"))
  stop("Network matching failed because network inputs are malformed.", call. = FALSE)
}

match_network <- function(network_df, signed_df) {
  if (nrow(network_df) == 0 || nrow(signed_df) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  matched <- merge(
    network_df,
    signed_df,
    by.x = "target_gene",
    by.y = "gene",
    all = FALSE
  )

  if (nrow(matched) == 0) {
    return(matched)
  }

  matched$signed_target_contribution <- matched$interaction_weight * matched$activity_value

  matched$target_observed_direction <- ifelse(
    matched$activity_value > 0,
    "up",
    ifelse(matched$activity_value < 0, "down", "neutral")
  )

  matched$network_expected_direction <- ifelse(
    matched$interaction_weight > 0,
    "up",
    ifelse(matched$interaction_weight < 0, "down", "neutral")
  )

  matched$direction_agreement <- ifelse(
    matched$target_observed_direction == "neutral" |
      matched$network_expected_direction == "neutral",
    "neutral_or_unknown",
    ifelse(
      matched$target_observed_direction == matched$network_expected_direction,
      "agreement",
      "opposition"
    )
  )

  matched
}

matched_tf <- match_network(tf_network, signed_std)
matched_pathway <- match_network(pathway_network, signed_std)

combined_matched <- rbind(
  matched_tf,
  matched_pathway
)

network_target_counts <- function(network_df) {
  if (nrow(network_df) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  aggregate(
    target_gene ~ network_type + regulator,
    data = unique(network_df[, c("network_type", "regulator", "target_gene")]),
    FUN = length
  )
}

matched_counts <- function(matched_df) {
  if (nrow(matched_df) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  aggregate(
    target_gene ~ network_type + regulator + contrast_id,
    data = unique(matched_df[, c("network_type", "regulator", "contrast_id", "target_gene")]),
    FUN = length
  )
}

target_counts <- network_target_counts(rbind(tf_network, pathway_network))
names(target_counts)[names(target_counts) == "target_gene"] <- "network_targets_total"

matched_target_counts <- matched_counts(combined_matched)
names(matched_target_counts)[names(matched_target_counts) == "target_gene"] <- "measured_targets"

if (nrow(matched_target_counts) > 0) {
  coverage <- merge(
    matched_target_counts,
    target_counts,
    by = c("network_type", "regulator"),
    all.x = TRUE
  )
} else {
  coverage <- data.frame(
    network_type = character(),
    regulator = character(),
    contrast_id = character(),
    measured_targets = integer(),
    network_targets_total = integer(),
    stringsAsFactors = FALSE
  )
}

summarize_numeric <- function(matched_df) {
  if (nrow(matched_df) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  groups <- unique(matched_df[, c("network_type", "regulator", "contrast_id")])
  rows <- vector("list", nrow(groups))

  for (i in seq_len(nrow(groups))) {
    idx <- matched_df$network_type == groups$network_type[i] &
      matched_df$regulator == groups$regulator[i] &
      matched_df$contrast_id == groups$contrast_id[i]

    sub <- matched_df[idx, , drop = FALSE]

    rows[[i]] <- data.frame(
      network_type = groups$network_type[i],
      regulator = groups$regulator[i],
      contrast_id = groups$contrast_id[i],
      positive_weight_targets = sum(sub$interaction_weight > 0, na.rm = TRUE),
      negative_weight_targets = sum(sub$interaction_weight < 0, na.rm = TRUE),
      agreement_targets = sum(sub$direction_agreement == "agreement", na.rm = TRUE),
      opposition_targets = sum(sub$direction_agreement == "opposition", na.rm = TRUE),
      mean_abs_activity_value = mean(abs(sub$activity_value), na.rm = TRUE),
      sum_signed_target_contribution = sum(sub$signed_target_contribution, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}

numeric_summary <- summarize_numeric(combined_matched)

if (nrow(coverage) > 0 && nrow(numeric_summary) > 0) {
  coverage <- merge(
    coverage,
    numeric_summary,
    by = c("network_type", "regulator", "contrast_id"),
    all.x = TRUE
  )
}

coverage$coverage_fraction <- safe_divide(
  coverage$measured_targets,
  coverage$network_targets_total
)

min_tf_targets <- as.integer(param_value(params, "min_regulator_targets", "5"))
min_pathway_targets <- as.integer(param_value(params, "min_pathway_targets", "10"))

coverage$minimum_targets_required <- ifelse(
  coverage$network_type == "tf_target",
  min_tf_targets,
  min_pathway_targets
)

coverage$preliminary_coverage_status <- ifelse(
  coverage$measured_targets >= coverage$minimum_targets_required,
  "sufficient_for_inference",
  "low_coverage"
)

measured_genes <- sort(unique(signed_std$gene))
tf_targets <- unique(tf_network$target_gene)
pathway_targets <- unique(pathway_network$target_gene)

unmatched <- data.frame(
  gene = measured_genes,
  in_tf_target_network = measured_genes %in% tf_targets,
  in_pathway_signature_network = measured_genes %in% pathway_targets,
  stringsAsFactors = FALSE
)

unmatched$match_status <- ifelse(
  unmatched$in_tf_target_network | unmatched$in_pathway_signature_network,
  "represented_in_at_least_one_network",
  "not_represented_in_networks"
)

unmatched_problem <- unmatched[unmatched$match_status == "not_represented_in_networks", , drop = FALSE]

if (nrow(unmatched_problem) > 0) {
  add_issue(
    "WARNING",
    "measured_genes_not_represented_in_networks",
    paste0(nrow(unmatched_problem), " measured genes are absent from both TF and pathway networks.")
  )
}

if (nrow(matched_tf) == 0) {
  add_issue("ERROR", "no_tf_matches", "No measured genes matched the TF-target network.")
}

if (nrow(matched_pathway) == 0) {
  add_issue("ERROR", "no_pathway_matches", "No measured genes matched the pathway-response signatures.")
}

low_cov <- coverage[coverage$preliminary_coverage_status == "low_coverage", , drop = FALSE]
if (nrow(low_cov) > 0) {
  add_issue(
    "WARNING",
    "low_coverage_regulators_or_pathways",
    paste0(nrow(low_cov), " regulator/pathway contrast rows have low target coverage.")
  )
}

write_tsv(matched_tf, file.path(processed_dir, "matched_tf_target_features.tsv"))
write_tsv(matched_pathway, file.path(processed_dir, "matched_pathway_signature_features.tsv"))
write_tsv(combined_matched, file.path(processed_dir, "activity_network_matched_target_features.tsv"))
write_tsv(coverage, file.path(processed_dir, "activity_network_gene_match_summary.tsv"))
write_tsv(unmatched, file.path(processed_dir, "activity_network_unmatched_genes.tsv"))
write_csv(issues, file.path(processed_dir, "activity_network_match_issues.csv"))

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "signed_gene_rows",
    "unique_measured_genes",
    "tf_network_rows",
    "pathway_signature_rows",
    "matched_tf_rows",
    "matched_pathway_rows",
    "combined_matched_rows",
    "regulator_pathway_coverage_rows",
    "genes_absent_from_all_networks",
    "warnings",
    "errors"
  ),
  value = c(
    if (any(issues$severity == "ERROR")) {
      "FAIL"
    } else if (any(issues$severity == "WARNING")) {
      "WARNING"
    } else {
      "PASS"
    },
    node_version,
    nrow(signed_std),
    length(measured_genes),
    nrow(tf_network),
    nrow(pathway_network),
    nrow(matched_tf),
    nrow(matched_pathway),
    nrow(combined_matched),
    nrow(coverage),
    nrow(unmatched_problem),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

status <- summary_df$value[summary_df$metric == "status"]

write_tsv(summary_df, file.path(processed_dir, "activity_network_match_summary.tsv"))
jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "activity_network_match_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

top_coverage <- coverage[order(
  coverage$network_type,
  -coverage$measured_targets,
  coverage$regulator
), , drop = FALSE]

top_coverage <- head(top_coverage, 30)

coverage_rows <- if (nrow(top_coverage) == 0) {
  "<tr><td colspan=\"6\">No matched network coverage rows.</td></tr>"
} else {
  paste(
    apply(top_coverage, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["network_type"]]), "</td>",
        "<td>", html_escape(row[["regulator"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["measured_targets"]]), "</td>",
        "<td>", html_escape(row[["network_targets_total"]]), "</td>",
        "<td>", html_escape(row[["preliminary_coverage_status"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows <- if (nrow(issues) == 0) {
  "<tr><td colspan=\"3\">No issues.</td></tr>"
} else {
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
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Activity network gene matching</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;vertical-align:top;}",
  "th{background:#f3f4f6;text-align:left;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  "</style></head><body>\n",
  "<h1>Activity network gene matching</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Matched signed gene statistics to TF-target and pathway-response networks. ",
  "This node prepares matched target-level features and coverage summaries; it does not infer activity scores.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Measured genes: ", length(measured_genes), "</li>",
  "<li>Matched TF-target rows: ", nrow(matched_tf), "</li>",
  "<li>Matched pathway-signature rows: ", nrow(matched_pathway), "</li>",
  "<li>Measured genes absent from both networks: ", nrow(unmatched_problem), "</li>",
  "</ul>",
  "<h2>Top coverage rows</h2>\n",
  "<table><tr><th>Network</th><th>Regulator/pathway</th><th>Contrast</th><th>Measured targets</th><th>Total network targets</th><th>Status</th></tr>",
  coverage_rows,
  "</table>\n",
  "<h2>Issues</h2>\n",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "activity_network_match_report.html"))

message("Activity network gene matching complete.")
message("Status: ", status)
message("Measured genes: ", length(measured_genes))
message("Matched TF-target rows: ", nrow(matched_tf))
message("Matched pathway-signature rows: ", nrow(matched_pathway))
message("Genes absent from both networks: ", nrow(unmatched_problem))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "Activity network gene matching failed. See data/processed/activity_network_match_issues.csv",
    call. = FALSE
  )
}