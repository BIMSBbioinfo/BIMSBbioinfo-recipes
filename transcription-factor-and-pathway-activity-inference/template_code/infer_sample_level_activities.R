#!/usr/bin/env Rscript
# language: R

node_version <- "infer_sample_level_activities_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

invisible(dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE))
invisible(dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE))

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Required R package not available: jsonlite", call. = FALSE)
}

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
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_csv <- function(x, path) {
  invisible(dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
  write.csv(x, file = path, row.names = FALSE, na = "")
}

first_existing <- function(paths, required = FALSE, label = "input") {
  hits <- paths[file.exists(paths)]
  if (length(hits) > 0) {
    return(hits[1])
  }
  if (required) {
    stop(paste0("No file found for ", label, ". Tried: ", paste(paths, collapse = "; ")), call. = FALSE)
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

as_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

as_bool <- function(x, default = FALSE) {
  value <- tolower(clean_text(x)[1])
  if (!nzchar(value)) {
    return(default)
  }
  if (value %in% c("true", "t", "yes", "y", "1")) {
    return(TRUE)
  }
  if (value %in% c("false", "f", "no", "n", "0")) {
    return(FALSE)
  }
  default
}

fmt_num <- function(x, digits = 3) {
  x <- suppressWarnings(as.numeric(x))
  out <- rep("", length(x))
  ok <- !is.na(x)
  out[ok] <- formatC(x[ok], format = "f", digits = digits)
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

pick_col <- function(df, candidates) {
  original <- names(df)
  lower <- tolower(original)

  for (candidate in candidates) {
    hit <- which(lower == tolower(candidate))
    if (length(hit) > 0) {
      return(original[hit[1]])
    }
  }

  NA_character_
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

safe_t_test_p <- function(x, y) {
  x <- as_num(x)
  y <- as_num(y)
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]

  if (length(x) < 2 || length(y) < 2) {
    return(NA_real_)
  }

  if (stats::sd(x) == 0 && stats::sd(y) == 0) {
    return(NA_real_)
  }

  tryCatch(
    stats::t.test(x, y)$p.value,
    error = function(e) NA_real_
  )
}

collapse_unique <- function(x, max_items = 10) {
  x <- unique(clean_text(x))
  x <- x[nzchar(x)]
  if (length(x) == 0) {
    return("")
  }
  if (length(x) > max_items) {
    x <- c(x[seq_len(max_items)], paste0("plus_", length(x) - max_items, "_more"))
  }
  paste(x, collapse = ";")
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

empty_scores <- data.frame(
  activity_class = character(),
  network_type = character(),
  regulator_or_pathway = character(),
  contrast_id = character(),
  sample_id = character(),
  sample_activity_score = numeric(),
  measured_targets = integer(),
  top_supporting_genes = character(),
  activity_score_method = character(),
  interpretation_caveat = character(),
  stringsAsFactors = FALSE
)

empty_contrasts <- data.frame(
  activity_class = character(),
  network_type = character(),
  regulator_or_pathway = character(),
  contrast_id = character(),
  condition_column = character(),
  case_value = character(),
  control_value = character(),
  case_samples = integer(),
  control_samples = integer(),
  mean_case_activity = numeric(),
  mean_control_activity = numeric(),
  activity_difference = numeric(),
  p_value = numeric(),
  adjusted_p_value = numeric(),
  inferred_case_activity = character(),
  sample_level_call = character(),
  top_supporting_genes = character(),
  stringsAsFactors = FALSE
)

matched_path <- file.path(processed_dir, "activity_network_matched_features_with_coverage.tsv")
params_path <- first_existing(
  c(
    file.path(processed_dir, "activity_inference_parameters_validated.tsv"),
    file.path(processed_dir, "activity_inference_parameters.tsv")
  ),
  required = FALSE,
  label = "activity inference parameters"
)

expr_path <- first_existing(
  c(
    file.path(processed_dir, "prepared_expression_matrix_resolved.tsv"),
    file.path(processed_dir, "activity_expression_matrix_resolved.tsv"),
    file.path(processed_dir, "prepared_expression_matrix.tsv"),
    file.path(processed_dir, "expression_matrix_prepared.tsv"),
    file.path(processed_dir, "activity_expression_matrix.tsv"),
    file.path("input", "expression_matrix.tsv")
  ),
  required = FALSE,
  label = "prepared expression matrix"
)

metadata_path <- first_existing(
  c(
    file.path(processed_dir, "prepared_sample_metadata.tsv"),
    file.path(processed_dir, "prepared_activity_sample_metadata.tsv"),
    file.path(processed_dir, "activity_sample_metadata.tsv"),
    file.path(processed_dir, "sample_metadata_prepared.tsv"),
    file.path("input", "sample_metadata.tsv")
  ),
  required = FALSE,
  label = "sample metadata"
)

contrast_path <- first_existing(
  c(
    file.path(processed_dir, "prepared_activity_contrasts.tsv"),
    file.path(processed_dir, "activity_contrasts_validated.tsv"),
    file.path(processed_dir, "prepared_contrasts.tsv"),
    file.path(processed_dir, "contrasts_prepared.tsv"),
    file.path("input", "contrasts.tsv")
  ),
  required = FALSE,
  label = "contrasts"
)

params <- if (!is.na(params_path)) read_tsv(params_path, required = FALSE) else data.frame(stringsAsFactors = FALSE)
sample_level_enabled <- as_bool(param_value(params, "sample_level_activity_enabled", "TRUE"), TRUE)

skip_reason <- ""

if (!file.exists(matched_path)) {
  add_issue("ERROR", "missing_matched_network_features", matched_path)
} else if (!sample_level_enabled) {
  skip_reason <- "Sample-level activity inference is disabled in parameters."
  add_issue("WARNING", "sample_level_activity_disabled", skip_reason)
} else if (is.na(expr_path)) {
  skip_reason <- "No prepared expression matrix was found."
  add_issue("WARNING", "expression_matrix_missing", skip_reason)
}

if (any(issues$severity == "ERROR")) {
  write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))
  stop("Sample-level activity inference failed before reading expression data.", call. = FALSE)
}

if (nzchar(skip_reason)) {
  sample_scores <- empty_scores
  sample_contrasts <- empty_contrasts
  network_features_used <- data.frame(stringsAsFactors = FALSE)

  status <- "WARNING"
} else {
  matched <- read_tsv(matched_path)
  expr_raw <- read_tsv(expr_path)
  metadata <- if (!is.na(metadata_path)) read_tsv(metadata_path, required = FALSE) else data.frame(stringsAsFactors = FALSE)
  contrasts <- if (!is.na(contrast_path)) read_tsv(contrast_path, required = FALSE) else data.frame(stringsAsFactors = FALSE)

  required_matched_cols <- c(
    "network_type",
    "regulator",
    "contrast_id",
    "target_gene",
    "interaction_weight",
    "coverage_status"
  )

  missing_matched_cols <- setdiff(required_matched_cols, names(matched))
  if (length(missing_matched_cols) > 0) {
    add_issue("ERROR", "missing_matched_feature_columns", paste(missing_matched_cols, collapse = ";"))
  }

  gene_col <- pick_col(expr_raw, c("resolved_gene_symbol", "approved_symbol", "gene_symbol", "gene", "gene_id"))
  if (is.na(gene_col)) {
    add_issue("ERROR", "missing_expression_gene_column", "Expression matrix has no gene-symbol column.")
  }

  if (any(issues$severity == "ERROR")) {
    write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))
    stop("Sample-level activity inference failed before scoring.", call. = FALSE)
  }

  annotation_cols <- c(
    gene_col,
    "ensembl_gene_id",
    "gene_name",
    "gene_biotype",
    "resolved_gene_symbol",
    "approved_symbol",
    "input_gene_symbol"
  )

  candidate_sample_cols <- setdiff(names(expr_raw), annotation_cols)
  numeric_counts <- vapply(candidate_sample_cols, function(col) {
    sum(!is.na(as_num(expr_raw[[col]])))
  }, integer(1))

  sample_cols <- candidate_sample_cols[numeric_counts > 0]

  if (length(sample_cols) == 0) {
    add_issue("ERROR", "no_numeric_expression_sample_columns", "No numeric sample columns were found in the expression matrix.")
    write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))
    stop("Sample-level activity inference failed because expression values are unavailable.", call. = FALSE)
  }

  expr_df <- data.frame(
    gene = clean_symbol(expr_raw[[gene_col]]),
    stringsAsFactors = FALSE
  )

  for (col in sample_cols) {
    expr_df[[col]] <- as_num(expr_raw[[col]])
  }

  expr_df <- expr_df[nzchar(expr_df$gene), , drop = FALSE]

  genes <- sort(unique(expr_df$gene))
  expr_mat <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = length(sample_cols),
    dimnames = list(genes, sample_cols)
  )

  for (gene in genes) {
    idx <- which(expr_df$gene == gene)
    values <- as.matrix(expr_df[idx, sample_cols, drop = FALSE])
    mode(values) <- "numeric"
    expr_mat[gene, ] <- colMeans(values, na.rm = TRUE)
  }

  row_means <- rowMeans(expr_mat, na.rm = TRUE)
  row_sds <- apply(expr_mat, 1, stats::sd, na.rm = TRUE)

  z_mat <- expr_mat
  for (i in seq_len(nrow(z_mat))) {
    if (is.na(row_sds[i]) || row_sds[i] == 0) {
      z_mat[i, ] <- 0
    } else {
      z_mat[i, ] <- (expr_mat[i, ] - row_means[i]) / row_sds[i]
    }
  }

  z_mat[is.na(z_mat)] <- 0

  matched$network_type <- clean_text(matched$network_type)
  matched$regulator <- clean_text(matched$regulator)
  matched$contrast_id <- clean_text(matched$contrast_id)
  matched$target_gene <- clean_symbol(matched$target_gene)
  matched$coverage_status <- clean_text(matched$coverage_status)
  matched$interaction_weight <- as_num(matched$interaction_weight)

  eligible_edges <- matched[
    matched$network_type %in% c("tf_target", "pathway_signature") &
      matched$coverage_status == "sufficient_for_inference" &
      nzchar(matched$regulator) &
      nzchar(matched$target_gene) &
      !is.na(matched$interaction_weight),
    ,
    drop = FALSE
  ]

  eligible_edges <- eligible_edges[eligible_edges$target_gene %in% rownames(z_mat), , drop = FALSE]

  if (nrow(eligible_edges) == 0) {
    add_issue("ERROR", "no_expression_matched_network_edges", "No coverage-passing network edges matched expression-matrix genes.")
    write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))
    stop("Sample-level activity inference failed because no network edges matched expression genes.", call. = FALSE)
  }

  edge_groups <- unique(eligible_edges[, c("network_type", "regulator", "contrast_id", "target_gene"), drop = FALSE])
  collapsed_edges <- vector("list", nrow(edge_groups))

  for (i in seq_len(nrow(edge_groups))) {
    sub <- eligible_edges[
      eligible_edges$network_type == edge_groups$network_type[i] &
        eligible_edges$regulator == edge_groups$regulator[i] &
        eligible_edges$contrast_id == edge_groups$contrast_id[i] &
        eligible_edges$target_gene == edge_groups$target_gene[i],
      ,
      drop = FALSE
    ]

    collapsed_edges[[i]] <- data.frame(
      activity_class = ifelse(edge_groups$network_type[i] == "tf_target", "transcription_factor", "pathway"),
      network_type = edge_groups$network_type[i],
      regulator_or_pathway = edge_groups$regulator[i],
      contrast_id = edge_groups$contrast_id[i],
      target_gene = edge_groups$target_gene[i],
      interaction_weight = mean(sub$interaction_weight, na.rm = TRUE),
      source_rows_collapsed = nrow(sub),
      stringsAsFactors = FALSE
    )
  }

  network_features_used <- do.call(rbind, collapsed_edges)

  activity_groups <- unique(network_features_used[, c(
    "activity_class",
    "network_type",
    "regulator_or_pathway",
    "contrast_id"
  ), drop = FALSE])

  score_rows <- list()
  support_rows <- list()

  for (i in seq_len(nrow(activity_groups))) {
    sub <- network_features_used[
      network_features_used$activity_class == activity_groups$activity_class[i] &
        network_features_used$network_type == activity_groups$network_type[i] &
        network_features_used$regulator_or_pathway == activity_groups$regulator_or_pathway[i] &
        network_features_used$contrast_id == activity_groups$contrast_id[i],
      ,
      drop = FALSE
    ]

    sub <- sub[!is.na(sub$interaction_weight) & sub$interaction_weight != 0, , drop = FALSE]
    sub <- sub[sub$target_gene %in% rownames(z_mat), , drop = FALSE]

    if (nrow(sub) == 0) {
      next
    }

    weights <- sub$interaction_weight
    denominator <- sqrt(sum(weights^2, na.rm = TRUE))

    if (denominator == 0 || is.na(denominator)) {
      next
    }

    gene_z <- z_mat[sub$target_gene, , drop = FALSE]
    sample_scores_numeric <- as.numeric(crossprod(weights, gene_z)) / denominator

    ordered_support <- sub[order(-abs(sub$interaction_weight), sub$target_gene), , drop = FALSE]
    top_support <- head(ordered_support, 10)

    score_rows[[length(score_rows) + 1]] <- data.frame(
      activity_class = activity_groups$activity_class[i],
      network_type = activity_groups$network_type[i],
      regulator_or_pathway = activity_groups$regulator_or_pathway[i],
      contrast_id = activity_groups$contrast_id[i],
      sample_id = sample_cols,
      sample_activity_score = sample_scores_numeric,
      measured_targets = nrow(sub),
      top_supporting_genes = paste(top_support$target_gene, collapse = ";"),
      activity_score_method = "sum(network_weight * sample_gene_z_score) / sqrt(sum(network_weight^2))",
      interpretation_caveat = "Inferred sample-level activity from expression pattern; not a direct measurement or proof of causality.",
      stringsAsFactors = FALSE
    )

    support_rows[[length(support_rows) + 1]] <- data.frame(
      activity_class = activity_groups$activity_class[i],
      network_type = activity_groups$network_type[i],
      regulator_or_pathway = activity_groups$regulator_or_pathway[i],
      contrast_id = activity_groups$contrast_id[i],
      target_gene = ordered_support$target_gene,
      interaction_weight = ordered_support$interaction_weight,
      stringsAsFactors = FALSE
    )
  }

  sample_scores <- if (length(score_rows) > 0) {
    do.call(rbind, score_rows)
  } else {
    empty_scores
  }

  sample_supporting <- if (length(support_rows) > 0) {
    do.call(rbind, support_rows)
  } else {
    data.frame(
      activity_class = character(),
      network_type = character(),
      regulator_or_pathway = character(),
      contrast_id = character(),
      target_gene = character(),
      interaction_weight = numeric(),
      stringsAsFactors = FALSE
    )
  }

  if (nrow(sample_scores) == 0) {
    add_issue("ERROR", "no_sample_level_activity_scores", "No sample-level activity scores were produced.")
    write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))
    stop("Sample-level activity inference failed because no sample scores were produced.", call. = FALSE)
  }

  sample_id_col <- pick_col(metadata, c("sample_id", "sample", "sample_name"))
  if (nrow(metadata) == 0 || is.na(sample_id_col)) {
    metadata_std <- data.frame(
      sample_id = sample_cols,
      condition = "unknown",
      stringsAsFactors = FALSE
    )
    add_issue("WARNING", "sample_metadata_missing_or_malformed", "Sample scores were computed, but condition comparisons cannot be trusted without sample metadata.")
  } else {
    metadata_std <- metadata
    metadata_std$sample_id <- clean_text(metadata[[sample_id_col]])
    metadata_std <- metadata_std[metadata_std$sample_id %in% sample_cols, , drop = FALSE]

    if (nrow(metadata_std) == 0) {
      metadata_std <- data.frame(
        sample_id = sample_cols,
        condition = "unknown",
        stringsAsFactors = FALSE
      )
      add_issue("WARNING", "no_metadata_samples_matched_expression", "No sample metadata rows matched expression matrix columns.")
    }
  }

  if (nrow(contrasts) == 0) {
    condition_col <- pick_col(metadata_std, c("condition", "group", "treatment"))
    if (!is.na(condition_col)) {
      groups <- unique(clean_text(metadata_std[[condition_col]]))
      groups <- groups[nzchar(groups)]
      if (length(groups) == 2) {
        contrasts <- data.frame(
          contrast_id = "auto_condition_contrast",
          condition_column = condition_col,
          case_value = groups[2],
          control_value = groups[1],
          stringsAsFactors = FALSE
        )
      }
    }
  }

  contrast_rows <- list()

  if (nrow(contrasts) == 0) {
    add_issue("WARNING", "contrast_table_missing", "Sample-level scores were written, but condition comparisons were skipped.")
    sample_contrasts <- empty_contrasts
  } else {
    contrast_id_col <- pick_col(contrasts, c("contrast_id", "contrast", "comparison"))
    condition_col_def <- pick_col(contrasts, c("condition_column", "group_column", "factor", "variable"))
    case_col <- pick_col(contrasts, c("case_value", "treated_value", "test_value", "numerator", "case", "treatment"))
    control_col <- pick_col(contrasts, c("control_value", "reference_value", "denominator", "control"))

    for (i in seq_len(nrow(contrasts))) {
      contrast_id <- if (!is.na(contrast_id_col)) clean_text(contrasts[[contrast_id_col]][i]) else "contrast_1"
      condition_col <- if (!is.na(condition_col_def)) clean_text(contrasts[[condition_col_def]][i]) else "condition"
      case_value <- if (!is.na(case_col)) clean_text(contrasts[[case_col]][i]) else "treated"
      control_value <- if (!is.na(control_col)) clean_text(contrasts[[control_col]][i]) else "control"

      if (!condition_col %in% names(metadata_std)) {
        add_issue("WARNING", "contrast_condition_column_missing", paste0("Missing condition column: ", condition_col))
        next
      }

      case_samples <- metadata_std$sample_id[clean_text(metadata_std[[condition_col]]) == case_value]
      control_samples <- metadata_std$sample_id[clean_text(metadata_std[[condition_col]]) == control_value]

      if (length(case_samples) == 0 || length(control_samples) == 0) {
        add_issue("WARNING", "contrast_groups_missing_samples", paste0(contrast_id, ": ", case_value, " vs ", control_value))
        next
      }

      score_groups <- unique(sample_scores[, c(
        "activity_class",
        "network_type",
        "regulator_or_pathway",
        "contrast_id"
      ), drop = FALSE])

      for (j in seq_len(nrow(score_groups))) {
        sub <- sample_scores[
          sample_scores$activity_class == score_groups$activity_class[j] &
            sample_scores$network_type == score_groups$network_type[j] &
            sample_scores$regulator_or_pathway == score_groups$regulator_or_pathway[j] &
            sample_scores$contrast_id == score_groups$contrast_id[j],
          ,
          drop = FALSE
        ]

        case_scores <- sub$sample_activity_score[sub$sample_id %in% case_samples]
        control_scores <- sub$sample_activity_score[sub$sample_id %in% control_samples]

        mean_case <- mean(case_scores, na.rm = TRUE)
        mean_control <- mean(control_scores, na.rm = TRUE)
        diff_value <- mean_case - mean_control
        p_value <- safe_t_test_p(case_scores, control_scores)

        contrast_rows[[length(contrast_rows) + 1]] <- data.frame(
          activity_class = score_groups$activity_class[j],
          network_type = score_groups$network_type[j],
          regulator_or_pathway = score_groups$regulator_or_pathway[j],
          contrast_id = contrast_id,
          condition_column = condition_col,
          case_value = case_value,
          control_value = control_value,
          case_samples = length(case_scores),
          control_samples = length(control_scores),
          mean_case_activity = mean_case,
          mean_control_activity = mean_control,
          activity_difference = diff_value,
          p_value = p_value,
          adjusted_p_value = NA_real_,
          inferred_case_activity = ifelse(diff_value > 0, "higher_in_case", "lower_in_case"),
          sample_level_call = "unadjusted",
          top_supporting_genes = collapse_unique(sub$top_supporting_genes),
          stringsAsFactors = FALSE
        )
      }
    }

    sample_contrasts <- if (length(contrast_rows) > 0) {
      do.call(rbind, contrast_rows)
    } else {
      empty_contrasts
    }

    if (nrow(sample_contrasts) > 0) {
      sample_contrasts$adjusted_p_value <- p.adjust(sample_contrasts$p_value, method = "BH")

      sample_contrasts$sample_level_call <- ifelse(
        !is.na(sample_contrasts$adjusted_p_value) &
          sample_contrasts$adjusted_p_value <= 0.05 &
          abs(sample_contrasts$activity_difference) >= 1,
        paste0("significant_", sample_contrasts$inferred_case_activity),
        ifelse(
          !is.na(sample_contrasts$p_value) &
            sample_contrasts$p_value <= 0.05 &
            abs(sample_contrasts$activity_difference) >= 0.75,
          paste0("nominal_", sample_contrasts$inferred_case_activity),
          "weak_or_uncertain"
        )
      )

      sample_contrasts <- sample_contrasts[order(
        sample_contrasts$adjusted_p_value,
        -abs(sample_contrasts$activity_difference),
        sample_contrasts$activity_class,
        sample_contrasts$regulator_or_pathway
      ), , drop = FALSE]
    }
  }

  write_tsv(sample_supporting, file.path(processed_dir, "sample_level_activity_supporting_genes.tsv"))

  status <- if (any(issues$severity == "ERROR")) {
    "FAIL"
  } else if (any(issues$severity == "WARNING")) {
    "WARNING"
  } else {
    "PASS"
  }
}

write_tsv(sample_scores, file.path(processed_dir, "sample_level_activity_scores.tsv"))
write_tsv(sample_contrasts, file.path(processed_dir, "sample_level_activity_contrasts.tsv"))
write_tsv(network_features_used, file.path(processed_dir, "sample_level_activity_network_features.tsv"))

write_csv(sample_scores, file.path(outputs_dir, "sample_level_activity_scores.csv"))
write_csv(sample_contrasts, file.path(outputs_dir, "sample_level_activity_contrasts.csv"))
write_csv(issues, file.path(processed_dir, "sample_level_activity_issues.csv"))

significant_sample_calls <- if (nrow(sample_contrasts) > 0) {
  sum(grepl("^significant_", sample_contrasts$sample_level_call))
} else {
  0
}

nominal_sample_calls <- if (nrow(sample_contrasts) > 0) {
  sum(grepl("^nominal_", sample_contrasts$sample_level_call))
} else {
  0
}

summary_df <- data.frame(
  metric = c(
    "status",
    "node_version",
    "sample_level_activity_enabled",
    "skip_reason",
    "sample_activity_score_rows",
    "sample_contrast_rows",
    "unique_samples_scored",
    "unique_activities_scored",
    "tf_activities_scored",
    "pathway_activities_scored",
    "significant_sample_level_calls",
    "nominal_sample_level_calls",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    sample_level_enabled,
    skip_reason,
    nrow(sample_scores),
    nrow(sample_contrasts),
    length(unique(sample_scores$sample_id)),
    length(unique(paste(sample_scores$activity_class, sample_scores$regulator_or_pathway))),
    length(unique(sample_scores$regulator_or_pathway[sample_scores$activity_class == "transcription_factor"])),
    length(unique(sample_scores$regulator_or_pathway[sample_scores$activity_class == "pathway"])),
    significant_sample_calls,
    nominal_sample_calls,
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary_df, file.path(processed_dir, "sample_level_activity_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary_df$value, summary_df$metric)),
  path = file.path(processed_dir, "sample_level_activity_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

top_contrasts <- head(sample_contrasts, 40)

contrast_rows_html <- if (nrow(top_contrasts) == 0) {
  "<tr><td colspan=\"9\">No sample-level condition contrasts were produced.</td></tr>"
} else {
  paste(
    apply(top_contrasts, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["activity_class"]]), "</td>",
        "<td>", html_escape(row[["regulator_or_pathway"]]), "</td>",
        "<td>", html_escape(row[["contrast_id"]]), "</td>",
        "<td>", html_escape(row[["case_value"]]), " vs ", html_escape(row[["control_value"]]), "</td>",
        "<td>", html_escape(fmt_num(row[["mean_case_activity"]], 3)), "</td>",
        "<td>", html_escape(fmt_num(row[["mean_control_activity"]], 3)), "</td>",
        "<td>", html_escape(fmt_num(row[["activity_difference"]], 3)), "</td>",
        "<td>", html_escape(fmt_num(row[["adjusted_p_value"]], 4)), "</td>",
        "<td>", html_escape(row[["sample_level_call"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

issue_rows_html <- if (nrow(issues) == 0) {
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
  "<html><head><meta charset=\"utf-8\"><title>Sample-level activity inference</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:24px;color:#222;}",
  "table{border-collapse:collapse;width:100%;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px;font-size:13px;vertical-align:top;}",
  "th{background:#f3f4f6;text-align:left;}",
  "code{background:#f6f8fa;padding:1px 4px;border-radius:3px;}",
  "</style></head><body>\n",
  "<h1>Sample-level activity inference</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<p>Sample-level activities are inferred from expression z-scores and TF/pathway network weights. ",
  "They are not direct measurements and are not proof of causality.</p>\n",
  "<h2>Summary</h2>\n",
  "<ul>",
  "<li>Sample activity score rows: ", nrow(sample_scores), "</li>",
  "<li>Condition contrast rows: ", nrow(sample_contrasts), "</li>",
  "<li>Unique samples scored: ", length(unique(sample_scores$sample_id)), "</li>",
  "<li>Significant sample-level calls: ", significant_sample_calls, "</li>",
  "</ul>",
  "<h2>Top sample-level contrasts</h2>",
  "<table><tr><th>Class</th><th>Activity</th><th>Contrast</th><th>Groups</th><th>Case mean</th><th>Control mean</th><th>Difference</th><th>Adjusted p</th><th>Call</th></tr>",
  contrast_rows_html,
  "</table>",
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows_html,
  "</table>",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "sample_level_activity_report.html"))

message("Sample-level activity inference complete.")
message("Status: ", status)
message("Sample activity score rows: ", nrow(sample_scores))
message("Sample contrast rows: ", nrow(sample_contrasts))
message("Unique samples scored: ", length(unique(sample_scores$sample_id)))
message("Unique activities scored: ", length(unique(paste(sample_scores$activity_class, sample_scores$regulator_or_pathway))))
message("Significant sample-level calls: ", significant_sample_calls)
message("Nominal sample-level calls: ", nominal_sample_calls)
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop(
    "Sample-level activity inference failed. See data/processed/sample_level_activity_issues.csv",
    call. = FALSE
  )
}