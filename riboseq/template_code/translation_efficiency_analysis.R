#!/usr/bin/env Rscript

outdir <- "translation_efficiency_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "contrasts"), recursive = TRUE, showWarnings = FALSE)

fdr_threshold <- 0.05
pseudocount <- 1

first_existing <- function(paths) {
  for (path in paths) {
    if (!is.na(path) && file.exists(path)) {
      return(path)
    }
  }
  return(NA_character_)
}

write_tsv <- function(x, path) {
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

json_get_string <- function(path, key) {
  if (is.na(path) || !file.exists(path)) {
    return(NA_character_)
  }

  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  pattern <- paste0('"', key, '"\\s*:\\s*"([^"]*)"')
  hit <- regexec(pattern, txt, perl = TRUE)
  value <- regmatches(txt, hit)[[1]]

  if (length(value) >= 2) {
    return(value[2])
  }

  return(NA_character_)
}

json_get_bool <- function(path, key) {
  if (is.na(path) || !file.exists(path)) {
    return(NA)
  }

  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  pattern <- paste0('"', key, '"\\s*:\\s*(true|false|TRUE|FALSE)')
  hit <- regexec(pattern, txt, perl = TRUE)
  value <- regmatches(txt, hit)[[1]]

  if (length(value) >= 2) {
    return(tolower(value[2]) == "true")
  }

  return(NA)
}

write_status <- function(status, reason, extra = list()) {
  status_path <- file.path(outdir, "translation_efficiency_status.json")

  entries <- c(
    paste0('  "status": "', status, '"'),
    paste0('  "reason": "', gsub('"', '\\"', reason), '"'),
    paste0('  "fdr_threshold": ', fdr_threshold)
  )

  if (length(extra) > 0) {
    for (name in names(extra)) {
      value <- extra[[name]]
      if (is.numeric(value) || is.integer(value)) {
        entries <- c(entries, paste0('  "', name, '": ', value))
      } else if (is.logical(value)) {
        entries <- c(entries, paste0('  "', name, '": ', tolower(as.character(value))))
      } else {
        entries <- c(entries, paste0('  "', name, '": "', gsub('"', '\\"', as.character(value)), '"'))
      }
    }
  }

  writeLines(
    c("{", paste(entries, collapse = ",\n"), "}"),
    status_path
  )
}

write_skipped_report <- function(reason, extra = list()) {
  write_status("skipped", reason, extra)

  skipped <- data.frame(
    contrast_name = "",
    status = "skipped",
    reason = reason,
    tested_genes = 0,
    significant_genes = 0,
    deseq2_status = "not_run",
    deseq2_message = "",
    stringsAsFactors = FALSE
  )

  write_tsv(skipped, file.path(outdir, "translation_efficiency_summary.tsv"))

  html <- paste0(
    "<!doctype html>\n<html><head><meta charset=\"utf-8\">",
    "<title>Translation Efficiency Analysis</title></head><body>",
    "<h1>Translation Efficiency Analysis</h1>",
    "<p><strong>Status:</strong> skipped</p>",
    "<p>", reason, "</p>",
    "</body></html>\n"
  )

  writeLines(html, file.path(outdir, "report_index.html"))
  message(reason)
  quit(save = "no", status = 0)
}

read_table_if_exists <- function(path) {
  if (is.na(path) || !file.exists(path)) {
    return(NULL)
  }

  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
}

pick_col <- function(df, candidates) {
  if (is.null(df)) {
    return(NA_character_)
  }

  for (candidate in candidates) {
    if (candidate %in% colnames(df)) {
      return(candidate)
    }
  }

  lowered <- setNames(colnames(df), tolower(colnames(df)))
  for (candidate in candidates) {
    if (tolower(candidate) %in% names(lowered)) {
      return(lowered[[tolower(candidate)]])
    }
  }

  return(NA_character_)
}

is_numericish <- function(values) {
  raw <- trimws(as.character(values))
  raw <- raw[!is.na(raw) & raw != ""]

  if (length(raw) == 0) {
    return(FALSE)
  }

  nums <- suppressWarnings(as.numeric(raw))
  all(!is.na(nums))
}

read_count_matrix <- function(path, preferred_samples = character()) {
  df <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (ncol(df) < 2) {
    stop("Count matrix must contain an ID column and sample count columns: ", path, call. = FALSE)
  }

  feature_col <- pick_col(df, c("feature_id", "gene_id", "transcript_id", "id"))
  if (is.na(feature_col)) {
    feature_col <- colnames(df)[1]
  }

  feature_id <- trimws(as.character(df[[feature_col]]))

  if (any(is.na(feature_id) | feature_id == "")) {
    stop("Count matrix contains empty feature IDs: ", path, call. = FALSE)
  }

  if (anyDuplicated(feature_id)) {
    duplicated_ids <- unique(feature_id[duplicated(feature_id)])
    stop(
      "Count matrix contains duplicated feature IDs: ",
      paste(head(duplicated_ids, 10), collapse = ", "),
      call. = FALSE
    )
  }

  preferred_samples <- unique(preferred_samples[!is.na(preferred_samples) & preferred_samples != ""])
  sample_cols <- preferred_samples[preferred_samples %in% colnames(df)]

  if (length(sample_cols) == 0) {
    non_sample_cols <- c(
      feature_col,
      "gene_name",
      "gene_symbol",
      "symbol",
      "description",
      "chromosome",
      "seqnames",
      "start",
      "end",
      "strand",
      "biotype",
      "type"
    )

    candidates <- setdiff(colnames(df), non_sample_cols)
    sample_cols <- candidates[vapply(df[candidates], is_numericish, logical(1))]
  }

  if (length(sample_cols) == 0) {
    stop("No numeric sample count columns detected in: ", path, call. = FALSE)
  }

  mat <- matrix(
    NA_real_,
    nrow = nrow(df),
    ncol = length(sample_cols),
    dimnames = list(feature_id, sample_cols)
  )

  for (sample in sample_cols) {
    raw <- trimws(as.character(df[[sample]]))
    numeric_values <- suppressWarnings(as.numeric(raw))
    bad <- which(is.na(numeric_values) & !is.na(raw) & raw != "")

    if (length(bad) > 0) {
      examples <- paste(head(unique(raw[bad]), 5), collapse = ", ")
      stop(
        "Non-numeric values found in sample column '",
        sample,
        "' of ",
        path,
        ". Examples: ",
        examples,
        call. = FALSE
      )
    }

    numeric_values[is.na(numeric_values)] <- 0

    if (any(numeric_values < 0)) {
      stop("Negative counts found in sample column '", sample, "' of ", path, call. = FALSE)
    }

    mat[, sample] <- numeric_values
  }

  return(mat)
}

to_cpm <- function(mat) {
  lib <- colSums(mat)
  lib[lib <= 0] <- 1
  sweep(mat, 2, lib, "/") * 1e6
}

condition_from_coldata <- function(sample, coldata) {
  if (is.null(coldata)) {
    return(NA_character_)
  }

  sample_col <- pick_col(coldata, c("sample", "sample_id", "name"))
  condition_col <- pick_col(coldata, c("condition", "sample_type", "group", "treatment"))

  if (is.na(sample_col) || is.na(condition_col)) {
    return(NA_character_)
  }

  idx <- which(coldata[[sample_col]] == sample)
  if (length(idx) == 0) {
    return(NA_character_)
  }

  as.character(coldata[[condition_col]][idx[1]])
}

clean_base_sample <- function(x) {
  sub("(_RIBO|_RPF|_RNA|_RNASEQ)$", "", x, ignore.case = TRUE)
}

build_pairs <- function(matched, ribo_coldata, rna_coldata, ribo_samples = NULL, rna_samples = NULL) {
  if (!is.null(matched) && nrow(matched) > 0) {
    ribo_col <- pick_col(matched, c("riboseq_sample", "ribo_sample", "rpf_sample", "riboseq", "ribo"))
    rna_col <- pick_col(matched, c("rnaseq_sample", "rna_sample", "mrna_sample", "rnaseq", "rna"))
    pair_col <- pick_col(matched, c("pair_id", "matched_pair", "biological_sample", "sample_id", "sample"))
    condition_col <- pick_col(matched, c("condition", "sample_type", "group", "treatment"))

    if (!is.na(ribo_col) && !is.na(rna_col)) {
      pair_id <- if (is.na(pair_col)) paste0("pair_", seq_len(nrow(matched))) else matched[[pair_col]]
      condition <- if (is.na(condition_col)) rep(NA_character_, nrow(matched)) else matched[[condition_col]]

      return(data.frame(
        pair_id = as.character(pair_id),
        riboseq_sample = as.character(matched[[ribo_col]]),
        rnaseq_sample = as.character(matched[[rna_col]]),
        condition = as.character(condition),
        stringsAsFactors = FALSE
      ))
    }
  }

  if (!is.null(ribo_coldata) && !is.null(rna_coldata)) {
    ribo_sample_col <- pick_col(ribo_coldata, c("sample", "sample_id", "name"))
    rna_sample_col <- pick_col(rna_coldata, c("sample", "sample_id", "name"))
    ribo_bio_col <- pick_col(ribo_coldata, c("biological_sample", "pair_id", "sample_base", "sample_id"))
    rna_bio_col <- pick_col(rna_coldata, c("biological_sample", "pair_id", "sample_base", "sample_id"))
    ribo_condition_col <- pick_col(ribo_coldata, c("condition", "sample_type", "group", "treatment"))

    if (!is.na(ribo_sample_col) && !is.na(rna_sample_col) && !is.na(ribo_bio_col) && !is.na(rna_bio_col)) {
      ribo_df <- data.frame(
        bio = as.character(ribo_coldata[[ribo_bio_col]]),
        riboseq_sample = as.character(ribo_coldata[[ribo_sample_col]]),
        condition = if (is.na(ribo_condition_col)) NA_character_ else as.character(ribo_coldata[[ribo_condition_col]]),
        stringsAsFactors = FALSE
      )

      rna_df <- data.frame(
        bio = as.character(rna_coldata[[rna_bio_col]]),
        rnaseq_sample = as.character(rna_coldata[[rna_sample_col]]),
        stringsAsFactors = FALSE
      )

      merged <- merge(ribo_df, rna_df, by = "bio")

      if (nrow(merged) > 0) {
        return(data.frame(
          pair_id = merged$bio,
          riboseq_sample = merged$riboseq_sample,
          rnaseq_sample = merged$rnaseq_sample,
          condition = merged$condition,
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  if (!is.null(ribo_samples) && !is.null(rna_samples)) {
    ribo_base <- clean_base_sample(ribo_samples)
    rna_base <- clean_base_sample(rna_samples)
    shared <- intersect(ribo_base, rna_base)

    rows <- list()

    for (base in shared) {
      ribo_sample <- ribo_samples[which(ribo_base == base)[1]]
      rna_sample <- rna_samples[which(rna_base == base)[1]]

      rows[[length(rows) + 1]] <- data.frame(
        pair_id = base,
        riboseq_sample = ribo_sample,
        rnaseq_sample = rna_sample,
        condition = condition_from_coldata(ribo_sample, ribo_coldata),
        stringsAsFactors = FALSE
      )
    }

    if (length(rows) > 0) {
      return(do.call(rbind, rows))
    }
  }

  data.frame(
    pair_id = character(),
    riboseq_sample = character(),
    rnaseq_sample = character(),
    condition = character(),
    stringsAsFactors = FALSE
  )
}

parse_contrasts <- function(path) {
  if (is.na(path) || !file.exists(path)) {
    return(data.frame())
  }

  raw <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (nrow(raw) == 0) {
    return(data.frame())
  }

  rows <- list()

  for (i in seq_len(nrow(raw))) {
    row <- raw[i, , drop = FALSE]

    contrast_name <- if ("contrast_name" %in% colnames(raw)) {
      as.character(row$contrast_name)
    } else if ("contrast" %in% colnames(raw)) {
      as.character(row$contrast)
    } else {
      paste0("contrast_", i)
    }

    variable <- if ("variable" %in% colnames(raw)) {
      as.character(row$variable)
    } else {
      "condition"
    }

    numerator <- NA_character_
    denominator <- NA_character_

    if (all(c("numerator", "denominator") %in% colnames(raw))) {
      numerator <- as.character(row$numerator)
      denominator <- as.character(row$denominator)
    } else if (all(c("case", "control") %in% colnames(raw))) {
      numerator <- as.character(row$case)
      denominator <- as.character(row$control)
    } else if (all(c("treatment", "control") %in% colnames(raw))) {
      numerator <- as.character(row$treatment)
      denominator <- as.character(row$control)
    } else if (all(c("treatment_label", "control_label") %in% colnames(raw))) {
      numerator <- as.character(row$treatment_label)
      denominator <- as.character(row$control_label)
    }

    rows[[length(rows) + 1]] <- data.frame(
      contrast_name = contrast_name,
      variable = variable,
      numerator = numerator,
      denominator = denominator,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}

run_deseq_interaction <- function(raw_ribo, raw_rna, genes, pairs_sub, numerator, denominator) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    return(list(ok = FALSE, error = "DESeq2 is not installed."))
  }

  rna_counts <- raw_rna[genes, pairs_sub$rnaseq_sample, drop = FALSE]
  ribo_counts <- raw_ribo[genes, pairs_sub$riboseq_sample, drop = FALSE]

  colnames(rna_counts) <- paste0(make.names(pairs_sub$pair_id, unique = TRUE), "__RNA")
  colnames(ribo_counts) <- paste0(make.names(pairs_sub$pair_id, unique = TRUE), "__RPF")

  combined <- round(cbind(rna_counts, ribo_counts))
  storage.mode(combined) <- "integer"

  keep <- rowSums(combined) >= 10
  combined <- combined[keep, , drop = FALSE]

  if (nrow(combined) < 2) {
    return(list(ok = FALSE, error = "Too few genes with sufficient counts for DESeq2 interaction analysis."))
  }

  coldata <- data.frame(
    sample = colnames(combined),
    assay = factor(
      c(rep("RNA", nrow(pairs_sub)), rep("RPF", nrow(pairs_sub))),
      levels = c("RNA", "RPF")
    ),
    condition = factor(
      c(pairs_sub$condition, pairs_sub$condition),
      levels = c(denominator, numerator)
    ),
    stringsAsFactors = FALSE
  )

  rownames(coldata) <- coldata$sample

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = combined,
    colData = coldata,
    design = ~ condition + assay + condition:assay
  )

  fits <- c("parametric", "local", "mean")
  fit_used <- NA_character_
  fitted <- NULL
  last_error <- NULL

  for (fit in fits) {
    fitted <- tryCatch(
      DESeq2::DESeq(dds, fitType = fit, quiet = TRUE),
      error = function(e) {
        last_error <<- conditionMessage(e)
        NULL
      }
    )

    if (!is.null(fitted)) {
      fit_used <- fit
      break
    }
  }

  if (is.null(fitted)) {
    return(list(ok = FALSE, error = last_error))
  }

  result_names <- DESeq2::resultsNames(fitted)
  interaction_names <- grep("condition.*assay|assay.*condition", result_names, value = TRUE)

  if (length(interaction_names) == 0) {
    return(list(
      ok = FALSE,
      error = paste("No interaction coefficient found. Available coefficients:", paste(result_names, collapse = ", "))
    ))
  }

  coef_name <- interaction_names[length(interaction_names)]
  res <- as.data.frame(DESeq2::results(fitted, name = coef_name))
  res$feature_id <- rownames(res)

  list(ok = TRUE, results = res, coefficient = coef_name, fit_type = fit_used)
}

plot_volcano <- function(results, path, title) {
  png(path, width = 1000, height = 800)

  pcol <- if ("deseq2_padj" %in% colnames(results) && any(!is.na(results$deseq2_padj))) {
    "deseq2_padj"
  } else {
    "te_padj"
  }

  x <- results$delta_log2_te
  y <- -log10(results[[pcol]])
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) == 0) {
    plot.new()
    text(0.5, 0.5, "No finite values available")
  } else {
    sig <- results[[pcol]] < fdr_threshold & abs(x) >= 1
    sig[is.na(sig)] <- FALSE

    plot(
      x[ok],
      y[ok],
      pch = 16,
      col = ifelse(sig[ok], "#C23B22", "#666666"),
      xlab = "Delta log2 translation efficiency",
      ylab = paste0("-log10(", pcol, ")"),
      main = title
    )
    abline(v = c(-1, 1), lty = 2, col = "#999999")
    abline(h = -log10(fdr_threshold), lty = 2, col = "#999999")
  }

  dev.off()
}

plot_te_scatter <- function(results, path, title) {
  png(path, width = 900, height = 900)

  x <- results$mean_log2_te_denominator
  y <- results$mean_log2_te_numerator
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) == 0) {
    plot.new()
    text(0.5, 0.5, "No finite values available")
  } else {
    plot(
      x[ok],
      y[ok],
      pch = 16,
      col = "#3366AA",
      xlab = "Mean log2 TE in denominator group",
      ylab = "Mean log2 TE in numerator group",
      main = title
    )
    abline(0, 1, lty = 2, col = "#999999")
  }

  dev.off()
}

branch_status_path <- first_existing(c(
  "summarize_matched_rnaseq_branch/matched_rnaseq_branch_status.json",
  "check_matched_rnaseq_branch/rnaseq_branch_status.json",
  "validate_riboseq_inputs/optional_branch_status.json"
))

branch_status <- json_get_string(branch_status_path, "status")
branch_ready <- json_get_bool(branch_status_path, "ready_for_translation_efficiency")

if (!is.na(branch_status) && toupper(branch_status) == "SKIPPED") {
  write_skipped_report(
    "Matched RNA-seq branch is marked SKIPPED, so translation-efficiency analysis was not run.",
    list(branch_status_file = branch_status_path)
  )
}

raw_ribo_path <- first_existing(c(
  "validate_rpf_count_data/riboseq_rpf_counts.tsv",
  "build_rpf_count_matrix/riboseq_rpf_counts.tsv"
))

raw_rna_path <- first_existing(c(
  "validate_rpf_count_data/rnaseq_gene_counts.tsv",
  "build_rpf_count_matrix/rnaseq_gene_counts.tsv"
))

norm_ribo_path <- first_existing(c(
  "normalize_rpf_counts/riboseq/riboseq_normalized_counts.tsv"
))

norm_rna_path <- first_existing(c(
  "normalize_rpf_counts/rnaseq/rnaseq_normalized_counts.tsv"
))

matched_path <- first_existing(c(
  "summarize_matched_rnaseq_branch/matched_riboseq_rnaseq_samples.tsv",
  "check_matched_rnaseq_branch/checked_matched_riboseq_rnaseq_samples.tsv",
  "validate_rpf_count_data/matched_riboseq_rnaseq_samples.tsv",
  "build_rpf_count_matrix/matched_riboseq_rnaseq_samples.tsv",
  "prepare_sample_metadata/matched_riboseq_rnaseq_samples.tsv"
))

ribo_coldata_path <- first_existing(c(
  "validate_rpf_count_data/riboseq_coldata.tsv",
  "build_rpf_count_matrix/riboseq_coldata.tsv",
  "prepare_sample_metadata/riboseq_coldata.tsv"
))

rna_coldata_path <- first_existing(c(
  "validate_rpf_count_data/rnaseq_coldata.tsv",
  "build_rpf_count_matrix/rnaseq_coldata.tsv",
  "prepare_sample_metadata/rnaseq_coldata.tsv"
))

contrasts_path <- first_existing(c(
  "validate_rpf_count_data/contrasts.tsv",
  "build_rpf_count_matrix/contrasts.tsv",
  "prepare_sample_metadata/contrasts.tsv"
))

if (is.na(raw_ribo_path)) {
  stop("Ribo-seq RPF count matrix was not found.", call. = FALSE)
}

if (is.na(raw_rna_path)) {
  write_skipped_report(
    "Matched RNA-seq count matrix was not found; translation-efficiency analysis requires the optional RNA-seq branch.",
    list(branch_status_file = branch_status_path)
  )
}

if (!is.na(branch_ready) && !branch_ready) {
  required_files_present <- !is.na(raw_ribo_path) &&
    !is.na(raw_rna_path) &&
    !is.na(matched_path)

  if (!required_files_present) {
    write_skipped_report(
      "Matched RNA-seq branch is not ready and required TE input files are missing.",
      list(branch_status_file = branch_status_path)
    )
  }
}

matched <- read_table_if_exists(matched_path)
ribo_coldata <- read_table_if_exists(ribo_coldata_path)
rna_coldata <- read_table_if_exists(rna_coldata_path)

initial_pairs <- build_pairs(matched, ribo_coldata, rna_coldata)

raw_ribo_obj <- read_count_matrix(raw_ribo_path, initial_pairs$riboseq_sample)
raw_rna_obj <- read_count_matrix(raw_rna_path, initial_pairs$rnaseq_sample)

raw_ribo <- raw_ribo_obj
raw_rna <- raw_rna_obj

pairs <- build_pairs(
  matched = matched,
  ribo_coldata = ribo_coldata,
  rna_coldata = rna_coldata,
  ribo_samples = colnames(raw_ribo),
  rna_samples = colnames(raw_rna)
)

for (i in seq_len(nrow(pairs))) {
  if (is.na(pairs$condition[i]) || pairs$condition[i] == "") {
    pairs$condition[i] <- condition_from_coldata(pairs$riboseq_sample[i], ribo_coldata)
  }
}

pairs <- pairs[
  pairs$riboseq_sample %in% colnames(raw_ribo) &
    pairs$rnaseq_sample %in% colnames(raw_rna) &
    !is.na(pairs$condition) &
    pairs$condition != "",
  ,
  drop = FALSE
]

if (nrow(pairs) == 0) {
  write_skipped_report(
    "No usable matched Ribo-seq/RNA-seq sample pairs were found.",
    list(branch_status_file = branch_status_path)
  )
}

raw_ribo <- raw_ribo[, pairs$riboseq_sample, drop = FALSE]
raw_rna <- raw_rna[, pairs$rnaseq_sample, drop = FALSE]

norm_ribo <- if (!is.na(norm_ribo_path) && file.exists(norm_ribo_path)) {
  read_count_matrix(norm_ribo_path, pairs$riboseq_sample)
} else {
  to_cpm(raw_ribo)
}

norm_rna <- if (!is.na(norm_rna_path) && file.exists(norm_rna_path)) {
  read_count_matrix(norm_rna_path, pairs$rnaseq_sample)
} else {
  to_cpm(raw_rna)
}

common_genes <- Reduce(intersect, list(
  rownames(raw_ribo),
  rownames(raw_rna),
  rownames(norm_ribo),
  rownames(norm_rna)
))

if (length(common_genes) == 0) {
  write_skipped_report(
    "No shared genes were found between Ribo-seq and RNA-seq count matrices.",
    list(branch_status_file = branch_status_path)
  )
}

raw_ribo <- raw_ribo[common_genes, , drop = FALSE]
raw_rna <- raw_rna[common_genes, , drop = FALSE]
norm_ribo <- norm_ribo[common_genes, , drop = FALSE]
norm_rna <- norm_rna[common_genes, , drop = FALSE]

te_mat <- matrix(
  NA_real_,
  nrow = length(common_genes),
  ncol = nrow(pairs),
  dimnames = list(common_genes, pairs$pair_id)
)

for (i in seq_len(nrow(pairs))) {
  te_mat[, i] <- log2(
    (norm_ribo[, pairs$riboseq_sample[i]] + pseudocount) /
      (norm_rna[, pairs$rnaseq_sample[i]] + pseudocount)
  )
}

write_tsv(
  data.frame(feature_id = rownames(te_mat), te_mat, check.names = FALSE),
  file.path(outdir, "per_sample_log2_translation_efficiency.tsv")
)

write_tsv(pairs, file.path(outdir, "matched_te_samples.tsv"))

contrasts <- parse_contrasts(contrasts_path)

if (nrow(contrasts) == 0) {
  write_skipped_report(
    "No usable contrast table was found for translation-efficiency analysis.",
    list(branch_status_file = branch_status_path)
  )
}

summary_rows <- list()
contrast_links <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast_name <- contrasts$contrast_name[i]
  variable <- contrasts$variable[i]
  numerator <- contrasts$numerator[i]
  denominator <- contrasts$denominator[i]

  if (is.na(variable) || variable == "") {
    variable <- "condition"
  }

  safe_name <- gsub("[^A-Za-z0-9_.-]+", "_", contrast_name)
  contrast_dir <- file.path(outdir, "contrasts", safe_name)
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  if (variable != "condition") {
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      contrast_name = contrast_name,
      status = "skipped",
      reason = paste0("Only condition contrasts are supported; got variable=", variable),
      tested_genes = 0,
      significant_genes = 0,
      deseq2_status = "not_run",
      deseq2_message = "",
      stringsAsFactors = FALSE
    )
    next
  }

  if (is.na(numerator) || is.na(denominator) || numerator == "" || denominator == "") {
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      contrast_name = contrast_name,
      status = "skipped",
      reason = "Contrast is missing numerator/denominator labels.",
      tested_genes = 0,
      significant_genes = 0,
      deseq2_status = "not_run",
      deseq2_message = "",
      stringsAsFactors = FALSE
    )
    next
  }

  case_idx <- which(pairs$condition == numerator)
  control_idx <- which(pairs$condition == denominator)

  if (length(case_idx) == 0 || length(control_idx) == 0) {
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      contrast_name = contrast_name,
      status = "skipped",
      reason = "No matched TE samples found for one or both contrast groups.",
      tested_genes = 0,
      significant_genes = 0,
      deseq2_status = "not_run",
      deseq2_message = "",
      stringsAsFactors = FALSE
    )
    next
  }

  mean_case <- rowMeans(te_mat[, case_idx, drop = FALSE], na.rm = TRUE)
  mean_control <- rowMeans(te_mat[, control_idx, drop = FALSE], na.rm = TRUE)
  delta <- mean_case - mean_control

  pvals <- rep(NA_real_, nrow(te_mat))

  if (length(case_idx) >= 2 && length(control_idx) >= 2) {
    for (g in seq_len(nrow(te_mat))) {
      x <- te_mat[g, case_idx]
      y <- te_mat[g, control_idx]

      if (sum(is.finite(x)) >= 2 && sum(is.finite(y)) >= 2) {
        pvals[g] <- tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
      }
    }
  }

  results <- data.frame(
    feature_id = rownames(te_mat),
    mean_log2_te_numerator = mean_case,
    mean_log2_te_denominator = mean_control,
    delta_log2_te = delta,
    te_pvalue = pvals,
    te_padj = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )

  deseq_result <- run_deseq_interaction(
    raw_ribo = raw_ribo,
    raw_rna = raw_rna,
    genes = rownames(te_mat),
    pairs_sub = pairs[c(control_idx, case_idx), , drop = FALSE],
    numerator = numerator,
    denominator = denominator
  )

  if (isTRUE(deseq_result$ok)) {
    de <- deseq_result$results[, c("feature_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
    colnames(de) <- c(
      "feature_id",
      "deseq2_baseMean",
      "deseq2_log2FoldChange",
      "deseq2_lfcSE",
      "deseq2_stat",
      "deseq2_pvalue",
      "deseq2_padj"
    )

    results <- merge(results, de, by = "feature_id", all.x = TRUE)
    deseq2_status <- "ok"
    deseq2_message <- paste0("coefficient=", deseq_result$coefficient, "; fitType=", deseq_result$fit_type)
  } else {
    results$deseq2_baseMean <- NA_real_
    results$deseq2_log2FoldChange <- NA_real_
    results$deseq2_lfcSE <- NA_real_
    results$deseq2_stat <- NA_real_
    results$deseq2_pvalue <- NA_real_
    results$deseq2_padj <- NA_real_
    deseq2_status <- "failed"
    deseq2_message <- deseq_result$error
  }

  results <- results[order(results$te_padj, -abs(results$delta_log2_te), na.last = TRUE), ]

  write_tsv(results, file.path(contrast_dir, "translation_efficiency_results.tsv"))

  sig <- results[
    (!is.na(results$te_padj) & results$te_padj < fdr_threshold) |
      (!is.na(results$deseq2_padj) & results$deseq2_padj < fdr_threshold),
    ,
    drop = FALSE
  ]

  write_tsv(sig, file.path(contrast_dir, "significant_translation_efficiency_results.tsv"))

  plot_volcano(
    results,
    file.path(contrast_dir, "translation_efficiency_volcano.png"),
    paste0("Translation efficiency: ", contrast_name)
  )

  plot_te_scatter(
    results,
    file.path(contrast_dir, "translation_efficiency_scatter.png"),
    paste0("Translation efficiency: ", contrast_name)
  )

  writeLines(
    paste0(
      "<!doctype html>\n<html><head><meta charset=\"utf-8\">",
      "<title>Translation Efficiency: ", contrast_name, "</title></head><body>",
      "<h1>Translation Efficiency: ", contrast_name, "</h1>",
      "<p><strong>Numerator:</strong> ", numerator, "</p>",
      "<p><strong>Denominator:</strong> ", denominator, "</p>",
      "<p><strong>DESeq2 interaction status:</strong> ", deseq2_status, "</p>",
      "<p>", deseq2_message, "</p>",
      "<ul>",
      "<li><a href=\"translation_efficiency_results.tsv\">Translation efficiency results</a></li>",
      "<li><a href=\"significant_translation_efficiency_results.tsv\">Significant TE results</a></li>",
      "<li><a href=\"translation_efficiency_volcano.png\">Volcano plot</a></li>",
      "<li><a href=\"translation_efficiency_scatter.png\">TE scatter plot</a></li>",
      "</ul>",
      "</body></html>\n"
    ),
    file.path(contrast_dir, "report.html")
  )

  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    contrast_name = contrast_name,
    status = "ok",
    reason = "",
    tested_genes = nrow(results),
    significant_genes = nrow(sig),
    deseq2_status = deseq2_status,
    deseq2_message = deseq2_message,
    stringsAsFactors = FALSE
  )

  contrast_links[[length(contrast_links) + 1]] <- data.frame(
    contrast_name = contrast_name,
    report = file.path("contrasts", safe_name, "report.html"),
    results = file.path("contrasts", safe_name, "translation_efficiency_results.tsv"),
    significant_results = file.path("contrasts", safe_name, "significant_translation_efficiency_results.tsv"),
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)
write_tsv(summary_df, file.path(outdir, "translation_efficiency_summary.tsv"))

links_df <- if (length(contrast_links) > 0) {
  do.call(rbind, contrast_links)
} else {
  data.frame(
    contrast_name = character(),
    report = character(),
    results = character(),
    significant_results = character(),
    stringsAsFactors = FALSE
  )
}

write_tsv(links_df, file.path(outdir, "translation_efficiency_outputs.tsv"))

write_tsv(
  data.frame(
    input = c(
      "branch_status",
      "raw_ribo_counts",
      "raw_rnaseq_counts",
      "normalized_ribo_counts",
      "normalized_rnaseq_counts",
      "matched_samples",
      "contrasts"
    ),
    path = c(
      branch_status_path,
      raw_ribo_path,
      raw_rna_path,
      norm_ribo_path,
      norm_rna_path,
      matched_path,
      contrasts_path
    ),
    stringsAsFactors = FALSE
  ),
  file.path(outdir, "input_files.tsv")
)

write_status(
  "ok",
  "Translation efficiency analysis completed.",
  list(
    branch_status_file = branch_status_path,
    matched_pairs = nrow(pairs),
    shared_genes = length(common_genes),
    contrasts = nrow(contrasts)
  )
)

html <- c(
  "<!doctype html>",
  "<html><head><meta charset=\"utf-8\">",
  "<title>Translation Efficiency Analysis</title></head><body>",
  "<h1>Translation Efficiency Analysis</h1>",
  "<ul>",
  "<li><a href=\"translation_efficiency_summary.tsv\">Summary table</a></li>",
  "<li><a href=\"per_sample_log2_translation_efficiency.tsv\">Per-sample log2 TE matrix</a></li>",
  "<li><a href=\"matched_te_samples.tsv\">Matched Ribo-seq/RNA-seq samples</a></li>",
  "<li><a href=\"input_files.tsv\">Input files</a></li>",
  "</ul>",
  "<h2>Contrasts</h2>",
  "<ul>"
)

if (nrow(links_df) > 0) {
  for (i in seq_len(nrow(links_df))) {
    html <- c(
      html,
      paste0(
        "<li>",
        links_df$contrast_name[i],
        ": <a href=\"",
        links_df$report[i],
        "\">report</a></li>"
      )
    )
  }
} else {
  html <- c(html, "<li>No completed contrasts.</li>")
}

html <- c(html, "</ul>", "</body></html>")
writeLines(html, file.path(outdir, "report_index.html"))

message("Translation efficiency analysis complete.")
message("Outputs written to: ", outdir)