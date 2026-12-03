#!/usr/bin/env Rscript

outdir <- "rip_enrichment_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_path <- "standardize_rip_count_matrix/standardized_counts.tsv"
coldata_path <- "prepare_sample_metadata/coldata.tsv"
contrasts_path <- "prepare_sample_metadata/contrasts.tsv"
gene_metadata_path <- "standardize_rip_count_matrix/gene_metadata.tsv"

contrast_summary_out <- file.path(outdir, "contrast_summary.tsv")
report_index_out <- file.path(outdir, "report_index.html")
summary_json_out <- file.path(outdir, "rip_enrichment_summary.json")
issues_out <- file.path(outdir, "rip_enrichment_issues.csv")

write_issues <- function(rows = NULL) {
  if (is.null(rows) || nrow(rows) == 0) {
    rows <- data.frame(
      level = "PASS",
      item = "rip_enrichment_analysis",
      message = "No issues found",
      stringsAsFactors = FALSE
    )
  }

  write.csv(rows, issues_out, row.names = FALSE, quote = TRUE)
}

fail <- function(message, item = "rip_enrichment_analysis") {
  write_issues(data.frame(
    level = "ERROR",
    item = item,
    message = message,
    stringsAsFactors = FALSE
  ))
  stop(message, call. = FALSE)
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

json_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub('"', '\\"', x)
  x
}

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  ifelse(x == "", "contrast", x)
}

read_input_value <- function(key, default) {
  if (!file.exists("input.json")) {
    return(default)
  }

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    parsed <- tryCatch(
      jsonlite::fromJSON("input.json", simplifyVector = FALSE),
      error = function(e) NULL
    )

    if (!is.null(parsed) && !is.null(parsed[[key]])) {
      value <- parsed[[key]]

      if (is.list(value)) {
        for (nested_key in c("value", "path", "input", "default")) {
          if (!is.null(value[[nested_key]])) {
            return(value[[nested_key]])
          }
        }
        return(default)
      }

      return(value)
    }
  }

  text <- paste(readLines("input.json", warn = FALSE), collapse = "\n")

  string_pattern <- paste0('"', key, '"\\s*:\\s*"([^"]+)"')
  string_match <- regexec(string_pattern, text, perl = TRUE)
  string_result <- regmatches(text, string_match)[[1]]

  if (length(string_result) >= 2) {
    return(string_result[2])
  }

  number_pattern <- paste0('"', key, '"\\s*:\\s*([-+0-9.eE]+)')
  number_match <- regexec(number_pattern, text, perl = TRUE)
  number_result <- regmatches(text, number_match)[[1]]

  if (length(number_result) >= 2) {
    return(number_result[2])
  }

  default
}

format_number <- function(x) {
  if (length(x) == 0 || is.na(x)) {
    return("")
  }

  if (is.numeric(x)) {
    if (!is.finite(x)) {
      return("")
    }
    return(formatC(x, digits = 6, format = "fg"))
  }

  as.character(x)
}

read_table_checked <- function(path, label) {
  if (!file.exists(path)) {
    fail(paste(label, "does not exist:", path), path)
  }

  df <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (ncol(df) == 0) {
    fail(paste(label, "has no columns:", path), path)
  }

  df
}

read_counts <- function(path) {
  df <- read_table_checked(path, "Standardized RIP count matrix")

  if (!"gene_id" %in% colnames(df)) {
    fail("Standardized count matrix must contain a gene_id column.", path)
  }

  if (any(df$gene_id == "" | is.na(df$gene_id))) {
    fail("Standardized count matrix contains empty gene_id values.", path)
  }

  if (any(duplicated(df$gene_id))) {
    duplicated_ids <- unique(df$gene_id[duplicated(df$gene_id)])
    fail(
      paste("Duplicate gene_id values in standardized count matrix:", paste(head(duplicated_ids, 20), collapse = ", ")),
      path
    )
  }

  gene_name <- if ("gene_name" %in% colnames(df)) df$gene_name else rep("", nrow(df))
  sample_cols <- setdiff(colnames(df), c("gene_id", "gene_name"))

  if (length(sample_cols) < 2) {
    fail("Standardized count matrix must contain at least two sample columns.", path)
  }

  count_df <- df[, sample_cols, drop = FALSE]

  for (sample in sample_cols) {
    values <- suppressWarnings(as.numeric(count_df[[sample]]))

    if (any(is.na(values))) {
      fail(paste("Non-numeric count values in sample:", sample), path)
    }

    if (any(values < 0)) {
      fail(paste("Negative count values in sample:", sample), path)
    }

    rounded <- round(values)

    if (any(abs(values - rounded) > 1e-8)) {
      fail(paste("Non-integer count values in sample:", sample), path)
    }

    count_df[[sample]] <- as.integer(rounded)
  }

  mat <- as.matrix(count_df)
  rownames(mat) <- df$gene_id
  storage.mode(mat) <- "integer"

  list(
    matrix = mat,
    gene_ids = df$gene_id,
    gene_names = setNames(gene_name, df$gene_id)
  )
}

read_gene_metadata <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(gene_id = character(), stringsAsFactors = FALSE))
  }

  df <- read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (!"gene_id" %in% colnames(df)) {
    return(data.frame(gene_id = character(), stringsAsFactors = FALSE))
  }

  df <- df[!is.na(df$gene_id) & df$gene_id != "", , drop = FALSE]
  df <- df[!duplicated(df$gene_id), , drop = FALSE]
  df
}

lookup_metadata <- function(gene_ids, metadata, column, default = "") {
  if (nrow(metadata) == 0 || !column %in% colnames(metadata)) {
    return(rep(default, length(gene_ids)))
  }

  idx <- match(gene_ids, metadata$gene_id)
  out <- rep(default, length(gene_ids))
  keep <- !is.na(idx)
  out[keep] <- as.character(metadata[[column]][idx[keep]])
  out[is.na(out)] <- default
  out
}

safe_deseq <- function(dds) {
  tryCatch(
    DESeq2::DESeq(dds, quiet = TRUE),
    error = function(e1) {
      message("DESeq parametric fit failed: ", conditionMessage(e1))
      message("Retrying with fitType='local'.")

      tryCatch(
        DESeq2::DESeq(dds, fitType = "local", quiet = TRUE),
        error = function(e2) {
          message("DESeq local fit failed: ", conditionMessage(e2))
          message("Retrying with fitType='mean'.")

          tryCatch(
            DESeq2::DESeq(dds, fitType = "mean", quiet = TRUE),
            error = function(e3) {
              message("DESeq mean fit failed: ", conditionMessage(e3))
              message("Using gene-wise dispersion estimates as final estimates.")

              dds2 <- DESeq2::estimateSizeFactors(dds)
              dds2 <- DESeq2::estimateDispersionsGeneEst(dds2, quiet = TRUE)
              DESeq2::dispersions(dds2) <- S4Vectors::mcols(dds2)$dispGeneEst
              DESeq2::nbinomWaldTest(dds2, quiet = TRUE)
            }
          )
        }
      )
    }
  )
}

find_interaction_coefficient <- function(dds, condition_numerator, assay_numerator) {
  result_names <- DESeq2::resultsNames(dds)

  candidates <- result_names[
    grepl(condition_numerator, result_names, fixed = TRUE) &
      grepl(assay_numerator, result_names, fixed = TRUE) &
      grepl("\\.", result_names)
  ]

  if (length(candidates) == 1) {
    return(candidates)
  }

  candidates <- result_names[
    grepl(condition_numerator, result_names, ignore.case = TRUE) &
      grepl(assay_numerator, result_names, ignore.case = TRUE)
  ]

  if (length(candidates) >= 1) {
    return(candidates[length(candidates)])
  }

  fail(
    paste(
      "Could not identify interaction coefficient. Available DESeq2 result names:",
      paste(result_names, collapse = ", ")
    ),
    "interaction_coefficient"
  )
}

make_direction_plot <- function(path, title, numerator_label, denominator_label, numerator_count, denominator_count) {
  grDevices::svg(path, width = 7.5, height = 5)
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    grDevices::dev.off()
  })

  barplot(
    c(numerator_count, denominator_count),
    names.arg = c(paste("higher in", numerator_label), paste("higher in", denominator_label)),
    col = c("#4C78A8", "#D95F02"),
    main = title,
    ylab = "Significant genes",
    las = 2
  )
}

write_result_table <- function(path, df, fields) {
  write.table(
    df[, fields, drop = FALSE],
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

if (!file.exists(counts_path)) {
  fail(paste("Standardized count matrix does not exist:", counts_path), counts_path)
}

if (!file.exists(coldata_path)) {
  fail(paste("Prepared sample metadata does not exist:", coldata_path), coldata_path)
}

if (!file.exists(contrasts_path)) {
  fail(paste("Prepared contrasts file does not exist:", contrasts_path), contrasts_path)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  fail("The R package DESeq2 is required but is not installed.", "DESeq2")
}

suppressPackageStartupMessages(library(DESeq2))

fdr_threshold <- as.numeric(read_input_value("FDR_THRESHOLD", 0.05))
log2fc_threshold <- as.numeric(read_input_value("LOG2FC_THRESHOLD", 1.0))

if (is.na(fdr_threshold) || fdr_threshold <= 0 || fdr_threshold > 1) {
  fail("FDR_THRESHOLD must be numeric, > 0, and <= 1.", "FDR_THRESHOLD")
}

if (is.na(log2fc_threshold) || log2fc_threshold < 0) {
  fail("LOG2FC_THRESHOLD must be numeric and non-negative.", "LOG2FC_THRESHOLD")
}

counts_info <- read_counts(counts_path)
counts_matrix <- counts_info$matrix
gene_name_map <- counts_info$gene_names
gene_metadata <- read_gene_metadata(gene_metadata_path)

coldata <- read_table_checked(coldata_path, "Prepared sample metadata")

if (!"sample" %in% colnames(coldata)) {
  fail("Prepared sample metadata must contain a sample column.", coldata_path)
}

if (any(coldata$sample == "" | is.na(coldata$sample))) {
  fail("Prepared sample metadata contains empty sample IDs.", coldata_path)
}

if (any(duplicated(coldata$sample))) {
  duplicated_samples <- unique(coldata$sample[duplicated(coldata$sample)])
  fail(
    paste("Duplicate sample IDs in prepared metadata:", paste(duplicated_samples, collapse = ", ")),
    coldata_path
  )
}

rownames(coldata) <- coldata$sample

missing_samples <- setdiff(rownames(coldata), colnames(counts_matrix))
if (length(missing_samples) > 0) {
  fail(
    paste("Samples in metadata missing from count matrix:", paste(missing_samples, collapse = ", ")),
    counts_path
  )
}

counts_matrix <- counts_matrix[, rownames(coldata), drop = FALSE]

contrasts <- read_table_checked(contrasts_path, "Prepared contrasts")

required_contrast_cols <- c("contrast_name", "variable", "numerator", "denominator")
missing_contrast_cols <- setdiff(required_contrast_cols, colnames(contrasts))

if (length(missing_contrast_cols) > 0) {
  fail(
    paste("Contrast table missing columns:", paste(missing_contrast_cols, collapse = ", ")),
    contrasts_path
  )
}

if (!"subset_variable" %in% colnames(contrasts)) {
  contrasts$subset_variable <- ""
}

if (!"subset_value" %in% colnames(contrasts)) {
  contrasts$subset_value <- ""
}

if (!"interpretation" %in% colnames(contrasts)) {
  contrasts$interpretation <- ""
}

if (!"contrast_type" %in% colnames(contrasts)) {
  contrasts$contrast_type <- "simple"
}

if (!"assay_numerator" %in% colnames(contrasts)) {
  contrasts$assay_numerator <- "RIP"
}

if (!"assay_denominator" %in% colnames(contrasts)) {
  contrasts$assay_denominator <- "INPUT"
}

result_fields <- c(
  "gene_id",
  "gene_name",
  "gene_biotype",
  "category",
  "contrast_name",
  "variable",
  "numerator",
  "denominator",
  "subset_variable",
  "subset_value",
  "numerator_samples",
  "denominator_samples",
  "numerator_mean_normalized_count",
  "denominator_mean_normalized_count",
  "log2_fold_change",
  "pvalue",
  "padj",
  "significant",
  "direction",
  "test_method"
)

contrast_summaries <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast_name <- trimws(as.character(contrasts$contrast_name[i]))
  variable <- trimws(as.character(contrasts$variable[i]))
  numerator <- trimws(as.character(contrasts$numerator[i]))
  denominator <- trimws(as.character(contrasts$denominator[i]))
  subset_variable <- trimws(as.character(contrasts$subset_variable[i]))
  subset_value <- trimws(as.character(contrasts$subset_value[i]))
  interpretation <- trimws(as.character(contrasts$interpretation[i]))
  contrast_type <- tolower(trimws(as.character(contrasts$contrast_type[i])))
  assay_numerator <- trimws(as.character(contrasts$assay_numerator[i]))
  assay_denominator <- trimws(as.character(contrasts$assay_denominator[i]))

  if (contrast_name == "") {
    fail("Contrast table contains a row with empty contrast_name.", contrasts_path)
  }

  if (variable == "" || numerator == "" || denominator == "") {
    fail(paste("Contrast has empty variable/numerator/denominator:", contrast_name), contrast_name)
  }

  if (contrast_type == "" || is.na(contrast_type)) {
    contrast_type <- "simple"
  }

  contrast_dir <- file.path(outdir, sanitize_name(contrast_name))
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  if (contrast_type %in% c("interaction", "rip_interaction", "condition_assay_interaction")) {
    condition_col <- variable
    assay_col <- if ("assay" %in% colnames(coldata)) "assay" else ""

    if (condition_col == "" || !condition_col %in% colnames(coldata)) {
      fail(paste("Interaction contrast variable not found in metadata:", condition_col), contrast_name)
    }

    if (assay_col == "") {
      fail("Interaction contrast requires an assay column in metadata.", contrast_name)
    }

    keep_samples <- coldata[[condition_col]] %in% c(numerator, denominator) &
      coldata[[assay_col]] %in% c(assay_numerator, assay_denominator)

    if (subset_variable != "" && subset_value != "" && subset_variable %in% colnames(coldata)) {
      keep_samples <- keep_samples & coldata[[subset_variable]] == subset_value
    }

    contrast_coldata <- coldata[keep_samples, , drop = FALSE]

    if (nrow(contrast_coldata) < 4) {
      fail(paste("Interaction contrast has too few samples:", contrast_name), contrast_name)
    }

    contrast_coldata[[condition_col]] <- factor(contrast_coldata[[condition_col]])
    contrast_coldata[[condition_col]] <- relevel(contrast_coldata[[condition_col]], ref = denominator)

    contrast_coldata[[assay_col]] <- factor(contrast_coldata[[assay_col]])
    contrast_coldata[[assay_col]] <- relevel(contrast_coldata[[assay_col]], ref = assay_denominator)

    design_formula <- as.formula(paste("~", condition_col, "+", assay_col, "+", paste0(condition_col, ":", assay_col)))

    contrast_counts <- counts_matrix[, rownames(contrast_coldata), drop = FALSE]

    keep_genes <- rowSums(contrast_counts >= 10) >= 2
    if (sum(keep_genes) < 2) {
      keep_genes <- rowSums(contrast_counts) > 0
    }

    contrast_counts <- contrast_counts[keep_genes, , drop = FALSE]

    if (nrow(contrast_counts) < 2) {
      fail(paste("Too few non-zero genes for contrast:", contrast_name), contrast_name)
    }

    dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = contrast_counts,
      colData = contrast_coldata,
      design = design_formula
    )

    dds <- safe_deseq(dds)

    coefficient_name <- find_interaction_coefficient(
      dds,
      condition_numerator = numerator,
      assay_numerator = assay_numerator
    )

    res <- DESeq2::results(
      dds,
      name = coefficient_name,
      alpha = fdr_threshold
    )

    normalized_counts <- DESeq2::counts(dds, normalized = TRUE)

    numerator_samples <- rownames(contrast_coldata)[
      contrast_coldata[[condition_col]] == numerator &
        contrast_coldata[[assay_col]] == assay_numerator
    ]

    denominator_samples <- rownames(contrast_coldata)[
      contrast_coldata[[condition_col]] == denominator &
        contrast_coldata[[assay_col]] == assay_numerator
    ]

    test_method <- paste0("DESeq2_interaction_", deparse(design_formula), "_coefficient_", coefficient_name)

  } else {
    if (!variable %in% colnames(coldata)) {
      fail(paste("Contrast variable not found in metadata:", variable), contrast_name)
    }

    if (subset_variable != "" && !subset_variable %in% colnames(coldata)) {
      fail(paste("Contrast subset_variable not found in metadata:", subset_variable), contrast_name)
    }

    keep_samples <- coldata[[variable]] %in% c(numerator, denominator)

    if (subset_variable != "" && subset_value != "") {
      keep_samples <- keep_samples & coldata[[subset_variable]] == subset_value
    }

    contrast_coldata <- coldata[keep_samples, , drop = FALSE]

    if (nrow(contrast_coldata) < 2) {
      fail(paste("Contrast has fewer than 2 samples:", contrast_name), contrast_name)
    }

    if (length(unique(contrast_coldata[[variable]])) != 2) {
      fail(paste("Contrast does not contain exactly two groups:", contrast_name), contrast_name)
    }

    numerator_samples <- rownames(contrast_coldata)[contrast_coldata[[variable]] == numerator]
    denominator_samples <- rownames(contrast_coldata)[contrast_coldata[[variable]] == denominator]

    if (length(numerator_samples) < 2 || length(denominator_samples) < 2) {
      fail(
        paste(
          "Contrast needs at least two samples per group:",
          contrast_name,
          "numerator samples =",
          length(numerator_samples),
          "denominator samples =",
          length(denominator_samples)
        ),
        contrast_name
      )
    }

    contrast_coldata[[variable]] <- factor(contrast_coldata[[variable]])
    contrast_coldata[[variable]] <- relevel(contrast_coldata[[variable]], ref = denominator)

    design_formula <- reformulate(variable)

    contrast_counts <- counts_matrix[, rownames(contrast_coldata), drop = FALSE]

    keep_genes <- rowSums(contrast_counts >= 10) >= 2
    if (sum(keep_genes) < 2) {
      keep_genes <- rowSums(contrast_counts) > 0
    }

    contrast_counts <- contrast_counts[keep_genes, , drop = FALSE]

    if (nrow(contrast_counts) < 2) {
      fail(paste("Too few non-zero genes for contrast:", contrast_name), contrast_name)
    }

    dds <- DESeq2::DESeqDataSetFromMatrix(
      countData = contrast_counts,
      colData = contrast_coldata,
      design = design_formula
    )

    dds <- safe_deseq(dds)

    res <- DESeq2::results(
      dds,
      contrast = c(variable, numerator, denominator),
      alpha = fdr_threshold
    )

    normalized_counts <- DESeq2::counts(dds, normalized = TRUE)

    test_method <- paste0("DESeq2_simple_", deparse(design_formula))
  }

  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)

  if (!"baseMean" %in% colnames(res_df)) res_df$baseMean <- NA_real_
  if (!"log2FoldChange" %in% colnames(res_df)) res_df$log2FoldChange <- NA_real_
  if (!"lfcSE" %in% colnames(res_df)) res_df$lfcSE <- NA_real_
  if (!"stat" %in% colnames(res_df)) res_df$stat <- NA_real_
  if (!"pvalue" %in% colnames(res_df)) res_df$pvalue <- NA_real_
  if (!"padj" %in% colnames(res_df)) res_df$padj <- NA_real_

  gene_ids <- res_df$gene_id

  gene_names <- unname(gene_name_map[gene_ids])
  gene_names[is.na(gene_names)] <- ""

  metadata_gene_names <- lookup_metadata(gene_ids, gene_metadata, "gene_name", "")
  gene_names[gene_names == ""] <- metadata_gene_names[gene_names == ""]

  gene_biotype <- lookup_metadata(gene_ids, gene_metadata, "gene_biotype", "")
  category <- lookup_metadata(gene_ids, gene_metadata, "category", "")

  numerator_mean <- rowMeans(normalized_counts[gene_ids, numerator_samples, drop = FALSE])
  denominator_mean <- rowMeans(normalized_counts[gene_ids, denominator_samples, drop = FALSE])

  significant <- !is.na(res_df$padj) &
    res_df$padj <= fdr_threshold &
    !is.na(res_df$log2FoldChange) &
    abs(res_df$log2FoldChange) >= log2fc_threshold

  direction <- ifelse(
    !is.na(res_df$log2FoldChange) & res_df$log2FoldChange >= log2fc_threshold,
    "enriched_in_numerator",
    ifelse(
      !is.na(res_df$log2FoldChange) & res_df$log2FoldChange <= -log2fc_threshold,
      "enriched_in_denominator",
      "no_large_change"
    )
  )

  out_df <- data.frame(
    gene_id = gene_ids,
    gene_name = gene_names,
    gene_biotype = gene_biotype,
    category = category,
    contrast_name = contrast_name,
    variable = variable,
    numerator = numerator,
    denominator = denominator,
    subset_variable = subset_variable,
    subset_value = subset_value,
    numerator_samples = paste(numerator_samples, collapse = ","),
    denominator_samples = paste(denominator_samples, collapse = ","),
    numerator_mean_normalized_count = numerator_mean,
    denominator_mean_normalized_count = denominator_mean,
    log2_fold_change = res_df$log2FoldChange,
    pvalue = res_df$pvalue,
    padj = res_df$padj,
    significant = ifelse(significant, "yes", "no"),
    direction = direction,
    test_method = test_method,
    stringsAsFactors = FALSE
  )

  order_index <- order(
    is.na(out_df$padj),
    out_df$padj,
    is.na(out_df$pvalue),
    out_df$pvalue,
    -abs(out_df$log2_fold_change)
  )

  out_df <- out_df[order_index, , drop = FALSE]

  significant_df <- out_df[out_df$significant == "yes", , drop = FALSE]

  numerator_enriched <- significant_df[significant_df$direction == "enriched_in_numerator", , drop = FALSE]
  denominator_enriched <- significant_df[significant_df$direction == "enriched_in_denominator", , drop = FALSE]

  results_path <- file.path(contrast_dir, "rip_enrichment_results.tsv")
  significant_path <- file.path(contrast_dir, "significant_rip_enrichment_results.tsv")
  top_path <- file.path(contrast_dir, "top_enriched_rnas.tsv")
  direction_plot_path <- file.path(contrast_dir, "significant_direction_counts.svg")
  report_path <- file.path(contrast_dir, "report.html")

  write_result_table(results_path, out_df, result_fields)
  write_result_table(significant_path, significant_df, result_fields)
  write_result_table(top_path, head(out_df, 25), result_fields)

  make_direction_plot(
    direction_plot_path,
    paste("Significant RIP enrichment:", contrast_name),
    numerator,
    denominator,
    nrow(numerator_enriched),
    nrow(denominator_enriched)
  )

  top_rows <- head(out_df, 15)

  table_rows <- paste(
    apply(top_rows, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["gene_id"]]), "</td>",
        "<td>", html_escape(row[["gene_name"]]), "</td>",
        "<td>", html_escape(row[["log2_fold_change"]]), "</td>",
        "<td>", html_escape(row[["pvalue"]]), "</td>",
        "<td>", html_escape(row[["padj"]]), "</td>",
        "<td>", html_escape(row[["significant"]]), "</td>",
        "<td>", html_escape(row[["direction"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )

  report_html <- paste0(
    "<!doctype html>\n",
    "<html>\n",
    "<head><meta charset=\"utf-8\"><title>RIP enrichment: ", html_escape(contrast_name), "</title></head>\n",
    "<body>\n",
    "<h1>RIP enrichment: ", html_escape(contrast_name), "</h1>\n",
    "<p>Contrast: <code>", html_escape(numerator), "</code> vs <code>", html_escape(denominator),
    "</code> using variable <code>", html_escape(variable), "</code>.</p>\n",
    "<p>", html_escape(interpretation), "</p>\n",
    "<ul>\n",
    "<li>Method: <code>", html_escape(test_method), "</code></li>\n",
    "<li>Tested genes: <code>", nrow(out_df), "</code></li>\n",
    "<li>Significant genes: <code>", nrow(significant_df), "</code></li>\n",
    "<li>Higher in numerator: <code>", nrow(numerator_enriched), "</code></li>\n",
    "<li>Higher in denominator: <code>", nrow(denominator_enriched), "</code></li>\n",
    "<li>FDR threshold: <code>", fdr_threshold, "</code></li>\n",
    "<li>Absolute log2 fold-change threshold: <code>", log2fc_threshold, "</code></li>\n",
    "</ul>\n",
    "<h2>Outputs</h2>\n",
    "<ul>\n",
    "<li><a href=\"rip_enrichment_results.tsv\">Full RIP enrichment results</a></li>\n",
    "<li><a href=\"significant_rip_enrichment_results.tsv\">Significant RIP enrichment results</a></li>\n",
    "<li><a href=\"top_enriched_rnas.tsv\">Top enriched RNAs</a></li>\n",
    "<li><a href=\"significant_direction_counts.svg\">Significant direction plot</a></li>\n",
    "</ul>\n",
    "<h2>Top Results</h2>\n",
    "<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">\n",
    "<tr><th>gene_id</th><th>gene_name</th><th>log2FC</th><th>pvalue</th><th>padj</th><th>significant</th><th>direction</th></tr>\n",
    table_rows,
    "\n</table>\n",
    "</body>\n",
    "</html>\n"
  )

  writeLines(report_html, con = report_path)

  contrast_summaries[[length(contrast_summaries) + 1]] <- data.frame(
    contrast_name = contrast_name,
    variable = variable,
    numerator = numerator,
    denominator = denominator,
    subset_variable = subset_variable,
    subset_value = subset_value,
    tested_genes = nrow(out_df),
    significant_genes = nrow(significant_df),
    enriched_in_numerator = nrow(numerator_enriched),
    enriched_in_denominator = nrow(denominator_enriched),
    results = results_path,
    significant_results = significant_path,
    report = report_path,
    stringsAsFactors = FALSE
  )
}

if (length(contrast_summaries) == 0) {
  fail("No contrasts were analyzed.", contrasts_path)
}

contrast_summary <- do.call(rbind, contrast_summaries)

write.table(
  contrast_summary,
  file = contrast_summary_out,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

index_items <- paste(
  apply(contrast_summary, 1, function(row) {
    paste0(
      "<li><a href=\"", sanitize_name(row[["contrast_name"]]), "/report.html\">",
      html_escape(row[["contrast_name"]]),
      "</a>: ",
      row[["significant_genes"]],
      " significant RNA(s)</li>"
    )
  }),
  collapse = "\n"
)

index_html <- paste0(
  "<!doctype html>\n",
  "<html>\n",
  "<head><meta charset=\"utf-8\"><title>RIP-seq enrichment analysis</title></head>\n",
  "<body>\n",
  "<h1>RIP-seq enrichment analysis</h1>\n",
  "<p>DESeq2 count-aware RIP-seq enrichment analysis using standardized raw counts and prepared metadata.</p>\n",
  "<h2>Contrasts</h2>\n",
  "<ul>\n",
  index_items,
  "\n</ul>\n",
  "<h2>Summary</h2>\n",
  "<p><a href=\"contrast_summary.tsv\">contrast_summary.tsv</a></p>\n",
  "</body>\n",
  "</html>\n"
)

writeLines(index_html, con = report_index_out)

total_significant <- sum(as.integer(contrast_summary$significant_genes))

summary_json <- paste0(
  "{\n",
  '  "status": "PASS",\n',
  '  "method": "DESeq2",\n',
  '  "contrast_count": ', nrow(contrast_summary), ",\n",
  '  "total_significant_genes": ', total_significant, ",\n",
  '  "fdr_threshold": ', fdr_threshold, ",\n",
  '  "log2fc_threshold": ', log2fc_threshold, ",\n",
  '  "outputs": {\n',
  '    "contrast_summary": "', json_escape(contrast_summary_out), '",\n',
  '    "report_index": "', json_escape(report_index_out), '"\n',
  "  }\n",
  "}\n"
)

writeLines(summary_json, con = summary_json_out)

write_issues()

message("RIP enrichment analysis complete.")
message("Method: DESeq2")
message("Contrasts: ", nrow(contrast_summary))
message("Total significant genes: ", total_significant)
message("Outputs written to: ", outdir)