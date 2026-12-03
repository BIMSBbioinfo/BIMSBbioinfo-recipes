#!/usr/bin/env Rscript

outdir <- "differential_mirna_expression_report"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

first_existing <- function(paths, label) {
  for (path in paths) {
    if (file.exists(path)) {
      return(path)
    }
  }

  stop(
    label,
    " not found. Tried: ",
    paste(paths, collapse = ", "),
    call. = FALSE
  )
}

counts_path <- first_existing(
  c(
    "standardize_mirna_count_matrix/standardized_mirna_counts.tsv",
    "standardize_mirna_count_matrix/standardized_counts.tsv",
    "collate_mirna_count_matrix/raw_mirna_counts.tsv",
    "collate_mirna_count_matrix/raw_counts.tsv"
  ),
  "miRNA count matrix"
)

coldata_path <- first_existing(
  c(
    "standardize_mirna_count_matrix/coldata.tsv",
    "prepare_sample_metadata_and_design/coldata.tsv",
    "collate_mirna_count_matrix/coldata.tsv"
  ),
  "sample metadata"
)

contrasts_path <- first_existing(
  c(
    "standardize_mirna_count_matrix/contrasts.tsv",
    "prepare_sample_metadata_and_design/contrasts.tsv",
    "collate_mirna_count_matrix/contrasts.tsv",
    "input/contrasts.tsv"
  ),
  "contrast table"
)

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop(
    "The R package DESeq2 is required but is not installed.",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
})

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "contrast", x)
}

find_col <- function(df, candidates) {
  lower_names <- tolower(colnames(df))

  for (candidate in candidates) {
    hit <- which(lower_names == tolower(candidate))
    if (length(hit) > 0) {
      return(colnames(df)[hit[1]])
    }
  }

  NA_character_
}

fit_deseq_robust <- function(counts_matrix, coldata, design_formula) {
  dds <- DESeqDataSetFromMatrix(
    countData = counts_matrix,
    colData = coldata,
    design = design_formula
  )

  dds <- estimateSizeFactors(dds, type = "poscounts")

  dispersion_method <- "parametric"
  fit_error <- ""

  fitted <- tryCatch(
    estimateDispersions(dds, fitType = "parametric", quiet = TRUE),
    error = function(e) {
      fit_error <<- conditionMessage(e)
      NULL
    }
  )

  if (is.null(fitted)) {
    dispersion_method <- "local"
    fitted <- tryCatch(
      estimateDispersions(dds, fitType = "local", quiet = TRUE),
      error = function(e) {
        fit_error <<- paste(fit_error, conditionMessage(e), sep = " | ")
        NULL
      }
    )
  }

  if (is.null(fitted)) {
    dispersion_method <- "mean"
    fitted <- tryCatch(
      estimateDispersions(dds, fitType = "mean", quiet = TRUE),
      error = function(e) {
        fit_error <<- paste(fit_error, conditionMessage(e), sep = " | ")
        NULL
      }
    )
  }

  if (is.null(fitted)) {
    dispersion_method <- "gene_estimates_as_final"

    fitted <- estimateDispersionsGeneEst(dds, quiet = TRUE)
    gene_disp <- mcols(fitted)$dispGeneEst

    fallback_disp <- median(gene_disp, na.rm = TRUE)
    if (!is.finite(fallback_disp)) {
      fallback_disp <- 0.1
    }

    gene_disp[!is.finite(gene_disp)] <- fallback_disp
    gene_disp <- pmax(gene_disp, 1e-8)

    dispersions(fitted) <- gene_disp
  }

  fitted <- nbinomWaldTest(fitted, quiet = TRUE)

  list(
    dds = fitted,
    dispersion_method = dispersion_method,
    dispersion_error = fit_error
  )
}

counts_df <- read.delim(
  counts_path,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

coldata <- read.delim(
  coldata_path,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

contrasts <- read.delim(
  contrasts_path,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  comment.char = "",
  quote = ""
)

if (!"sample" %in% colnames(coldata)) {
  stop("Sample metadata must contain a 'sample' column.", call. = FALSE)
}

rownames(coldata) <- coldata$sample

missing_samples <- setdiff(rownames(coldata), colnames(counts_df))
if (length(missing_samples) > 0) {
  stop(
    "Samples in metadata missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

counts_df <- counts_df[, rownames(coldata), drop = FALSE]

counts_matrix <- apply(
  counts_df,
  2,
  function(x) as.numeric(as.character(x))
)

rownames(counts_matrix) <- rownames(counts_df)
colnames(counts_matrix) <- colnames(counts_df)

if (any(is.na(counts_matrix))) {
  stop("Count matrix contains non-numeric values.", call. = FALSE)
}

if (any(counts_matrix < 0)) {
  stop("Count matrix contains negative values.", call. = FALSE)
}

counts_matrix <- round(counts_matrix)
storage.mode(counts_matrix) <- "integer"

keep <- rowSums(counts_matrix) > 0
counts_matrix <- counts_matrix[keep, , drop = FALSE]

if (nrow(counts_matrix) < 2) {
  stop("At least two non-zero miRNA features are required.", call. = FALSE)
}

name_col <- find_col(
  contrasts,
  c("contrast", "name", "contrast_name", "comparison")
)

variable_col <- find_col(
  contrasts,
  c("variable", "factor", "column", "condition_column")
)

test_col <- find_col(
  contrasts,
  c("test", "numerator", "case", "treatment", "group1", "group_1")
)

ref_col <- find_col(
  contrasts,
  c("reference", "denominator", "control", "baseline", "group2", "group_2")
)

if (is.na(variable_col)) {
  if ("condition" %in% colnames(coldata)) {
    contrasts$variable <- "condition"
    variable_col <- "variable"
  } else {
    stop("Contrast table needs a variable/factor column.", call. = FALSE)
  }
}

if (is.na(test_col) || is.na(ref_col)) {
  stop(
    "Contrast table needs test/numerator and reference/denominator columns.",
    call. = FALSE
  )
}

summary_rows <- list()
fit_rows <- list()
index_links <- character()

for (i in seq_len(nrow(contrasts))) {
  variable <- contrasts[[variable_col]][i]
  test_level <- contrasts[[test_col]][i]
  ref_level <- contrasts[[ref_col]][i]

  if (is.na(variable) || variable == "") {
    stop("Contrast row ", i, " has empty variable.", call. = FALSE)
  }

  if (!variable %in% colnames(coldata)) {
    stop("Variable not found in metadata: ", variable, call. = FALSE)
  }

  if (is.na(test_level) || test_level == "" ||
      is.na(ref_level) || ref_level == "") {
    stop("Contrast row ", i, " has empty group labels.", call. = FALSE)
  }

  contrast_name <- paste(test_level, "vs", ref_level, sep = "_")

  if (!is.na(name_col)) {
    given_name <- contrasts[[name_col]][i]
    if (!is.na(given_name) && given_name != "") {
      contrast_name <- given_name
    }
  }

  cd <- coldata

  cd[[variable]] <- factor(cd[[variable]])

  if (!test_level %in% levels(cd[[variable]]) ||
      !ref_level %in% levels(cd[[variable]])) {
    stop(
      "Contrast levels not present in metadata for ",
      variable,
      ": ",
      test_level,
      ", ",
      ref_level,
      call. = FALSE
    )
  }

  cd[[variable]] <- relevel(cd[[variable]], ref = ref_level)

  design_terms <- variable

  if ("batch" %in% colnames(cd) && variable != "batch") {
    batch_values <- cd$batch
    batch_values <- batch_values[!is.na(batch_values) & batch_values != ""]

    if (length(unique(batch_values)) > 1) {
      cd$batch <- factor(cd$batch)
      design_terms <- c("batch", variable)
    }
  }

  design_formula <- as.formula(
    paste("~", paste(design_terms, collapse = " + "))
  )

  fit <- fit_deseq_robust(
    counts_matrix = counts_matrix,
    coldata = cd,
    design_formula = design_formula
  )

  dds <- fit$dds

  res <- results(
    dds,
    contrast = c(variable, test_level, ref_level),
    independentFiltering = TRUE
  )

  res_df <- as.data.frame(res)
  res_df$feature_id <- rownames(res_df)

  res_df <- res_df[
    order(res_df$padj, res_df$pvalue, na.last = TRUE),
    c("feature_id", setdiff(colnames(res_df), "feature_id"))
  ]

  contrast_dir <- file.path(outdir, safe_name(contrast_name))
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  result_path <- file.path(contrast_dir, "deseq2_results.tsv")

  write.table(
    res_df,
    file = result_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  png(file.path(contrast_dir, "ma_plot.png"), width = 900, height = 700)
  plotMA(res, main = contrast_name, ylim = c(-6, 6))
  dev.off()

  png(file.path(contrast_dir, "volcano_plot.png"), width = 900, height = 700)

  log2fc <- res_df$log2FoldChange
  pvalue <- res_df$pvalue
  neglog10p <- -log10(pvalue)
  neglog10p[is.infinite(neglog10p)] <- NA

  sig <- !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    !is.na(log2fc) &
    abs(log2fc) >= 1

  plot(
    log2fc,
    neglog10p,
    pch = 16,
    col = ifelse(sig, "#b2182b", "#4d4d4d"),
    xlab = "log2 fold change",
    ylab = "-log10 p-value",
    main = paste("Volcano:", contrast_name)
  )

  abline(v = c(-1, 1), lty = 2, col = "#777777")
  abline(h = -log10(0.05), lty = 2, col = "#777777")
  dev.off()

  png(file.path(contrast_dir, "pvalue_histogram.png"), width = 900, height = 700)

  hist(
    res_df$pvalue,
    breaks = 20,
    col = "#6b7fd7",
    border = "white",
    main = paste("P-value histogram:", contrast_name),
    xlab = "p-value"
  )

  dev.off()

  tested <- sum(!is.na(res_df$pvalue))
  significant <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
  up <- sum(sig & res_df$log2FoldChange > 0)
  down <- sum(sig & res_df$log2FoldChange < 0)

  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    contrast = contrast_name,
    variable = variable,
    test = test_level,
    reference = ref_level,
    design = paste(deparse(design_formula), collapse = ""),
    tested_features = tested,
    significant_padj_0_05 = significant,
    significant_up_log2fc_1 = up,
    significant_down_log2fc_1 = down,
    result_table = result_path,
    stringsAsFactors = FALSE
  )

  fit_rows[[length(fit_rows) + 1]] <- data.frame(
    contrast = contrast_name,
    dispersion_method = fit$dispersion_method,
    dispersion_error = fit$dispersion_error,
    stringsAsFactors = FALSE
  )

  report_path <- file.path(contrast_dir, "report.html")

  html <- paste0(
    "<!doctype html>\n",
    "<html>\n<head>\n<meta charset=\"utf-8\">\n",
    "<title>", html_escape(contrast_name), "</title>\n",
    "</head>\n<body>\n",
    "<h1>Differential miRNA expression: ",
    html_escape(contrast_name), "</h1>\n",
    "<p>Variable: <code>", html_escape(variable), "</code></p>\n",
    "<p>Test: <code>", html_escape(test_level),
    "</code>; Reference: <code>", html_escape(ref_level), "</code></p>\n",
    "<p>Dispersion method: <code>",
    html_escape(fit$dispersion_method),
    "</code></p>\n",
    "<ul>\n",
    "<li>Tested miRNAs: ", tested, "</li>\n",
    "<li>Significant miRNAs, padj &lt; 0.05: ",
    significant, "</li>\n",
    "<li>Upregulated, padj &lt; 0.05 and log2FC &gt;= 1: ",
    up, "</li>\n",
    "<li>Downregulated, padj &lt; 0.05 and log2FC &lt;= -1: ",
    down, "</li>\n",
    "</ul>\n",
    "<h2>Outputs</h2>\n",
    "<ul>\n",
    "<li><a href=\"deseq2_results.tsv\">DESeq2 results</a></li>\n",
    "<li><a href=\"ma_plot.png\">MA plot</a></li>\n",
    "<li><a href=\"volcano_plot.png\">Volcano plot</a></li>\n",
    "<li><a href=\"pvalue_histogram.png\">P-value histogram</a></li>\n",
    "</ul>\n",
    "</body>\n</html>\n"
  )

  writeLines(html, report_path)

  index_links <- c(
    index_links,
    paste0(
      "<li><a href=\"",
      safe_name(contrast_name),
      "/report.html\">",
      html_escape(contrast_name),
      "</a></li>"
    )
  )
}

summary_df <- do.call(rbind, summary_rows)

write.table(
  summary_df,
  file = file.path(outdir, "differential_mirna_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

fit_df <- do.call(rbind, fit_rows)

write.table(
  fit_df,
  file = file.path(outdir, "deseq2_fit_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

index_html <- paste0(
  "<!doctype html>\n",
  "<html>\n<head>\n<meta charset=\"utf-8\">\n",
  "<title>Differential miRNA expression reports</title>\n",
  "</head>\n<body>\n",
  "<h1>Differential miRNA expression reports</h1>\n",
  "<ul>\n",
  paste(index_links, collapse = "\n"),
  "\n</ul>\n",
  "</body>\n</html>\n"
)

writeLines(index_html, file.path(outdir, "report_index.html"))

message("Differential miRNA expression reports written to: ", outdir)