#!/usr/bin/env Rscript

outdir <- "differential_isoform_expression"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_path <- "standardize_isoform_count_matrix/deseq2_isoform_count_matrix.tsv"
metadata_counts_path <- "standardize_isoform_count_matrix/standardized_isoform_counts.tsv"
coldata_path <- "standardize_isoform_count_matrix/coldata.tsv"
contrasts_path <- "standardize_isoform_count_matrix/contrasts.tsv"
isoform_metadata_path <- "standardize_isoform_count_matrix/isoform_metadata.tsv"

alpha <- 0.05
lfc_threshold <- 1

if (!file.exists(counts_path)) {
  stop("DESeq2 isoform count matrix does not exist: ", counts_path, call. = FALSE)
}

if (!file.exists(coldata_path)) {
  stop("coldata.tsv does not exist: ", coldata_path, call. = FALSE)
}

if (!file.exists(contrasts_path)) {
  stop("contrasts.tsv does not exist: ", contrasts_path, call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("The R package DESeq2 is required but is not installed.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(DESeq2)
})

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (x == "") "contrast" else x
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

read_counts <- function(path) {
  df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (!"isoform_id" %in% colnames(df)) {
    stop("Count matrix must contain isoform_id column.", call. = FALSE)
  }

  rownames(df) <- df$isoform_id
  counts <- df[, setdiff(colnames(df), "isoform_id"), drop = FALSE]

  for (sample in colnames(counts)) {
    values <- suppressWarnings(as.numeric(counts[[sample]]))

    if (any(is.na(values))) {
      stop("Non-numeric count values in sample ", sample, call. = FALSE)
    }

    if (any(values < 0)) {
      stop("Negative count values in sample ", sample, call. = FALSE)
    }

    counts[[sample]] <- as.integer(round(values))
  }

  mat <- as.matrix(counts)
  storage.mode(mat) <- "integer"
  mat
}

safe_deseq <- function(dds) {
  tryCatch(
    DESeq(dds, quiet = TRUE),
    error = function(e1) {
      message("DESeq parametric fit failed: ", conditionMessage(e1))
      message("Retrying with fitType='local'.")
      tryCatch(
        DESeq(dds, fitType = "local", quiet = TRUE),
        error = function(e2) {
          message("DESeq local fit failed: ", conditionMessage(e2))
          message("Retrying with fitType='mean'.")
          tryCatch(
            DESeq(dds, fitType = "mean", quiet = TRUE),
            error = function(e3) {
              message("DESeq mean fit failed: ", conditionMessage(e3))
              message("Using gene-wise dispersion estimates as final estimates.")
              dds <- estimateSizeFactors(dds)
              dds <- estimateDispersionsGeneEst(dds)
              dispersions(dds) <- mcols(dds)$dispGeneEst
              nbinomWaldTest(dds)
            }
          )
        }
      )
    }
  )
}

counts_matrix <- read_counts(counts_path)

coldata <- read.table(
  coldata_path,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

if (!"sample" %in% colnames(coldata)) {
  stop("coldata.tsv must contain sample column.", call. = FALSE)
}

rownames(coldata) <- coldata$sample

missing_samples <- setdiff(rownames(coldata), colnames(counts_matrix))
if (length(missing_samples) > 0) {
  stop(
    "Samples in coldata missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

counts_matrix <- counts_matrix[, rownames(coldata), drop = FALSE]

contrasts <- read.table(
  contrasts_path,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

required_contrast_cols <- c("contrast_name", "variable", "numerator", "denominator")
missing_contrast_cols <- setdiff(required_contrast_cols, colnames(contrasts))

if (length(missing_contrast_cols) > 0) {
  stop(
    "Contrast table missing columns: ",
    paste(missing_contrast_cols, collapse = ", "),
    call. = FALSE
  )
}

isoform_metadata <- data.frame(
  isoform_id = rownames(counts_matrix),
  gene_id = "",
  gene_name = "",
  transcript_length = "",
  stringsAsFactors = FALSE
)

if (file.exists(isoform_metadata_path)) {
  meta <- read.table(
    isoform_metadata_path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if ("isoform_id" %in% colnames(meta)) {
    keep_cols <- intersect(
      c("isoform_id", "gene_id", "gene_name", "transcript_length", "seqname", "strand"),
      colnames(meta)
    )
    isoform_metadata <- meta[, keep_cols, drop = FALSE]
  }
} else if (file.exists(metadata_counts_path)) {
  meta <- read.table(
    metadata_counts_path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  keep_cols <- intersect(
    c("isoform_id", "gene_id", "gene_name", "transcript_length"),
    colnames(meta)
  )

  if ("isoform_id" %in% keep_cols) {
    isoform_metadata <- meta[, keep_cols, drop = FALSE]
  }
}

contrast_summaries <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast_name <- contrasts$contrast_name[i]
  variable <- contrasts$variable[i]
  numerator <- contrasts$numerator[i]
  denominator <- contrasts$denominator[i]

  contrast_dir_name <- sanitize_name(contrast_name)
  contrast_dir <- file.path(outdir, contrast_dir_name)
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  if (!variable %in% colnames(coldata)) {
    stop("Contrast variable not found in coldata: ", variable, call. = FALSE)
  }

  keep_samples <- coldata[[variable]] %in% c(numerator, denominator)
  contrast_coldata <- coldata[keep_samples, , drop = FALSE]
  contrast_counts <- counts_matrix[, rownames(contrast_coldata), drop = FALSE]

  if (nrow(contrast_coldata) < 2) {
    stop("Contrast ", contrast_name, " has fewer than 2 samples.", call. = FALSE)
  }

  if (length(unique(contrast_coldata[[variable]])) != 2) {
    stop("Contrast ", contrast_name, " does not contain exactly two groups.", call. = FALSE)
  }

  group_counts <- table(contrast_coldata[[variable]])

  contrast_coldata[[variable]] <- factor(contrast_coldata[[variable]])
  contrast_coldata[[variable]] <- relevel(contrast_coldata[[variable]], ref = denominator)

  keep_isoforms <- rowSums(contrast_counts >= 10) >= 2
  if (sum(keep_isoforms) < 2) {
    keep_isoforms <- rowSums(contrast_counts) > 0
  }

  contrast_counts <- contrast_counts[keep_isoforms, , drop = FALSE]

  if (nrow(contrast_counts) < 2) {
    stop("Contrast ", contrast_name, " has fewer than 2 non-zero isoforms.", call. = FALSE)
  }

  design_formula <- as.formula(paste("~", variable))

  dds <- DESeqDataSetFromMatrix(
    countData = contrast_counts,
    colData = contrast_coldata,
    design = design_formula
  )

  dds <- safe_deseq(dds)

  res <- results(
    dds,
    contrast = c(variable, numerator, denominator),
    alpha = alpha
  )

  res_df <- as.data.frame(res)
  res_df$isoform_id <- rownames(res_df)

  res_df <- merge(
    isoform_metadata,
    res_df,
    by = "isoform_id",
    all.y = TRUE,
    sort = FALSE
  )

  for (col in c("gene_id", "gene_name", "transcript_length", "seqname", "strand")) {
    if (!col %in% colnames(res_df)) {
      res_df[[col]] <- ""
    }
  }

  ordered_cols <- c(
    "isoform_id",
    "gene_id",
    "gene_name",
    "transcript_length",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )

  res_df <- res_df[, ordered_cols, drop = FALSE]
  res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), ]

  results_path <- file.path(contrast_dir, "deseq2_isoform_results.tsv")

  write.table(
    res_df,
    file = results_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  significant <- res_df[
    !is.na(res_df$padj) &
      res_df$padj < alpha &
      !is.na(res_df$log2FoldChange) &
      abs(res_df$log2FoldChange) >= lfc_threshold,
    ,
    drop = FALSE
  ]

  significant_path <- file.path(contrast_dir, "significant_isoform_results.tsv")

  write.table(
    significant,
    file = significant_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
  normalized$isoform_id <- rownames(normalized)

  normalized <- merge(
    isoform_metadata,
    normalized,
    by = "isoform_id",
    all.y = TRUE,
    sort = FALSE
  )

  normalized_path <- file.path(contrast_dir, "contrast_normalized_isoform_counts.tsv")

  write.table(
    normalized,
    file = normalized_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  ma_plot <- file.path(contrast_dir, "ma_plot.png")
  png(ma_plot, width = 900, height = 700)
  plotMA(
    res,
    main = paste("Differential isoform expression:", contrast_name),
    ylim = c(-6, 6)
  )
  dev.off()

  volcano_plot <- file.path(contrast_dir, "volcano_plot.png")
  volcano_df <- res_df
  volcano_df$neg_log10_padj <- -log10(volcano_df$padj)
  volcano_df$neg_log10_padj[!is.finite(volcano_df$neg_log10_padj)] <- NA
  volcano_df$significant <- !is.na(volcano_df$padj) &
    volcano_df$padj < alpha &
    !is.na(volcano_df$log2FoldChange) &
    abs(volcano_df$log2FoldChange) >= lfc_threshold

  png(volcano_plot, width = 900, height = 700)
  plot(
    volcano_df$log2FoldChange,
    volcano_df$neg_log10_padj,
    pch = 16,
    cex = 0.8,
    col = ifelse(volcano_df$significant, "#C62828", "#555555"),
    xlab = paste0("log2 fold change: ", numerator, " vs ", denominator),
    ylab = "-log10 adjusted p-value",
    main = paste("Differential isoform expression:", contrast_name)
  )
  abline(v = c(-lfc_threshold, lfc_threshold), lty = 2, col = "#777777")
  abline(h = -log10(alpha), lty = 2, col = "#777777")
  dev.off()

  pvalue_histogram <- file.path(contrast_dir, "pvalue_histogram.png")
  png(pvalue_histogram, width = 900, height = 700)
  hist(
    res_df$pvalue,
    breaks = 30,
    col = "#4C78A8",
    border = "white",
    main = paste("P-value distribution:", contrast_name),
    xlab = "p-value"
  )
  dev.off()

  top_table_path <- file.path(contrast_dir, "top_isoforms.tsv")
  top_table <- head(res_df, 50)

  write.table(
    top_table,
    file = top_table_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  up_count <- sum(
    !is.na(significant$log2FoldChange) &
      significant$log2FoldChange > 0
  )

  down_count <- sum(
    !is.na(significant$log2FoldChange) &
      significant$log2FoldChange < 0
  )

  report_path <- file.path(contrast_dir, "report.html")

  report_html <- paste0(
    "<!doctype html>\n",
    "<html><head><meta charset=\"utf-8\"><title>", html_escape(contrast_name), "</title></head><body>\n",
    "<h1>Differential isoform expression: ", html_escape(contrast_name), "</h1>\n",
    "<p>Contrast: <code>", html_escape(numerator), "</code> vs <code>", html_escape(denominator), "</code> using variable <code>", html_escape(variable), "</code>.</p>\n",
    "<ul>\n",
    "<li>Samples tested: <code>", nrow(contrast_coldata), "</code></li>\n",
    "<li>Tested isoforms: <code>", nrow(res_df), "</code></li>\n",
    "<li>Significant isoforms: <code>", nrow(significant), "</code></li>\n",
    "<li>Higher in numerator: <code>", up_count, "</code></li>\n",
    "<li>Lower in numerator: <code>", down_count, "</code></li>\n",
    "</ul>\n",
    "<h2>Plots</h2>\n",
    "<ul>\n",
    "<li><a href=\"ma_plot.png\">MA plot</a></li>\n",
    "<li><a href=\"volcano_plot.png\">Volcano plot</a></li>\n",
    "<li><a href=\"pvalue_histogram.png\">P-value histogram</a></li>\n",
    "</ul>\n",
    "<h2>Tables</h2>\n",
    "<ul>\n",
    "<li><a href=\"deseq2_isoform_results.tsv\">DESeq2 isoform results</a></li>\n",
    "<li><a href=\"significant_isoform_results.tsv\">Significant isoform results</a></li>\n",
    "<li><a href=\"top_isoforms.tsv\">Top isoforms</a></li>\n",
    "<li><a href=\"contrast_normalized_isoform_counts.tsv\">Contrast normalized isoform counts</a></li>\n",
    "</ul>\n",
    "</body></html>\n"
  )

  writeLines(report_html, con = report_path)

  contrast_summaries[[length(contrast_summaries) + 1]] <- data.frame(
    contrast_name = contrast_name,
    contrast_dir = contrast_dir_name,
    variable = variable,
    numerator = numerator,
    denominator = denominator,
    numerator_samples = as.integer(group_counts[[numerator]]),
    denominator_samples = as.integer(group_counts[[denominator]]),
    tested_isoforms = nrow(res_df),
    significant_isoforms = nrow(significant),
    higher_in_numerator = up_count,
    lower_in_numerator = down_count,
    results = results_path,
    significant_results = significant_path,
    report = report_path,
    stringsAsFactors = FALSE
  )
}

if (length(contrast_summaries) == 0) {
  stop("No contrasts were analyzed.", call. = FALSE)
}

contrast_summary <- do.call(rbind, contrast_summaries)

write.table(
  contrast_summary,
  file = file.path(outdir, "contrast_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

output_paths <- data.frame(
  name = c(
    "CONTRAST_SUMMARY",
    "REPORT_INDEX"
  ),
  path = c(
    file.path(outdir, "contrast_summary.tsv"),
    file.path(outdir, "report_index.html")
  ),
  stringsAsFactors = FALSE
)

write.table(
  output_paths,
  file = file.path(outdir, "output_paths.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

index_items <- paste(
  apply(contrast_summary, 1, function(row) {
    paste0(
      "<li><a href=\"",
      row[["contrast_dir"]],
      "/report.html\">",
      html_escape(row[["contrast_name"]]),
      "</a>: ",
      row[["significant_isoforms"]],
      " significant isoform(s)</li>"
    )
  }),
  collapse = "\n"
)

index_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Differential isoform expression</title></head><body>\n",
  "<h1>Differential isoform expression</h1>\n",
  "<p>DESeq2 differential analysis of standardized long-read isoform counts.</p>\n",
  "<h2>Contrasts</h2>\n",
  "<ul>\n",
  index_items,
  "\n</ul>\n",
  "<h2>Summary Table</h2>\n",
  "<p><a href=\"contrast_summary.tsv\">contrast_summary.tsv</a></p>\n",
  "</body></html>\n"
)

writeLines(index_html, con = file.path(outdir, "report_index.html"))

summary_json <- paste0(
  "{\n",
  '  "status": "PASS",\n',
  '  "contrast_count": ', nrow(contrast_summary), ",\n",
  '  "total_significant_isoforms": ', sum(contrast_summary$significant_isoforms), ",\n",
  '  "alpha": ', alpha, ",\n",
  '  "lfc_threshold": ', lfc_threshold, ",\n",
  '  "outputs": {\n',
  '    "contrast_summary": "', file.path(outdir, "contrast_summary.tsv"), '",\n',
  '    "report_index": "', file.path(outdir, "report_index.html"), '"\n',
  "  }\n",
  "}\n"
)

writeLines(summary_json, con = file.path(outdir, "differential_isoform_expression_summary.json"))

message("Differential isoform expression complete.")
message("Contrasts: ", nrow(contrast_summary))
message("Total significant isoforms: ", sum(contrast_summary$significant_isoforms))
message("Outputs written to: ", outdir)