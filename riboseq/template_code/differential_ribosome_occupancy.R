#!/usr/bin/env Rscript

outdir <- "differential_ribosome_occupancy"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

validated_dir <- "validate_rpf_count_data"

counts_path <- file.path(validated_dir, "riboseq_rpf_counts.tsv")
coldata_path <- file.path(validated_dir, "riboseq_coldata.tsv")
contrasts_path <- file.path(validated_dir, "contrasts.tsv")
gene_metadata_path <- file.path(validated_dir, "gene_metadata.tsv")

if (!file.exists(counts_path)) {
  stop("Ribo-seq RPF count matrix does not exist: ", counts_path, call. = FALSE)
}

if (!file.exists(coldata_path)) {
  stop("Ribo-seq coldata does not exist: ", coldata_path, call. = FALSE)
}

if (!file.exists(contrasts_path)) {
  stop("Contrast table does not exist: ", contrasts_path, call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("The R package DESeq2 is required but is not installed.", call. = FALSE)
}

suppressPackageStartupMessages(library(DESeq2))

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (x == "") "contrast" else x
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

  if (!"gene_id" %in% colnames(df)) {
    stop("Count matrix must contain gene_id column.", call. = FALSE)
  }

  gene_name <- if ("gene_name" %in% colnames(df)) df$gene_name else rep("", nrow(df))
  sample_cols <- setdiff(colnames(df), c("gene_id", "gene_name"))

  counts <- df[, sample_cols, drop = FALSE]

  for (sample in sample_cols) {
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
  rownames(mat) <- df$gene_id
  storage.mode(mat) <- "integer"

  list(
    matrix = mat,
    gene_id = df$gene_id,
    gene_name = gene_name
  )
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
          DESeq(dds, fitType = "mean", quiet = TRUE)
        }
      )
    }
  )
}

counts_info <- read_counts(counts_path)
counts_matrix <- counts_info$matrix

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
  stop("Ribo-seq coldata must contain sample column.", call. = FALSE)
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

gene_name_map <- setNames(counts_info$gene_name, counts_info$gene_id)

contrast_summaries <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast_name <- contrasts$contrast_name[i]
  variable <- contrasts$variable[i]
  numerator <- contrasts$numerator[i]
  denominator <- contrasts$denominator[i]

  contrast_dir <- file.path(outdir, sanitize_name(contrast_name))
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

  contrast_coldata[[variable]] <- factor(contrast_coldata[[variable]])
  contrast_coldata[[variable]] <- relevel(contrast_coldata[[variable]], ref = denominator)

  keep_genes <- rowSums(contrast_counts >= 10) >= 2
  if (sum(keep_genes) < 2) {
    keep_genes <- rowSums(contrast_counts) > 0
  }

  contrast_counts <- contrast_counts[keep_genes, , drop = FALSE]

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
    alpha = 0.05
  )

  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df$gene_name <- unname(gene_name_map[res_df$gene_id])
  res_df$gene_name[is.na(res_df$gene_name)] <- ""

  res_df <- res_df[, c(
    "gene_id",
    "gene_name",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )]

  res_df <- res_df[order(res_df$padj, res_df$pvalue, na.last = TRUE), ]

  results_path <- file.path(contrast_dir, "deseq2_ribosome_occupancy_results.tsv")

  write.table(
    res_df,
    file = results_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  significant <- res_df[
    !is.na(res_df$padj) &
      res_df$padj < 0.05 &
      !is.na(res_df$log2FoldChange) &
      abs(res_df$log2FoldChange) >= 1,
    ,
    drop = FALSE
  ]

  significant_path <- file.path(contrast_dir, "significant_ribosome_occupancy_results.tsv")

  write.table(
    significant,
    file = significant_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
  normalized$gene_id <- rownames(normalized)
  normalized$gene_name <- unname(gene_name_map[normalized$gene_id])
  normalized$gene_name[is.na(normalized$gene_name)] <- ""
  normalized <- normalized[, c("gene_id", "gene_name", rownames(contrast_coldata)), drop = FALSE]

  normalized_path <- file.path(contrast_dir, "contrast_normalized_rpf_counts.tsv")

  write.table(
    normalized,
    file = normalized_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  ma_plot <- file.path(contrast_dir, "ma_plot.png")
  png(ma_plot, width = 900, height = 700)
  plotMA(res, main = paste("Ribo-seq occupancy:", contrast_name), ylim = c(-6, 6))
  dev.off()

  volcano_plot <- file.path(contrast_dir, "volcano_plot.png")
  volcano_df <- res_df
  volcano_df$neg_log10_padj <- -log10(volcano_df$padj)
  volcano_df$neg_log10_padj[!is.finite(volcano_df$neg_log10_padj)] <- NA
  volcano_df$significant <- !is.na(volcano_df$padj) &
    volcano_df$padj < 0.05 &
    !is.na(volcano_df$log2FoldChange) &
    abs(volcano_df$log2FoldChange) >= 1

  png(volcano_plot, width = 900, height = 700)
  plot(
    volcano_df$log2FoldChange,
    volcano_df$neg_log10_padj,
    pch = 16,
    cex = 0.8,
    col = ifelse(volcano_df$significant, "#C62828", "#555555"),
    xlab = paste0("log2 fold change: ", numerator, " vs ", denominator),
    ylab = "-log10 adjusted p-value",
    main = paste("Ribo-seq occupancy:", contrast_name)
  )
  abline(v = c(-1, 1), lty = 2, col = "#777777")
  abline(h = -log10(0.05), lty = 2, col = "#777777")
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

  up_count <- sum(
    !is.na(significant$log2FoldChange) &
      significant$log2FoldChange > 0
  )

  down_count <- sum(
    !is.na(significant$log2FoldChange) &
      significant$log2FoldChange < 0
  )

  report_path <- file.path(contrast_dir, "report.html")

  html <- paste0(
    "<!doctype html>\n",
    "<html><head><meta charset=\"utf-8\"><title>", contrast_name, "</title></head><body>\n",
    "<h1>Differential ribosome occupancy: ", contrast_name, "</h1>\n",
    "<p>Contrast: <code>", numerator, "</code> vs <code>", denominator, "</code> using variable <code>", variable, "</code>.</p>\n",
    "<ul>\n",
    "<li>Tested genes: <code>", nrow(res_df), "</code></li>\n",
    "<li>Significant genes: <code>", nrow(significant), "</code></li>\n",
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
    "<li><a href=\"deseq2_ribosome_occupancy_results.tsv\">DESeq2 results</a></li>\n",
    "<li><a href=\"significant_ribosome_occupancy_results.tsv\">Significant results</a></li>\n",
    "<li><a href=\"contrast_normalized_rpf_counts.tsv\">Normalized RPF counts</a></li>\n",
    "</ul>\n",
    "</body></html>\n"
  )

  writeLines(html, con = report_path)

  contrast_summaries[[length(contrast_summaries) + 1]] <- data.frame(
    contrast_name = contrast_name,
    variable = variable,
    numerator = numerator,
    denominator = denominator,
    sample_count = nrow(contrast_coldata),
    tested_genes = nrow(res_df),
    significant_genes = nrow(significant),
    higher_in_numerator = up_count,
    lower_in_numerator = down_count,
    results = results_path,
    significant_results = significant_path,
    report = report_path,
    stringsAsFactors = FALSE
  )
}

contrast_summary <- do.call(rbind, contrast_summaries)

write.table(
  contrast_summary,
  file = file.path(outdir, "contrast_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

index_items <- paste(
  apply(contrast_summary, 1, function(row) {
    paste0(
      "<li><a href=\"", sanitize_name(row[["contrast_name"]]), "/report.html\">",
      row[["contrast_name"]],
      "</a>: ",
      row[["significant_genes"]],
      " significant gene(s)</li>"
    )
  }),
  collapse = "\n"
)

index_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Differential ribosome occupancy</title></head><body>\n",
  "<h1>Differential ribosome occupancy</h1>\n",
  "<p>DESeq2 differential analysis of Ribo-seq RPF counts.</p>\n",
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
  '  "total_significant_genes": ', sum(contrast_summary$significant_genes), ",\n",
  '  "outputs": {\n',
  '    "contrast_summary": "', file.path(outdir, "contrast_summary.tsv"), '",\n',
  '    "report_index": "', file.path(outdir, "report_index.html"), '"\n',
  "  }\n",
  "}\n"
)

writeLines(summary_json, con = file.path(outdir, "differential_ribosome_occupancy_summary.json"))

message("Differential ribosome occupancy complete.")
message("Contrasts: ", nrow(contrast_summary))
message("Total significant genes: ", sum(contrast_summary$significant_genes))
message("Outputs written to: ", outdir)