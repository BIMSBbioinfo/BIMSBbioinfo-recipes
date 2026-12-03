#!/usr/bin/env Rscript

counts_path <- "standardize_mirna_count_matrix/standardized_counts.tsv"
coldata_path <- "standardize_mirna_count_matrix/coldata.tsv"
outdir <- "normalize_mirna_counts"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(counts_path)) {
  stop("Missing count matrix: ", counts_path, call. = FALSE)
}

if (!file.exists(coldata_path)) {
  stop("Missing coldata: ", coldata_path, call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 is required but is not installed.", call. = FALSE)
}

suppressPackageStartupMessages(library(DESeq2))

counts_df <- read.table(
  counts_path,
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

coldata <- read.table(
  coldata_path,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"sample" %in% colnames(coldata)) {
  stop("coldata must contain a sample column.", call. = FALSE)
}

rownames(coldata) <- coldata$sample

missing_samples <- setdiff(rownames(coldata), colnames(counts_df))

if (length(missing_samples) > 0) {
  stop(
    "Samples missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

counts_df <- counts_df[, rownames(coldata), drop = FALSE]
counts_matrix <- round(as.matrix(counts_df))
storage.mode(counts_matrix) <- "integer"

dds <- DESeqDataSetFromMatrix(
  countData = counts_matrix,
  colData = coldata,
  design = ~ 1
)

dds <- estimateSizeFactors(dds, type = "poscounts")

norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$feature_id <- rownames(norm_counts)
norm_counts <- norm_counts[
  ,
  c("feature_id", setdiff(colnames(norm_counts), "feature_id")),
  drop = FALSE
]

write.table(
  norm_counts,
  file = file.path(outdir, "deseq2_normalized_mirna_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  norm_counts,
  file = file.path(outdir, "deseq2_normalized_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

size_factors <- data.frame(
  sample = names(sizeFactors(dds)),
  size_factor = as.numeric(sizeFactors(dds))
)

write.table(
  size_factors,
  file = file.path(outdir, "deseq2_size_factors.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary <- data.frame(
  metric = c("features", "samples", "total_raw_counts", "method"),
  value = c(
    nrow(counts_matrix),
    ncol(counts_matrix),
    sum(counts_matrix),
    "DESeq2_poscounts"
  )
)

write.table(
  summary,
  file = file.path(outdir, "normalization_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Normalized miRNA counts written to: ", outdir)