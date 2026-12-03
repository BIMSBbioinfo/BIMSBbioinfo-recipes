#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Normalize Counts"
PROCESSED_DIR     <- file.path("data", "processed")
COUNTS_DIR        <- file.path("outputs", "counts")
QC_DIR            <- file.path("outputs", "qc", "samples")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
RAW_COUNTS_FILE   <- file.path(COUNTS_DIR, "raw_counts.tsv")
NORMALIZED_FILE   <- file.path(COUNTS_DIR, "normalized_counts.tsv")
SIZE_FACTORS_FILE <- file.path(COUNTS_DIR, "size_factors.tsv")
VST_FILE          <- file.path(COUNTS_DIR, "vst_counts.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "normalization_summary.tsv")
PCA_PNG           <- file.path(QC_DIR, "pca_plot.png")
PCA_PDF           <- file.path(QC_DIR, "pca_plot.pdf")
DISTANCE_PNG      <- file.path(QC_DIR, "sample_distance_plot.png")
DISTANCE_PDF      <- file.path(QC_DIR, "sample_distance_plot.pdf")
RESERVED_COLUMNS  <- c("sample", "read1", "read2", "paired_end", "sample_type")
VST_MIN_GENES     <- 1000
PCA_TOP_GENES     <- 500
MAX_SHAPE_LEVELS  <- 6
BASE_FONT_SIZE    <- 12
PLOT_WIDTH        <- 6.5
PLOT_HEIGHT       <- 5
PLOT_DPI          <- 300

log_warnings    <- character(0)
log_errors      <- character(0)
outputs_written <- character(0)
counts          <- list()

finish <- function(status) {
  cat(NODE_NAME, " node complete.\n", sep = "")
  cat("Status: ", status, "\n", sep = "")
  for (nm in names(counts)) cat(nm, ": ", counts[[nm]], "\n", sep = "")
  cat("Warnings: ", length(log_warnings), "\n", sep = "")
  for (w in log_warnings) cat("  [warning] ", w, "\n", sep = "")
  cat("Errors: ", length(log_errors), "\n", sep = "")
  for (e in log_errors) cat("  [error] ", e, "\n", sep = "")
  cat("Outputs written: ", length(outputs_written), "\n", sep = "")
  for (o in outputs_written) cat("  [output] ", o, "\n", sep = "")
  if (status != "PASS") quit(save = "no", status = 1)
}

# Remove this node's outputs from earlier runs first, so a failed run never leaves stale results behind.
unlink(c(NORMALIZED_FILE, SIZE_FACTORS_FILE, VST_FILE))
unlink(QC_DIR, recursive = TRUE)
dir.create(COUNTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

save_plot <- function(path, plot, ...) {
  err <- tryCatch({
    ggsave(path, plot, ...)
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(err)) {
    log_errors <<- c(log_errors, paste0("Could not save ", path, ": ", err))
    finish("FAIL")
  }
  outputs_written <<- c(outputs_written, path)
}

for (p in c(SAMPLE_TABLE_FILE, RAW_COUNTS_FILE)) {
  if (!file.exists(p)) {
    node <- if (p == SAMPLE_TABLE_FILE) "Validate Inputs" else "Count Reads"
    log_errors <- c(log_errors, paste0("Missing ", p, ". Run the ", node, " node first."))
    finish("FAIL")
  }
}
sample_table <- utils::read.delim(SAMPLE_TABLE_FILE, colClasses = "character", na.strings = character(0),
                                  quote = "", comment.char = "", stringsAsFactors = FALSE)
counts_df <- utils::read.delim(RAW_COUNTS_FILE, check.names = FALSE, quote = "", comment.char = "",
                               stringsAsFactors = FALSE)
if (!all(c("sample", "sample_type") %in% colnames(sample_table)) || !("feature_id" %in% colnames(counts_df))) {
  log_errors <- c(log_errors, "The sample table or the raw count matrix is incomplete. Re-run Validate Inputs and Count Reads.")
  finish("FAIL")
}
sample_ids <- sample_table$sample
missing_samples <- setdiff(sample_ids, colnames(counts_df))
if (length(missing_samples) > 0) {
  log_errors <- c(log_errors, paste0("Sample(s) missing from the count matrix: ", paste(missing_samples, collapse = ", "),
                                     ". Re-run Count Reads."))
  finish("FAIL")
}

count_matrix <- round(as.matrix(counts_df[, sample_ids, drop = FALSE]))
rownames(count_matrix) <- counts_df$feature_id
n_input <- nrow(count_matrix)
keep <- rowSums(count_matrix) > 0
count_matrix <- count_matrix[keep, , drop = FALSE]
n_zero <- n_input - nrow(count_matrix)
if (nrow(count_matrix) < 2) {
  log_errors <- c(log_errors, "Fewer than two genes have counts; normalization is not possible.")
  finish("FAIL")
}

cov_cols <- setdiff(colnames(sample_table), RESERVED_COLUMNS)
col_data <- sample_table[, c("sample", "sample_type", cov_cols), drop = FALSE]
col_data[] <- lapply(col_data, factor)
rownames(col_data) <- sample_ids

dds <- suppressMessages(DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~ 1))

# Median-of-ratios size factors; the positive-counts estimator is the DESeq2 fallback for sparse data.
size_method <- "ratio"
dds <- tryCatch(estimateSizeFactors(dds), error = function(e) NULL)
if (is.null(dds)) {
  size_method <- "poscounts"
  dds <- suppressMessages(DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~ 1))
  dds <- estimateSizeFactors(dds, type = "poscounts")
  log_warnings <- c(log_warnings, "Every gene has a zero in at least one sample; size factors use the positive-counts estimator.")
}

normalized <- as.data.frame(counts(dds, normalized = TRUE))
normalized <- data.frame(feature_id = rownames(normalized), normalized, check.names = FALSE, stringsAsFactors = FALSE)
write.table(normalized, NORMALIZED_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
size_factors <- data.frame(sample = names(sizeFactors(dds)), size_factor = as.numeric(sizeFactors(dds)),
                           stringsAsFactors = FALSE)
write.table(size_factors, SIZE_FACTORS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, NORMALIZED_FILE, SIZE_FACTORS_FILE)

# Variance-stabilized values for the sample-level plots.
# The fast vst needs at least VST_MIN_GENES genes with a mean normalized count above 5; when it cannot be used,
# the slower varianceStabilizingTransformation is tried before the log2 fallback.
vsd_method <- "none"
vsd <- NULL
if (nrow(dds) >= VST_MIN_GENES) {
  vsd <- tryCatch(suppressMessages(DESeq2::vst(dds, blind = TRUE)), error = function(e) NULL)
  if (!is.null(vsd)) vsd_method <- "vst"
}
if (is.null(vsd)) {
  vsd <- tryCatch(suppressMessages(DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)), error = function(e) NULL)
  if (!is.null(vsd)) vsd_method <- "varianceStabilizingTransformation"
}
if (is.null(vsd)) {
  vsd_method <- "log2(normalized + 1)"
  vsd <- DESeq2::normTransform(dds)
  log_warnings <- c(log_warnings, "The variance-stabilizing transformation failed; the plots use log2(normalized counts + 1).")
}
vst_matrix <- SummarizedExperiment::assay(vsd)
vst_out <- data.frame(feature_id = rownames(vst_matrix), round(vst_matrix, 4), check.names = FALSE, stringsAsFactors = FALSE)
write.table(vst_out, VST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, VST_FILE)

# PCA of the most variable genes
gene_var <- apply(vst_matrix, 1, stats::var)
top_idx  <- order(gene_var, decreasing = TRUE)[seq_len(min(PCA_TOP_GENES, length(gene_var)))]
pca <- stats::prcomp(t(vst_matrix[top_idx, , drop = FALSE]))
pc_percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)

shape_col <- cov_cols[vapply(cov_cols, function(v) nlevels(col_data[[v]]) %in% 2:MAX_SHAPE_LEVELS, logical(1))]
shape_col <- if (length(shape_col) > 0) shape_col[1] else NA_character_

if (ncol(pca$x) >= 2) {
  pca_df <- data.frame(sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                       sample_type = col_data$sample_type, stringsAsFactors = FALSE)
  p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = sample_type))
  if (!is.na(shape_col)) {
    pca_df$shape_group <- col_data[[shape_col]]
    p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = sample_type, shape = shape_group)) + labs(shape = shape_col)
  }
  p_pca <- p_pca +
    geom_point(size = 3.5) +
    geom_text(aes(label = sample), vjust = -1, size = 3, show.legend = FALSE) +
    labs(title = "PCA of variance-stabilized counts",
         subtitle = paste0("Top ", length(top_idx), " most variable genes"),
         x = sprintf("PC1: %.1f%% variance", pc_percent[1]),
         y = sprintf("PC2: %.1f%% variance", pc_percent[2]),
         color = "sample_type") +
    theme_minimal(base_size = BASE_FONT_SIZE)
  save_plot(PCA_PNG, p_pca, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
  save_plot(PCA_PDF, p_pca, width = PLOT_WIDTH, height = PLOT_HEIGHT)
} else {
  log_warnings <- c(log_warnings, "Fewer than two principal components are available; the PCA plot was skipped.")
}

# Sample-to-sample distances, with samples ordered by hierarchical clustering
dist_obj <- stats::dist(t(vst_matrix))
dist_mat <- as.matrix(dist_obj)
n_s      <- nrow(dist_mat)
ord      <- rownames(dist_mat)[stats::hclust(dist_obj)$order]
dist_df  <- data.frame(x = factor(rep(colnames(dist_mat), each = n_s), levels = ord),
                       y = factor(rep(rownames(dist_mat), times = n_s), levels = rev(ord)),
                       distance = as.vector(dist_mat))
p_dist <- ggplot(dist_df, aes(x = x, y = y, fill = distance)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#08306b", high = "#f7fbff", name = "Distance") +
  labs(title = "Sample distances", subtitle = "Euclidean distance between variance-stabilized profiles", x = NULL, y = NULL) +
  theme_minimal(base_size = BASE_FONT_SIZE) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
save_plot(DISTANCE_PNG, p_dist, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
save_plot(DISTANCE_PDF, p_dist, width = PLOT_WIDTH, height = PLOT_HEIGHT)

summary_tbl <- data.frame(
  metric = c("samples", "genes_in_count_matrix", "genes_used", "genes_dropped_all_zero", "size_factor_method",
             "transformation", "pca_genes", "pc1_percent_variance", "pc2_percent_variance"),
  value  = c(ncol(count_matrix), n_input, nrow(count_matrix), n_zero, size_method, vsd_method, length(top_idx),
             round(pc_percent[1], 2), if (length(pc_percent) >= 2) round(pc_percent[2], 2) else NA),
  stringsAsFactors = FALSE
)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

counts[["Samples"]] <- ncol(count_matrix)
counts[["Genes used"]] <- paste0(nrow(count_matrix), " of ", n_input, " (", n_zero, " all-zero genes dropped)")
counts[["Size factors"]] <- paste0(round(min(size_factors$size_factor), 3), " to ", round(max(size_factors$size_factor), 3),
                                   " (", size_method, ")")
counts[["Transformation for plots"]] <- vsd_method
counts[["PCA variance (PC1, PC2) %"]] <- paste(round(pc_percent[1], 1), if (length(pc_percent) >= 2) round(pc_percent[2], 1) else "NA", sep = ", ")

finish("PASS")