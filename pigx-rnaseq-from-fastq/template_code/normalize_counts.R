#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME            <- "Normalize Counts"
PROCESSED_DIR        <- file.path("data", "processed")
COUNTS_MANIFEST_FILE <- file.path(PROCESSED_DIR, "counts_manifest.tsv")
COLDATA_FILE         <- file.path(PROCESSED_DIR, "colData.tsv")
NORMALIZED_ROOT      <- file.path("outputs", "counts", "normalized")
options(scipen = 999)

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
# Only the folders of the gene counts are removed; the Salmon results are written by another node.
unlink(file.path(NORMALIZED_ROOT, c("hisat2", "star")), recursive = TRUE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(DESeq2)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

if (!file.exists(COUNTS_MANIFEST_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", COUNTS_MANIFEST_FILE, ". Run the Count Reads node first."))
  finish("FAIL")
}
manifest <- tryCatch(
  utils::read.delim(COUNTS_MANIFEST_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
if (is.null(manifest) || !all(c("setting", "value") %in% colnames(manifest))) {
  log_errors <- c(log_errors, paste0(COUNTS_MANIFEST_FILE, " could not be read. Re-run Count Reads."))
  finish("FAIL")
}
get_key <- function(key) {
  v <- manifest$value[manifest$setting == key]
  if (length(v) == 1) v else ""
}
counts_file <- get_key("counts_file")
aligner     <- get_key("aligner")
if (!nzchar(counts_file) || !file.exists(counts_file)) {
  log_errors <- c(log_errors, paste0("The count matrix was not found: ", counts_file, ". Re-run Count Reads."))
  finish("FAIL")
}
if (!file.exists(COLDATA_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", COLDATA_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}

# gene names can contain quotes or hash signs (for example beta'COP), so they are read as plain text
count_matrix <- read.table(counts_file, header = TRUE, row.names = 1, sep = "\t", quote = "", comment.char = "", check.names = FALSE)
col_data     <- read.table(COLDATA_FILE)

common <- intersect(colnames(count_matrix), rownames(col_data))
if (length(common) < ncol(count_matrix)) {
  log_errors <- c(log_errors, "Not all samples in the count matrix can be found in the sample table (colData).")
  finish("FAIL")
}
# the counts and the sample table follow the order of the common samples
col_data     <- col_data[common, , drop = FALSE]
count_matrix <- count_matrix[, common, drop = FALSE]

dds <- DESeq2::DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~1)

# The size factors are the median-of-ratios estimates of DESeq2. When every gene has a zero count
# the ratio method cannot be used, and the positive-counts estimate takes its place.
size_method <- "ratio"
dds_sf <- tryCatch(DESeq2::estimateSizeFactors(dds), error = function(e) NULL)
if (is.null(dds_sf)) {
  dds_sf <- tryCatch(DESeq2::estimateSizeFactors(dds, type = "poscounts"), error = function(e) NULL)
  size_method <- "poscounts"
  if (is.null(dds_sf)) {
    log_errors <- c(log_errors, "The size factors could not be estimated from the count matrix.")
    finish("FAIL")
  }
  log_warnings <- c(log_warnings, "Every gene has at least one zero count, so the size factors were estimated with the 'poscounts' method.")
}
dds <- dds_sf
size_factor <- DESeq2::sizeFactors(dds)

out_dir <- file.path(NORMALIZED_ROOT, aligner)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
norm_counts_file  <- file.path(out_dir, "deseq_normalized_counts.tsv")
size_factors_file <- file.path(out_dir, "deseq_size_factors.txt")

write.table(x = as.data.frame(size_factor), file = size_factors_file, quote = FALSE, sep = "\t")
write.table(x = DESeq2::counts(dds, normalized = TRUE), file = norm_counts_file, quote = FALSE, sep = "\t")
outputs_written <- c(outputs_written, norm_counts_file, size_factors_file)

counts[["Samples"]] <- ncol(count_matrix)
counts[["Genes"]] <- format(nrow(count_matrix), big.mark = ",", trim = TRUE)
counts[["Size factor method"]] <- size_method
counts[["Size factors (min to max)"]] <- paste0(round(min(size_factor), 3), " to ", round(max(size_factor), 3))

finish("PASS")