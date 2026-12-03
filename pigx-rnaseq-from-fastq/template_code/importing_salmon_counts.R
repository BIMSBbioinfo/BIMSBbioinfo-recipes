#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Import Salmon Counts"
PROCESSED_DIR     <- file.path("data", "processed")
SALMON_DIR        <- file.path("outputs", "salmon")
RAW_DIR           <- file.path("outputs", "counts", "raw_counts", "salmon")
NORMALIZED_DIR    <- file.path("outputs", "counts", "normalized", "salmon")
COLDATA_FILE      <- file.path(PROCESSED_DIR, "colData.tsv")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "salmon_counts_manifest.tsv")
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
unlink(c(RAW_DIR, NORMALIZED_DIR), recursive = TRUE)
unlink(MANIFEST_FILE)
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(NORMALIZED_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
    library(data.table)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

if (!file.exists(COLDATA_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", COLDATA_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
col_data <- read.table(COLDATA_FILE)
samples  <- rownames(col_data)

quant_files <- function(type) {
  file_name <- if (type == "transcripts") "quant.sf" else "quant.genes.sf"
  files <- file.path(SALMON_DIR, samples, file_name)
  names(files) <- samples
  files
}
for (type in c("transcripts", "genes")) {
  missing <- quant_files(type)[!file.exists(quant_files(type))]
  if (length(missing) > 0) {
    log_errors <- c(log_errors, paste0("Salmon results not found: ", paste(missing, collapse = ", "),
                                       ". Re-run Salmon Quantification."))
    finish("FAIL")
  }
}

# Raw counts of transcripts and genes, through tximport and DESeq2, as in PiGx
write_counts <- function(type) {
  files <- quant_files(type)
  txi <- tximport::tximport(files, type = "salmon", txOut = TRUE)
  design <- if (length(unique(col_data$sample_type)) < 2) ~1 else ~group
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(txi, col_data, design))
  out_file <- file.path(RAW_DIR, paste0("counts_from_SALMON.", type, ".tsv"))
  write.table(x = DESeq2::counts(dds), file = out_file, quote = FALSE, sep = "\t")
  list(file = out_file, rows = nrow(dds), total = sum(DESeq2::counts(dds)))
}

# TPM values, merged over the samples by the name of the transcript or gene
write_tpm <- function(type) {
  files <- quant_files(type)
  tpm_tables <- lapply(names(files), function(n) {
    df <- subset(data.table::fread(files[[n]]), select = c("Name", "TPM"))
    colnames(df) <- c("Name", n)
    df
  })
  names(tpm_tables) <- names(files)
  tpm_matrix <- as.data.frame(Reduce(function(...) merge(..., all = TRUE, by = c("Name")), tpm_tables))
  rownames(tpm_matrix) <- tpm_matrix$Name
  tpm_matrix <- tpm_matrix[-1]
  out_file <- file.path(NORMALIZED_DIR, paste0("TPM_counts_from_SALMON.", type, ".tsv"))
  write.table(x = tpm_matrix, file = out_file, quote = FALSE, sep = "\t")
  list(file = out_file, rows = nrow(tpm_matrix))
}

res <- tryCatch({
  list(raw_transcripts = write_counts("transcripts"), raw_genes = write_counts("genes"),
       tpm_transcripts = write_tpm("transcripts"), tpm_genes = write_tpm("genes"))
}, error = function(e) e)
if (inherits(res, "error")) {
  log_errors <- c(log_errors, paste0("The Salmon results could not be imported: ", conditionMessage(res)))
  finish("FAIL")
}

manifest <- data.frame(
  setting = c("counts_transcripts", "counts_genes", "tpm_transcripts", "tpm_genes"),
  value   = c(res$raw_transcripts$file, res$raw_genes$file, res$tpm_transcripts$file, res$tpm_genes$file),
  stringsAsFactors = FALSE
)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, res$raw_transcripts$file, res$raw_genes$file,
                     res$tpm_transcripts$file, res$tpm_genes$file, MANIFEST_FILE)

counts[["Samples"]] <- length(samples)
counts[["Transcripts"]] <- format(res$raw_transcripts$rows, big.mark = ",", trim = TRUE)
counts[["Genes"]] <- format(res$raw_genes$rows, big.mark = ",", trim = TRUE)
counts[["Estimated counts, transcript level (all samples)"]] <- format(round(res$raw_transcripts$total), big.mark = ",", trim = TRUE)
counts[["Estimated counts, gene level (all samples)"]] <- format(round(res$raw_genes$total), big.mark = ",", trim = TRUE)

finish("PASS")