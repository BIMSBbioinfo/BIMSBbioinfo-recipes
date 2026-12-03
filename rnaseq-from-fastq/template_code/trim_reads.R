#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Trim Reads"
PROCESSED_DIR     <- file.path("data", "processed")
TRIMMED_DIR       <- file.path(PROCESSED_DIR, "trimmed_reads")
QC_DIR            <- file.path("outputs", "qc", "trimming")
REPORTS_DIR       <- file.path(QC_DIR, "reports")
LOGS_DIR          <- file.path(QC_DIR, "logs")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
MANIFEST_FILE     <- file.path(TRIMMED_DIR, "trimmed_manifest.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "trimming_summary.tsv")
TRIM_TOOL         <- "trim_galore"
TRIM_CONDA_PACKAGE <- "trim-galore"
TRIM_QUALITY      <- 20
MIN_LENGTH        <- 20
THREADS           <- 2
LOW_RETENTION_WARNING <- 0.5
COUNT_CHUNK_LINES <- 4e6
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
unlink(TRIMMED_DIR, recursive = TRUE)
unlink(QC_DIR, recursive = TRUE)
dir.create(TRIMMED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOGS_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SAMPLE_TABLE_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SAMPLE_TABLE_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
samples <- tryCatch(
  utils::read.delim(SAMPLE_TABLE_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
needed <- c("sample", "read1", "read2", "paired_end")
if (is.null(samples) || nrow(samples) == 0 || !all(needed %in% colnames(samples))) {
  log_errors <- c(log_errors, paste0(SAMPLE_TABLE_FILE, " could not be read or is incomplete. Re-run Validate Inputs."))
  finish("FAIL")
}

trim_path <- unname(Sys.which(TRIM_TOOL))
if (!nzchar(trim_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", TRIM_TOOL, "' was not found in this node's environment ",
                                     "(conda package: ", TRIM_CONDA_PACKAGE, ")."))
  finish("FAIL")
}

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}

ver_out <- run_tool(trim_path, "--version")$output
ver_out <- ver_out[nzchar(trimws(ver_out))]
tool_version <- if (length(ver_out) > 0) trimws(ver_out[1]) else "unknown"

count_reads <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  n <- 0
  repeat {
    chunk <- readLines(con, n = COUNT_CHUNK_LINES, warn = FALSE)
    if (length(chunk) == 0) break
    n <- n + length(chunk)
  }
  n %/% 4
}

fastq_pattern <- "\\.f(ast)?q(\\.gz)?$"
manifest_rows <- list()
summary_rows  <- list()

for (i in seq_len(nrow(samples))) {
  sample  <- samples$sample[i]
  read1   <- samples$read1[i]
  read2   <- samples$read2[i]
  paired  <- samples$paired_end[i] == "yes"
  out_dir <- file.path(TRIMMED_DIR, sample)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  args <- c("-q", TRIM_QUALITY, "--length", MIN_LENGTH, "--cores", THREADS,
            "--basename", shQuote(sample), "-o", shQuote(out_dir))
  if (paired) args <- c(args, "--paired", shQuote(read1), shQuote(read2)) else args <- c(args, shQuote(read1))

  res <- run_tool(trim_path, args)
  log_path <- file.path(LOGS_DIR, paste0(sample, ".trim_galore.log"))
  writeLines(c(paste0("COMMAND: ", TRIM_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", res$output), log_path)
  outputs_written <- c(outputs_written, log_path)

  if (res$status != 0) {
    tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
    log_errors <- c(log_errors, paste0(TRIM_TOOL, " failed for sample ", sample, " (exit status ", res$status,
                                       "). Last output: ", paste(tail_lines, collapse = " | "), " See ", log_path, "."))
    finish("FAIL")
  }

  produced <- list.files(out_dir)
  if (paired) {
    out1 <- produced[startsWith(produced, paste0(sample, "_val_1.")) & grepl(fastq_pattern, produced)]
    out2 <- produced[startsWith(produced, paste0(sample, "_val_2.")) & grepl(fastq_pattern, produced)]
  } else {
    out1 <- produced[startsWith(produced, paste0(sample, "_trimmed.")) & grepl(fastq_pattern, produced)]
    out2 <- character(0)
  }
  if (length(out1) != 1 || (paired && length(out2) != 1)) {
    log_errors <- c(log_errors, paste0("Could not find the trimmed FASTQ file(s) for sample ", sample, " in ", out_dir,
                                       ". Files present: ", paste(produced, collapse = ", "), "."))
    finish("FAIL")
  }

  report_files <- list.files(out_dir, pattern = "report", ignore.case = TRUE, full.names = TRUE)
  if (length(report_files) > 0) {
    file.copy(report_files, REPORTS_DIR, overwrite = TRUE)
    unlink(report_files)
  }

  trimmed1 <- file.path(out_dir, out1)
  trimmed2 <- if (paired) file.path(out_dir, out2) else ""
  reads_in  <- count_reads(read1)
  reads_out <- count_reads(trimmed1)
  if (reads_out == 0) {
    log_errors <- c(log_errors, paste0("No reads remain for sample ", sample, " after trimming."))
    finish("FAIL")
  }
  retained <- reads_out / reads_in
  if (retained < LOW_RETENTION_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", round(100 * retained, 1),
                                           "% of reads remain after trimming."))
  }

  manifest_rows[[i]] <- data.frame(sample = sample, read1 = trimmed1, read2 = trimmed2,
                                   paired_end = if (paired) "yes" else "no", stringsAsFactors = FALSE)
  summary_rows[[i]]  <- data.frame(sample = sample, paired_end = if (paired) "yes" else "no",
                                   reads_in = reads_in, reads_out = reads_out,
                                   percent_retained = round(100 * retained, 2),
                                   trimmed_read1 = trimmed1, trimmed_read2 = trimmed2,
                                   stringsAsFactors = FALSE)
}

manifest <- do.call(rbind, manifest_rows)
summary_tbl <- do.call(rbind, summary_rows)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE, SUMMARY_FILE)

n_reports <- length(list.files(REPORTS_DIR))
counts[["Trimmer"]] <- tool_version
counts[["Samples"]] <- nrow(summary_tbl)
counts[["Reads in (total)"]]  <- format(sum(summary_tbl$reads_in), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Reads out (total)"]] <- format(sum(summary_tbl$reads_out), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Retained per sample (%)"]] <- paste0(min(summary_tbl$percent_retained), " to ", max(summary_tbl$percent_retained))
counts[["Trimming reports"]] <- n_reports

finish("PASS")