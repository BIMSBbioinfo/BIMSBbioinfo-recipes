#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Trim and QC Reads"
PROCESSED_DIR     <- file.path("data", "processed")
TRIMMED_DIR       <- file.path(PROCESSED_DIR, "trimmed_reads")
QC_DIR            <- file.path("outputs", "qc", "fastp")
LOGS_DIR          <- file.path(QC_DIR, "logs")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
MANIFEST_FILE     <- file.path(TRIMMED_DIR, "trimmed_manifest.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "fastp_summary.tsv")
TRIM_TOOL         <- "fastp"
TRIM_CONDA_PACKAGE <- "fastp"
# Adapter sequences given to fastp, as in the PiGx settings (Illumina TruSeq adapters).
ADAPTER_READ1     <- "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_READ2     <- "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
LOW_RETENTION_WARNING <- 0.5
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
dir.create(LOGS_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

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

# Value of a nested field of the fastp JSON report; 0 when it is absent.
field <- function(x, ...) {
  for (k in c(...)) {
    if (is.null(x[[k]])) return(0)
    x <- x[[k]]
  }
  as.numeric(x)
}

summary_rows  <- list()
manifest_rows <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples$sample[i]
  read1  <- samples$read1[i]
  read2  <- samples$read2[i]
  paired <- samples$paired_end[i] == "yes"
  kind   <- if (paired) "pe" else "se"

  out1 <- file.path(TRIMMED_DIR, paste0(sample, if (paired) ".trimmed.R1.fq.gz" else ".trimmed.fq.gz"))
  out2 <- if (paired) file.path(TRIMMED_DIR, paste0(sample, ".trimmed.R2.fq.gz")) else ""
  html <- file.path(QC_DIR, paste0(sample, ".", kind, ".fastp.html"))
  json <- file.path(QC_DIR, paste0(sample, ".", kind, ".fastp.json"))

  args <- c("--in1", shQuote(read1))
  if (paired) args <- c(args, "--in2", shQuote(read2))
  args <- c(args, "--out1", shQuote(out1))
  if (paired) args <- c(args, "--out2", shQuote(out2))
  args <- c(args, "-h", shQuote(html), "-j", shQuote(json),
            paste0("--adapter_sequence=", ADAPTER_READ1), paste0("--adapter_sequence_r2=", ADAPTER_READ2))

  res <- run_tool(trim_path, args)
  log_path <- file.path(LOGS_DIR, paste0(sample, ".fastp.log"))
  writeLines(c(paste0("COMMAND: ", TRIM_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", res$output), log_path)
  outputs_written <- c(outputs_written, log_path)

  if (res$status != 0) {
    tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
    log_errors <- c(log_errors, paste0(TRIM_TOOL, " failed for sample ", sample, " (exit status ", res$status,
                                       "). Last output: ", paste(tail_lines, collapse = " | "), " See ", log_path, "."))
    finish("FAIL")
  }
  for (f in c(out1, if (paired) out2, json, html)) {
    if (!file.exists(f)) {
      log_errors <- c(log_errors, paste0("fastp did not write the expected file for sample ", sample, ": ", f))
      finish("FAIL")
    }
  }

  fp <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(fp)) {
    log_errors <- c(log_errors, paste0("The fastp report could not be read: ", json))
    finish("FAIL")
  }
  unit      <- if (paired) 2 else 1
  reads_in  <- field(fp, "summary", "before_filtering", "total_reads") / unit
  reads_out <- field(fp, "summary", "after_filtering", "total_reads") / unit
  if (reads_in == 0) {
    log_errors <- c(log_errors, paste0("No reads were found in the input of sample ", sample, "."))
    finish("FAIL")
  }
  if (reads_out == 0) {
    log_errors <- c(log_errors, paste0("No reads remain for sample ", sample, " after trimming and filtering."))
    finish("FAIL")
  }
  retained <- reads_out / reads_in
  if (retained < LOW_RETENTION_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", round(100 * retained, 1),
                                           "% of reads remain after trimming and filtering."))
  }

  outputs_written <- c(outputs_written, json, html)
  manifest_rows[[i]] <- data.frame(sample = sample, read1 = out1, read2 = out2,
                                   paired_end = if (paired) "yes" else "no", stringsAsFactors = FALSE)
  summary_rows[[i]]  <- data.frame(
    sample = sample, paired_end = if (paired) "yes" else "no",
    reads_in = reads_in, reads_out = reads_out, percent_retained = round(100 * retained, 2),
    low_quality_reads = field(fp, "filtering_result", "low_quality_reads") / unit,
    too_many_N_reads  = field(fp, "filtering_result", "too_many_N_reads") / unit,
    too_short_reads   = field(fp, "filtering_result", "too_short_reads") / unit,
    adapter_trimmed_reads = field(fp, "adapter_cutting", "adapter_trimmed_reads"),
    q30_rate_before = round(field(fp, "summary", "before_filtering", "q30_rate"), 4),
    q30_rate_after  = round(field(fp, "summary", "after_filtering", "q30_rate"), 4),
    trimmed_read1 = out1, trimmed_read2 = out2, stringsAsFactors = FALSE
  )
}

manifest    <- do.call(rbind, manifest_rows)
summary_tbl <- do.call(rbind, summary_rows)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE, SUMMARY_FILE)

counts[["Trimmer"]] <- tool_version
counts[["Samples"]] <- nrow(summary_tbl)
counts[["Reads in (total, pairs for paired-end)"]]  <- format(sum(summary_tbl$reads_in), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Reads out (total, pairs for paired-end)"]] <- format(sum(summary_tbl$reads_out), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Retained per sample (%)"]] <- paste0(min(summary_tbl$percent_retained), " to ", max(summary_tbl$percent_retained))
counts[["Adapter-trimmed reads (total, mates counted separately)"]] <- format(sum(summary_tbl$adapter_trimmed_reads), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Mean Q30 rate before / after"]] <- paste0(round(mean(summary_tbl$q30_rate_before), 3), " / ", round(mean(summary_tbl$q30_rate_after), 3))
counts[["fastp reports (HTML and JSON)"]] <- 2 * nrow(summary_tbl)

finish("PASS")