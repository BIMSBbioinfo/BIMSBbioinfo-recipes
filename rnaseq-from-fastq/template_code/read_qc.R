#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Read QC"
PROCESSED_DIR     <- file.path("data", "processed")
QC_DIR            <- file.path("outputs", "qc", "fastqc")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "fastqc_summary.tsv")
RUN_LOG_FILE      <- file.path(QC_DIR, "fastqc_run.log")
FASTQC_TOOL       <- "fastqc"
FASTQC_CONDA_PACKAGE <- "fastqc"
THREADS           <- 2
# Modules whose FAIL status is reported as a warning (other FAILs are common in RNA-seq data).
WARN_ON_FAIL_MODULES <- c("per_base_sequence_quality", "per_sequence_quality_scores", "adapter_content")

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
unlink(QC_DIR, recursive = TRUE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SAMPLE_TABLE_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SAMPLE_TABLE_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
samples <- tryCatch(
  utils::read.delim(SAMPLE_TABLE_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
if (is.null(samples) || nrow(samples) == 0 || !all(c("sample", "read1", "read2") %in% colnames(samples))) {
  log_errors <- c(log_errors, paste0(SAMPLE_TABLE_FILE, " could not be read or is incomplete. Re-run Validate Inputs."))
  finish("FAIL")
}

fastqc_path <- unname(Sys.which(FASTQC_TOOL))
if (!nzchar(fastqc_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", FASTQC_TOOL, "' was not found in this node's environment ",
                                     "(conda package: ", FASTQC_CONDA_PACKAGE, ")."))
  finish("FAIL")
}

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}
ver_out <- run_tool(fastqc_path, "--version")$output
ver_out <- ver_out[nzchar(trimws(ver_out))]
tool_version <- if (length(ver_out) > 0) trimws(ver_out[1]) else "unknown"

fq_inputs <- rbind(
  data.frame(sample = samples$sample, read = "R1", path = samples$read1, stringsAsFactors = FALSE),
  data.frame(sample = samples$sample, read = "R2", path = samples$read2, stringsAsFactors = FALSE)
)
fq_inputs <- fq_inputs[nzchar(fq_inputs$path), , drop = FALSE]
fq_inputs <- fq_inputs[order(match(fq_inputs$sample, samples$sample), fq_inputs$read), , drop = FALSE]

# FastQC names its output after the file name without the FASTQ and compression extensions.
fastqc_name <- function(path) {
  x <- basename(path)
  x <- sub("\\.gz$", "", x)
  x <- sub("\\.bz2$", "", x)
  x <- sub("\\.(txt|fastq|fq|csfastq|sam|bam)$", "", x)
  x
}
fq_inputs$report_name <- vapply(fq_inputs$path, fastqc_name, character(1))
if (anyDuplicated(fq_inputs$report_name) > 0) {
  dups <- unique(fq_inputs$report_name[duplicated(fq_inputs$report_name)])
  log_errors <- c(log_errors, paste0("FASTQ file names must be unique across samples, because FastQC names its reports after them: ",
                                     paste(dups, collapse = ", ")))
  finish("FAIL")
}

args <- c("--quiet", "--threads", THREADS, "--outdir", shQuote(QC_DIR), shQuote(fq_inputs$path))
res  <- run_tool(fastqc_path, args)
writeLines(c(paste0("COMMAND: ", FASTQC_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", res$output), RUN_LOG_FILE)
outputs_written <- c(outputs_written, RUN_LOG_FILE)

zips <- file.path(QC_DIR, paste0(fq_inputs$report_name, "_fastqc.zip"))
missing_zip <- zips[!file.exists(zips)]
if (res$status != 0 || length(missing_zip) > 0) {
  tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
  log_errors <- c(log_errors, paste0("FastQC failed (exit status ", res$status, "); ", length(missing_zip),
                                     " report(s) missing. Last output: ", paste(tail_lines, collapse = " | "),
                                     " See ", RUN_LOG_FILE, "."))
  finish("FAIL")
}

parse_report <- function(zip, report_name) {
  tmp <- tempfile("fastqc_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  inner <- paste0(report_name, "_fastqc/", c("summary.txt", "fastqc_data.txt"))
  utils::unzip(zip, files = inner, exdir = tmp, junkpaths = TRUE)
  summary_lines <- readLines(file.path(tmp, "summary.txt"), warn = FALSE)
  parts <- strsplit(summary_lines, "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 2]
  status <- vapply(parts, function(p) p[1], character(1))
  module <- gsub("[^a-z0-9]+", "_", tolower(vapply(parts, function(p) p[2], character(1))))
  module <- sub("_$", "", module)
  names(status) <- module
  data_lines <- readLines(file.path(tmp, "fastqc_data.txt"), n = 60, warn = FALSE)
  pick <- function(key) {
    l <- data_lines[startsWith(data_lines, paste0(key, "\t"))]
    if (length(l) == 0) NA_character_ else sub(paste0("^", key, "\t"), "", l[1])
  }
  list(status = status, total = pick("Total Sequences"), length = pick("Sequence length"), gc = pick("%GC"))
}

rows <- vector("list", nrow(fq_inputs))
for (i in seq_len(nrow(fq_inputs))) {
  rep_i <- tryCatch(parse_report(zips[i], fq_inputs$report_name[i]), error = function(e) NULL)
  if (is.null(rep_i)) {
    log_errors <- c(log_errors, paste0("Could not read the FastQC report ", zips[i], "."))
    finish("FAIL")
  }
  rows[[i]] <- cbind(
    data.frame(sample = fq_inputs$sample[i], read = fq_inputs$read[i], fastq = basename(fq_inputs$path[i]),
               total_sequences = rep_i$total, sequence_length = rep_i$length, percent_gc = rep_i$gc,
               stringsAsFactors = FALSE),
    as.data.frame(as.list(rep_i$status), stringsAsFactors = FALSE)
  )
  failed <- names(rep_i$status)[rep_i$status == "FAIL" & names(rep_i$status) %in% WARN_ON_FAIL_MODULES]
  for (m in failed) {
    log_warnings <- c(log_warnings, paste0(fq_inputs$sample[i], " ", fq_inputs$read[i], ": FastQC reports FAIL for ",
                                           gsub("_", " ", m), "."))
  }
}
summary_tbl <- do.call(rbind, rows)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

module_cols <- setdiff(colnames(summary_tbl), c("sample", "read", "fastq", "total_sequences", "sequence_length", "percent_gc"))
status_all <- unlist(summary_tbl[, module_cols, drop = FALSE])
total_seq  <- suppressWarnings(as.numeric(summary_tbl$total_sequences))

counts[["FastQC"]] <- tool_version
counts[["Samples"]] <- length(unique(summary_tbl$sample))
counts[["FASTQ files analysed"]] <- nrow(summary_tbl)
counts[["Reads per file"]] <- paste0(format(min(total_seq, na.rm = TRUE), big.mark = ",", scientific = FALSE, trim = TRUE), " to ",
                                     format(max(total_seq, na.rm = TRUE), big.mark = ",", scientific = FALSE, trim = TRUE))
counts[["Module results (PASS / WARN / FAIL)"]] <- paste(sum(status_all == "PASS"), sum(status_all == "WARN"),
                                                         sum(status_all == "FAIL"), sep = " / ")

finish("PASS")