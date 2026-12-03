#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Salmon Quantification"
PROCESSED_DIR     <- file.path("data", "processed")
SALMON_DIR        <- file.path("outputs", "salmon")
QC_DIR            <- file.path("outputs", "qc", "salmon")
LOGS_DIR          <- file.path(QC_DIR, "logs")
TRIMMED_MANIFEST_FILE <- file.path(PROCESSED_DIR, "trimmed_reads", "trimmed_manifest.tsv")
INDEX_MANIFEST_FILE   <- file.path(PROCESSED_DIR, "salmon_index_manifest.tsv")
REFERENCE_FILE    <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "salmon_summary.tsv")
SALMON_TOOL       <- "salmon"
SALMON_CONDA_PACKAGE <- "salmon"
THREADS           <- 2
# Options of salmon quant, as in the PiGx snakefile: automatic library type, sequence and GC bias correction.
SALMON_QUANT_ARGS <- c("-l", "A", "--seqBias", "--gcBias")
LOW_MAPPING_WARNING <- 50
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
unlink(SALMON_DIR, recursive = TRUE)
unlink(QC_DIR, recursive = TRUE)
dir.create(SALMON_DIR, recursive = TRUE, showWarnings = FALSE)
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

read_table <- function(path, what) {
  if (!file.exists(path)) {
    log_errors <<- c(log_errors, paste0("Missing ", path, ". Run the ", what, " node first."))
    finish("FAIL")
  }
  tbl <- tryCatch(
    utils::read.delim(path, colClasses = "character", na.strings = character(0),
                      quote = "", comment.char = "", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(tbl) || nrow(tbl) == 0) {
    log_errors <<- c(log_errors, paste0(path, " could not be read. Re-run the ", what, " node."))
    finish("FAIL")
  }
  tbl
}
getter <- function(tbl) {
  function(key) {
    v <- tbl$value[tbl$setting == key]
    if (length(v) == 1) v else ""
  }
}

samples   <- read_table(TRIMMED_MANIFEST_FILE, "Trim and QC Reads")
get_index <- getter(read_table(INDEX_MANIFEST_FILE, "Build Salmon Index"))
get_ref   <- getter(read_table(REFERENCE_FILE, "Prepare Reference"))
if (!all(c("sample", "read1", "read2", "paired_end") %in% colnames(samples))) {
  log_errors <- c(log_errors, paste0(TRIMMED_MANIFEST_FILE, " is incomplete. Re-run Trim and QC Reads."))
  finish("FAIL")
}
index_dir <- get_index("index_dir")
gtf_file  <- get_ref("gtf")
if (!nzchar(index_dir) || !dir.exists(index_dir)) {
  log_errors <- c(log_errors, paste0("The Salmon index was not found: ", index_dir, ". Re-run Build Salmon Index."))
  finish("FAIL")
}
if (!nzchar(gtf_file) || !file.exists(gtf_file)) {
  log_errors <- c(log_errors, paste0("The annotation file was not found: ", gtf_file, ". Re-run Prepare Reference."))
  finish("FAIL")
}

salmon_path <- unname(Sys.which(SALMON_TOOL))
if (!nzchar(salmon_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", SALMON_TOOL, "' was not found in this node's environment ",
                                     "(conda package: ", SALMON_CONDA_PACKAGE, ")."))
  finish("FAIL")
}
ver_out <- suppressWarnings(system2(salmon_path, "--version", stdout = TRUE, stderr = TRUE))
ver_out <- ver_out[nzchar(trimws(ver_out))]
tool_version <- if (length(ver_out) > 0) trimws(ver_out[length(ver_out)]) else "unknown"

# Value of a field of a Salmon JSON file, NA when it is absent or the file cannot be read.
json_field <- function(path, key) {
  if (!file.exists(path)) return(NA)
  x <- tryCatch(jsonlite::fromJSON(path, simplifyVector = TRUE), error = function(e) NULL)
  if (is.null(x) || is.null(x[[key]])) return(NA)
  paste(x[[key]], collapse = ",")
}

summary_rows <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples$sample[i]
  paired <- samples$paired_end[i] == "yes"
  out_dir <- file.path(SALMON_DIR, sample)

  reads_args <- if (paired) c("-1", shQuote(samples$read1[i]), "-2", shQuote(samples$read2[i])) else c("-r", shQuote(samples$read1[i]))
  args <- c("quant", "-i", shQuote(index_dir), SALMON_QUANT_ARGS, "-p", THREADS, reads_args,
            "-o", shQuote(out_dir), "-g", shQuote(gtf_file))
  out <- suppressWarnings(system2(salmon_path, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  status <- if (is.null(status)) 0L else status
  log_path <- file.path(LOGS_DIR, paste0(sample, ".salmon.log"))
  writeLines(c(paste0("COMMAND: ", SALMON_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", as.character(out)), log_path)
  outputs_written <- c(outputs_written, log_path)
  if (status != 0) {
    tail_lines <- utils::tail(as.character(out)[nzchar(trimws(as.character(out)))], 5)
    log_errors <- c(log_errors, paste0("salmon quant failed for sample ", sample, " (exit status ", status,
                                       "). Last output: ", paste(tail_lines, collapse = " | "), " See ", log_path, "."))
    finish("FAIL")
  }
  expected <- file.path(out_dir, c("quant.sf", "quant.genes.sf", file.path("libParams", "flenDist.txt")))
  for (f in expected) {
    if (!file.exists(f)) {
      log_errors <- c(log_errors, paste0("Salmon did not write the expected file for sample ", sample, ": ", f))
      finish("FAIL")
    }
  }

  meta <- file.path(out_dir, "aux_info", "meta_info.json")
  processed <- suppressWarnings(as.numeric(json_field(meta, "num_processed")))
  mapped    <- suppressWarnings(as.numeric(json_field(meta, "num_mapped")))
  pct       <- suppressWarnings(as.numeric(json_field(meta, "percent_mapped")))
  if (is.na(pct) && !is.na(processed) && processed > 0) pct <- 100 * mapped / processed
  lib_type  <- json_field(file.path(out_dir, "lib_format_counts.json"), "expected_format")
  if (is.na(lib_type)) lib_type <- json_field(meta, "library_types")
  if (!is.na(pct) && pct < LOW_MAPPING_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", round(pct, 2), "% of the reads were mapped by Salmon."))
  }
  summary_rows[[i]] <- data.frame(sample = sample, paired_end = if (paired) "yes" else "no",
                                  library_type = lib_type, reads_processed = processed, reads_mapped = mapped,
                                  percent_mapped = round(pct, 2), quant_file = file.path(out_dir, "quant.sf"),
                                  stringsAsFactors = FALSE)
}

summary_tbl <- do.call(rbind, summary_rows)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

counts[["Tool"]] <- tool_version
counts[["Samples"]] <- nrow(summary_tbl)
counts[["Library types detected"]] <- paste(unique(summary_tbl$library_type), collapse = ", ")
counts[["Reads processed (all samples)"]] <- format(sum(summary_tbl$reads_processed, na.rm = TRUE), big.mark = ",", trim = TRUE)
counts[["Mapped (%) per sample"]] <- if (all(is.na(summary_tbl$percent_mapped))) "not reported" else
  paste0(min(summary_tbl$percent_mapped, na.rm = TRUE), " to ", max(summary_tbl$percent_mapped, na.rm = TRUE))

finish("PASS")