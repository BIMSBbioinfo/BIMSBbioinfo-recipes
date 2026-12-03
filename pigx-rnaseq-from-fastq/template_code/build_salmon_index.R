#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Build Salmon Index"
PROCESSED_DIR     <- file.path("data", "processed")
CACHE_DIR         <- file.path("data", "cached", "genome_index", "salmon")
REPORT_DIR        <- file.path("outputs", "reference")
REFERENCE_FILE    <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "salmon_index_manifest.tsv")
BUILD_LOG_FILE    <- file.path(REPORT_DIR, "salmon_index_build.log")
SALMON_TOOL       <- "salmon"
SALMON_CONDA_PACKAGE <- "salmon"
THREADS           <- 2
COMPLETE_MARKER   <- ".index_complete"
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

dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove this node's outputs from earlier runs first, so a failed run never leaves stale results behind.
# The index cache is intentionally kept.
unlink(c(MANIFEST_FILE, BUILD_LOG_FILE))

if (!file.exists(REFERENCE_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", REFERENCE_FILE, ". Run the Prepare Reference node first."))
  finish("FAIL")
}
reference <- tryCatch(
  utils::read.delim(REFERENCE_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
if (is.null(reference) || !all(c("setting", "value") %in% colnames(reference))) {
  log_errors <- c(log_errors, paste0(REFERENCE_FILE, " could not be read. Re-run Prepare Reference."))
  finish("FAIL")
}
get_ref <- function(key) {
  v <- reference$value[reference$setting == key]
  if (length(v) == 1) v else ""
}
cdna_file <- get_ref("cdna_fasta")
cdna_md5  <- get_ref("cdna_fasta_md5")
if (!nzchar(cdna_file) || !file.exists(cdna_file) || !nzchar(cdna_md5)) {
  log_errors <- c(log_errors, paste0("The transcript sequences were not found: ", cdna_file, ". Re-run Prepare Reference."))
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
version_tag  <- gsub("[^A-Za-z0-9.]+", "_", sub("^salmon\\s*", "", tool_version))

# The index depends on the transcript sequences and the Salmon version, so it is reused when both are unchanged.
index_dir <- file.path(CACHE_DIR, paste0(version_tag, "_", substr(cdna_md5, 1, 12)))
marker    <- file.path(index_dir, COMPLETE_MARKER)

if (file.exists(marker)) {
  index_source <- "reused from cache"
} else {
  unlink(index_dir, recursive = TRUE)
  args <- c("index", "-t", shQuote(cdna_file), "-i", shQuote(index_dir), "-p", THREADS)
  out <- suppressWarnings(system2(salmon_path, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  status <- if (is.null(status)) 0L else status
  writeLines(c(paste0("COMMAND: ", SALMON_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", as.character(out)), BUILD_LOG_FILE)
  outputs_written <- c(outputs_written, BUILD_LOG_FILE)
  if (status != 0 || !dir.exists(index_dir) || length(list.files(index_dir)) == 0) {
    unlink(index_dir, recursive = TRUE)
    tail_lines <- utils::tail(as.character(out)[nzchar(trimws(as.character(out)))], 5)
    log_errors <- c(log_errors, paste0("salmon index failed (exit status ", status, "). Last output: ",
                                       paste(tail_lines, collapse = " | "), " See ", BUILD_LOG_FILE, "."))
    finish("FAIL")
  }
  writeLines(tool_version, marker)
  index_source <- "built"
}

index_files <- list.files(index_dir, recursive = TRUE, all.files = TRUE)
index_files <- index_files[index_files != COMPLETE_MARKER]
index_size_mb <- round(sum(file.size(file.path(index_dir, index_files))) / 1e6, 1)

count_sequences <- function(path) {
  con <- file(path, "r")
  on.exit(close(con))
  n <- 0L
  repeat {
    lines <- readLines(con, n = 200000L, warn = FALSE)
    if (length(lines) == 0) break
    n <- n + sum(startsWith(lines, ">"))
  }
  n
}
n_transcripts <- count_sequences(cdna_file)

manifest <- data.frame(
  setting = c("tool_version", "index_source", "index_dir", "cdna_fasta", "cdna_fasta_md5", "transcripts"),
  value   = c(tool_version, index_source, index_dir, cdna_file, cdna_md5, n_transcripts),
  stringsAsFactors = FALSE
)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE)

counts[["Tool"]] <- tool_version
counts[["Index"]] <- index_source
counts[["Index location"]] <- index_dir
counts[["Index files"]] <- length(index_files)
counts[["Index size (MB)"]] <- index_size_mb
counts[["Transcripts indexed"]] <- format(n_transcripts, big.mark = ",", trim = TRUE)

finish("PASS")