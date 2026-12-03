#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME        <- "MultiQC"
PROCESSED_DIR    <- file.path("data", "processed")
QC_ROOT          <- file.path("outputs", "qc")
OUT_DIR          <- file.path(QC_ROOT, "multiqc")
FASTP_DIR        <- file.path(QC_ROOT, "fastp")
SALMON_DIR       <- file.path("outputs", "salmon")
ALIGN_LOG_DIR    <- file.path(QC_ROOT, "alignment", "logs")
FLAGSTAT_DIR     <- file.path(QC_ROOT, "alignment", "flagstat")
SETTINGS_FILE    <- file.path(PROCESSED_DIR, "run_settings.tsv")
REPORT_NAME      <- "multiqc_report"
REPORT_FILE      <- file.path(OUT_DIR, paste0(REPORT_NAME, ".html"))
RUN_LOG_FILE     <- file.path(OUT_DIR, "multiqc_run.log")
MULTIQC_TOOL     <- "multiqc"
MULTIQC_CONDA_PACKAGE <- "multiqc"
ALIGNER_MODULES  <- c(hisat2 = "HISAT2", star = "STAR")
ALIGNER_LOG_PATTERNS <- c(hisat2 = "\\.hisat2\\.log$", star = "Log\\.final\\.out$")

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
unlink(OUT_DIR, recursive = TRUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SETTINGS_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SETTINGS_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
settings <- tryCatch(
  utils::read.delim(SETTINGS_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
aligner <- if (!is.null(settings) && all(c("setting", "value") %in% colnames(settings))) {
  settings$value[settings$setting == "aligner"]
} else {
  character(0)
}
if (length(aligner) != 1 || !(aligner %in% names(ALIGNER_MODULES))) {
  log_errors <- c(log_errors, paste0("The aligner could not be read from ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}

# Every input of the summary comes from an upstream node; a missing one means that node has not run.
n_files <- function(dir, pattern, recursive = FALSE) {
  if (!dir.exists(dir)) return(0L)
  length(list.files(dir, pattern = pattern, recursive = recursive))
}
inputs_needed <- list(
  list(label = "fastp reports", dir = FASTP_DIR, pattern = "\\.fastp\\.json$", node = "Trim and QC Reads", recursive = FALSE),
  list(label = paste0(ALIGNER_MODULES[[aligner]], " alignment logs"), dir = ALIGN_LOG_DIR,
       pattern = ALIGNER_LOG_PATTERNS[[aligner]], node = "Align Reads", recursive = FALSE),
  list(label = "samtools flagstat files", dir = FLAGSTAT_DIR, pattern = "\\.flagstat\\.txt$", node = "Align Reads", recursive = FALSE),
  list(label = "Salmon results", dir = SALMON_DIR, pattern = "^quant\\.sf$", node = "Salmon Quantification", recursive = TRUE)
)
for (inp in inputs_needed) {
  if (n_files(inp$dir, inp$pattern, inp$recursive) == 0) {
    log_errors <- c(log_errors, paste0("No ", inp$label, " found in ", inp$dir, ". Run the ", inp$node, " node first."))
    finish("FAIL")
  }
}

multiqc_path <- unname(Sys.which(MULTIQC_TOOL))
if (!nzchar(multiqc_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", MULTIQC_TOOL, "' was not found in this node's environment ",
                                     "(conda package: ", MULTIQC_CONDA_PACKAGE, ")."))
  finish("FAIL")
}

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}
ver_out <- run_tool(multiqc_path, "--version")$output
ver_out <- ver_out[nzchar(trimws(ver_out))]
tool_version <- if (length(ver_out) > 0) trimws(ver_out[length(ver_out)]) else "unknown"

# MultiQC reads the quality-control results of the other nodes: the fastp reports, the aligner logs,
# the flagstat files and the Salmon results. Only these folders are scanned, so nothing is read twice.
args <- c("-q", "-f", "-n", REPORT_NAME, "-o", shQuote(OUT_DIR),
          shQuote(FASTP_DIR), shQuote(ALIGN_LOG_DIR), shQuote(FLAGSTAT_DIR), shQuote(SALMON_DIR))
res <- run_tool(multiqc_path, args)
writeLines(c(paste0("COMMAND: ", MULTIQC_TOOL, " ", paste(args, collapse = " ")), "", "OUTPUT:", res$output), RUN_LOG_FILE)
outputs_written <- c(outputs_written, RUN_LOG_FILE)

if (res$status != 0 || !file.exists(REPORT_FILE)) {
  tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
  log_errors <- c(log_errors, paste0("MultiQC failed (exit status ", res$status, "). Last output: ",
                                     paste(tail_lines, collapse = " | "), " See ", RUN_LOG_FILE, "."))
  finish("FAIL")
}
outputs_written <- c(outputs_written, REPORT_FILE)

# Which modules produced results, and for how many samples.
modules <- character(0)
# MultiQC names its data folder after the report name, so the sources file is searched for.
sources_files <- list.files(OUT_DIR, pattern = "^multiqc_sources\\.txt$", recursive = TRUE, full.names = TRUE)
if (length(sources_files) > 0) {
  src <- tryCatch(
    utils::read.delim(sources_files[1], quote = "", check.names = FALSE, colClasses = "character", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (!is.null(src) && all(c("Module", "Sample Name") %in% colnames(src))) {
    pairs <- unique(src[, c("Module", "Sample Name")])
    tab <- table(pairs$Module)
    modules <- setNames(as.integer(tab), names(tab))
  }
}
if (length(modules) == 0) {
  log_warnings <- c(log_warnings, "The MultiQC sources file could not be read, so the modules in the report were not checked.")
} else {
  found <- tolower(names(modules))
  expected <- list(
    "fastp" = "fastp",
    "alignment" = tolower(ALIGNER_MODULES[[aligner]]),
    "Samtools" = "samtools",
    "Salmon" = "salmon"
  )
  for (label in names(expected)) {
    if (!any(grepl(expected[[label]], found))) {
      log_warnings <- c(log_warnings, paste0("MultiQC found no ", label, " results; that section is missing from the report."))
    }
  }
  counts[["Modules in report"]] <- paste0(names(modules), " (", modules, ")", collapse = ", ")
}

counts[["MultiQC"]] <- tool_version
counts[["Aligner"]] <- aligner

finish("PASS")