#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Compute Coverage"
PROCESSED_DIR     <- file.path("data", "processed")
COVERAGE_ROOT     <- file.path("outputs", "coverage")
QC_DIR            <- file.path("outputs", "qc", "coverage")
LOGS_DIR          <- file.path(QC_DIR, "logs")
WORK_DIR          <- file.path(PROCESSED_DIR, "coverage_tmp")
BAM_MANIFEST_FILE <- file.path(PROCESSED_DIR, "bam_manifest.tsv")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
STRAND_FILE       <- file.path(PROCESSED_DIR, "strandedness.tsv")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "coverage_manifest.tsv")
COVERAGE_TOOL     <- "megadepth"
COVERAGE_CONDA_PACKAGE <- "megadepth"
THREADS           <- 2
options(scipen = 999)

log_warnings    <- character(0)
log_errors      <- character(0)
outputs_written <- character(0)
counts          <- list()

finish <- function(status) {
  unlink(WORK_DIR, recursive = TRUE)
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
unlink(file.path(COVERAGE_ROOT, c("hisat2", "star")), recursive = TRUE)
unlink(c(QC_DIR, WORK_DIR, MANIFEST_FILE), recursive = TRUE)
dir.create(LOGS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)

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

bams         <- read_table(BAM_MANIFEST_FILE, "Align Reads")
aligner      <- getter(read_table(SETTINGS_FILE, "Validate Inputs"))("aligner")
strandedness <- getter(read_table(STRAND_FILE, "Detect Strandedness"))("strandedness")
if (!all(c("sample", "bam", "paired_end") %in% colnames(bams))) {
  log_errors <- c(log_errors, paste0(BAM_MANIFEST_FILE, " is incomplete. Re-run Align Reads."))
  finish("FAIL")
}
if (!(aligner %in% c("hisat2", "star"))) {
  log_errors <- c(log_errors, paste0("Unsupported aligner '", aligner, "' in ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}
if (!(strandedness %in% c("unspecific", "forward", "reverse"))) {
  log_errors <- c(log_errors, paste0("Unexpected strandedness '", strandedness, "' in ", STRAND_FILE, ". Re-run Detect Strandedness."))
  finish("FAIL")
}
for (b in bams$bam) {
  if (!file.exists(b) || !file.exists(paste0(b, ".bai"))) {
    log_errors <- c(log_errors, paste0("BAM file or its index not found: ", b, ". Re-run Align Reads."))
    finish("FAIL")
  }
}

tool_path     <- unname(Sys.which(COVERAGE_TOOL))
samtools_path <- unname(Sys.which("samtools"))
if (!nzchar(tool_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", COVERAGE_TOOL, "' was not found in this node's environment ",
                                     "(conda package: ", COVERAGE_CONDA_PACKAGE, ")."))
  finish("FAIL")
}
if (!nzchar(samtools_path)) {
  log_errors <- c(log_errors, "Required tool 'samtools' was not found in this node's environment (conda package: samtools).")
  finish("FAIL")
}

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}
first_line <- function(x) {
  x <- x[nzchar(trimws(x))]
  if (length(x) > 0) trimws(x[1]) else "unknown"
}
megadepth_version <- first_line(run_tool(tool_path, "--version")$output)
samtools_version  <- first_line(run_tool(samtools_path, "--version")$output)

# Reads of a strand track. For a forward library (and for an unspecific one, where the strand only
# describes the alignment) the fragment strand is the strand of read 1; for a reverse library it is the opposite.
# Paired-end fragments are taken from properly paired reads (flags 99 and 147 for the plus strand, 83 and 163 for the minus strand).
strand_expression <- function(track, paired, strandedness) {
  plus_track <- (track == "forward") == (strandedness != "reverse")
  if (paired) {
    if (plus_track) "((flag&99)==99 || (flag&147)==147)" else "((flag&83)==83 || (flag&163)==163)"
  } else {
    if (plus_track) "!(flag&16)" else "(flag&16)"
  }
}

out_dir <- file.path(COVERAGE_ROOT, aligner)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

manifest_rows <- list()
for (i in seq_len(nrow(bams))) {
  sample <- bams$sample[i]
  bam    <- bams$bam[i]
  paired <- bams$paired_end[i] == "yes"
  log_lines <- character(0)

  # Coverage of all reads, as in the PiGx megadepth rule
  all_prefix <- file.path(out_dir, sample)
  args <- c(shQuote(bam), "--threads", THREADS, "--bigwig", "--prefix", shQuote(all_prefix))
  res <- run_tool(tool_path, args)
  log_lines <- c(log_lines, paste0("COMMAND: ", COVERAGE_TOOL, " ", paste(args, collapse = " ")), res$output, "")
  all_bw <- paste0(all_prefix, ".all.bw")
  if (res$status != 0 || !file.exists(all_bw)) {
    log_path <- file.path(LOGS_DIR, paste0(sample, ".coverage.log"))
    writeLines(log_lines, log_path)
    log_errors <- c(log_errors, paste0(COVERAGE_TOOL, " failed for sample ", sample, " (exit status ", res$status,
                                       "). Last output: ", paste(utils::tail(res$output[nzchar(trimws(res$output))], 3), collapse = " | "),
                                       " See ", log_path, "."))
    outputs_written <- c(outputs_written, log_path)
    finish("FAIL")
  }

  # Coverage of the plus-strand and minus-strand fragments
  strand_bw <- character(0)
  for (track in c("forward", "reverse")) {
    expr    <- strand_expression(track, paired, strandedness)
    tmp_bam <- file.path(WORK_DIR, paste0(sample, ".", track, ".bam"))
    a1 <- c("view", "-b", "-e", shQuote(expr), "-o", shQuote(tmp_bam), shQuote(bam))
    r1 <- run_tool(samtools_path, a1)
    log_lines <- c(log_lines, paste0("COMMAND: samtools ", paste(a1, collapse = " ")), r1$output)
    r2 <- if (r1$status == 0) run_tool(samtools_path, c("index", shQuote(tmp_bam))) else r1
    track_prefix <- file.path(WORK_DIR, paste0(sample, ".", track))
    a3 <- c(shQuote(tmp_bam), "--threads", THREADS, "--bigwig", "--prefix", shQuote(track_prefix))
    r3 <- if (r2$status == 0) run_tool(tool_path, a3) else r2
    log_lines <- c(log_lines, paste0("COMMAND: ", COVERAGE_TOOL, " ", paste(a3, collapse = " ")), r3$output, "")
    produced <- paste0(track_prefix, ".all.bw")
    final_bw <- file.path(out_dir, paste0(sample, ".", track, ".bw"))
    if (r3$status != 0 || !file.exists(produced) || !file.rename(produced, final_bw)) {
      log_path <- file.path(LOGS_DIR, paste0(sample, ".coverage.log"))
      writeLines(log_lines, log_path)
      log_errors <- c(log_errors, paste0("The ", track, " strand coverage could not be computed for sample ", sample,
                                         ". Last output: ", paste(utils::tail(c(r1$output, r3$output)[nzchar(trimws(c(r1$output, r3$output)))], 3), collapse = " | "),
                                         " See ", log_path, "."))
      outputs_written <- c(outputs_written, log_path)
      finish("FAIL")
    }
    unlink(c(tmp_bam, paste0(tmp_bam, ".bai")))
    strand_bw[track] <- final_bw
  }

  log_path <- file.path(LOGS_DIR, paste0(sample, ".coverage.log"))
  writeLines(log_lines, log_path)
  outputs_written <- c(outputs_written, log_path, all_bw, strand_bw[["forward"]], strand_bw[["reverse"]])
  manifest_rows[[i]] <- data.frame(sample = sample, all = all_bw, forward = strand_bw[["forward"]],
                                   reverse = strand_bw[["reverse"]], stringsAsFactors = FALSE)
}

manifest <- do.call(rbind, manifest_rows)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE)

counts[["Tools"]] <- paste0(megadepth_version, "; ", samtools_version)
counts[["Samples"]] <- nrow(manifest)
counts[["Strandedness used"]] <- strandedness
counts[["Strand tracks describe"]] <- if (strandedness == "unspecific") "the alignment strand (library is not strand-specific)" else "the strand of the gene"
counts[["bigWig files"]] <- 3 * nrow(manifest)

finish("PASS")