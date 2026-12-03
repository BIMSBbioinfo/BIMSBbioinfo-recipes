#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Align Reads"
PROCESSED_DIR     <- file.path("data", "processed")
ALIGN_DIR         <- file.path("outputs", "alignments")
QC_DIR            <- file.path("outputs", "qc", "alignment")
LOGS_DIR          <- file.path(QC_DIR, "logs")
FLAGSTAT_DIR      <- file.path(QC_DIR, "flagstat")
WORK_DIR          <- file.path(PROCESSED_DIR, "alignment_work")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
INDEX_FILE        <- file.path(PROCESSED_DIR, "index_manifest.tsv")
TRIMMED_FILE      <- file.path(PROCESSED_DIR, "trimmed_reads", "trimmed_manifest.tsv")
BAM_MANIFEST_FILE <- file.path(PROCESSED_DIR, "bam_manifest.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "alignment_summary.tsv")
THREADS               <- 2
STAR_MIN_BAM_SORT_RAM <- 1e9
LOW_MAPPING_WARNING   <- 50
# Options given to HISAT2, as in the PiGx settings.
HISAT2_ARGS           <- "--fast"
options(scipen = 999)
TOOL_COMMANDS  <- c(hisat2 = "hisat2", star = "STAR", samtools = "samtools")
CONDA_PACKAGES <- c(hisat2 = "hisat2", star = "star", samtools = "samtools")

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
unlink(c(ALIGN_DIR, QC_DIR, WORK_DIR), recursive = TRUE)
unlink(BAM_MANIFEST_FILE)
dir.create(ALIGN_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOGS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FLAGSTAT_DIR, recursive = TRUE, showWarnings = FALSE)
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

get_run   <- getter(read_table(SETTINGS_FILE, "Validate Inputs"))
get_index <- getter(read_table(INDEX_FILE, "Build Genome Index"))
aligner      <- get_run("aligner")
index_aligner <- get_index("aligner")
index_prefix <- get_index("index_prefix")

if (!(aligner %in% c("hisat2", "star"))) {
  log_errors <- c(log_errors, paste0("Unsupported aligner '", aligner, "' in ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}
if (index_aligner != aligner) {
  log_errors <- c(log_errors, paste0("The genome index was built for '", index_aligner, "' but the aligner is now '",
                                     aligner, "'. Re-run Build Genome Index."))
  finish("FAIL")
}
index_ok <- if (aligner == "hisat2") {
  length(list.files(dirname(index_prefix), pattern = paste0("^", basename(index_prefix), "\\..*\\.ht2l?$"))) > 0
} else {
  file.exists(file.path(index_prefix, "Genome"))
}
if (!index_ok) {
  log_errors <- c(log_errors, paste0("The genome index was not found at ", index_prefix, ". Re-run Build Genome Index."))
  finish("FAIL")
}

reads <- read_table(TRIMMED_FILE, "Trim Reads")
needed <- c("sample", "read1", "read2", "paired_end")
if (!all(needed %in% colnames(reads))) {
  log_errors <- c(log_errors, paste0(TRIMMED_FILE, " is incomplete. Re-run Trim Reads."))
  finish("FAIL")
}

tool_paths <- list()
for (key in c(aligner, "samtools")) {
  p <- unname(Sys.which(TOOL_COMMANDS[[key]]))
  if (!nzchar(p)) {
    log_errors <- c(log_errors, paste0("Required tool '", TOOL_COMMANDS[[key]], "' was not found in this node's environment ",
                                       "(conda package: ", CONDA_PACKAGES[[key]], ")."))
    finish("FAIL")
  }
  tool_paths[[key]] <- p
}
aligner_path  <- tool_paths[[aligner]]
samtools_path <- tool_paths[["samtools"]]

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}
first_version <- function(path, pattern = NULL) {
  out <- run_tool(path, "--version")$output
  out <- out[nzchar(trimws(out))]
  if (length(out) == 0) return("unknown")
  if (!is.null(pattern)) {
    txt <- paste(out, collapse = " ")
    m <- regmatches(txt, regexpr(pattern, txt))
    return(if (length(m) == 1) sub("^version ", "", m) else "unknown")
  }
  trimws(out[1])
}
aligner_version  <- if (aligner == "hisat2") first_version(aligner_path, "version [0-9][0-9A-Za-z.]*") else first_version(aligner_path)
samtools_version <- first_version(samtools_path, "samtools [0-9][0-9A-Za-z.]*")

bam_sort_ram <- NA_real_
if (aligner == "star") {
  index_bytes  <- sum(file.size(list.files(index_prefix, recursive = TRUE, full.names = TRUE)))
  bam_sort_ram <- max(STAR_MIN_BAM_SORT_RAM, index_bytes)
}

# HISAT2 output is piped straight into samtools sort, so no large SAM file is written.
align_hisat2 <- function(r1, r2, paired, bam, log_path) {
  reads_args <- if (paired) paste("-1", shQuote(r1), "-2", shQuote(r2)) else paste("-U", shQuote(r1))
  cmd <- paste0("set -o pipefail; ", shQuote(aligner_path), " ", HISAT2_ARGS, " -p ", THREADS, " -x ", shQuote(index_prefix), " -q ",
                reads_args, " 2> ", shQuote(log_path), " | ", shQuote(samtools_path), " sort -@ ", THREADS,
                " -o ", shQuote(bam), " -")
  res <- run_tool("bash", c("-c", shQuote(cmd)))
  list(status = res$status, output = res$output)
}

align_star <- function(sample, r1, r2, paired, bam, log_path) {
  work <- file.path(WORK_DIR, sample)
  unlink(work, recursive = TRUE)
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  # STAR needs a temporary directory that supports FIFO files, which Windows-mounted
  # drives do not. R's temporary location is on the Linux filesystem.
  tmp_dir <- tempfile(pattern = paste0("STARtmp_", sample, "_"))
  args <- c("--runThreadN", THREADS, "--genomeDir", shQuote(index_prefix),
            "--readFilesIn", shQuote(r1), if (paired) shQuote(r2),
            if (endsWith(r1, ".gz")) c("--readFilesCommand", "gunzip", "-c"),
            "--outSAMtype", "BAM", "SortedByCoordinate",
            "--limitBAMsortRAM", format(bam_sort_ram, scientific = FALSE, trim = TRUE),
            "--outTmpDir", shQuote(tmp_dir),
            "--outFileNamePrefix", shQuote(paste0(work, "/")))
  res <- run_tool(aligner_path, args)
  writeLines(c(paste0("COMMAND: STAR ", paste(args, collapse = " ")), "", "OUTPUT:", res$output), log_path)
  produced <- file.path(work, "Aligned.sortedByCoord.out.bam")
  if (res$status == 0 && file.exists(produced)) {
    file.copy(produced, bam, overwrite = TRUE)
    final_log <- file.path(work, "Log.final.out")
    if (file.exists(final_log)) file.copy(final_log, file.path(LOGS_DIR, paste0(sample, "_Log.final.out")), overwrite = TRUE)
  }
  unlink(c(work, tmp_dir), recursive = TRUE)
  list(status = res$status, output = res$output)
}

parse_flagstat <- function(lines) {
  num <- function(pattern) {
    l <- grep(pattern, lines, value = TRUE)
    if (length(l) == 0) NA_real_ else as.numeric(sub(" .*$", "", l[1]))
  }
  total  <- num(" primary$")
  mapped <- num(" primary mapped \\(")
  if (is.na(total))  total  <- num(" in total \\(")
  if (is.na(mapped)) mapped <- num(" mapped \\(")
  list(total = total, mapped = mapped)
}

# STAR does not write unmapped reads to the BAM, so its totals come from its own log.
parse_star_log <- function(path) {
  if (!file.exists(path)) return(list(total = NA_real_, mapped = NA_real_))
  lines <- readLines(path, warn = FALSE)
  val <- function(label) {
    l <- grep(label, lines, fixed = TRUE, value = TRUE)
    if (length(l) == 0) NA_real_ else as.numeric(trimws(sub("^.*\\|", "", l[1])))
  }
  list(total = val("Number of input reads"),
       mapped = val("Uniquely mapped reads number") + val("Number of reads mapped to multiple loci"))
}

bam_rows     <- list()
summary_rows <- list()

for (i in seq_len(nrow(reads))) {
  sample <- reads$sample[i]
  r1     <- reads$read1[i]
  r2     <- reads$read2[i]
  paired <- reads$paired_end[i] == "yes"
  bam    <- file.path(ALIGN_DIR, paste0(sample, "_Aligned.sortedByCoord.out.bam"))
  log_path <- file.path(LOGS_DIR, paste0(sample, ".", aligner, ".log"))

  res <- if (aligner == "hisat2") align_hisat2(r1, r2, paired, bam, log_path) else align_star(sample, r1, r2, paired, bam, log_path)
  outputs_written <- c(outputs_written, log_path)

  if (res$status != 0 || !file.exists(bam) || file.size(bam) == 0) {
    unlink(bam)
    tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
    log_errors <- c(log_errors, paste0(aligner, " alignment failed for sample ", sample, " (exit status ", res$status,
                                       "). Last output: ", paste(tail_lines, collapse = " | "), " See ", log_path, "."))
    finish("FAIL")
  }

  check <- run_tool(samtools_path, c("quickcheck", shQuote(bam)))
  idx   <- run_tool(samtools_path, c("index", "-@", THREADS, shQuote(bam)))
  if (check$status != 0 || idx$status != 0 || !file.exists(paste0(bam, ".bai"))) {
    log_errors <- c(log_errors, paste0("The BAM file for sample ", sample, " is not valid or could not be indexed: ",
                                       paste(c(check$output, idx$output), collapse = " | ")))
    finish("FAIL")
  }

  flag <- run_tool(samtools_path, c("flagstat", "-@", THREADS, shQuote(bam)))
  flag_path <- file.path(FLAGSTAT_DIR, paste0(sample, ".flagstat.txt"))
  writeLines(flag$output, flag_path)
  fs <- if (aligner == "star") parse_star_log(file.path(LOGS_DIR, paste0(sample, "_Log.final.out"))) else parse_flagstat(flag$output)
  if (is.na(fs$total)) {
    log_errors <- c(log_errors, paste0("The alignment statistics of sample ", sample, " could not be read."))
    finish("FAIL")
  }
  # Paired-end samples are counted in pairs for both aligners (flagstat counts the two mates separately).
  if (aligner == "hisat2" && paired) {
    fs$total  <- fs$total / 2
    fs$mapped <- fs$mapped / 2
  }
  pct <- if (is.na(fs$total) || fs$total == 0) NA_real_ else round(100 * fs$mapped / fs$total, 2)
  if (!is.na(pct) && pct < LOW_MAPPING_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", pct,
                                           "% of reads map. Check that the genome matches the organism."))
  }

  bam_rows[[i]] <- data.frame(sample = sample, bam = bam, bai = paste0(bam, ".bai"),
                              paired_end = if (paired) "yes" else "no", stringsAsFactors = FALSE)
  summary_rows[[i]] <- data.frame(sample = sample, aligner = aligner, paired_end = if (paired) "yes" else "no",
                                  reads = round(fs$total), mapped_reads = round(fs$mapped), percent_mapped = pct,
                                  statistics_source = if (aligner == "star") "STAR Log.final.out" else "samtools flagstat",
                                  bam = bam, stringsAsFactors = FALSE)
}

unlink(WORK_DIR, recursive = TRUE)
bam_manifest <- do.call(rbind, bam_rows)
summary_tbl  <- do.call(rbind, summary_rows)
write.table(bam_manifest, BAM_MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, BAM_MANIFEST_FILE, SUMMARY_FILE)

counts[["Aligner"]]  <- paste0(aligner, " ", aligner_version)
counts[["samtools"]] <- samtools_version
counts[["Samples"]]  <- nrow(summary_tbl)
counts[["Reads (all samples, pairs for paired-end)"]]  <- format(sum(summary_tbl$reads, na.rm = TRUE), scientific = FALSE, big.mark = ",", trim = TRUE)
counts[["Mapped (%) per sample"]] <- paste0(min(summary_tbl$percent_mapped, na.rm = TRUE), " to ", max(summary_tbl$percent_mapped, na.rm = TRUE))
counts[["BAM files"]] <- nrow(bam_manifest)

finish("PASS")