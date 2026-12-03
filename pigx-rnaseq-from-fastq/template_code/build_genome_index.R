#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME           <- "Build Genome Index"
PROCESSED_DIR       <- file.path("data", "processed")
CACHE_ROOT          <- file.path("data", "cached", "genome_index")
REPORT_DIR          <- file.path("outputs", "reference")
SETTINGS_FILE       <- file.path(PROCESSED_DIR, "run_settings.tsv")
REFERENCE_FILE      <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
GENOME_SEQ_FILE     <- file.path(PROCESSED_DIR, "genome_sequences.tsv")
INDEX_MANIFEST_FILE <- file.path(PROCESSED_DIR, "index_manifest.tsv")
BUILD_LOG_FILE      <- file.path(REPORT_DIR, "index_build.log")
# As in PiGx, HISAT2 builds a large index without splice-site information.
HISAT2_BUILD_ARGS   <- c("-f", "--large-index")
COMPLETE_MARKER     <- "build_complete.txt"
THREADS             <- 2
STAR_READ_LENGTH_ASSUMED <- 100
STAR_MAX_SA_INDEX_NBASES <- 14
STAR_MAX_CHR_BIN_NBITS   <- 18
STAR_MEMORY_WARNING_BP   <- 1e9
GTF_PROBE_LINES          <- 50000
TOOL_COMMANDS  <- c(hisat2 = "hisat2-build", star = "STAR")
CONDA_PACKAGES <- c(hisat2 = "hisat2", star = "star")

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
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove this node's outputs from earlier runs first. The index cache is intentionally kept.
unlink(c(INDEX_MANIFEST_FILE, BUILD_LOG_FILE))

read_settings <- function(path, what) {
  if (!file.exists(path)) {
    log_errors <<- c(log_errors, paste0("Missing ", path, ". Run the ", what, " node first."))
    finish("FAIL")
  }
  tbl <- tryCatch(
    utils::read.delim(path, colClasses = "character", na.strings = character(0),
                      quote = "", comment.char = "", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(tbl) || !all(c("setting", "value") %in% colnames(tbl))) {
    log_errors <<- c(log_errors, paste0(path, " could not be read. Re-run the ", what, " node."))
    finish("FAIL")
  }
  function(key) {
    v <- tbl$value[tbl$setting == key]
    if (length(v) == 1) v else ""
  }
}

get_run    <- read_settings(SETTINGS_FILE, "Validate Inputs")
get_ref    <- read_settings(REFERENCE_FILE, "Prepare Reference")
aligner    <- get_run("aligner")
fasta      <- get_ref("genome_fasta")
gtf        <- get_ref("gtf")
fasta_md5  <- get_ref("genome_fasta_md5")
gtf_md5    <- get_ref("gtf_md5")
genome_build <- get_ref("genome_build")

if (!(aligner %in% names(TOOL_COMMANDS))) {
  log_errors <- c(log_errors, paste0("Unsupported aligner '", aligner, "' in ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}
for (p in c(fasta, gtf)) {
  if (!nzchar(p) || !file.exists(p) || dir.exists(p)) {
    log_errors <- c(log_errors, paste0("Reference file not found: ", p, ". Re-run Prepare Reference."))
    finish("FAIL")
  }
}
if (!nzchar(genome_build)) {
  log_errors <- c(log_errors, paste0("No genome build label in ", REFERENCE_FILE, ". Re-run Prepare Reference."))
  finish("FAIL")
}
if (!file.exists(GENOME_SEQ_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", GENOME_SEQ_FILE, ". Run the Check Annotation node first."))
  finish("FAIL")
}
genome_seq <- utils::read.delim(GENOME_SEQ_FILE, colClasses = c("character", "numeric"),
                                quote = "", stringsAsFactors = FALSE)
genome_size <- sum(genome_seq$length)
n_sequences <- nrow(genome_seq)

tool_cmd <- TOOL_COMMANDS[[aligner]]
tool_path <- unname(Sys.which(tool_cmd))
if (!nzchar(tool_path)) {
  log_errors <- c(log_errors, paste0("Required tool '", tool_cmd, "' was not found in this node's environment ",
                                     "(conda package: ", CONDA_PACKAGES[[aligner]], ")."))
  finish("FAIL")
}

run_tool <- function(cmd, args) {
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(output = as.character(out), status = if (is.null(status)) 0L else status)
}

ver_out <- run_tool(tool_path, "--version")$output
tool_version <- "unknown"
if (aligner == "hisat2") {
  m <- regmatches(paste(ver_out, collapse = " "), regexpr("version [0-9][0-9A-Za-z.]*", paste(ver_out, collapse = " ")))
  if (length(m) == 1) tool_version <- sub("^version ", "", m)
} else if (length(ver_out) > 0 && nzchar(trimws(ver_out[1]))) {
  tool_version <- trimws(ver_out[1])
}
version_tag <- gsub("[^A-Za-z0-9.]", "_", tool_version)

# STAR annotates splice junctions from exon records that carry a transcript_id.
if (aligner == "star") {
  probe <- readLines(gtf, n = GTF_PROBE_LINES, warn = FALSE)
  exon_lines <- probe[!startsWith(probe, "#") & grepl("\texon\t", probe, fixed = TRUE)]
  if (!any(grepl('transcript_id "', exon_lines, fixed = TRUE))) {
    log_errors <- c(log_errors, "STAR needs exon records with a transcript_id attribute in the GTF to annotate splice junctions. Use HISAT2, or provide a GTF that has transcript_id.")
    finish("FAIL")
  }
  if (genome_size > STAR_MEMORY_WARNING_BP) {
    log_warnings <- c(log_warnings, paste0("STAR typically needs several times the genome size in memory; this genome has ",
                                           format(genome_size, scientific = FALSE, big.mark = ","), " bp."))
  }
}

# Index location: one cache folder per aligner, tool version and reference.
ref_key <- if (aligner == "star") {
  paste0(version_tag, "_", substr(fasta_md5, 1, 12), "_", substr(gtf_md5, 1, 12))
} else {
  paste0(version_tag, "_", substr(fasta_md5, 1, 12), "_large")
}
index_dir <- file.path(CACHE_ROOT, aligner, ref_key)
marker    <- file.path(index_dir, COMPLETE_MARKER)

sa_nbases <- NA_integer_
chr_bits  <- NA_integer_
if (aligner == "star") {
  sa_nbases <- as.integer(max(4, min(STAR_MAX_SA_INDEX_NBASES, round(log2(genome_size) / 2 - 1))))
  chr_bits  <- as.integer(min(STAR_MAX_CHR_BIN_NBITS,
                              floor(log2(max(genome_size / n_sequences, STAR_READ_LENGTH_ASSUMED)))))
}

index_source <- "cache"
if (!file.exists(marker)) {
  index_source <- "built"
  unlink(index_dir, recursive = TRUE)
  dir.create(index_dir, recursive = TRUE, showWarnings = FALSE)

  if (aligner == "hisat2") {
    args <- c(HISAT2_BUILD_ARGS[1], "-p", THREADS, HISAT2_BUILD_ARGS[-1], shQuote(fasta),
              shQuote(file.path(index_dir, paste0(genome_build, "_index"))))
  } else {
    args <- c("--runMode", "genomeGenerate", "--runThreadN", THREADS,
              "--genomeDir", shQuote(index_dir),
              "--genomeFastaFiles", shQuote(fasta),
              "--sjdbGTFfile", shQuote(gtf),
              "--genomeSAindexNbases", sa_nbases,
              "--genomeChrBinNbits", chr_bits,
              "--outFileNamePrefix", shQuote(file.path(index_dir, "build_")))
  }
  cmd_text <- paste(tool_cmd, paste(args, collapse = " "))
  res <- run_tool(tool_path, args)
  writeLines(c(paste0("COMMAND: ", cmd_text), paste0("VERSION: ", tool_version), "", "OUTPUT:", res$output), BUILD_LOG_FILE)
  outputs_written <- c(outputs_written, BUILD_LOG_FILE)

  built_ok <- res$status == 0 && if (aligner == "hisat2") {
    length(list.files(index_dir, pattern = paste0("^", genome_build, "_index\\.[0-9]\\.ht2l$"))) == 8
  } else {
    all(file.exists(file.path(index_dir, c("Genome", "SA", "SAindex"))))
  }
  if (!built_ok) {
    unlink(index_dir, recursive = TRUE)
    tail_lines <- tail(res$output[nzchar(trimws(res$output))], 5)
    log_errors <- c(log_errors, paste0(tool_cmd, " failed (exit status ", res$status, "). Last output: ",
                                       paste(tail_lines, collapse = " | "), " See ", BUILD_LOG_FILE, "."))
    finish("FAIL")
  }
  writeLines(c(paste0("command: ", cmd_text), paste0("version: ", tool_version)), marker)
} else {
  writeLines(c(paste0("Index reused from cache: ", index_dir), "", readLines(marker)), BUILD_LOG_FILE)
  outputs_written <- c(outputs_written, BUILD_LOG_FILE)
}

index_files <- list.files(index_dir, recursive = TRUE, full.names = TRUE)
index_files <- index_files[basename(index_files) != COMPLETE_MARKER]
index_bytes <- sum(file.size(index_files))
index_prefix <- if (aligner == "hisat2") file.path(index_dir, paste0(genome_build, "_index")) else index_dir

manifest <- data.frame(
  setting = c("aligner", "tool_version", "index_source", "index_dir", "index_prefix", "genome_build",
              "genome_fasta", "gtf", "genome_fasta_md5", "gtf_md5"),
  value   = c(aligner, tool_version, index_source, index_dir, index_prefix, genome_build,
              fasta, gtf, fasta_md5, gtf_md5),
  stringsAsFactors = FALSE
)
write.table(manifest, INDEX_MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, INDEX_MANIFEST_FILE)

counts[["Aligner"]]      <- paste0(aligner, " ", tool_version)
counts[["Index"]]        <- if (index_source == "cache") "reused from cache" else "built"
counts[["Index location"]] <- index_dir
counts[["Genome build label"]] <- genome_build
counts[["Index files"]]  <- length(index_files)
counts[["Index size (MB)"]] <- round(index_bytes / 1024^2, 1)
counts[["Genome size (bp)"]] <- format(genome_size, scientific = FALSE, trim = TRUE)
if (aligner == "star") {
  counts[["STAR genomeSAindexNbases"]] <- sa_nbases
  counts[["STAR genomeChrBinNbits"]]   <- chr_bits
}

finish("PASS")