#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Detect Strandedness"
PROCESSED_DIR     <- file.path("data", "processed")
QC_DIR            <- file.path("outputs", "qc", "strandedness")
BAM_MANIFEST_FILE <- file.path(PROCESSED_DIR, "bam_manifest.tsv")
REFERENCE_FILE    <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
CALL_FILE         <- file.path(PROCESSED_DIR, "strandedness.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "strandedness_summary.tsv")
# The strandedness is detected from the reads. Set the override to "unspecific", "forward" or "reverse" to skip the detection.
STRANDEDNESS_OVERRIDE <- "auto"
COUNT_FEATURE     <- "exon"
DETECT_ALIGNMENTS <- 1000000L
DETECT_MIN_READS  <- 1000
STRANDED_FRACTION <- 0.8
UNSTRANDED_BAND   <- 0.15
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
unlink(QC_DIR, recursive = TRUE)
unlink(CALL_FILE)
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(GenomicAlignments)
    library(rtracklayer)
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

bams <- read_table(BAM_MANIFEST_FILE, "Align Reads")
if (!all(c("sample", "bam", "paired_end") %in% colnames(bams))) {
  log_errors <- c(log_errors, paste0(BAM_MANIFEST_FILE, " is incomplete. Re-run Align Reads."))
  finish("FAIL")
}
ref <- read_table(REFERENCE_FILE, "Prepare Reference")
gtf_file <- ref$value[ref$setting == "gtf"]
if (length(gtf_file) != 1 || !file.exists(gtf_file)) {
  log_errors <- c(log_errors, paste0("The annotation file was not found: ", gtf_file, ". Re-run Prepare Reference."))
  finish("FAIL")
}
if (!(STRANDEDNESS_OVERRIDE %in% c("auto", "unspecific", "forward", "reverse"))) {
  log_errors <- c(log_errors, paste0("STRANDEDNESS_OVERRIDE must be auto, unspecific, forward or reverse; found '", STRANDEDNESS_OVERRIDE, "'."))
  finish("FAIL")
}
for (b in bams$bam) {
  if (!file.exists(b) || !file.exists(paste0(b, ".bai"))) {
    log_errors <- c(log_errors, paste0("BAM file or its index not found: ", b, ". Re-run Align Reads."))
    finish("FAIL")
  }
}

gtf  <- rtracklayer::import.gff(gtf_file, format = "gtf")
feat <- gtf[gtf$type == COUNT_FEATURE]
if (length(feat) == 0) {
  log_errors <- c(log_errors, paste0("The GTF file has no '", COUNT_FEATURE, "' features."))
  finish("FAIL")
}
gene_strand <- as.character(GenomicRanges::strand(feat))

# For reads that overlap features of one strand only, compare the read strand
# (the strand of read 1 for pairs) with the strand of the feature.
orientation_counts <- function(bam_path, paired) {
  bf <- Rsamtools::BamFile(bam_path, asMates = paired, yieldSize = DETECT_ALIGNMENTS)
  open(bf)
  on.exit(close(bf))
  prm <- Rsamtools::ScanBamParam(flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE, isUnmappedQuery = FALSE))
  aln <- if (paired) GenomicAlignments::readGAlignmentPairs(bf, param = prm) else GenomicAlignments::readGAlignments(bf, param = prm)
  rd  <- if (paired) GenomicRanges::granges(aln, on.discordant.seqnames = "drop") else GenomicRanges::granges(aln)
  ov  <- suppressWarnings(GenomicRanges::findOverlaps(rd, feat, ignore.strand = TRUE))
  q   <- S4Vectors::queryHits(ov)
  gs  <- gene_strand[S4Vectors::subjectHits(ov)]
  n_plus  <- tabulate(q[gs == "+"], nbins = length(rd))
  n_minus <- tabulate(q[gs == "-"], nbins = length(rd))
  rs <- as.character(GenomicRanges::strand(rd))
  only_plus  <- n_plus > 0 & n_minus == 0
  only_minus <- n_minus > 0 & n_plus == 0
  c(forward = sum((rs == "+" & only_plus) | (rs == "-" & only_minus)),
    reverse = sum((rs == "-" & only_plus) | (rs == "+" & only_minus)))
}
call_strand <- function(f, r) {
  total <- f + r
  if (total < DETECT_MIN_READS) return("too_few_reads")
  fraction <- f / total
  if (fraction >= STRANDED_FRACTION) return("forward")
  if (fraction <= 1 - STRANDED_FRACTION) return("reverse")
  if (abs(fraction - 0.5) <= UNSTRANDED_BAND) return("unspecific")
  "inconclusive"
}

samples <- bams$sample
orient <- matrix(0, nrow = length(samples), ncol = 2, dimnames = list(samples, c("forward", "reverse")))
detect_errors <- character(0)
if (STRANDEDNESS_OVERRIDE == "auto") {
  for (i in seq_along(samples)) {
    res_i <- tryCatch(orientation_counts(bams$bam[i], bams$paired_end[i] == "yes"), error = function(e) conditionMessage(e))
    if (is.character(res_i)) detect_errors <- c(detect_errors, paste0(samples[i], ": ", res_i)) else orient[i, ] <- res_i
  }
}
sample_calls <- vapply(seq_along(samples), function(i) call_strand(orient[i, "forward"], orient[i, "reverse"]), character(1))
pooled_f <- sum(orient[, "forward"])
pooled_r <- sum(orient[, "reverse"])
pooled   <- call_strand(pooled_f, pooled_r)
pooled_fraction <- if (pooled_f + pooled_r > 0) pooled_f / (pooled_f + pooled_r) else NA_real_

if (STRANDEDNESS_OVERRIDE != "auto") {
  strandedness <- STRANDEDNESS_OVERRIDE
  note <- "set by override"
} else if (pooled %in% c("forward", "reverse", "unspecific")) {
  strandedness <- pooled
  note <- "detected"
} else {
  strandedness <- "unspecific"
  note <- if (length(detect_errors) > 0) "detection failed" else if (pooled == "too_few_reads") "too few informative reads" else "inconclusive orientation"
  log_warnings <- c(log_warnings, paste0("The library strandedness could not be determined (", note,
                                         "); reads will be counted as unspecific.",
                                         if (length(detect_errors) > 0) paste0(" ", detect_errors[1]) else ""))
}
if (STRANDEDNESS_OVERRIDE == "auto") {
  odd <- which(sample_calls %in% c("forward", "reverse", "unspecific") & sample_calls != strandedness)
  for (i in odd) {
    log_warnings <- c(log_warnings, paste0("Sample ", samples[i], " looks ", sample_calls[i],
                                           " but all samples are counted as ", strandedness, "."))
  }
}

informative <- orient[, "forward"] + orient[, "reverse"]
summary_tbl <- data.frame(sample = samples, informative_reads = informative,
                          forward_reads = orient[, "forward"], reverse_reads = orient[, "reverse"],
                          forward_fraction = round(ifelse(informative > 0, orient[, "forward"] / informative, NA_real_), 3),
                          call = sample_calls, strandedness_used = strandedness, stringsAsFactors = FALSE)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
call_tbl <- data.frame(
  setting = c("strandedness", "source", "pooled_forward_fraction", "informative_reads"),
  value   = c(strandedness, note, if (is.na(pooled_fraction)) "" else round(pooled_fraction, 3), pooled_f + pooled_r),
  stringsAsFactors = FALSE
)
write.table(call_tbl, CALL_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE, CALL_FILE)

counts[["Samples"]] <- length(samples)
counts[["Strandedness"]] <- paste0(strandedness, " (", note,
                                   if (!is.na(pooled_fraction)) paste0("; forward fraction ", round(pooled_fraction, 2)) else "", ")")
counts[["Informative reads (all samples)"]] <- format(pooled_f + pooled_r, big.mark = ",", trim = TRUE)

finish("PASS")