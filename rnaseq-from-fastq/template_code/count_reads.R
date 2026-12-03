#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME          <- "Count Reads"
PROCESSED_DIR      <- file.path("data", "processed")
COUNTS_DIR         <- file.path("outputs", "counts")
QC_DIR             <- file.path("outputs", "qc", "counting")
SAMPLE_TABLE_FILE  <- file.path(PROCESSED_DIR, "sample_table.tsv")
BAM_MANIFEST_FILE  <- file.path(PROCESSED_DIR, "bam_manifest.tsv")
REFERENCE_FILE     <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
FLAGSTAT_DIR       <- file.path("outputs", "qc", "alignment", "flagstat")
RAW_COUNTS_FILE    <- file.path(COUNTS_DIR, "raw_counts.tsv")
SUMMARY_FILE       <- file.path(QC_DIR, "counting_summary.tsv")
FEATURE_TYPE       <- "exon"
GROUP_BY           <- "gene_id"
COUNT_MODE         <- "Union"
# Strandedness is detected from the reads. Set the override to "unstranded", "forward" or "reverse" to skip the detection.
STRANDEDNESS_OVERRIDE <- "auto"
DETECT_ALIGNMENTS  <- 1000000L
DETECT_MIN_READS   <- 1000
STRANDED_FRACTION  <- 0.8
UNSTRANDED_BAND    <- 0.15
STRAND_FILE        <- file.path(QC_DIR, "strandedness.tsv")
INTER_FEATURE      <- TRUE
YIELD_SIZE         <- 2000000L
LOW_ASSIGNMENT_WARNING <- 50
MULTI_MAPPING_WARNING  <- 50
# Secondary alignments (extra locations of multi-mapping reads) are left out, so every read is counted once.
COUNT_SECONDARY_ALIGNMENTS <- FALSE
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
unlink(RAW_COUNTS_FILE)
unlink(QC_DIR, recursive = TRUE)
dir.create(COUNTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(GenomicAlignments)
    library(GenomicRanges)
    library(Rsamtools)
    library(rtracklayer)
    library(SummarizedExperiment)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

SCAN_PARAM <- if (COUNT_SECONDARY_ALIGNMENTS) {
  Rsamtools::ScanBamParam()
} else {
  Rsamtools::ScanBamParam(flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE))
}

read_table <- function(path, what, required = NULL) {
  if (!file.exists(path)) {
    log_errors <<- c(log_errors, paste0("Missing ", path, ". Run the ", what, " node first."))
    finish("FAIL")
  }
  tbl <- tryCatch(
    utils::read.delim(path, colClasses = "character", na.strings = character(0),
                      quote = "", comment.char = "", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(tbl) || nrow(tbl) == 0 || (!is.null(required) && !all(required %in% colnames(tbl)))) {
    log_errors <<- c(log_errors, paste0(path, " could not be read or is incomplete. Re-run the ", what, " node."))
    finish("FAIL")
  }
  tbl
}

samples  <- read_table(SAMPLE_TABLE_FILE, "Validate Inputs", c("sample", "paired_end"))
bams     <- read_table(BAM_MANIFEST_FILE, "Align Reads", c("sample", "bam", "paired_end"))
ref_tbl  <- read_table(REFERENCE_FILE, "Prepare Reference", c("setting", "value"))
gtf_path <- ref_tbl$value[ref_tbl$setting == "gtf"]
if (length(gtf_path) != 1 || !nzchar(gtf_path) || !file.exists(gtf_path)) {
  log_errors <- c(log_errors, paste0("The annotation GTF was not found (", paste(gtf_path, collapse = ""), "). Re-run Prepare Reference."))
  finish("FAIL")
}

sample_ids <- samples$sample
missing_bam <- setdiff(sample_ids, bams$sample)
if (length(missing_bam) > 0) {
  log_errors <- c(log_errors, paste0("No BAM file recorded for sample(s): ", paste(missing_bam, collapse = ", "),
                                     ". Re-run Align Reads."))
  finish("FAIL")
}
bams <- bams[match(sample_ids, bams$sample), , drop = FALSE]
absent <- bams$bam[!file.exists(bams$bam)]
if (length(absent) > 0) {
  log_errors <- c(log_errors, paste0("BAM file(s) not found: ", paste(absent, collapse = ", "), ". Re-run Align Reads."))
  finish("FAIL")
}

gtf <- rtracklayer::import(gtf_path)
features_gr <- gtf[gtf$type == FEATURE_TYPE]
if (length(features_gr) == 0) {
  log_errors <- c(log_errors, paste0("No '", FEATURE_TYPE, "' features found in the GTF."))
  finish("FAIL")
}
if (!(GROUP_BY %in% colnames(mcols(features_gr))) || anyNA(mcols(features_gr)[[GROUP_BY]])) {
  log_errors <- c(log_errors, paste0("Every ", FEATURE_TYPE, " feature in the GTF needs a ", GROUP_BY, " attribute."))
  finish("FAIL")
}
features <- split(features_gr, mcols(features_gr)[[GROUP_BY]])

bam_seqs <- seqlevels(Rsamtools::BamFile(bams$bam[1]))
if (length(intersect(bam_seqs, seqlevels(features_gr))) == 0) {
  log_errors <- c(log_errors, paste0("The BAM files and the GTF share no sequence names (BAM: ",
                                     paste(head(bam_seqs, 3), collapse = ", "), "; GTF: ",
                                     paste(head(seqlevels(features_gr), 3), collapse = ", "), ")."))
  finish("FAIL")
}

# Reverse-stranded libraries are counted against the opposite gene strand.
gene_strand <- as.character(strand(features_gr))
features_rev_gr <- features_gr
strand(features_rev_gr) <- ifelse(gene_strand == "+", "-", ifelse(gene_strand == "-", "+", "*"))
features_rev <- split(features_rev_gr, mcols(features_rev_gr)[[GROUP_BY]])

# Strandedness: for reads that overlap genes of one strand only, compare the read strand
# (the strand of read 1 for pairs) with the gene strand.
orientation_counts <- function(bam_path, paired) {
  bf <- Rsamtools::BamFile(bam_path, asMates = paired, yieldSize = DETECT_ALIGNMENTS)
  open(bf)
  on.exit(close(bf))
  prm <- Rsamtools::ScanBamParam(flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE, isUnmappedQuery = FALSE))
  aln <- if (paired) GenomicAlignments::readGAlignmentPairs(bf, param = prm) else GenomicAlignments::readGAlignments(bf, param = prm)
  rd  <- if (paired) GenomicRanges::granges(aln, on.discordant.seqnames = "drop") else GenomicRanges::granges(aln)
  ov  <- suppressWarnings(GenomicRanges::findOverlaps(rd, features_gr, ignore.strand = TRUE))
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
  if (abs(fraction - 0.5) <= UNSTRANDED_BAND) return("unstranded")
  "inconclusive"
}

if (!(STRANDEDNESS_OVERRIDE %in% c("auto", "unstranded", "forward", "reverse"))) {
  log_errors <- c(log_errors, paste0("STRANDEDNESS_OVERRIDE must be auto, unstranded, forward or reverse; found '", STRANDEDNESS_OVERRIDE, "'."))
  finish("FAIL")
}
orient <- matrix(0, nrow = length(sample_ids), ncol = 2, dimnames = list(sample_ids, c("forward", "reverse")))
detect_errors <- character(0)
if (STRANDEDNESS_OVERRIDE == "auto") {
  for (i in seq_along(sample_ids)) {
    res_i <- tryCatch(orientation_counts(bams$bam[i], bams$paired_end[i] == "yes"), error = function(e) conditionMessage(e))
    if (is.character(res_i)) detect_errors <- c(detect_errors, paste0(sample_ids[i], ": ", res_i)) else orient[i, ] <- res_i
  }
}
sample_calls <- vapply(seq_along(sample_ids), function(i) call_strand(orient[i, "forward"], orient[i, "reverse"]), character(1))
pooled_f <- sum(orient[, "forward"])
pooled_r <- sum(orient[, "reverse"])
pooled   <- call_strand(pooled_f, pooled_r)
pooled_fraction <- if (pooled_f + pooled_r > 0) pooled_f / (pooled_f + pooled_r) else NA_real_
if (STRANDEDNESS_OVERRIDE != "auto") {
  strand_mode <- STRANDEDNESS_OVERRIDE
  detection_note <- "set by override"
} else if (pooled %in% c("forward", "reverse", "unstranded")) {
  strand_mode <- pooled
  detection_note <- "detected"
} else {
  strand_mode <- "unstranded"
  detection_note <- if (length(detect_errors) > 0) "detection failed" else if (pooled == "too_few_reads") "too few informative reads" else "inconclusive orientation"
  log_warnings <- c(log_warnings, paste0("The library strandedness could not be determined (", detection_note,
                                         "); reads are counted as unstranded.",
                                         if (length(detect_errors) > 0) paste0(" ", detect_errors[1]) else ""))
}
if (STRANDEDNESS_OVERRIDE == "auto") {
  odd <- which(sample_calls %in% c("forward", "reverse", "unstranded") & sample_calls != strand_mode)
  for (i in odd) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample_ids[i], " looks ", sample_calls[i],
                                           " but all samples are counted as ", strand_mode, "."))
  }
}
informative <- orient[, "forward"] + orient[, "reverse"]
strand_tbl <- data.frame(sample = sample_ids, informative_reads = informative,
                         forward_reads = orient[, "forward"], reverse_reads = orient[, "reverse"],
                         forward_fraction = round(ifelse(informative > 0, orient[, "forward"] / informative, NA_real_), 3),
                         call = sample_calls, strand_mode_used = strand_mode, stringsAsFactors = FALSE)
write.table(strand_tbl, STRAND_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
active_features <- if (strand_mode == "reverse") features_rev else features

# Units to compare against: primary mapped reads, as pairs for paired-end samples. Secondary
# alignments of multi-mapping reads are not counted, so their share is reported separately.
mapped_units  <- rep(NA_real_, length(sample_ids))
secondary_pct <- rep(NA_real_, length(sample_ids))
first_count <- function(lines, pattern) {
  hit <- grep(pattern, lines, value = TRUE)
  if (length(hit) > 0) as.numeric(sub(" .*$", "", hit[1])) else NA_real_
}
for (i in seq_along(sample_ids)) {
  fs_path <- file.path(FLAGSTAT_DIR, paste0(sample_ids[i], ".flagstat.txt"))
  if (file.exists(fs_path)) {
    fs_lines <- readLines(fs_path, warn = FALSE)
    m <- first_count(fs_lines, " mapped \\(")
    p_mapped <- first_count(fs_lines, " primary mapped \\(")
    base_units <- if (!is.na(p_mapped)) p_mapped else m
    if (!is.na(base_units)) mapped_units[i] <- if (bams$paired_end[i] == "yes") base_units / 2 else base_units
    if (!is.na(m) && !is.na(p_mapped) && m > 0) secondary_pct[i] <- round(100 * (1 - p_mapped / m), 2)
  }
}
if (all(is.na(mapped_units))) {
  log_warnings <- c(log_warnings, paste0("No flagstat files found in ", FLAGSTAT_DIR, "; assignment percentages are not computed."))
}

count_cols   <- vector("list", length(sample_ids))
summary_rows <- vector("list", length(sample_ids))
for (i in seq_along(sample_ids)) {
  sample   <- sample_ids[i]
  paired   <- bams$paired_end[i] == "yes"
  bam_path <- bams$bam[i]
  bam_file <- Rsamtools::BamFile(bam_path, asMates = paired, yieldSize = YIELD_SIZE)

  # Sequence-name mismatches (for example scaffolds without genes) raise harmless warnings.
  se <- suppressWarnings(GenomicAlignments::summarizeOverlaps(
    features = active_features, reads = bam_file, mode = COUNT_MODE, singleEnd = !paired,
    ignore.strand = (strand_mode == "unstranded"), inter.feature = INTER_FEATURE, param = SCAN_PARAM
  ))
  gene_counts <- as.integer(SummarizedExperiment::assay(se, "counts")[, 1])
  count_cols[[i]] <- gene_counts
  assigned <- sum(gene_counts)
  if (assigned == 0) {
    log_errors <- c(log_errors, paste0("No reads were assigned to genes for sample ", sample,
                                       ". Check that the annotation matches the genome used for alignment."))
    finish("FAIL")
  }
  pct <- if (is.na(mapped_units[i]) || mapped_units[i] == 0) NA_real_ else round(100 * assigned / mapped_units[i], 2)
  if (!is.na(pct) && pct < LOW_ASSIGNMENT_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", pct, "% of mapped reads are assigned to genes."))
  }
  if (!is.na(secondary_pct[i]) && secondary_pct[i] > MULTI_MAPPING_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": ", secondary_pct[i],
                                           "% of alignments are secondary alignments of multi-mapping reads (not counted)."))
  }
  summary_rows[[i]] <- data.frame(sample = sample, paired_end = bams$paired_end[i], assigned_reads = assigned,
                                  mapped_units = mapped_units[i], percent_assigned = pct,
                                  secondary_alignments_percent = secondary_pct[i], strand_mode = strand_mode,
                                  genes_with_counts = sum(gene_counts > 0), bam = bam_path,
                                  stringsAsFactors = FALSE)
}

count_matrix <- do.call(cbind, count_cols)
colnames(count_matrix) <- sample_ids
rownames(count_matrix) <- names(features)

raw_counts <- data.frame(feature_id = rownames(count_matrix), count_matrix,
                         check.names = FALSE, stringsAsFactors = FALSE)
write.table(raw_counts, RAW_COUNTS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
summary_tbl <- do.call(rbind, summary_rows)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(RAW_COUNTS_FILE, SUMMARY_FILE, STRAND_FILE)

all_zero <- sum(rowSums(count_matrix) == 0)
counts[["Samples"]] <- length(sample_ids)
counts[["Library strandedness"]] <- paste0(strand_mode, " (", detection_note, if (!is.na(pooled_fraction)) paste0("; forward fraction ", round(pooled_fraction, 2)) else "", ")")
counts[["Genes in annotation"]] <- nrow(count_matrix)
counts[["Genes with at least one count"]] <- nrow(count_matrix) - all_zero
counts[["Genes with no counts in any sample"]] <- all_zero
counts[["Reads assigned (all samples)"]] <- format(sum(summary_tbl$assigned_reads), scientific = FALSE, big.mark = ",", trim = TRUE)
if (any(!is.na(summary_tbl$percent_assigned))) {
  counts[["Assigned to genes (%) per sample"]] <- paste0(min(summary_tbl$percent_assigned, na.rm = TRUE), " to ",
                                                        max(summary_tbl$percent_assigned, na.rm = TRUE))
}

finish("PASS")