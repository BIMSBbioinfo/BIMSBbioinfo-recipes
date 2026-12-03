#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Count Reads"
PROCESSED_DIR     <- file.path("data", "processed")
READ_COUNTS_DIR   <- file.path(PROCESSED_DIR, "read_counts")
RAW_COUNTS_ROOT   <- file.path("outputs", "counts", "raw_counts")
QC_DIR            <- file.path("outputs", "qc", "counting")
FLAGSTAT_DIR      <- file.path("outputs", "qc", "alignment", "flagstat")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
BAM_MANIFEST_FILE <- file.path(PROCESSED_DIR, "bam_manifest.tsv")
REFERENCE_FILE    <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
STRAND_FILE       <- file.path(PROCESSED_DIR, "strandedness.tsv")
COLDATA_FILE      <- file.path(PROCESSED_DIR, "colData.tsv")
COUNTS_MANIFEST_FILE <- file.path(PROCESSED_DIR, "counts_manifest.tsv")
SUMMARY_FILE      <- file.path(QC_DIR, "counting_summary.tsv")
# Counting settings, as in the PiGx settings file
COUNTING_MODE     <- "Union"      # or "IntersectionStrict", "IntersectionNotEmpty"
DROP_NONUNIQUE    <- TRUE         # passed to summarizeOverlaps as inter.feature
FEATURE           <- "exon"
GROUP_FEATURE_BY  <- "gene_id"
YIELD_SIZE        <- 2000000
# PiGx counts every alignment record, including the secondary alignments of multi-mapping reads.
COUNT_SECONDARY_ALIGNMENTS <- TRUE
LOW_ASSIGNMENT_WARNING <- 50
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
unlink(READ_COUNTS_DIR, recursive = TRUE)
unlink(file.path(RAW_COUNTS_ROOT, c("hisat2", "star")), recursive = TRUE)
unlink(c(QC_DIR, COUNTS_MANIFEST_FILE), recursive = TRUE)
dir.create(READ_COUNTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(GenomicAlignments)
    library(rtracklayer)
    library(SummarizedExperiment)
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

get_run    <- getter(read_table(SETTINGS_FILE, "Validate Inputs"))
get_ref    <- getter(read_table(REFERENCE_FILE, "Prepare Reference"))
get_strand <- getter(read_table(STRAND_FILE, "Detect Strandedness"))
bams       <- read_table(BAM_MANIFEST_FILE, "Align Reads")
aligner      <- get_run("aligner")
gtf_file     <- get_ref("gtf")
strandedness <- get_strand("strandedness")
if (!(aligner %in% c("hisat2", "star"))) {
  log_errors <- c(log_errors, paste0("Unsupported aligner '", aligner, "' in ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}
if (!(strandedness %in% c("unspecific", "forward", "reverse"))) {
  log_errors <- c(log_errors, paste0("Unexpected strandedness '", strandedness, "' in ", STRAND_FILE, ". Re-run Detect Strandedness."))
  finish("FAIL")
}
if (!file.exists(gtf_file)) {
  log_errors <- c(log_errors, paste0("The annotation file was not found: ", gtf_file, ". Re-run Prepare Reference."))
  finish("FAIL")
}
if (!all(c("sample", "bam", "paired_end") %in% colnames(bams))) {
  log_errors <- c(log_errors, paste0(BAM_MANIFEST_FILE, " is incomplete. Re-run Align Reads."))
  finish("FAIL")
}
if (!file.exists(COLDATA_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", COLDATA_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
col_data <- read.table(COLDATA_FILE, header = TRUE, row.names = 1)
missing_samples <- setdiff(rownames(col_data), bams$sample)
if (length(missing_samples) > 0) {
  log_errors <- c(log_errors, paste0("No alignment was found for sample(s): ", paste(missing_samples, collapse = ", "),
                                     ". Re-run Align Reads."))
  finish("FAIL")
}
for (b in bams$bam) {
  if (!file.exists(b) || !file.exists(paste0(b, ".bai"))) {
    log_errors <- c(log_errors, paste0("BAM file or its index not found: ", b, ". Re-run Align Reads."))
    finish("FAIL")
  }
}
if (!(COUNTING_MODE %in% c("Union", "IntersectionStrict", "IntersectionNotEmpty"))) {
  log_errors <- c(log_errors, "COUNTING_MODE must be Union, IntersectionStrict or IntersectionNotEmpty.")
  finish("FAIL")
}

# Annotation: the features to count, grouped as in PiGx
gtf_data <- rtracklayer::import.gff(gtf_file, format = "gtf")
feat <- gtf_data[gtf_data$type == FEATURE]
if (length(feat) == 0) {
  log_errors <- c(log_errors, paste0("The GTF file doesn't contain the feature '", FEATURE, "' in the column 'type'."))
  finish("FAIL")
}
if (!(GROUP_FEATURE_BY %in% colnames(S4Vectors::mcols(feat)))) {
  log_errors <- c(log_errors, paste0("The grouping attribute '", GROUP_FEATURE_BY, "' does not exist in the GTF file."))
  finish("FAIL")
}
feat <- split(feat, S4Vectors::mcols(feat)[[GROUP_FEATURE_BY]])

strand_ignore <- strandedness == "unspecific"

# Mapped alignments from the flagstat files of the Align Reads node, in pairs for paired-end samples.
first_count <- function(lines, pattern) {
  hit <- grep(pattern, lines, value = TRUE)
  if (length(hit) > 0) as.numeric(sub(" .*$", "", hit[1])) else NA_real_
}

count_list   <- list()
summary_rows <- list()
for (i in seq_len(nrow(bams))) {
  sample <- bams$sample[i]
  paired <- bams$paired_end[i] == "yes"

  bam_file <- Rsamtools::BamFile(bams$bam[i], asMates = paired, yieldSize = YIELD_SIZE)
  args <- list(features = feat, reads = bam_file, mode = COUNTING_MODE, singleEnd = !paired,
               ignore.strand = strand_ignore, inter.feature = DROP_NONUNIQUE)
  if (strandedness == "reverse") args$preprocess.reads <- GenomicAlignments::invertStrand
  if (!COUNT_SECONDARY_ALIGNMENTS) {
    args$param <- Rsamtools::ScanBamParam(flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE))
  }
  se <- tryCatch(suppressWarnings(do.call(GenomicAlignments::summarizeOverlaps, args)), error = function(e) e)
  if (inherits(se, "error")) {
    log_errors <- c(log_errors, paste0("Counting failed for sample ", sample, ": ", conditionMessage(se)))
    finish("FAIL")
  }
  sample_counts <- SummarizedExperiment::assay(se, "counts")
  colnames(sample_counts) <- sample
  count_list[[sample]] <- sample_counts

  # One file per sample, as in PiGx
  per_sample_file <- file.path(READ_COUNTS_DIR, paste0(sample, ".read_counts.csv"))
  write.csv(sample_counts, per_sample_file, quote = FALSE)

  fs_path <- file.path(FLAGSTAT_DIR, paste0(sample, ".flagstat.txt"))
  mapped_all <- NA_real_
  primary_mapped <- NA_real_
  if (file.exists(fs_path)) {
    fs_lines <- readLines(fs_path, warn = FALSE)
    mapped_all     <- first_count(fs_lines, " mapped \\(")
    primary_mapped <- first_count(fs_lines, " primary mapped \\(")
    if (is.na(primary_mapped)) primary_mapped <- mapped_all
    if (paired) {
      mapped_all     <- mapped_all / 2
      primary_mapped <- primary_mapped / 2
    }
  }
  denominator <- if (COUNT_SECONDARY_ALIGNMENTS) mapped_all else primary_mapped
  assigned <- sum(sample_counts)
  pct <- if (is.na(denominator) || denominator == 0) NA_real_ else round(100 * assigned / denominator, 2)
  secondary_pct <- if (is.na(mapped_all) || mapped_all == 0) NA_real_ else round(100 * (1 - primary_mapped / mapped_all), 2)
  if (!is.na(pct) && pct < LOW_ASSIGNMENT_WARNING) {
    log_warnings <- c(log_warnings, paste0("Sample ", sample, ": only ", pct, "% of mapped alignments are assigned to genes."))
  }
  summary_rows[[i]] <- data.frame(sample = sample, paired_end = if (paired) "yes" else "no",
                                  assigned_reads = assigned, mapped_units = round(denominator), percent_assigned = pct,
                                  secondary_alignments_percent = secondary_pct,
                                  genes_with_counts = sum(sample_counts > 0), strandedness = strandedness,
                                  stringsAsFactors = FALSE)
}

# Collate the counts of all samples, in the order of the sample sheet, as in PiGx
counts_all <- do.call(cbind, unname(count_list))
counts_all <- counts_all[, rownames(col_data), drop = FALSE]
counts_dir  <- file.path(RAW_COUNTS_ROOT, aligner)
dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)
counts_file <- file.path(counts_dir, "counts.tsv")
write.table(counts_all, counts_file, quote = FALSE, sep = "\t")

summary_tbl <- do.call(rbind, summary_rows)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
manifest <- data.frame(
  setting = c("counts_file", "aligner", "strandedness", "count_secondary_alignments", "samples", "genes"),
  value   = c(counts_file, aligner, strandedness, COUNT_SECONDARY_ALIGNMENTS, ncol(counts_all), nrow(counts_all)),
  stringsAsFactors = FALSE
)
write.table(manifest, COUNTS_MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, counts_file, SUMMARY_FILE, COUNTS_MANIFEST_FILE)

zero_genes <- sum(rowSums(counts_all) == 0)
counts[["Samples"]] <- ncol(counts_all)
counts[["Strandedness used"]] <- strandedness
counts[["Secondary alignments counted"]] <- if (COUNT_SECONDARY_ALIGNMENTS) "yes (as in PiGx)" else "no"
counts[["Genes in annotation"]] <- format(nrow(counts_all), big.mark = ",", trim = TRUE)
counts[["Genes with at least one count"]] <- format(nrow(counts_all) - zero_genes, big.mark = ",", trim = TRUE)
counts[["Genes with no counts in any sample"]] <- format(zero_genes, big.mark = ",", trim = TRUE)
counts[["Reads assigned (all samples)"]] <- format(sum(summary_tbl$assigned_reads), big.mark = ",", trim = TRUE)
counts[["Assigned to genes (%) per sample"]] <- paste0(min(summary_tbl$percent_assigned, na.rm = TRUE), " to ",
                                                       max(summary_tbl$percent_assigned, na.rm = TRUE))

finish("PASS")