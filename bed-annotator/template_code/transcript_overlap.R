#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Transcript Overlap"
INPUT_JSON        <- "input.json"
VALIDATED_FILE    <- file.path("data", "processed", "validated_intervals.tsv")
RANGES_FILE       <- file.path("data", "processed", "annotation_ranges.rds")
OUT_DIR           <- file.path("outputs", "annotation_results")
ANNOTATED_FILE    <- file.path(OUT_DIR, "annotated_intervals.tsv")
SUMMARY_FILE      <- file.path(OUT_DIR, "summary_by_file.tsv")
CATEGORY_LEVELS   <- c("TSS", "exon", "intron", "other")
EXTRA_STYLES      <- c("UCSC")
MAX_NAMES_PRINTED <- 10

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

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
    library(GenomicRanges)
    library(IRanges)
    library(GenomeInfoDb)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
unlink(list.files(OUT_DIR, full.names = TRUE))

inputs <- tryCatch(jsonlite::fromJSON(INPUT_JSON), error = function(e) NULL)
if (is.null(inputs)) {
  log_errors <- c(log_errors, "Could not read input.json from the working directory.")
  finish("FAIL")
}
custom_file <- trimws(as.character(unlist(inputs[["CUSTOM_ANNOTATION_FILE"]])))
custom_file <- custom_file[!is.na(custom_file) & nzchar(custom_file)]
genome <- trimws(as.character(unlist(inputs[["GENOME_ASSEMBLY"]])))
genome <- genome[!is.na(genome) & nzchar(genome)]
# With a custom annotation the label is the custom file's name (see Prepare Annotation).
if (length(custom_file) == 1) {
  genome <- basename(custom_file)
} else if (length(genome) != 1) {
  log_errors <- c(log_errors, paste0("GENOME_ASSEMBLY must contain exactly one assembly name (e.g. hg38); found ",
                                     length(genome), ": ", paste(genome, collapse = " | ")))
  finish("FAIL")
}

if (!file.exists(VALIDATED_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", VALIDATED_FILE, ". Run the Validate BED node first."))
  finish("FAIL")
}
if (!file.exists(RANGES_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", RANGES_FILE, ". Run the Prepare Annotation node first."))
  finish("FAIL")
}

ann <- tryCatch(readRDS(RANGES_FILE), error = function(e) NULL)
needed <- c("exon", "intron", "tss", "seqinfo", "assembly", "source_type", "source_detail")
if (is.null(ann) || !all(needed %in% names(ann))) {
  log_errors <- c(log_errors, paste0(RANGES_FILE, " could not be read or is incomplete. Re-run Prepare Annotation."))
  finish("FAIL")
}
if (!identical(ann$assembly, genome)) {
  log_errors <- c(log_errors, paste0("The prepared annotation was built for '", ann$assembly,
                                     "' but the current inputs point to '", genome, "'. Re-run Prepare Annotation."))
  finish("FAIL")
}
exon_ranges   <- ann$exon
intron_ranges <- ann$intron
tss_ranges    <- ann$tss
ann_si        <- ann$seqinfo
ann_levels    <- seqlevels(ann_si)

validated <- tryCatch(
  utils::read.delim(VALIDATED_FILE, stringsAsFactors = FALSE, quote = "", comment.char = "",
                    na.strings = character(0),
                    colClasses = c(file = "character", line = "integer", chrom = "character",
                                   start = "numeric", end = "numeric")),
  error = function(e) NULL
)
if (is.null(validated) || nrow(validated) == 0) {
  log_errors <- c(log_errors, paste0(VALIDATED_FILE, " could not be read or contains no intervals."))
  finish("FAIL")
}

# BED start is 0-based, so the conversion to GRanges needs the flag below.
# The GRanges is built without the annotation's seqinfo so that intervals on
# chromosomes absent from the annotation can be counted and reported.
bed <- makeGRangesFromDataFrame(
  validated,
  keep.extra.columns = TRUE,
  seqnames.field = "chrom",
  start.field = "start",
  end.field = "end",
  ignore.strand = TRUE,
  starts.in.df.are.0based = TRUE
)
n_in <- length(bed)

# Chromosome naming: keep the names as provided unless converting to the
# annotation's own naming style (or UCSC) matches more intervals.
count_matched <- function(x) sum(as.character(seqnames(x)) %in% ann_levels)
try_style <- function(x, style) {
  tryCatch({
    y <- x
    suppressWarnings(seqlevelsStyle(y) <- style)
    y
  }, error = function(e) NULL)
}
ann_styles <- tryCatch(as.character(seqlevelsStyle(ann_levels)), error = function(e) character(0))
candidates <- unique(c(EXTRA_STYLES, ann_styles))
candidates <- candidates[!is.na(candidates)]

naming_mode <- "names as provided"
best_n      <- count_matched(bed)
for (st in candidates) {
  y <- try_style(bed, st)
  if (!is.null(y)) {
    n_y <- count_matched(y)
    if (n_y > best_n) {
      bed         <- y
      best_n      <- n_y
      naming_mode <- paste0("converted to ", st, " style")
    }
  }
}

if (best_n == 0) {
  log_errors <- c(log_errors, paste0(
    "No chromosome names in the intervals match the annotation (assembly label '", genome, "'). ",
    "Interval names: ", paste(head(seqlevels(bed), 5), collapse = ", "),
    ". Annotation names: ", paste(head(ann_levels, 5), collapse = ", "),
    ". Check GENOME_ASSEMBLY, CUSTOM_ANNOTATION_FILE and the chromosome naming of the BED file."))
  finish("FAIL")
}

unmatched_levels <- setdiff(seqlevels(bed), ann_levels)
common_levels    <- intersect(seqlevels(bed), ann_levels)
bed <- keepSeqlevels(bed, common_levels, pruning.mode = "coarse")
n_unmatched <- n_in - length(bed)
if (n_unmatched > 0) {
  shown <- head(unmatched_levels, MAX_NAMES_PRINTED)
  more  <- if (length(unmatched_levels) > MAX_NAMES_PRINTED) paste0(" (+", length(unmatched_levels) - MAX_NAMES_PRINTED, " more)") else ""
  log_warnings <- c(log_warnings, paste0(n_unmatched, " interval(s) excluded: chromosome absent from the annotation: ",
                                         paste(shown, collapse = ", "), more))
}

# Trim out-of-bounds ranges only when the annotation provides chromosome lengths.
si_used   <- ann_si[seqlevels(bed)]
bounds_ok <- !anyNA(seqlengths(si_used))
n_zero    <- 0L
if (bounds_ok) {
  suppressWarnings({
    seqinfo(bed) <- si_used
    bed <- trim(bed)
  })
  n_zero <- sum(width(bed) <= 0)
  bed <- bed[width(bed) > 0]
  if (n_zero > 0) {
    log_warnings <- c(log_warnings, paste0(n_zero, " interval(s) excluded: no bases within chromosome bounds after trimming."))
  }
}

n <- length(bed)
if (n == 0) {
  log_errors <- c(log_errors, "No intervals remain after matching to the annotation.")
  finish("FAIL")
}

suppressWarnings({
  exon_hit   <- seq_len(n) %in% queryHits(findOverlaps(bed, exon_ranges, ignore.strand = TRUE))
  intron_hit <- seq_len(n) %in% queryHits(findOverlaps(bed, intron_ranges, ignore.strand = TRUE))
  tss_hit    <- seq_len(n) %in% queryHits(findOverlaps(bed, tss_ranges, ignore.strand = TRUE))
})

# Later assignments win: TSS > exon > intron > other.
category <- rep("other", n)
category[intron_hit] <- "intron"
category[exon_hit]   <- "exon"
category[tss_hit]    <- "TSS"

src_file <- as.character(S4Vectors::mcols(bed)$file)
annotations <- data.frame(
  file = src_file,
  row = seq_len(n),
  line_in_source = S4Vectors::mcols(bed)$line,
  chrom = as.character(seqnames(bed)),
  start_1based = start(bed),
  end_1based = end(bed),
  overlaps_exon = exon_hit,
  overlaps_intron = intron_hit,
  overlaps_TSS = tss_hit,
  assigned_category = category,
  stringsAsFactors = FALSE
)

cat_counts <- table(factor(category, levels = CATEGORY_LEVELS))
summary_df <- data.frame(
  file = paste(unique(src_file), collapse = ","),
  category = names(cat_counts),
  n_intervals = as.integer(cat_counts),
  total_intervals = n,
  percent = round(as.integer(cat_counts) / n * 100, 2),
  stringsAsFactors = FALSE
)

write.table(annotations, ANNOTATED_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_df, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(ANNOTATED_FILE, SUMMARY_FILE)

counts[["Genome assembly"]]    <- genome
counts[["Annotation source"]]  <- paste0(ann$source_type, " - ", ann$source_detail)
counts[["Chromosome naming"]]  <- naming_mode
counts[["Bounds check"]]       <- if (bounds_ok) "applied" else "skipped (no chromosome lengths in annotation)"
counts[["Intervals received"]] <- n_in
counts[["Excluded (chromosome not in annotation)"]] <- n_unmatched
counts[["Excluded (outside chromosome bounds)"]]    <- n_zero
counts[["Intervals annotated"]] <- n
for (i in seq_len(nrow(summary_df))) {
  counts[[paste0("Category ", summary_df$category[i])]] <-
    paste0(summary_df$n_intervals[i], " (", summary_df$percent[i], "%)")
}

finish("PASS")