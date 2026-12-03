#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Check Annotation"
PROCESSED_DIR     <- file.path("data", "processed")
REPORT_DIR        <- file.path("outputs", "reference")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
STATS_FILE        <- file.path(REPORT_DIR, "input_annotation_stats.tsv")
GENOME_SEQ_FILE   <- file.path(PROCESSED_DIR, "genome_sequences.tsv")
ARCHIVE_FILE      <- file.path(REPORT_DIR, "annotations.tgz")
ARCHIVE_TMP_DIR   <- file.path(PROCESSED_DIR, "annotations")
GTF_CHUNK_LINES   <- 200000L
# Below this fraction of matching transcript identifiers, gene-level Salmon results are unreliable.
MIN_TRANSCRIPT_MATCH_FRACTION <- 0.1
MAX_MESSAGES_PRINTED <- 5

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

dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
unlink(c(STATS_FILE, ARCHIVE_FILE, GENOME_SEQ_FILE))
unlink(ARCHIVE_TMP_DIR, recursive = TRUE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(Biostrings)
    library(GenomeInfoDb)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

if (!file.exists(MANIFEST_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", MANIFEST_FILE, ". Run the Prepare Reference node first."))
  finish("FAIL")
}
manifest <- tryCatch(
  utils::read.delim(MANIFEST_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
if (is.null(manifest) || !all(c("setting", "value") %in% colnames(manifest))) {
  log_errors <- c(log_errors, paste0(MANIFEST_FILE, " could not be read. Re-run Prepare Reference."))
  finish("FAIL")
}
get_key <- function(key) {
  v <- manifest$value[manifest$setting == key]
  if (length(v) == 1) v else ""
}
gtf_file    <- get_key("gtf")
cdna_file   <- get_key("cdna_fasta")
genome_file <- get_key("genome_fasta")
for (p in c(gtf_file, cdna_file, genome_file)) {
  if (!nzchar(p) || !file.exists(p)) {
    log_errors <- c(log_errors, paste0("Reference file not found: ", p, ". Re-run Prepare Reference."))
    finish("FAIL")
  }
}

# GTF: read in chunks, so that large annotations do not have to fit in memory.
# Collects the number of features, the sequence names, the gene and transcript identifiers and the exon count.
value_of <- function(attributes, key) {
  pattern <- paste0('(^|[ ;])', key, ' "([^"]*)"')
  hit <- regexpr(pattern, attributes, perl = TRUE)
  out <- rep(NA_character_, length(attributes))
  found <- hit > 0
  out[found] <- sub(pattern, "\\2", regmatches(attributes, hit), perl = TRUE)
  out
}
scan_gtf <- function(path) {
  con <- file(path, "r")
  on.exit(close(con))
  res <- list(features = 0, seqlevels = character(0), genes = character(0), transcripts = character(0),
              exons = 0, bad = 0, bad_example = "")
  repeat {
    lines <- readLines(con, n = GTF_CHUNK_LINES, warn = FALSE)
    if (length(lines) == 0) break
    lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
    if (length(lines) == 0) next
    ok <- grepl("^([^\t]*\t){8}", lines)
    if (any(!ok)) {
      if (res$bad == 0) res$bad_example <- substr(lines[!ok][1], 1, 80)
      res$bad <- res$bad + sum(!ok)
      lines <- lines[ok]
    }
    if (length(lines) == 0) next
    attrs <- sub("^([^\t]*\t){8}", "", lines)
    type  <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*$", "\\1", lines)
    res$features  <- res$features + length(lines)
    res$exons     <- res$exons + sum(type == "exon")
    res$seqlevels <- union(res$seqlevels, unique(sub("\t.*$", "", lines)))
    g <- value_of(attrs, "gene_id")
    t <- value_of(attrs, "transcript_id")
    res$genes       <- union(res$genes, unique(g[!is.na(g)]))
    res$transcripts <- union(res$transcripts, unique(t[!is.na(t)]))
  }
  res
}
gtf <- scan_gtf(gtf_file)
if (gtf$bad > 0) {
  log_errors <- c(log_errors, paste0(gtf$bad, " line(s) of the GTF do not have the nine tab-separated columns, for example: ", gtf$bad_example))
  finish("FAIL")
}
if (gtf$features == 0) {
  log_errors <- c(log_errors, paste0("The GTF file seems to be empty: ", gtf_file))
  finish("FAIL")
}
if (length(gtf$genes) == 0) {
  log_errors <- c(log_errors, "Can't access gene_id in the GTF file, check the format of the file.")
}
if (length(gtf$transcripts) == 0) {
  log_errors <- c(log_errors, "Can't access transcript_id in the GTF file, check the format of the file.")
}
if (gtf$exons == 0) {
  log_errors <- c(log_errors, "The GTF file has no exon features, which are needed for read counting.")
}
if (length(log_errors) > 0) finish("FAIL")

# Transcript and genome FASTA: only the headers and lengths are read, not the sequences.
cdna_index <- Biostrings::fasta.index(cdna_file)
if (nrow(cdna_index) == 0) {
  log_errors <- c(log_errors, paste0("The cDNA FASTA file seems to be empty: ", cdna_file))
  finish("FAIL")
}
cdna_names <- cdna_index$desc
matched_tx <- length(intersect(cdna_names, gtf$transcripts))
if (matched_tx < MIN_TRANSCRIPT_MATCH_FRACTION * length(gtf$transcripts)) {
  log_warnings <- c(log_warnings, paste0(
    "Only ", matched_tx, " of ", length(gtf$transcripts), " transcript identifiers of the GTF match the cDNA FASTA. ",
    "Gene-level Salmon estimates will be affected, transcript-level estimates will not. The annotation sources may differ, ",
    "or the FASTA headers carry extra text after the identifier; for Ensembl files the headers can be cleaned with: ",
    "sed 's/\\(ENST[0-9]*\\)\\.[0-9]*.*/\\1/g' cdna.fa > cdna.cleaned.fa"))
}

genome_index <- Biostrings::fasta.index(genome_file)
if (nrow(genome_index) == 0) {
  log_errors <- c(log_errors, paste0("The genome FASTA file seems to be empty: ", genome_file))
  finish("FAIL")
}
# Only the text before the first space of a header is the sequence name.
genome_names <- gsub(" .+$", "", genome_index$desc)
matched_seq  <- intersect(genome_names, gtf$seqlevels)
if (length(matched_seq) == 0) {
  log_errors <- c(log_errors, paste0(
    "No sequence name of the GTF matches the genome FASTA. Example names in the genome: ",
    paste(head(genome_names, 3), collapse = " "), ". Example names in the GTF: ",
    paste(head(gtf$seqlevels, 3), collapse = " "), "."))
  finish("FAIL")
}
missing_seq <- setdiff(gtf$seqlevels, genome_names)
if (length(missing_seq) > 0) {
  log_warnings <- c(log_warnings, paste0(length(missing_seq), " of ", length(gtf$seqlevels),
    " sequence names of the GTF are not in the genome FASTA, for example: ", paste(head(missing_seq, 3), collapse = " "), "."))
}

naming_style <- function(x) {
  s <- tryCatch(paste(GenomeInfoDb::seqlevelsStyle(x), collapse = " "), error = function(e) "unknown")
  if (!nzchar(s)) "unknown" else s
}
input_stats <- data.frame(
  Type = c("GTF", "GTF", "GTF", "DNA", "DNA", "cDNA", "cDNA", "cDNA vs GTF"),
  Description = c("Number of genes", "Number of transcripts", "Naming convention",
                  "Number of chromosomes", "Naming convention",
                  "Number of transcripts", "Mean length of transcripts",
                  "Number of matching transcript identifiers"),
  Value = c(length(gtf$genes), length(gtf$transcripts), naming_style(gtf$seqlevels),
            nrow(genome_index), naming_style(genome_names),
            nrow(cdna_index), mean(cdna_index$seqlength), matched_tx),
  stringsAsFactors = FALSE
)
write.table(input_stats, STATS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, STATS_FILE)
write.table(data.frame(sequence = genome_names, length = genome_index$seqlength, stringsAsFactors = FALSE),
            GENOME_SEQ_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, GENOME_SEQ_FILE)

# A copy of the annotation files is recorded with the results.
if (!nzchar(Sys.which("tar"))) {
  log_errors <- c(log_errors, "Required tool 'tar' was not found in this node's environment.")
  finish("FAIL")
}
dir.create(ARCHIVE_TMP_DIR, recursive = TRUE, showWarnings = FALSE)
copied <- file.copy(c(genome_file, gtf_file, cdna_file), ARCHIVE_TMP_DIR, overwrite = TRUE)
status <- if (all(copied)) {
  system2("tar", c("-czf", shQuote(ARCHIVE_FILE), "-C", shQuote(PROCESSED_DIR), "annotations"),
          stdout = FALSE, stderr = FALSE)
} else {
  1L
}
unlink(ARCHIVE_TMP_DIR, recursive = TRUE)
if (!identical(as.integer(status), 0L) || !file.exists(ARCHIVE_FILE)) {
  unlink(ARCHIVE_FILE)
  log_errors <- c(log_errors, "The archive of the annotation files could not be created. Check the free disk space.")
  finish("FAIL")
}
outputs_written <- c(outputs_written, ARCHIVE_FILE)

counts[["GTF features / genes / transcripts"]] <- paste0(format(gtf$features, big.mark = ","), " / ",
                                                         format(length(gtf$genes), big.mark = ","), " / ",
                                                         format(length(gtf$transcripts), big.mark = ","))
counts[["Genome sequences"]] <- format(nrow(genome_index), big.mark = ",")
counts[["Sequence names matching between GTF and genome"]] <- paste0(length(matched_seq), " of ", length(gtf$seqlevels))
counts[["Transcripts in cDNA FASTA"]] <- format(nrow(cdna_index), big.mark = ",")
counts[["Transcript identifiers matching between GTF and cDNA"]] <- paste0(format(matched_tx, big.mark = ","), " of ",
                                                                           format(length(gtf$transcripts), big.mark = ","))
counts[["Naming convention (GTF / genome)"]] <- paste0(naming_style(gtf$seqlevels), " / ", naming_style(genome_names))

finish("PASS")