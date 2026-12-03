#!/usr/bin/env Rscript

outdir <- "count_aligned_reads"
per_sample_dir <- file.path(outdir, "per_sample_counts")
logs_dir <- file.path(outdir, "logs")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(per_sample_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

input_json <- "input.json"
bam_manifest_path <- "align_ripseq_reads/bam_manifest.tsv"

required_packages <- c(
  "jsonlite",
  "GenomicAlignments",
  "Rsamtools",
  "rtracklayer",
  "GenomicRanges",
  "SummarizedExperiment"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Required R package(s) are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(jsonlite)
  library(GenomicAlignments)
  library(Rsamtools)
  library(rtracklayer)
  library(GenomicRanges)
  library(SummarizedExperiment)
})

get_input_value <- function(inputs, key, default = NULL) {
  if (!key %in% names(inputs)) {
    return(default)
  }

  value <- inputs[[key]]

  if (is.list(value)) {
    for (nested_key in c("value", "path", "input", "default")) {
      if (nested_key %in% names(value)) {
        return(value[[nested_key]])
      }
    }
    return(default)
  }

  value
}

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (identical(x, "")) "sample" else x
}

read_manifest <- function(path) {
  read.delim(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
}

write_empty_issue_if_needed <- function(path, issues) {
  if (nrow(issues) == 0) {
    issues <- data.frame(
      severity = "INFO",
      sample = "",
      issue = "No issues found",
      stringsAsFactors = FALSE
    )
  }

  write.csv(issues, path, row.names = FALSE, quote = TRUE)
}

if (!file.exists(input_json)) {
  stop("input.json was not found.", call. = FALSE)
}

if (!file.exists(bam_manifest_path)) {
  stop("BAM manifest not found: ", bam_manifest_path, call. = FALSE)
}

inputs <- jsonlite::fromJSON(input_json)

gtf_path <- get_input_value(
  inputs,
  "ANNOTATION_GTF",
  get_input_value(inputs, "GTF", "input/reference/annotation.gtf")
)

strandedness <- tolower(as.character(get_input_value(inputs, "STRANDEDNESS", "unstranded")))
ignore_strand <- strandedness %in% c("", "none", "no", "false", "unstranded", "unstrandedness")

if (!file.exists(gtf_path)) {
  stop("GTF annotation file does not exist: ", gtf_path, call. = FALSE)
}

bam_manifest <- read_manifest(bam_manifest_path)

required_cols <- c("sample", "bam", "paired_end")
missing_cols <- setdiff(required_cols, colnames(bam_manifest))

if (length(missing_cols) > 0) {
  stop(
    "BAM manifest missing required columns: ",
    paste(missing_cols, collapse = ", "),
    call. = FALSE
  )
}

if (nrow(bam_manifest) == 0) {
  stop("BAM manifest contains no samples.", call. = FALSE)
}

gtf <- rtracklayer::import(gtf_path)
exons <- gtf[gtf$type == "exon"]

if (length(exons) == 0) {
  stop("No exon features found in GTF annotation.", call. = FALSE)
}

if (!"gene_id" %in% colnames(S4Vectors::mcols(exons))) {
  stop("GTF exon features do not contain a gene_id attribute.", call. = FALSE)
}

gene_ids <- as.character(S4Vectors::mcols(exons)$gene_id)
keep_exons <- !is.na(gene_ids) & gene_ids != ""

exons <- exons[keep_exons]
gene_ids <- gene_ids[keep_exons]

if (length(exons) == 0) {
  stop("No exon features with valid gene_id were found in GTF annotation.", call. = FALSE)
}

gene_names <- rep("", length(gene_ids))
if ("gene_name" %in% colnames(S4Vectors::mcols(exons))) {
  gene_names <- as.character(S4Vectors::mcols(exons)$gene_name)
  gene_names[is.na(gene_names)] <- ""
}

gene_name_map <- tapply(
  gene_names,
  gene_ids,
  function(x) {
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) "" else x[[1]]
  }
)

features <- split(exons, gene_ids)
features <- GenomicRanges::reduce(features)

feature_ids <- names(features)

issues <- data.frame(
  severity = character(),
  sample = character(),
  issue = character(),
  stringsAsFactors = FALSE
)

summary_rows <- list()

for (i in seq_len(nrow(bam_manifest))) {
  sample <- bam_manifest$sample[[i]]
  bam_path <- bam_manifest$bam[[i]]
  paired_end <- tolower(as.character(bam_manifest$paired_end[[i]])) %in% c(
    "yes", "true", "1", "paired", "paired_end", "pe"
  )

  if (!file.exists(bam_path)) {
    issues <- rbind(
      issues,
      data.frame(
        severity = "ERROR",
        sample = sample,
        issue = paste("BAM file does not exist:", bam_path),
        stringsAsFactors = FALSE
      )
    )
    next
  }

  safe_sample <- sanitize_name(sample)
  log_path <- file.path(logs_dir, paste0(safe_sample, ".counting.log"))

  sample_result <- tryCatch(
    {
      bam_file <- Rsamtools::BamFile(
        bam_path,
        asMates = paired_end,
        yieldSize = 2000000
      )

      se <- GenomicAlignments::summarizeOverlaps(
        features = features,
        reads = bam_file,
        mode = "Union",
        singleEnd = !paired_end,
        ignore.strand = ignore_strand,
        inter.feature = TRUE,
        fragments = paired_end
      )

      counts <- SummarizedExperiment::assay(se, "counts")
      count_vector <- as.integer(counts[, 1])

      count_df <- data.frame(
        feature_id = feature_ids,
        gene_id = feature_ids,
        gene_name = unname(gene_name_map[feature_ids]),
        count = count_vector,
        stringsAsFactors = FALSE
      )

      count_df$gene_name[is.na(count_df$gene_name)] <- ""

      out_counts <- file.path(
        per_sample_dir,
        paste0(safe_sample, ".read_counts.csv")
      )

      write.csv(
        count_df,
        out_counts,
        row.names = FALSE,
        quote = FALSE
      )

      total_assigned_reads <- sum(count_vector, na.rm = TRUE)
      detected_features <- sum(count_vector > 0, na.rm = TRUE)

      writeLines(
        c(
          paste("sample:", sample),
          paste("bam:", bam_path),
          paste("paired_end:", paired_end),
          paste("strandedness:", strandedness),
          paste("ignore_strand:", ignore_strand),
          paste("feature_count:", length(feature_ids)),
          paste("detected_features:", detected_features),
          paste("total_assigned_reads:", total_assigned_reads)
        ),
        con = log_path
      )

      data.frame(
        sample = sample,
        bam = bam_path,
        paired_end = ifelse(paired_end, "yes", "no"),
        strandedness = strandedness,
        ignore_strand = ifelse(ignore_strand, "yes", "no"),
        counted_features = length(feature_ids),
        detected_features = detected_features,
        total_assigned_reads = total_assigned_reads,
        count_file = out_counts,
        log = log_path,
        stringsAsFactors = FALSE
      )
    },
    error = function(e) {
      issues <<- rbind(
        issues,
        data.frame(
          severity = "ERROR",
          sample = sample,
          issue = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      )

      writeLines(
        c(
          paste("sample:", sample),
          paste("bam:", bam_path),
          "status: ERROR",
          paste("error:", conditionMessage(e))
        ),
        con = log_path
      )

      NULL
    }
  )

  if (!is.null(sample_result)) {
    summary_rows[[length(summary_rows) + 1]] <- sample_result
  }
}

if (length(summary_rows) == 0) {
  write_empty_issue_if_needed(
    file.path(outdir, "counting_issues.csv"),
    issues
  )
  stop(
    "No samples were successfully counted. See ",
    file.path(outdir, "counting_issues.csv"),
    call. = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)

write.table(
  summary_df,
  file = file.path(outdir, "counting_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

manifest <- summary_df[, c("sample", "count_file"), drop = FALSE]

write.table(
  manifest,
  file = file.path(outdir, "count_files_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

feature_summary <- data.frame(
  metric = c(
    "gtf",
    "feature_type",
    "gene_feature_count",
    "exon_count",
    "strandedness",
    "ignore_strand",
    "sample_count",
    "total_assigned_reads"
  ),
  value = c(
    gtf_path,
    "exon_collapsed_by_gene_id",
    length(feature_ids),
    length(exons),
    strandedness,
    ifelse(ignore_strand, "yes", "no"),
    nrow(summary_df),
    sum(summary_df$total_assigned_reads)
  ),
  stringsAsFactors = FALSE
)

write.table(
  feature_summary,
  file = file.path(outdir, "count_aligned_reads_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

feature_table <- data.frame(
  feature_id = feature_ids,
  gene_id = feature_ids,
  gene_name = unname(gene_name_map[feature_ids]),
  exon_intervals = lengths(features),
  stringsAsFactors = FALSE
)

feature_table$gene_name[is.na(feature_table$gene_name)] <- ""

write.table(
  feature_table,
  file = file.path(outdir, "counted_features.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write_empty_issue_if_needed(
  file.path(outdir, "counting_issues.csv"),
  issues
)

status <- if (any(issues$severity == "ERROR")) "FAIL" else "PASS"

summary_json <- list(
  status = status,
  gtf = gtf_path,
  bam_manifest = bam_manifest_path,
  strandedness = strandedness,
  ignore_strand = ignore_strand,
  sample_count = nrow(summary_df),
  feature_count = length(feature_ids),
  exon_count = length(exons),
  total_assigned_reads = sum(summary_df$total_assigned_reads),
  outputs = list(
    count_files_manifest = file.path(outdir, "count_files_manifest.tsv"),
    counting_summary = file.path(outdir, "counting_summary.tsv"),
    counted_features = file.path(outdir, "counted_features.tsv"),
    count_aligned_reads_summary = file.path(outdir, "count_aligned_reads_summary.tsv"),
    counting_issues = file.path(outdir, "counting_issues.csv")
  )
)

jsonlite::write_json(
  summary_json,
  file.path(outdir, "count_aligned_reads_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

message("Counted aligned RIP-seq reads.")
message("Status: ", status)
message("Samples counted: ", nrow(summary_df))
message("Features counted: ", length(feature_ids))
message("Total assigned reads: ", sum(summary_df$total_assigned_reads))
message("Outputs written to: ", outdir)

if (status != "PASS") {
  stop(
    "Read counting failed for at least one sample. See ",
    file.path(outdir, "counting_issues.csv"),
    call. = FALSE
  )
}