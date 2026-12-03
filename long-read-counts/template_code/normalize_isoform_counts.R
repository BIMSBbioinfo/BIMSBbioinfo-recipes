#!/usr/bin/env Rscript

outdir <- "normalize_isoform_counts"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_path <- "standardize_isoform_count_matrix/deseq2_isoform_count_matrix.tsv"
metadata_counts_path <- "standardize_isoform_count_matrix/standardized_isoform_counts.tsv"
coldata_path <- "standardize_isoform_count_matrix/coldata.tsv"
isoform_metadata_path <- "standardize_isoform_count_matrix/isoform_metadata.tsv"

if (!file.exists(counts_path)) {
  stop("DESeq2 isoform count matrix does not exist: ", counts_path, call. = FALSE)
}

if (!file.exists(metadata_counts_path)) {
  stop("Standardized isoform count matrix does not exist: ", metadata_counts_path, call. = FALSE)
}

if (!file.exists(coldata_path)) {
  stop("Prepared coldata does not exist: ", coldata_path, call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("The R package DESeq2 is required but is not installed.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(DESeq2)
})

read_counts <- function(path) {
  df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (!"isoform_id" %in% colnames(df)) {
    stop("Count matrix must contain isoform_id column.", call. = FALSE)
  }

  rownames(df) <- df$isoform_id
  counts <- df[, setdiff(colnames(df), "isoform_id"), drop = FALSE]

  for (sample in colnames(counts)) {
    values <- suppressWarnings(as.numeric(counts[[sample]]))

    if (any(is.na(values))) {
      stop("Non-numeric count values in sample ", sample, call. = FALSE)
    }

    if (any(values < 0)) {
      stop("Negative count values in sample ", sample, call. = FALSE)
    }

    counts[[sample]] <- as.integer(round(values))
  }

  mat <- as.matrix(counts)
  storage.mode(mat) <- "integer"
  mat
}

counts_matrix <- read_counts(counts_path)

coldata <- read.table(
  coldata_path,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

if (!"sample" %in% colnames(coldata)) {
  stop("coldata.tsv must contain sample column.", call. = FALSE)
}

rownames(coldata) <- coldata$sample

missing_samples <- setdiff(rownames(coldata), colnames(counts_matrix))
if (length(missing_samples) > 0) {
  stop(
    "Samples in coldata missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

counts_matrix <- counts_matrix[, rownames(coldata), drop = FALSE]

if (nrow(counts_matrix) == 0) {
  stop("No isoforms found in count matrix.", call. = FALSE)
}

if (ncol(counts_matrix) == 0) {
  stop("No samples found in count matrix.", call. = FALSE)
}

keep <- rowSums(counts_matrix) > 0
counts_matrix <- counts_matrix[keep, , drop = FALSE]

if (nrow(counts_matrix) == 0) {
  stop("No non-zero isoforms available for normalization.", call. = FALSE)
}

dds <- DESeqDataSetFromMatrix(
  countData = counts_matrix,
  colData = coldata,
  design = ~ 1
)

dds <- estimateSizeFactors(dds)

normalized <- as.data.frame(
  counts(dds, normalized = TRUE),
  check.names = FALSE
)

normalized$isoform_id <- rownames(normalized)
normalized <- normalized[, c("isoform_id", setdiff(colnames(normalized), "isoform_id")), drop = FALSE]

write.table(
  normalized,
  file = file.path(outdir, "deseq2_normalized_isoform_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

log2_normalized <- normalized
sample_cols <- setdiff(colnames(log2_normalized), "isoform_id")

for (sample in sample_cols) {
  log2_normalized[[sample]] <- log2(as.numeric(log2_normalized[[sample]]) + 1)
}

write.table(
  log2_normalized,
  file = file.path(outdir, "log2_normalized_isoform_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

vst_matrix <- NULL
vst_status <- "not_run"

if (nrow(counts_matrix) >= 2 && ncol(counts_matrix) >= 2) {
  vst_status <- "success"

  vst_matrix <- tryCatch(
    {
      assay(varianceStabilizingTransformation(dds, blind = TRUE))
    },
    error = function(e) {
      vst_status <<- paste("failed:", conditionMessage(e))
      NULL
    }
  )
}

if (!is.null(vst_matrix)) {
  vst_df <- as.data.frame(vst_matrix, check.names = FALSE)
  vst_df$isoform_id <- rownames(vst_df)
  vst_df <- vst_df[, c("isoform_id", setdiff(colnames(vst_df), "isoform_id")), drop = FALSE]

  write.table(
    vst_df,
    file = file.path(outdir, "vst_isoform_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
} else {
  write.table(
    log2_normalized,
    file = file.path(outdir, "vst_isoform_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

size_factors <- data.frame(
  sample = names(sizeFactors(dds)),
  size_factor = as.numeric(sizeFactors(dds)),
  stringsAsFactors = FALSE
)

write.table(
  size_factors,
  file = file.path(outdir, "deseq2_size_factors.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sample_summary <- data.frame(
  sample = colnames(counts_matrix),
  raw_total_counts = colSums(counts_matrix),
  normalized_total_counts = colSums(as.matrix(normalized[, colnames(counts_matrix), drop = FALSE])),
  detected_isoforms = colSums(counts_matrix > 0),
  size_factor = as.numeric(sizeFactors(dds)),
  stringsAsFactors = FALSE
)

write.table(
  sample_summary,
  file = file.path(outdir, "normalization_sample_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (file.exists(metadata_counts_path)) {
  metadata_counts <- read.table(
    metadata_counts_path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  metadata_cols <- intersect(
    c("isoform_id", "gene_id", "gene_name", "transcript_length"),
    colnames(metadata_counts)
  )

  if (length(metadata_cols) > 0) {
    metadata_df <- metadata_counts[, metadata_cols, drop = FALSE]
  } else {
    metadata_df <- data.frame(isoform_id = rownames(counts_matrix), stringsAsFactors = FALSE)
  }

  metadata_df <- metadata_df[metadata_df$isoform_id %in% rownames(counts_matrix), , drop = FALSE]

  normalized_with_metadata <- merge(
    metadata_df,
    normalized,
    by = "isoform_id",
    all.y = TRUE,
    sort = FALSE
  )

  write.table(
    normalized_with_metadata,
    file = file.path(outdir, "deseq2_normalized_isoform_counts_with_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

if (file.exists(isoform_metadata_path)) {
  file.copy(
    isoform_metadata_path,
    file.path(outdir, "isoform_metadata.tsv"),
    overwrite = TRUE
  )
}

file.copy(
  coldata_path,
  file.path(outdir, "coldata.tsv"),
  overwrite = TRUE
)

summary_table <- data.frame(
  metric = c(
    "isoforms",
    "samples",
    "total_raw_counts",
    "vst_status"
  ),
  value = c(
    nrow(counts_matrix),
    ncol(counts_matrix),
    sum(counts_matrix),
    vst_status
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary_table,
  file = file.path(outdir, "normalization_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

output_paths <- data.frame(
  name = c(
    "NORMALIZED_ISOFORM_COUNTS",
    "NORMALIZED_ISOFORM_COUNTS_WITH_METADATA",
    "LOG2_NORMALIZED_ISOFORM_COUNTS",
    "VST_ISOFORM_COUNTS",
    "SIZE_FACTORS",
    "NORMALIZATION_SAMPLE_SUMMARY",
    "NORMALIZATION_SUMMARY",
    "ISOFORM_METADATA",
    "COLDATA"
  ),
  path = c(
    file.path(outdir, "deseq2_normalized_isoform_counts.tsv"),
    file.path(outdir, "deseq2_normalized_isoform_counts_with_metadata.tsv"),
    file.path(outdir, "log2_normalized_isoform_counts.tsv"),
    file.path(outdir, "vst_isoform_counts.tsv"),
    file.path(outdir, "deseq2_size_factors.tsv"),
    file.path(outdir, "normalization_sample_summary.tsv"),
    file.path(outdir, "normalization_summary.tsv"),
    file.path(outdir, "isoform_metadata.tsv"),
    file.path(outdir, "coldata.tsv")
  ),
  stringsAsFactors = FALSE
)

write.table(
  output_paths,
  file = file.path(outdir, "output_paths.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

json_text <- paste0(
  "{\n",
  '  "status": "PASS",\n',
  '  "isoform_count": ', nrow(counts_matrix), ",\n",
  '  "sample_count": ', ncol(counts_matrix), ",\n",
  '  "total_raw_counts": ', sum(counts_matrix), ",\n",
  '  "vst_status": ', jsonlite::toJSON(vst_status, auto_unbox = TRUE), ",\n",
  '  "outputs": {\n',
  '    "normalized_isoform_counts": "', file.path(outdir, "deseq2_normalized_isoform_counts.tsv"), '",\n',
  '    "log2_normalized_isoform_counts": "', file.path(outdir, "log2_normalized_isoform_counts.tsv"), '",\n',
  '    "vst_isoform_counts": "', file.path(outdir, "vst_isoform_counts.tsv"), '",\n',
  '    "size_factors": "', file.path(outdir, "deseq2_size_factors.tsv"), '"\n',
  "  }\n",
  "}\n"
)

writeLines(json_text, con = file.path(outdir, "normalization_summary.json"))

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Normalized isoform counts</title></head><body>\n",
  "<h1>Normalized isoform counts</h1>\n",
  "<ul>\n",
  "<li>Status: <code>PASS</code></li>\n",
  "<li>Isoforms: <code>", nrow(counts_matrix), "</code></li>\n",
  "<li>Samples: <code>", ncol(counts_matrix), "</code></li>\n",
  "<li>Total raw counts: <code>", sum(counts_matrix), "</code></li>\n",
  "<li>VST status: <code>", vst_status, "</code></li>\n",
  "</ul>\n",
  "<h2>Outputs</h2>\n",
  "<ul>\n",
  "<li><a href=\"deseq2_normalized_isoform_counts.tsv\">deseq2_normalized_isoform_counts.tsv</a></li>\n",
  "<li><a href=\"deseq2_normalized_isoform_counts_with_metadata.tsv\">deseq2_normalized_isoform_counts_with_metadata.tsv</a></li>\n",
  "<li><a href=\"log2_normalized_isoform_counts.tsv\">log2_normalized_isoform_counts.tsv</a></li>\n",
  "<li><a href=\"vst_isoform_counts.tsv\">vst_isoform_counts.tsv</a></li>\n",
  "<li><a href=\"deseq2_size_factors.tsv\">deseq2_size_factors.tsv</a></li>\n",
  "<li><a href=\"normalization_sample_summary.tsv\">normalization_sample_summary.tsv</a></li>\n",
  "<li><a href=\"normalization_summary.tsv\">normalization_summary.tsv</a></li>\n",
  "<li><a href=\"normalization_summary.json\">normalization_summary.json</a></li>\n",
  "<li><a href=\"output_paths.tsv\">output_paths.tsv</a></li>\n",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = file.path(outdir, "report.html"))

message("Normalized isoform counts.")
message("Isoforms: ", nrow(counts_matrix))
message("Samples: ", ncol(counts_matrix))
message("Outputs written to: ", outdir)