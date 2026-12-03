#!/usr/bin/env Rscript

outdir <- "normalize_rpf_counts"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

validated_dir <- "validate_rpf_count_data"

rpf_counts_path <- file.path(validated_dir, "riboseq_rpf_counts.tsv")
rnaseq_counts_path <- file.path(validated_dir, "rnaseq_gene_counts.tsv")
riboseq_coldata_path <- file.path(validated_dir, "riboseq_coldata.tsv")
rnaseq_coldata_path <- file.path(validated_dir, "rnaseq_coldata.tsv")
coldata_path <- file.path(validated_dir, "coldata.tsv")
contrasts_path <- file.path(validated_dir, "contrasts.tsv")
matched_samples_path <- file.path(validated_dir, "matched_riboseq_rnaseq_samples.tsv")
validation_summary_path <- file.path(validated_dir, "input_summary.json")

if (!file.exists(rpf_counts_path)) {
  stop("Validated Ribo-seq RPF count matrix does not exist: ", rpf_counts_path, call. = FALSE)
}

if (!file.exists(riboseq_coldata_path)) {
  stop("Validated Ribo-seq coldata does not exist: ", riboseq_coldata_path, call. = FALSE)
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("The R package DESeq2 is required but is not installed.", call. = FALSE)
}

suppressPackageStartupMessages(library(DESeq2))

read_count_matrix <- function(path, matrix_label, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop(matrix_label, " does not exist: ", path, call. = FALSE)
    }
    return(NULL)
  }

  df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (nrow(df) == 0) {
    if (required) {
      stop(matrix_label, " contains no rows: ", path, call. = FALSE)
    }
    return(NULL)
  }

  if (!"gene_id" %in% colnames(df)) {
    stop(matrix_label, " must contain a gene_id column.", call. = FALSE)
  }

  gene_id <- df$gene_id
  gene_name <- if ("gene_name" %in% colnames(df)) df$gene_name else rep("", nrow(df))

  sample_cols <- setdiff(colnames(df), c("gene_id", "gene_name"))

  if (length(sample_cols) == 0) {
    if (required) {
      stop(matrix_label, " has no sample columns.", call. = FALSE)
    }
    return(NULL)
  }

  counts_df <- df[, sample_cols, drop = FALSE]

  for (sample in sample_cols) {
    values <- suppressWarnings(as.numeric(counts_df[[sample]]))

    if (any(is.na(values))) {
      stop(matrix_label, " contains non-numeric counts in sample ", sample, call. = FALSE)
    }

    if (any(values < 0)) {
      stop(matrix_label, " contains negative counts in sample ", sample, call. = FALSE)
    }

    rounded <- round(values)

    if (any(abs(values - rounded) > 1e-8)) {
      stop(matrix_label, " contains non-integer counts in sample ", sample, call. = FALSE)
    }

    counts_df[[sample]] <- as.integer(rounded)
  }

  if (any(duplicated(gene_id))) {
    duplicated_ids <- unique(gene_id[duplicated(gene_id)])
    stop(
      matrix_label,
      " contains duplicate gene_id values: ",
      paste(head(duplicated_ids, 20), collapse = ", "),
      call. = FALSE
    )
  }

  counts_matrix <- as.matrix(counts_df)
  rownames(counts_matrix) <- gene_id
  storage.mode(counts_matrix) <- "integer"

  list(
    counts = counts_matrix,
    gene_id = gene_id,
    gene_name = gene_name,
    sample_cols = sample_cols
  )
}

read_coldata <- function(path, assay_label, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      stop(assay_label, " coldata does not exist: ", path, call. = FALSE)
    }
    return(NULL)
  }

  coldata <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  if (nrow(coldata) == 0) {
    if (required) {
      stop(assay_label, " coldata contains no rows: ", path, call. = FALSE)
    }
    return(NULL)
  }

  if (!"sample" %in% colnames(coldata)) {
    stop(assay_label, " coldata must contain a sample column.", call. = FALSE)
  }

  coldata$sample <- as.character(coldata$sample)

  if (any(coldata$sample == "")) {
    stop(assay_label, " coldata contains empty sample names.", call. = FALSE)
  }

  if (any(duplicated(coldata$sample))) {
    stop(assay_label, " coldata contains duplicate sample names.", call. = FALSE)
  }

  rownames(coldata) <- coldata$sample
  coldata
}

normalize_matrix <- function(count_info, coldata, assay_label, assay_outdir) {
  dir.create(assay_outdir, recursive = TRUE, showWarnings = FALSE)

  counts_matrix <- count_info$counts
  sample_cols <- count_info$sample_cols

  missing_samples <- setdiff(rownames(coldata), colnames(counts_matrix))
  if (length(missing_samples) > 0) {
    stop(
      assay_label,
      " samples in coldata missing from count matrix: ",
      paste(missing_samples, collapse = ", "),
      call. = FALSE
    )
  }

  extra_samples <- setdiff(colnames(counts_matrix), rownames(coldata))

  counts_matrix <- counts_matrix[, rownames(coldata), drop = FALSE]

  nonzero <- rowSums(counts_matrix) > 0
  dropped_all_zero <- sum(!nonzero)
  counts_matrix <- counts_matrix[nonzero, , drop = FALSE]

  if (nrow(counts_matrix) == 0) {
    stop(assay_label, " has no non-zero genes available for normalization.", call. = FALSE)
  }

  dds <- DESeqDataSetFromMatrix(
    countData = counts_matrix,
    colData = coldata,
    design = ~ 1
  )

  dds <- estimateSizeFactors(dds, type = "poscounts")

  normalized <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
  normalized$gene_id <- rownames(normalized)

  gene_name_map <- setNames(count_info$gene_name, count_info$gene_id)
  normalized$gene_name <- unname(gene_name_map[normalized$gene_id])
  normalized$gene_name[is.na(normalized$gene_name)] <- ""

  normalized <- normalized[, c("gene_id", "gene_name", rownames(coldata)), drop = FALSE]

  normalized_path <- file.path(assay_outdir, paste0(assay_label, "_normalized_counts.tsv"))

  write.table(
    normalized,
    file = normalized_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  size_factors <- data.frame(
    sample = names(sizeFactors(dds)),
    size_factor = as.numeric(sizeFactors(dds)),
    stringsAsFactors = FALSE
  )

  size_factor_path <- file.path(assay_outdir, paste0(assay_label, "_size_factors.tsv"))

  write.table(
    size_factors,
    file = size_factor_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  summary <- data.frame(
    metric = c(
      "assay",
      "input_genes",
      "normalized_genes",
      "dropped_all_zero_genes",
      "samples",
      "total_raw_counts",
      "minimum_size_factor",
      "maximum_size_factor",
      "extra_matrix_samples_not_in_coldata"
    ),
    value = c(
      assay_label,
      nrow(count_info$counts),
      nrow(counts_matrix),
      dropped_all_zero,
      ncol(counts_matrix),
      sum(counts_matrix),
      min(sizeFactors(dds)),
      max(sizeFactors(dds)),
      paste(extra_samples, collapse = ",")
    ),
    stringsAsFactors = FALSE
  )

  summary_path <- file.path(assay_outdir, paste0(assay_label, "_normalization_summary.tsv"))

  write.table(
    summary,
    file = summary_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  list(
    normalized_counts = normalized_path,
    size_factors = size_factor_path,
    summary = summary_path,
    normalized_gene_count = nrow(counts_matrix),
    sample_count = ncol(counts_matrix),
    total_raw_counts = sum(counts_matrix),
    dropped_all_zero_genes = dropped_all_zero
  )
}

copy_if_exists <- function(src, dst_name) {
  if (file.exists(src)) {
    dst <- file.path(outdir, dst_name)
    file.copy(src, dst, overwrite = TRUE)
    return(dst)
  }

  ""
}

rpf_info <- read_count_matrix(
  rpf_counts_path,
  matrix_label = "Ribo-seq RPF count matrix",
  required = TRUE
)

riboseq_coldata <- read_coldata(
  riboseq_coldata_path,
  assay_label = "Ribo-seq",
  required = TRUE
)

riboseq_result <- normalize_matrix(
  count_info = rpf_info,
  coldata = riboseq_coldata,
  assay_label = "riboseq",
  assay_outdir = file.path(outdir, "riboseq")
)

rnaseq_result <- NULL
rnaseq_branch_available <- FALSE

if (file.exists(rnaseq_counts_path) && file.exists(rnaseq_coldata_path)) {
  rnaseq_info <- read_count_matrix(
    rnaseq_counts_path,
    matrix_label = "RNA-seq gene count matrix",
    required = FALSE
  )

  rnaseq_coldata <- read_coldata(
    rnaseq_coldata_path,
    assay_label = "RNA-seq",
    required = FALSE
  )

  if (!is.null(rnaseq_info) && !is.null(rnaseq_coldata) && nrow(rnaseq_info$counts) > 0) {
    rnaseq_result <- normalize_matrix(
      count_info = rnaseq_info,
      coldata = rnaseq_coldata,
      assay_label = "rnaseq",
      assay_outdir = file.path(outdir, "rnaseq")
    )

    rnaseq_branch_available <- TRUE
  }
}

copied_coldata <- copy_if_exists(coldata_path, "coldata.tsv")
copied_riboseq_coldata <- copy_if_exists(riboseq_coldata_path, "riboseq_coldata.tsv")
copied_rnaseq_coldata <- copy_if_exists(rnaseq_coldata_path, "rnaseq_coldata.tsv")
copied_contrasts <- copy_if_exists(contrasts_path, "contrasts.tsv")
copied_matched_samples <- copy_if_exists(matched_samples_path, "matched_riboseq_rnaseq_samples.tsv")
copied_gene_metadata <- copy_if_exists(file.path(validated_dir, "gene_metadata.tsv"), "gene_metadata.tsv")

output_paths <- data.frame(
  name = c(
    "RIBOSEQ_NORMALIZED_COUNTS",
    "RIBOSEQ_SIZE_FACTORS",
    "RIBOSEQ_NORMALIZATION_SUMMARY",
    "RNASEQ_NORMALIZED_COUNTS",
    "RNASEQ_SIZE_FACTORS",
    "RNASEQ_NORMALIZATION_SUMMARY",
    "COLDATA",
    "RIBOSEQ_COLDATA",
    "RNASEQ_COLDATA",
    "CONTRASTS",
    "MATCHED_SAMPLES",
    "GENE_METADATA"
  ),
  path = c(
    riboseq_result$normalized_counts,
    riboseq_result$size_factors,
    riboseq_result$summary,
    if (!is.null(rnaseq_result)) rnaseq_result$normalized_counts else "",
    if (!is.null(rnaseq_result)) rnaseq_result$size_factors else "",
    if (!is.null(rnaseq_result)) rnaseq_result$summary else "",
    copied_coldata,
    copied_riboseq_coldata,
    copied_rnaseq_coldata,
    copied_contrasts,
    copied_matched_samples,
    copied_gene_metadata
  ),
  stringsAsFactors = FALSE
)

write.table(
  output_paths,
  file = file.path(outdir, "normalized_output_paths.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

workflow_summary <- data.frame(
  metric = c(
    "status",
    "riboseq_normalized_genes",
    "riboseq_samples",
    "riboseq_total_raw_counts",
    "riboseq_dropped_all_zero_genes",
    "rnaseq_branch_available",
    "rnaseq_normalized_genes",
    "rnaseq_samples",
    "rnaseq_total_raw_counts",
    "rnaseq_dropped_all_zero_genes"
  ),
  value = c(
    "PASS",
    riboseq_result$normalized_gene_count,
    riboseq_result$sample_count,
    riboseq_result$total_raw_counts,
    riboseq_result$dropped_all_zero_genes,
    rnaseq_branch_available,
    if (!is.null(rnaseq_result)) rnaseq_result$normalized_gene_count else 0,
    if (!is.null(rnaseq_result)) rnaseq_result$sample_count else 0,
    if (!is.null(rnaseq_result)) rnaseq_result$total_raw_counts else 0,
    if (!is.null(rnaseq_result)) rnaseq_result$dropped_all_zero_genes else 0
  ),
  stringsAsFactors = FALSE
)

write.table(
  workflow_summary,
  file = file.path(outdir, "normalization_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

json_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub('"', '\\"', x)
  x
}

summary_json <- paste0(
  "{\n",
  '  "status": "PASS",\n',
  '  "riboseq_normalized_genes": ', riboseq_result$normalized_gene_count, ",\n",
  '  "riboseq_samples": ', riboseq_result$sample_count, ",\n",
  '  "riboseq_total_raw_counts": ', riboseq_result$total_raw_counts, ",\n",
  '  "riboseq_dropped_all_zero_genes": ', riboseq_result$dropped_all_zero_genes, ",\n",
  '  "rnaseq_branch_available": ', ifelse(rnaseq_branch_available, "true", "false"), ",\n",
  '  "rnaseq_normalized_genes": ', if (!is.null(rnaseq_result)) rnaseq_result$normalized_gene_count else 0, ",\n",
  '  "rnaseq_samples": ', if (!is.null(rnaseq_result)) rnaseq_result$sample_count else 0, ",\n",
  '  "outputs": {\n',
  '    "riboseq_normalized_counts": "', json_escape(riboseq_result$normalized_counts), '",\n',
  '    "riboseq_size_factors": "', json_escape(riboseq_result$size_factors), '",\n',
  '    "rnaseq_normalized_counts": "', json_escape(if (!is.null(rnaseq_result)) rnaseq_result$normalized_counts else ""), '",\n',
  '    "rnaseq_size_factors": "', json_escape(if (!is.null(rnaseq_result)) rnaseq_result$size_factors else ""), '",\n',
  '    "normalized_output_paths": "', json_escape(file.path(outdir, "normalized_output_paths.tsv")), '"\n',
  "  }\n",
  "}\n"
)

writeLines(summary_json, con = file.path(outdir, "normalize_rpf_counts_summary.json"))

html <- paste0(
  "<!doctype html>\n",
  "<html>\n<head>\n<meta charset=\"utf-8\">\n",
  "<title>RPF normalization report</title>\n",
  "<style>body{font-family:Arial,sans-serif;margin:2rem;}table{border-collapse:collapse;width:100%;}th,td{border:1px solid #ccc;padding:0.35rem 0.5rem;font-size:0.9rem;}th{background:#f2f2f2;}code{background:#f6f6f6;padding:0.1rem 0.25rem;}</style>\n",
  "</head>\n<body>\n",
  "<h1>RPF normalization report</h1>\n",
  "<p>Ribo-seq RPF counts were normalized with DESeq2 size factors. Matched RNA-seq counts were normalized when available.</p>\n",
  "<h2>Summary</h2>\n",
  "<table><thead><tr><th>Metric</th><th>Value</th></tr></thead><tbody>\n",
  paste(
    apply(workflow_summary, 1, function(row) {
      paste0("<tr><td>", row[["metric"]], "</td><td>", row[["value"]], "</td></tr>")
    }),
    collapse = "\n"
  ),
  "\n</tbody></table>\n",
  "<h2>Output Files</h2>\n",
  "<table><thead><tr><th>Name</th><th>Path</th></tr></thead><tbody>\n",
  paste(
    apply(output_paths, 1, function(row) {
      paste0("<tr><td>", row[["name"]], "</td><td><code>", row[["path"]], "</code></td></tr>")
    }),
    collapse = "\n"
  ),
  "\n</tbody></table>\n",
  "</body>\n</html>\n"
)

writeLines(html, con = file.path(outdir, "normalize_rpf_counts_report.html"))

message("RPF normalization complete.")
message("Ribo-seq normalized genes: ", riboseq_result$normalized_gene_count)
message("Ribo-seq samples: ", riboseq_result$sample_count)
message("RNA-seq branch available: ", rnaseq_branch_available)
message("Outputs written to: ", outdir)