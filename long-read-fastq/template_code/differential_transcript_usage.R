#!/usr/bin/env Rscript

outdir <- "differential_transcript_usage"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_path <- "standardize_isoform_count_matrix/standardized_isoform_counts.tsv"
coldata_path <- "standardize_isoform_count_matrix/coldata.tsv"
contrasts_path <- "standardize_isoform_count_matrix/contrasts.tsv"
metadata_path <- "standardize_isoform_count_matrix/isoform_metadata.tsv"

PADJ_THRESHOLD <- 0.05
MIN_ABS_DELTA_USAGE <- 0.10
MIN_GENE_TOTAL_COUNT <- 20

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (is.na(x) || x == "") "contrast" else x
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

json_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub('"', '\\"', x)
  x
}

read_tsv <- function(path) {
  read.table(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
}

write_tsv <- function(df, path) {
  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

empty_table <- function(cols) {
  as.data.frame(
    setNames(replicate(length(cols), character(0), simplify = FALSE), cols),
    stringsAsFactors = FALSE
  )
}

placeholder_plot <- function(path, title, message) {
  png(path, width = 900, height = 700)
  plot.new()
  title(main = title)
  text(0.5, 0.5, message, cex = 1.2)
  dev.off()
}

safe_chisq <- function(mat) {
  tryCatch(
    {
      test <- suppressWarnings(chisq.test(mat, correct = FALSE))
      list(
        pvalue = as.numeric(test$p.value),
        min_expected = min(as.numeric(test$expected)),
        method = "chi_square"
      )
    },
    error = function(e) {
      list(
        pvalue = NA_real_,
        min_expected = NA_real_,
        method = paste0("chi_square_failed: ", conditionMessage(e))
      )
    }
  )
}

plot_gene_dtu <- function(path, gene_df, contrast_name) {
  if (nrow(gene_df) == 0 || all(is.na(gene_df$padj))) {
    placeholder_plot(path, paste("DTU genes:", contrast_name), "No testable DTU genes")
    return()
  }

  plot_df <- gene_df[!is.na(gene_df$padj), , drop = FALSE]
  plot_df <- plot_df[order(plot_df$padj, -plot_df$max_abs_delta_usage), , drop = FALSE]
  plot_df <- head(plot_df, 20)

  labels <- ifelse(
    !is.na(plot_df$gene_name) & plot_df$gene_name != "",
    plot_df$gene_name,
    plot_df$gene_id
  )

  values <- -log10(pmax(plot_df$padj, .Machine$double.xmin))

  png(path, width = 1100, height = 800)
  par(mar = c(10, 5, 4, 2))
  barplot(
    values,
    names.arg = labels,
    las = 2,
    col = "#4C78A8",
    border = NA,
    ylab = "-log10 adjusted p-value",
    main = paste("Top differential transcript usage genes:", contrast_name)
  )
  abline(h = -log10(PADJ_THRESHOLD), lty = 2, col = "#C62828")
  dev.off()
}

plot_isoform_delta <- function(path, isoform_df, contrast_name) {
  if (nrow(isoform_df) == 0) {
    placeholder_plot(path, paste("Isoform usage changes:", contrast_name), "No isoform usage changes available")
    return()
  }

  plot_df <- isoform_df[order(-isoform_df$abs_delta_usage), , drop = FALSE]
  plot_df <- head(plot_df, 25)

  labels <- ifelse(
    !is.na(plot_df$gene_name) & plot_df$gene_name != "",
    paste(plot_df$gene_name, plot_df$isoform_id, sep = ":"),
    paste(plot_df$gene_id, plot_df$isoform_id, sep = ":")
  )

  colors <- ifelse(plot_df$delta_usage >= 0, "#2E7D32", "#C62828")

  png(path, width = 1200, height = 850)
  par(mar = c(12, 5, 4, 2))
  barplot(
    plot_df$delta_usage,
    names.arg = labels,
    las = 2,
    col = colors,
    border = NA,
    ylab = "Delta isoform usage",
    main = paste("Largest isoform usage changes:", contrast_name)
  )
  abline(h = c(-MIN_ABS_DELTA_USAGE, 0, MIN_ABS_DELTA_USAGE), lty = c(2, 1, 2), col = "#777777")
  dev.off()
}

plot_pvalue_histogram <- function(path, gene_df, contrast_name) {
  if (nrow(gene_df) == 0 || all(is.na(gene_df$pvalue))) {
    placeholder_plot(path, paste("DTU p-values:", contrast_name), "No DTU p-values available")
    return()
  }

  png(path, width = 900, height = 700)
  hist(
    gene_df$pvalue,
    breaks = 30,
    col = "#72B7B2",
    border = "white",
    main = paste("DTU p-value distribution:", contrast_name),
    xlab = "p-value"
  )
  dev.off()
}

for (path in c(counts_path, coldata_path, contrasts_path)) {
  if (!file.exists(path)) {
    stop("Required input file does not exist: ", path, call. = FALSE)
  }
}

counts_df <- read_tsv(counts_path)
coldata <- read_tsv(coldata_path)
contrasts_raw <- read_tsv(contrasts_path)

if (!"sample" %in% colnames(coldata)) {
  stop("coldata.tsv must contain a 'sample' column.", call. = FALSE)
}

rownames(coldata) <- coldata$sample

id_col <- NULL
for (candidate in c("isoform_id", "transcript_id", "feature_id")) {
  if (candidate %in% colnames(counts_df)) {
    id_col <- candidate
    break
  }
}

if (is.null(id_col)) {
  id_col <- colnames(counts_df)[1]
}

isoform_ids <- counts_df[[id_col]]

if (any(is.na(isoform_ids) | isoform_ids == "")) {
  stop("Count matrix contains empty isoform identifiers.", call. = FALSE)
}

if (any(duplicated(isoform_ids))) {
  stop("Count matrix contains duplicated isoform identifiers.", call. = FALSE)
}

missing_samples <- setdiff(rownames(coldata), colnames(counts_df))
if (length(missing_samples) > 0) {
  stop(
    "Samples in coldata missing from count matrix: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

counts_matrix <- counts_df[, rownames(coldata), drop = FALSE]

for (sample in colnames(counts_matrix)) {
  values <- suppressWarnings(as.numeric(counts_matrix[[sample]]))

  if (any(is.na(values))) {
    stop("Non-numeric count values in sample: ", sample, call. = FALSE)
  }

  if (any(values < 0)) {
    stop("Negative count values in sample: ", sample, call. = FALSE)
  }

  counts_matrix[[sample]] <- as.integer(round(values))
}

counts_matrix <- as.matrix(counts_matrix)
rownames(counts_matrix) <- isoform_ids
storage.mode(counts_matrix) <- "integer"

annotation <- data.frame(
  isoform_id = isoform_ids,
  gene_id = "",
  gene_name = "",
  stringsAsFactors = FALSE
)

if ("gene_id" %in% colnames(counts_df)) {
  annotation$gene_id <- counts_df$gene_id
}

if ("gene_name" %in% colnames(counts_df)) {
  annotation$gene_name <- counts_df$gene_name
}

if (file.exists(metadata_path)) {
  metadata <- read_tsv(metadata_path)

  metadata_id_col <- NULL
  for (candidate in c("isoform_id", "transcript_id", "feature_id")) {
    if (candidate %in% colnames(metadata)) {
      metadata_id_col <- candidate
      break
    }
  }

  if (!is.null(metadata_id_col)) {
    match_idx <- match(annotation$isoform_id, metadata[[metadata_id_col]])

    if ("gene_id" %in% colnames(metadata)) {
      fill <- annotation$gene_id == "" | is.na(annotation$gene_id)
      annotation$gene_id[fill] <- metadata$gene_id[match_idx[fill]]
    }

    if ("gene_name" %in% colnames(metadata)) {
      fill <- annotation$gene_name == "" | is.na(annotation$gene_name)
      annotation$gene_name[fill] <- metadata$gene_name[match_idx[fill]]
    }
  }
}

missing_gene <- is.na(annotation$gene_id) | annotation$gene_id == ""
annotation$gene_id[missing_gene] <- annotation$isoform_id[missing_gene]
annotation$gene_name[is.na(annotation$gene_name)] <- ""

if (!all(c("contrast_name", "variable", "numerator", "denominator") %in% colnames(contrasts_raw))) {
  if (all(c("contrast_name", "case", "control") %in% colnames(contrasts_raw))) {
    variable <- if ("condition" %in% colnames(coldata)) {
      "condition"
    } else if ("sample_type" %in% colnames(coldata)) {
      "sample_type"
    } else {
      stop(
        "Contrast table uses case/control columns, but coldata has no condition or sample_type column.",
        call. = FALSE
      )
    }

    contrasts <- data.frame(
      contrast_name = contrasts_raw$contrast_name,
      variable = variable,
      numerator = contrasts_raw$case,
      denominator = contrasts_raw$control,
      stringsAsFactors = FALSE
    )
  } else {
    stop(
      "Contrast table must contain contrast_name/variable/numerator/denominator or contrast_name/case/control columns.",
      call. = FALSE
    )
  }
} else {
  contrasts <- contrasts_raw[, c("contrast_name", "variable", "numerator", "denominator"), drop = FALSE]
}

contrast_summaries <- list()

for (i in seq_len(nrow(contrasts))) {
  contrast_name <- contrasts$contrast_name[i]
  variable <- contrasts$variable[i]
  numerator <- contrasts$numerator[i]
  denominator <- contrasts$denominator[i]

  contrast_dir <- file.path(outdir, sanitize_name(contrast_name))
  dir.create(contrast_dir, recursive = TRUE, showWarnings = FALSE)

  if (!variable %in% colnames(coldata)) {
    stop("Contrast variable not found in coldata: ", variable, call. = FALSE)
  }

  numerator_samples <- rownames(coldata)[coldata[[variable]] == numerator]
  denominator_samples <- rownames(coldata)[coldata[[variable]] == denominator]

  if (length(numerator_samples) == 0 || length(denominator_samples) == 0) {
    stop(
      "Contrast ", contrast_name, " does not have samples in both groups.",
      call. = FALSE
    )
  }

  contrast_samples <- c(numerator_samples, denominator_samples)
  contrast_counts <- counts_matrix[, contrast_samples, drop = FALSE]

  gene_results <- list()
  isoform_results <- list()
  skipped_genes <- list()

  for (gene_id in sort(unique(annotation$gene_id))) {
    gene_idx <- which(annotation$gene_id == gene_id)
    expressed_idx <- gene_idx[rowSums(contrast_counts[gene_idx, , drop = FALSE]) > 0]

    if (length(expressed_idx) < 2) {
      skipped_genes[[length(skipped_genes) + 1]] <- data.frame(
        gene_id = gene_id,
        reason = "fewer_than_two_expressed_isoforms",
        stringsAsFactors = FALSE
      )
      next
    }

    numerator_counts <- rowSums(contrast_counts[expressed_idx, numerator_samples, drop = FALSE])
    denominator_counts <- rowSums(contrast_counts[expressed_idx, denominator_samples, drop = FALSE])

    names(numerator_counts) <- annotation$isoform_id[expressed_idx]
    names(denominator_counts) <- annotation$isoform_id[expressed_idx]

    active <- (numerator_counts + denominator_counts) > 0
    numerator_counts <- numerator_counts[active]
    denominator_counts <- denominator_counts[active]
    active_idx <- expressed_idx[active]

    if (length(active_idx) < 2) {
      skipped_genes[[length(skipped_genes) + 1]] <- data.frame(
        gene_id = gene_id,
        reason = "fewer_than_two_active_isoforms",
        stringsAsFactors = FALSE
      )
      next
    }

    total_numerator <- sum(numerator_counts)
    total_denominator <- sum(denominator_counts)
    total_gene_count <- total_numerator + total_denominator

    if (total_gene_count < MIN_GENE_TOTAL_COUNT) {
      skipped_genes[[length(skipped_genes) + 1]] <- data.frame(
        gene_id = gene_id,
        reason = "low_total_gene_count",
        stringsAsFactors = FALSE
      )
      next
    }

    if (total_numerator == 0 || total_denominator == 0) {
      skipped_genes[[length(skipped_genes) + 1]] <- data.frame(
        gene_id = gene_id,
        reason = "zero_counts_in_one_group",
        stringsAsFactors = FALSE
      )
      next
    }

    numerator_usage <- numerator_counts / total_numerator
    denominator_usage <- denominator_counts / total_denominator
    delta_usage <- numerator_usage - denominator_usage

    test_matrix <- rbind(
      numerator = numerator_counts,
      denominator = denominator_counts
    )

    test <- safe_chisq(test_matrix)

    gene_name_values <- annotation$gene_name[active_idx]
    gene_name_values <- gene_name_values[!is.na(gene_name_values) & gene_name_values != ""]
    gene_name <- if (length(gene_name_values) > 0) gene_name_values[1] else ""

    major_numerator <- names(numerator_usage)[which.max(numerator_usage)]
    major_denominator <- names(denominator_usage)[which.max(denominator_usage)]

    gene_results[[length(gene_results) + 1]] <- data.frame(
      contrast_name = contrast_name,
      gene_id = gene_id,
      gene_name = gene_name,
      isoform_count = length(active_idx),
      total_count = total_gene_count,
      numerator = numerator,
      denominator = denominator,
      numerator_sample_count = length(numerator_samples),
      denominator_sample_count = length(denominator_samples),
      numerator_total_count = total_numerator,
      denominator_total_count = total_denominator,
      max_abs_delta_usage = max(abs(delta_usage)),
      major_isoform_numerator = major_numerator,
      major_isoform_denominator = major_denominator,
      dominant_isoform_switch = major_numerator != major_denominator,
      pvalue = test$pvalue,
      min_expected_count = test$min_expected,
      test_method = test$method,
      stringsAsFactors = FALSE
    )

    iso_ann <- annotation[active_idx, , drop = FALSE]

    isoform_results[[length(isoform_results) + 1]] <- data.frame(
      contrast_name = contrast_name,
      gene_id = gene_id,
      gene_name = gene_name,
      isoform_id = iso_ann$isoform_id,
      numerator = numerator,
      denominator = denominator,
      numerator_count = as.integer(numerator_counts[iso_ann$isoform_id]),
      denominator_count = as.integer(denominator_counts[iso_ann$isoform_id]),
      numerator_usage = as.numeric(numerator_usage[iso_ann$isoform_id]),
      denominator_usage = as.numeric(denominator_usage[iso_ann$isoform_id]),
      delta_usage = as.numeric(delta_usage[iso_ann$isoform_id]),
      abs_delta_usage = abs(as.numeric(delta_usage[iso_ann$isoform_id])),
      gene_total_count = total_gene_count,
      gene_pvalue = test$pvalue,
      stringsAsFactors = FALSE
    )
  }

  gene_cols <- c(
    "contrast_name", "gene_id", "gene_name", "isoform_count", "total_count",
    "numerator", "denominator", "numerator_sample_count", "denominator_sample_count",
    "numerator_total_count", "denominator_total_count", "max_abs_delta_usage",
    "major_isoform_numerator", "major_isoform_denominator", "dominant_isoform_switch",
    "pvalue", "padj", "min_expected_count", "test_method", "significant"
  )

  isoform_cols <- c(
    "contrast_name", "gene_id", "gene_name", "isoform_id",
    "numerator", "denominator", "numerator_count", "denominator_count",
    "numerator_usage", "denominator_usage", "delta_usage", "abs_delta_usage",
    "gene_total_count", "gene_pvalue", "gene_padj", "significant_usage_change"
  )

  if (length(gene_results) > 0) {
    gene_df <- do.call(rbind, gene_results)
    gene_df$padj <- p.adjust(gene_df$pvalue, method = "BH")
    gene_df$significant <- !is.na(gene_df$padj) &
      gene_df$padj < PADJ_THRESHOLD &
      gene_df$max_abs_delta_usage >= MIN_ABS_DELTA_USAGE
    gene_df <- gene_df[, gene_cols, drop = FALSE]
    gene_df <- gene_df[order(gene_df$padj, -gene_df$max_abs_delta_usage, na.last = TRUE), , drop = FALSE]
  } else {
    gene_df <- empty_table(gene_cols)
  }

  if (length(isoform_results) > 0) {
    isoform_df <- do.call(rbind, isoform_results)
    padj_map <- setNames(gene_df$padj, gene_df$gene_id)
    isoform_df$gene_padj <- as.numeric(padj_map[isoform_df$gene_id])
    isoform_df$significant_usage_change <- !is.na(isoform_df$gene_padj) &
      isoform_df$gene_padj < PADJ_THRESHOLD &
      isoform_df$abs_delta_usage >= MIN_ABS_DELTA_USAGE

    isoform_df <- isoform_df[, isoform_cols, drop = FALSE]
    isoform_df <- isoform_df[
      order(isoform_df$gene_padj, -isoform_df$abs_delta_usage, na.last = TRUE),
      ,
      drop = FALSE
    ]
  } else {
    isoform_df <- empty_table(isoform_cols)
  }

  significant_genes <- gene_df[
    !is.na(gene_df$significant) & gene_df$significant,
    ,
    drop = FALSE
  ]

  significant_isoforms <- isoform_df[
    !is.na(isoform_df$significant_usage_change) & isoform_df$significant_usage_change,
    ,
    drop = FALSE
  ]

  if (length(skipped_genes) > 0) {
    skipped_df <- do.call(rbind, skipped_genes)
  } else {
    skipped_df <- empty_table(c("gene_id", "reason"))
  }

  write_tsv(gene_df, file.path(contrast_dir, "gene_dtu_results.tsv"))
  write_tsv(isoform_df, file.path(contrast_dir, "isoform_usage_results.tsv"))
  write_tsv(significant_genes, file.path(contrast_dir, "significant_dtu_genes.tsv"))
  write_tsv(significant_isoforms, file.path(contrast_dir, "significant_isoform_usage_changes.tsv"))
  write_tsv(skipped_df, file.path(contrast_dir, "skipped_genes.tsv"))

  sample_group_summary <- data.frame(
    group = c(numerator, denominator),
    sample_count = c(length(numerator_samples), length(denominator_samples)),
    samples = c(paste(numerator_samples, collapse = ","), paste(denominator_samples, collapse = ",")),
    stringsAsFactors = FALSE
  )

  write_tsv(sample_group_summary, file.path(contrast_dir, "sample_group_summary.tsv"))

  plot_gene_dtu(file.path(contrast_dir, "top_dtu_genes.png"), gene_df, contrast_name)
  plot_isoform_delta(file.path(contrast_dir, "top_isoform_usage_changes.png"), isoform_df, contrast_name)
  plot_pvalue_histogram(file.path(contrast_dir, "pvalue_histogram.png"), gene_df, contrast_name)

  report_html <- paste0(
    "<!doctype html>\n",
    "<html><head><meta charset=\"utf-8\"><title>Differential transcript usage: ",
    html_escape(contrast_name),
    "</title></head><body>\n",
    "<h1>Differential transcript usage: ", html_escape(contrast_name), "</h1>\n",
    "<p>Contrast: <code>", html_escape(numerator), "</code> vs <code>",
    html_escape(denominator), "</code> using variable <code>",
    html_escape(variable), "</code>.</p>\n",
    "<p>This node tests whether isoform usage within a gene differs between groups.</p>\n",
    "<ul>\n",
    "<li>Tested genes: <code>", nrow(gene_df), "</code></li>\n",
    "<li>Significant DTU genes: <code>", nrow(significant_genes), "</code></li>\n",
    "<li>Significant isoform usage changes: <code>", nrow(significant_isoforms), "</code></li>\n",
    "<li>Adjusted p-value threshold: <code>", PADJ_THRESHOLD, "</code></li>\n",
    "<li>Minimum absolute usage change: <code>", MIN_ABS_DELTA_USAGE, "</code></li>\n",
    "</ul>\n",
    "<h2>Plots</h2>\n",
    "<ul>\n",
    "<li><a href=\"top_dtu_genes.png\">Top DTU genes</a></li>\n",
    "<li><a href=\"top_isoform_usage_changes.png\">Top isoform usage changes</a></li>\n",
    "<li><a href=\"pvalue_histogram.png\">P-value histogram</a></li>\n",
    "</ul>\n",
    "<h2>Tables</h2>\n",
    "<ul>\n",
    "<li><a href=\"gene_dtu_results.tsv\">Gene-level DTU results</a></li>\n",
    "<li><a href=\"isoform_usage_results.tsv\">Isoform usage results</a></li>\n",
    "<li><a href=\"significant_dtu_genes.tsv\">Significant DTU genes</a></li>\n",
    "<li><a href=\"significant_isoform_usage_changes.tsv\">Significant isoform usage changes</a></li>\n",
    "<li><a href=\"skipped_genes.tsv\">Skipped genes</a></li>\n",
    "</ul>\n",
    "</body></html>\n"
  )

  writeLines(report_html, con = file.path(contrast_dir, "report.html"))

  contrast_summaries[[length(contrast_summaries) + 1]] <- data.frame(
    contrast_name = contrast_name,
    variable = variable,
    numerator = numerator,
    denominator = denominator,
    tested_genes = nrow(gene_df),
    significant_dtu_genes = nrow(significant_genes),
    significant_isoform_usage_changes = nrow(significant_isoforms),
    skipped_genes = nrow(skipped_df),
    report = file.path(contrast_dir, "report.html"),
    gene_results = file.path(contrast_dir, "gene_dtu_results.tsv"),
    isoform_usage_results = file.path(contrast_dir, "isoform_usage_results.tsv"),
    stringsAsFactors = FALSE
  )
}

contrast_summary <- do.call(rbind, contrast_summaries)

write_tsv(
  contrast_summary,
  file.path(outdir, "contrast_summary.tsv")
)

output_paths <- data.frame(
  name = c("CONTRAST_SUMMARY", "REPORT_INDEX"),
  path = c(
    file.path(outdir, "contrast_summary.tsv"),
    file.path(outdir, "report_index.html")
  ),
  stringsAsFactors = FALSE
)

write_tsv(
  output_paths,
  file.path(outdir, "output_paths.tsv")
)

index_items <- paste(
  apply(contrast_summary, 1, function(row) {
    contrast_dir <- sanitize_name(row[["contrast_name"]])
    paste0(
      "<li><a href=\"", contrast_dir, "/report.html\">",
      html_escape(row[["contrast_name"]]),
      "</a>: ",
      row[["significant_dtu_genes"]],
      " significant DTU gene(s), ",
      row[["significant_isoform_usage_changes"]],
      " significant isoform usage change(s)</li>"
    )
  }),
  collapse = "\n"
)

index_html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Differential transcript usage</title></head><body>\n",
  "<h1>Differential transcript usage</h1>\n",
  "<p>Gene-level transcript usage testing from standardized long-read isoform counts.</p>\n",
  "<h2>Contrasts</h2>\n",
  "<ul>\n",
  index_items,
  "\n</ul>\n",
  "<h2>Summary</h2>\n",
  "<p><a href=\"contrast_summary.tsv\">contrast_summary.tsv</a></p>\n",
  "</body></html>\n"
)

writeLines(index_html, con = file.path(outdir, "report_index.html"))

status <- if (sum(contrast_summary$tested_genes) > 0) "PASS" else "WARNING"

summary_json <- paste0(
  "{\n",
  '  "status": "', json_escape(status), '",\n',
  '  "contrast_count": ', nrow(contrast_summary), ",\n",
  '  "tested_genes": ', sum(contrast_summary$tested_genes), ",\n",
  '  "significant_dtu_genes": ', sum(contrast_summary$significant_dtu_genes), ",\n",
  '  "significant_isoform_usage_changes": ', sum(contrast_summary$significant_isoform_usage_changes), ",\n",
  '  "padj_threshold": ', PADJ_THRESHOLD, ",\n",
  '  "minimum_absolute_delta_usage": ', MIN_ABS_DELTA_USAGE, ",\n",
  '  "outputs": {\n',
  '    "contrast_summary": "', json_escape(file.path(outdir, "contrast_summary.tsv")), '",\n',
  '    "report_index": "', json_escape(file.path(outdir, "report_index.html")), '"\n',
  "  }\n",
  "}\n"
)

writeLines(summary_json, con = file.path(outdir, "differential_transcript_usage_summary.json"))

message("Differential transcript usage complete.")
message("Contrasts: ", nrow(contrast_summary))
message("Tested genes: ", sum(contrast_summary$tested_genes))
message("Significant DTU genes: ", sum(contrast_summary$significant_dtu_genes))
message("Outputs written to: ", outdir)