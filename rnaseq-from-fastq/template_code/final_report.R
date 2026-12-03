#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Report"
PROCESSED_DIR     <- file.path("data", "processed")
OUT_DIR           <- file.path("outputs", "report")
REPORT_FILE       <- file.path(OUT_DIR, "report.html")
REPORT_TITLE      <- "RNA-seq analysis report"
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
RESERVED_COLUMNS  <- c("sample", "read1", "read2", "paired_end", "sample_type")
MODULE_START_COLUMN <- 7
TOP_GENES_PER_CONTRAST <- 10
HIGHLIGHT_RETENTION_PERCENT <- 80
HIGHLIGHT_MAPPED_PERCENT    <- 70
HIGHLIGHT_ASSIGNED_PERCENT  <- 60

# Files this report is built from, with the node that writes each one.
SOURCES <- list(
  run_settings      = c(file.path(PROCESSED_DIR, "run_settings.tsv"), "Validate Inputs"),
  input_summary     = c(file.path("outputs", "validation", "input_summary.tsv"), "Validate Inputs"),
  validation_report = c(file.path("outputs", "validation", "validation_report.csv"), "Validate Inputs"),
  reference_summary = c(file.path("outputs", "reference", "reference_summary.tsv"), "Prepare Reference"),
  reference_report  = c(file.path("outputs", "reference", "reference_check_report.csv"), "Prepare Reference"),
  index_manifest    = c(file.path(PROCESSED_DIR, "index_manifest.tsv"), "Build Genome Index"),
  fastqc            = c(file.path("outputs", "qc", "fastqc", "fastqc_summary.tsv"), "Read QC"),
  trimming          = c(file.path("outputs", "qc", "trimming", "trimming_summary.tsv"), "Trim Reads"),
  alignment         = c(file.path("outputs", "qc", "alignment", "alignment_summary.tsv"), "Align Reads"),
  counting          = c(file.path("outputs", "qc", "counting", "counting_summary.tsv"), "Count Reads"),
  normalization     = c(file.path("outputs", "qc", "samples", "normalization_summary.tsv"), "Normalize Counts"),
  size_factors      = c(file.path("outputs", "counts", "size_factors.tsv"), "Normalize Counts"),
  pca_plot          = c(file.path("outputs", "qc", "samples", "pca_plot.png"), "Normalize Counts"),
  distance_plot     = c(file.path("outputs", "qc", "samples", "sample_distance_plot.png"), "Normalize Counts"),
  contrast_summary  = c(file.path("outputs", "differential_expression", "contrast_summary.tsv"), "Differential Expression"),
  multiqc           = c(file.path("outputs", "qc", "multiqc", "multiqc_report.html"), "QC Summary")
)
DE_DIR <- file.path("outputs", "differential_expression")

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
unlink(OUT_DIR, recursive = TRUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

# Every section needs its upstream node to have run; all missing files are listed together.
absent_files <- character(0)
for (nm in names(SOURCES)) {
  if (!file.exists(SOURCES[[nm]][1])) {
    absent_files <- c(absent_files, paste0(SOURCES[[nm]][1], " (", SOURCES[[nm]][2], ")"))
  }
}
if (!file.exists(SAMPLE_TABLE_FILE)) absent_files <- c(absent_files, paste0(SAMPLE_TABLE_FILE, " (Validate Inputs)"))
if (length(absent_files) > 0) {
  log_errors <- c(log_errors, paste0("Missing input file(s); run the node named in brackets first: ", paste(absent_files, collapse = "; ")))
  finish("FAIL")
}

read_tsv <- function(path, sep = "\t") {
  utils::read.table(path, header = TRUE, sep = sep, quote = if (sep == ",") "\"" else "", comment.char = "",
                    colClasses = "character", na.strings = character(0), check.names = FALSE,
                    stringsAsFactors = FALSE, fill = TRUE)
}
src_path <- function(name) SOURCES[[name]][1]
kv <- function(tbl, key_col) stats::setNames(tbl$value, tbl[[key_col]])
get_kv <- function(v, key) if (key %in% names(v) && nzchar(v[[key]])) v[[key]] else "not recorded"

esc <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
fmt_int <- function(x) format(suppressWarnings(as.numeric(x)), big.mark = ",", scientific = FALSE, trim = TRUE)
num <- function(x) suppressWarnings(as.numeric(x))

html_table <- function(df, flags = NULL, raw_cols = character(0)) {
  if (nrow(df) == 0) return("<p><em>No rows.</em></p>")
  head_row <- paste0("<tr>", paste0("<th>", esc(colnames(df)), "</th>", collapse = ""), "</tr>")
  body <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(seq_len(ncol(df)), function(j) {
      value <- if (colnames(df)[j] %in% raw_cols) as.character(df[i, j]) else esc(df[i, j])
      cls <- if (!is.null(flags) && isTRUE(flags[i, j])) " class=\"flag\"" else ""
      paste0("<td", cls, ">", value, "</td>")
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))
  paste0("<table>", head_row, paste(body, collapse = ""), "</table>")
}

n_images <- 0
img_tag <- function(path, alt, width = 440) {
  raw <- readBin(path, "raw", n = file.size(path))
  n_images <<- n_images + 1
  paste0("<img src=\"data:image/png;base64,", jsonlite::base64_enc(raw), "\" width=\"", width, "\" alt=\"", esc(alt), "\">")
}
link <- function(path, label) paste0("<a href=\"../", sub("^outputs/", "", path), "\">", esc(label), "</a>")

samples     <- read_tsv(SAMPLE_TABLE_FILE)
run_settings <- kv(read_tsv(src_path("run_settings")), "setting")
input_sum   <- kv(read_tsv(src_path("input_summary")), "metric")
ref_sum     <- kv(read_tsv(src_path("reference_summary")), "metric")
index_man   <- kv(read_tsv(file.path(PROCESSED_DIR, "index_manifest.tsv")), "setting")
validation  <- read_tsv(src_path("validation_report"), ",")
ref_report  <- read_tsv(src_path("reference_report"), ",")
fastqc      <- read_tsv(src_path("fastqc"))
trimming    <- read_tsv(src_path("trimming"))
alignment   <- read_tsv(src_path("alignment"))
counting    <- read_tsv(src_path("counting"))
norm_sum    <- kv(read_tsv(src_path("normalization")), "metric")
size_fac    <- read_tsv(src_path("size_factors"))
contrasts   <- read_tsv(src_path("contrast_summary"))

# Notes: everything an analyst should look at before trusting the results.
notes <- character(0)
for (tbl in list(validation, ref_report)) {
  if ("severity" %in% colnames(tbl)) {
    w <- tbl[tbl$severity == "WARNING", , drop = FALSE]
    if (nrow(w) > 0) notes <- c(notes, paste0(w$item, ": ", w$message))
  }
}
low_ret <- trimming$sample[which(num(trimming$percent_retained) < HIGHLIGHT_RETENTION_PERCENT)]
low_map <- alignment$sample[which(num(alignment$percent_mapped) < HIGHLIGHT_MAPPED_PERCENT)]
low_asg <- counting$sample[which(num(counting$percent_assigned) < HIGHLIGHT_ASSIGNED_PERCENT)]
if (length(low_ret) > 0) notes <- c(notes, paste0("Trimming kept less than ", HIGHLIGHT_RETENTION_PERCENT, "% of the reads for: ", paste(low_ret, collapse = ", ")))
if (length(low_map) > 0) notes <- c(notes, paste0("Less than ", HIGHLIGHT_MAPPED_PERCENT, "% of reads mapped for: ", paste(low_map, collapse = ", ")))
if (length(low_asg) > 0) notes <- c(notes, paste0("Less than ", HIGHLIGHT_ASSIGNED_PERCENT, "% of mapped reads were assigned to genes for: ", paste(low_asg, collapse = ", ")))
module_cols <- colnames(fastqc)[seq(MODULE_START_COLUMN, ncol(fastqc))]
n_fail <- rowSums(fastqc[, module_cols, drop = FALSE] == "FAIL")
n_warn <- rowSums(fastqc[, module_cols, drop = FALSE] == "WARN")
if (any(n_fail > 0)) notes <- c(notes, paste0("FastQC reports at least one FAIL for: ", paste(paste(fastqc$sample, fastqc$read)[n_fail > 0], collapse = ", ")))

# Section content
cov_cols <- setdiff(colnames(samples), RESERVED_COLUMNS)
sample_view <- data.frame(sample = samples$sample, sample_type = samples$sample_type,
                          layout = ifelse(samples$paired_end == "yes", "paired-end", "single-end"),
                          samples[, cov_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)

fastqc_name <- function(path) {
  x <- sub("\\.gz$", "", basename(path))
  x <- sub("\\.bz2$", "", x)
  sub("\\.(txt|fastq|fq|csfastq|sam|bam)$", "", x)
}
fastqc_view <- data.frame(sample = fastqc$sample, read = fastqc$read, reads = fmt_int(fastqc$total_sequences),
                          length = fastqc$sequence_length, gc_percent = fastqc$percent_gc,
                          fail = n_fail, warn = n_warn,
                          report = paste0("<a href=\"../qc/fastqc/", vapply(fastqc$fastq, fastqc_name, character(1)),
                                          "_fastqc.html\">FastQC</a>"),
                          stringsAsFactors = FALSE)
fastqc_flags <- matrix(FALSE, nrow(fastqc_view), ncol(fastqc_view))
fastqc_flags[, 6] <- n_fail > 0

trim_view <- data.frame(sample = trimming$sample, reads_in = fmt_int(trimming$reads_in), reads_out = fmt_int(trimming$reads_out),
                        percent_retained = trimming$percent_retained, stringsAsFactors = FALSE)
trim_flags <- matrix(FALSE, nrow(trim_view), ncol(trim_view))
trim_flags[, 4] <- num(trimming$percent_retained) < HIGHLIGHT_RETENTION_PERCENT

align_view <- data.frame(sample = alignment$sample, reads = fmt_int(alignment$reads), mapped = fmt_int(alignment$mapped_reads),
                         percent_mapped = alignment$percent_mapped, stringsAsFactors = FALSE)
align_flags <- matrix(FALSE, nrow(align_view), ncol(align_view))
align_flags[, 4] <- num(alignment$percent_mapped) < HIGHLIGHT_MAPPED_PERCENT

count_view <- data.frame(sample = counting$sample, assigned_reads = fmt_int(counting$assigned_reads),
                         percent_assigned = counting$percent_assigned, genes_with_counts = counting$genes_with_counts,
                         stringsAsFactors = FALSE)
if ("secondary_alignments_percent" %in% colnames(counting)) {
  count_view$secondary_alignments_percent <- counting$secondary_alignments_percent
}
if ("strand_mode" %in% colnames(counting)) {
  count_view$strand_mode <- counting$strand_mode
}
count_flags <- matrix(FALSE, nrow(count_view), ncol(count_view))
count_flags[, 3] <- !is.na(num(counting$percent_assigned)) & num(counting$percent_assigned) < HIGHLIGHT_ASSIGNED_PERCENT

size_view <- data.frame(sample = size_fac$sample, size_factor = round(num(size_fac$size_factor), 3), stringsAsFactors = FALSE)

contrast_sections <- character(0)
for (i in seq_len(nrow(contrasts))) {
  cn <- contrasts$contrast_name[i]
  cdir <- file.path(DE_DIR, cn)
  needed_files <- file.path(cdir, c("deseq2_results.tsv", "ma_plot.png", "volcano_plot.png", "report.html"))
  absent <- needed_files[!file.exists(needed_files)]
  if (length(absent) > 0) {
    log_errors <- c(log_errors, paste0("Missing result file(s) for contrast '", cn, "': ", paste(absent, collapse = ", "),
                                       ". Re-run Differential Expression."))
    finish("FAIL")
  }
  res <- read_tsv(file.path(cdir, "deseq2_results.tsv"))
  top <- head(res, TOP_GENES_PER_CONTRAST)
  keep_cols <- intersect(c("feature_id", "gene_name", "baseMean", "log2FoldChange", "pvalue", "padj"), colnames(top))
  top <- top[, keep_cols, drop = FALSE]
  for (col in intersect(c("baseMean", "log2FoldChange", "pvalue", "padj"), colnames(top))) {
    top[[col]] <- formatC(num(top[[col]]), format = "g", digits = 3)
  }
  stat_tbl <- data.frame(tested_features = contrasts$tested_features[i], significant = contrasts$significant[i],
                         up = contrasts$up[i], down = contrasts$down[i], padj_cutoff = contrasts$padj_cutoff[i],
                         stringsAsFactors = FALSE)
  contrast_sections <- c(
    contrast_sections,
    paste0("<h3>", esc(cn), "</h3>"),
    paste0("<p>", esc(contrasts$case[i]), " versus ", esc(contrasts$control[i]), "; design <code>",
           esc(contrasts$design_formula[i]), "</code>.</p>"),
    html_table(stat_tbl),
    "<div class=\"plots\">",
    img_tag(file.path(cdir, "ma_plot.png"), paste("MA plot", cn)),
    img_tag(file.path(cdir, "volcano_plot.png"), paste("Volcano plot", cn)),
    "</div>",
    paste0("<h4>Top ", nrow(top), " genes by adjusted p-value</h4>"),
    html_table(top),
    paste0("<p>", link(file.path(cdir, "deseq2_results.tsv"), "Full results table"), " | ",
           link(file.path(cdir, "report.html"), "Contrast report"), "</p>")
  )
}

aligner_label <- paste(get_kv(index_man, "aligner"), get_kv(index_man, "tool_version"))
reference_label <- if (get_kv(ref_sum, "reference_mode") == "download") {
  paste0("UCSC ", get_kv(ref_sum, "genome_assembly"), " (annotation track ", get_kv(ref_sum, "annotation_track"), ")")
} else {
  paste0("user files (", basename(get_kv(run_settings, "genome_fasta")), ", ", basename(get_kv(run_settings, "gtf")), ")")
}
total_sig <- sum(num(contrasts$significant))

strand_label <- if ("strand_mode" %in% colnames(counting)) paste(unique(counting$strand_mode), collapse = ", ") else "not recorded"

settings_tbl <- data.frame(
  setting = c("Aligner", "Genome index", "Reference", "Genome source", "Annotation source", "Genome sequences",
              "Genome size (bp)", "Genes in annotation (exon gene_id)", "Samples", "Library layout",
              "Sample types", "Contrasts", "Library strandedness", "Size-factor method", "Transformation for sample plots"),
  value = c(aligner_label, get_kv(index_man, "index_source"), reference_label, get_kv(ref_sum, "genome_source"),
            get_kv(ref_sum, "annotation_source"), fmt_int(get_kv(ref_sum, "genome_sequences")),
            fmt_int(get_kv(ref_sum, "genome_size_bp")), fmt_int(get_kv(ref_sum, "genes_from_exon_gene_id")),
            get_kv(input_sum, "samples"),
            paste0(get_kv(input_sum, "paired_end_samples"), " paired-end, ", get_kv(input_sum, "single_end_samples"), " single-end"),
            get_kv(input_sum, "sample_types"), get_kv(input_sum, "contrasts"),
            strand_label, get_kv(norm_sum, "size_factor_method"), get_kv(norm_sum, "transformation")),
  stringsAsFactors = FALSE
)

style <- "
body { font-family: Arial, Helvetica, sans-serif; max-width: 1000px; margin: 2em auto; padding: 0 1em; color: #222; line-height: 1.45; }
h1 { margin-bottom: 0.2em; } h2 { border-bottom: 1px solid #ccc; padding-bottom: 0.2em; margin-top: 2em; }
table { border-collapse: collapse; margin: 0.6em 0 1em 0; font-size: 0.9em; }
th, td { border: 1px solid #bbb; padding: 4px 8px; text-align: left; vertical-align: top; }
th { background: #f0f0f0; } td.flag { background: #fde2e2; font-weight: bold; }
.cards { display: flex; flex-wrap: wrap; gap: 12px; } .card { border: 1px solid #ccc; border-radius: 6px; padding: 8px 14px; min-width: 130px; }
.card .value { font-size: 1.5em; font-weight: bold; } .notes { background: #fff6e0; border: 1px solid #e6c36a; padding: 6px 14px; border-radius: 6px; }
.plots img { margin-right: 10px; border: 1px solid #ddd; } nav a { margin-right: 12px; } code { background: #f3f3f3; padding: 1px 4px; }
.small { color: #666; font-size: 0.85em; }
"

notes_block <- if (length(notes) == 0) {
  "<p>No warnings were recorded by the earlier steps.</p>"
} else {
  paste0("<div class=\"notes\"><ul>", paste0("<li>", esc(notes), "</li>", collapse = ""), "</ul></div>")
}

files_list <- c(
  link(file.path("outputs", "counts", "raw_counts.tsv"), "Raw counts"),
  link(file.path("outputs", "counts", "normalized_counts.tsv"), "Normalized counts"),
  link(file.path("outputs", "counts", "vst_counts.tsv"), "Variance-stabilized counts"),
  link(file.path("outputs", "differential_expression", "report_index.html"), "Differential expression index"),
  link(src_path("multiqc"), "MultiQC report"),
  link(file.path("outputs", "validation", "validation_report.csv"), "Validation report"),
  link(file.path("outputs", "reference", "reference_check_report.csv"), "Reference check report")
)
bam_note <- "Sorted, indexed BAM files are in <code>outputs/alignments/</code>."

html <- c(
  "<!doctype html>", "<html>", "<head>", "<meta charset=\"utf-8\">", paste0("<title>", REPORT_TITLE, "</title>"),
  paste0("<style>", style, "</style>"), "</head>", "<body>",
  paste0("<h1>", REPORT_TITLE, "</h1>"),
  "<nav><a href=\"#summary\">Summary</a><a href=\"#setup\">Setup</a><a href=\"#qc\">Read and alignment QC</a><a href=\"#samples\">Sample QC</a><a href=\"#de\">Differential expression</a><a href=\"#files\">Files</a></nav>",
  "<h2 id=\"summary\">Summary</h2>",
  "<div class=\"cards\">",
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "samples")), "</div>samples</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "contrasts")), "</div>contrasts</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", total_sig, "</div>significant results (all contrasts)</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(aligner_label), "</div>aligner</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", length(notes), "</div>notes</div>"),
  "</div>",
  "<h3>Notes</h3>", notes_block,
  "<h2 id=\"setup\">Setup</h2>", html_table(settings_tbl),
  "<h3>Samples</h3>", html_table(sample_view),
  "<h2 id=\"qc\">Read and alignment QC</h2>",
  paste0("<p>The full quality-control summary is in the ", link(src_path("multiqc"), "MultiQC report"),
         ". Shaded cells fall below the thresholds stated under each table.</p>"),
  "<h3>Read quality (FastQC)</h3>", html_table(fastqc_view, fastqc_flags, raw_cols = "report"),
  "<p class=\"small\">fail and warn count the FastQC modules with that status; shaded cells have at least one FAIL.</p>",
  "<h3>Trimming</h3>", html_table(trim_view, trim_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_RETENTION_PERCENT, "% of reads retained.</p>"),
  "<h3>Alignment</h3>", html_table(align_view, align_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_MAPPED_PERCENT, "% of reads mapped. ", bam_note, "</p>"),
  "<h3>Counting</h3>", html_table(count_view, count_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_ASSIGNED_PERCENT, "% of mapped reads assigned to genes. secondary_alignments_percent is the share of alignments that belong to multi-mapping reads; only the primary alignment of each read is counted.</p>"),
  "<h2 id=\"samples\">Sample QC</h2>",
  "<div class=\"plots\">",
  img_tag(src_path("pca_plot"), "PCA plot", 480),
  img_tag(src_path("distance_plot"), "Sample distance plot", 480),
  "</div>",
  "<h3>Size factors</h3>", html_table(size_view),
  "<h2 id=\"de\">Differential expression</h2>",
  contrast_sections,
  "<h2 id=\"files\">Files</h2>",
  paste0("<ul>", paste0("<li>", files_list, "</li>", collapse = ""), "</ul>"),
  paste0("<p>", bam_note, "</p>"),
  "</body>", "</html>"
)
writeLines(html, REPORT_FILE)
outputs_written <- c(outputs_written, REPORT_FILE)

counts[["Samples"]] <- nrow(samples)
counts[["Contrasts"]] <- nrow(contrasts)
counts[["Notes flagged"]] <- length(notes)
counts[["Plots embedded"]] <- n_images
counts[["Report size (MB)"]] <- round(file.size(REPORT_FILE) / 1024^2, 2)

finish("PASS")