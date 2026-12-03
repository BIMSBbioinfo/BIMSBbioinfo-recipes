#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Final Report"
PROCESSED_DIR     <- file.path("data", "processed")
OUT_DIR           <- file.path("outputs", "report")
REPORT_FILE       <- file.path(OUT_DIR, "report.html")
REPORT_TITLE      <- "RNA-seq analysis report (PiGx RNAseq replica)"
HIGHLIGHT_RETENTION_PERCENT <- 80
HIGHLIGHT_MAPPED_PERCENT    <- 70
HIGHLIGHT_ASSIGNED_PERCENT  <- 60
HIGHLIGHT_SALMON_PERCENT    <- 70
HIGH_SECONDARY_PERCENT      <- 50
options(scipen = 999)

# Files this report is built from, with the node that writes each one.
SOURCES <- list(
  run_settings      = c(file.path(PROCESSED_DIR, "run_settings.tsv"), "Validate Inputs"),
  sample_table      = c(file.path(PROCESSED_DIR, "sample_table.tsv"), "Validate Inputs"),
  input_summary     = c(file.path("outputs", "validation", "input_summary.tsv"), "Validate Inputs"),
  validation_report = c(file.path("outputs", "validation", "validation_report.csv"), "Validate Inputs"),
  reference_summary = c(file.path("outputs", "reference", "reference_summary.tsv"), "Prepare Reference"),
  annotation_stats  = c(file.path("outputs", "reference", "input_annotation_stats.tsv"), "Check Annotation"),
  index_manifest    = c(file.path(PROCESSED_DIR, "index_manifest.tsv"), "Build Genome Index"),
  salmon_index      = c(file.path(PROCESSED_DIR, "salmon_index_manifest.tsv"), "Build Salmon Index"),
  fastp             = c(file.path("outputs", "qc", "fastp", "fastp_summary.tsv"), "Trim and QC Reads"),
  alignment         = c(file.path("outputs", "qc", "alignment", "alignment_summary.tsv"), "Align Reads"),
  strandedness      = c(file.path(PROCESSED_DIR, "strandedness.tsv"), "Detect Strandedness"),
  strand_summary    = c(file.path("outputs", "qc", "strandedness", "strandedness_summary.tsv"), "Detect Strandedness"),
  counting          = c(file.path("outputs", "qc", "counting", "counting_summary.tsv"), "Count Reads"),
  salmon            = c(file.path("outputs", "qc", "salmon", "salmon_summary.tsv"), "Salmon Quantification"),
  coverage          = c(file.path(PROCESSED_DIR, "coverage_manifest.tsv"), "Compute Coverage"),
  de_summary        = c(file.path("outputs", "differential_expression", "de_summary.tsv"), "Differential Expression Reports"),
  multiqc           = c(file.path("outputs", "qc", "multiqc", "multiqc_report.html"), "MultiQC")
)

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

# Every section needs its upstream node to have run; all missing files are listed together.
absent_files <- character(0)
for (nm in names(SOURCES)) {
  if (!file.exists(SOURCES[[nm]][1])) {
    absent_files <- c(absent_files, paste0(SOURCES[[nm]][1], " (", SOURCES[[nm]][2], ")"))
  }
}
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
# Links are relative to outputs/report/, where the report is written.
link <- function(path, label) paste0("<a href=\"../", sub("^outputs/", "", path), "\">", esc(label), "</a>")

run_settings <- kv(read_tsv(src_path("run_settings")), "setting")
samples      <- read_tsv(src_path("sample_table"))
input_sum    <- kv(read_tsv(src_path("input_summary")), "metric")
validation   <- read_tsv(src_path("validation_report"), ",")
ref_sum      <- kv(read_tsv(src_path("reference_summary")), "metric")
ann          <- read_tsv(src_path("annotation_stats"))
ann_stats    <- stats::setNames(ann$Value, paste(ann$Type, ann$Description))
index_man    <- kv(read_tsv(src_path("index_manifest")), "setting")
salmon_idx   <- kv(read_tsv(src_path("salmon_index")), "setting")
fastp        <- read_tsv(src_path("fastp"))
alignment    <- read_tsv(src_path("alignment"))
strand_call  <- kv(read_tsv(src_path("strandedness")), "setting")
strand_sum   <- read_tsv(src_path("strand_summary"))
counting     <- read_tsv(src_path("counting"))
salmon       <- read_tsv(src_path("salmon"))
coverage     <- read_tsv(src_path("coverage"))
de_summary   <- read_tsv(src_path("de_summary"))

aligner  <- get_kv(run_settings, "aligner")
organism <- get_kv(run_settings, "organism")
size_file <- file.path("outputs", "counts", "normalized", aligner, "deseq_size_factors.txt")
if (!file.exists(size_file)) {
  log_errors <- c(log_errors, paste0("Missing ", size_file, " (Normalize Counts)."))
  finish("FAIL")
}
size_fac <- utils::read.table(size_file)

# Notes: everything an analyst should look at before trusting the results.
notes <- character(0)
if ("severity" %in% colnames(validation)) {
  w <- validation[validation$severity == "WARNING", , drop = FALSE]
  if (nrow(w) > 0) notes <- c(notes, paste0(w$item, ": ", w$message))
}
low_ret <- fastp$sample[which(num(fastp$percent_retained) < HIGHLIGHT_RETENTION_PERCENT)]
low_map <- alignment$sample[which(num(alignment$percent_mapped) < HIGHLIGHT_MAPPED_PERCENT)]
low_asg <- counting$sample[which(num(counting$percent_assigned) < HIGHLIGHT_ASSIGNED_PERCENT)]
low_sal <- salmon$sample[which(num(salmon$percent_mapped) < HIGHLIGHT_SALMON_PERCENT)]
high_sec <- counting$sample[which(num(counting$secondary_alignments_percent) > HIGH_SECONDARY_PERCENT)]
if (length(low_ret) > 0) notes <- c(notes, paste0("fastp kept less than ", HIGHLIGHT_RETENTION_PERCENT, "% of the reads for: ", paste(low_ret, collapse = ", ")))
if (length(low_map) > 0) notes <- c(notes, paste0("Less than ", HIGHLIGHT_MAPPED_PERCENT, "% of reads mapped for: ", paste(low_map, collapse = ", ")))
if (length(low_asg) > 0) notes <- c(notes, paste0("Less than ", HIGHLIGHT_ASSIGNED_PERCENT, "% of mapped alignments were assigned to genes for: ", paste(low_asg, collapse = ", ")))
if (length(low_sal) > 0) notes <- c(notes, paste0("Less than ", HIGHLIGHT_SALMON_PERCENT, "% of reads were mapped by Salmon for: ", paste(low_sal, collapse = ", ")))
if (length(high_sec) > 0) notes <- c(notes, paste0("More than ", HIGH_SECONDARY_PERCENT, "% of the alignments are secondary alignments of multi-mapping reads for: ", paste(high_sec, collapse = ", "), " (they are counted, as in PiGx)."))
strand_source <- get_kv(strand_call, "source")
if (!(strand_source %in% c("detected", "set by override"))) {
  notes <- c(notes, paste0("The library strandedness could not be determined (", strand_source, "); reads were counted as unspecific."))
}
odd <- strand_sum$sample[strand_sum$call %in% c("forward", "reverse", "unspecific") & strand_sum$call != strand_sum$strandedness_used]
if (length(odd) > 0) notes <- c(notes, paste0("The strandedness looked different from the rest for: ", paste(odd, collapse = ", ")))
if (organism == "not recorded") {
  notes <- c(notes, "No organism is set, so GO term enrichment was skipped in the differential expression reports.")
} else if ("go_status" %in% colnames(de_summary)) {
  go_not_done <- de_summary$go_status[grepl("^not done", de_summary$go_status)]
  if (length(go_not_done) > 0) {
    notes <- c(notes, paste0("GO term enrichment could not be done for ", length(go_not_done), " of ", nrow(de_summary),
                             " reports (", paste(unique(go_not_done), collapse = "; "), ")."))
  } else if (all(de_summary$go_status == "no enriched terms")) {
    notes <- c(notes, paste0("g:Profiler found no enriched GO terms for organism '", organism, "' in any report."))
  }
}
no_sig <- de_summary[which(num(de_summary$significant) == 0), , drop = FALSE]
if (nrow(no_sig) > 0) notes <- c(notes, paste0("No significant genes for: ", paste(paste0(no_sig$analysis, " (", no_sig$quantification, ")"), collapse = ", ")))

# Section content
reserved <- c("sample", "read1", "read2", "paired_end", "sample_type")
cov_cols <- setdiff(colnames(samples), reserved)
sample_view <- data.frame(sample = samples$sample, sample_type = samples$sample_type,
                          layout = ifelse(samples$paired_end == "yes", "paired-end", "single-end"),
                          samples[, cov_cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)

fastp_view <- data.frame(sample = fastp$sample, reads_in = fmt_int(fastp$reads_in), reads_out = fmt_int(fastp$reads_out),
                         percent_retained = fastp$percent_retained, adapter_trimmed_reads = fmt_int(fastp$adapter_trimmed_reads),
                         q30_rate_after = fastp$q30_rate_after, stringsAsFactors = FALSE)
fastp_flags <- matrix(FALSE, nrow(fastp_view), ncol(fastp_view))
fastp_flags[, 4] <- num(fastp$percent_retained) < HIGHLIGHT_RETENTION_PERCENT

align_view <- data.frame(sample = alignment$sample, reads = fmt_int(round(num(alignment$reads))), mapped = fmt_int(round(num(alignment$mapped_reads))),
                         percent_mapped = alignment$percent_mapped, stringsAsFactors = FALSE)
align_flags <- matrix(FALSE, nrow(align_view), ncol(align_view))
align_flags[, 4] <- num(alignment$percent_mapped) < HIGHLIGHT_MAPPED_PERCENT

strand_view <- data.frame(sample = strand_sum$sample, informative_reads = fmt_int(strand_sum$informative_reads),
                          forward_fraction = strand_sum$forward_fraction, call = strand_sum$call, stringsAsFactors = FALSE)

count_view <- data.frame(sample = counting$sample, assigned_reads = fmt_int(counting$assigned_reads),
                         percent_assigned = counting$percent_assigned,
                         secondary_alignments_percent = counting$secondary_alignments_percent,
                         genes_with_counts = counting$genes_with_counts, stringsAsFactors = FALSE)
count_flags <- matrix(FALSE, nrow(count_view), ncol(count_view))
count_flags[, 3] <- !is.na(num(counting$percent_assigned)) & num(counting$percent_assigned) < HIGHLIGHT_ASSIGNED_PERCENT

salmon_view <- data.frame(sample = salmon$sample, library_type = salmon$library_type,
                          reads_processed = fmt_int(salmon$reads_processed), percent_mapped = salmon$percent_mapped,
                          stringsAsFactors = FALSE)
salmon_flags <- matrix(FALSE, nrow(salmon_view), ncol(salmon_view))
salmon_flags[, 4] <- !is.na(num(salmon$percent_mapped)) & num(salmon$percent_mapped) < HIGHLIGHT_SALMON_PERCENT

size_view <- data.frame(sample = rownames(size_fac), size_factor = round(num(size_fac[[1]]), 3), stringsAsFactors = FALSE)

coverage_view <- data.frame(sample = coverage$sample,
                            all_reads = link(coverage$all, basename(coverage$all)),
                            forward = link(coverage$forward, basename(coverage$forward)),
                            reverse = link(coverage$reverse, basename(coverage$reverse)), stringsAsFactors = FALSE)

de_view <- data.frame(quantification = de_summary$quantification, analysis = de_summary$analysis,
                      case = de_summary$case, control = de_summary$control, covariates = de_summary$covariates,
                      genes_tested = de_summary$genes_tested, significant = de_summary$significant,
                      up = de_summary$up, down = de_summary$down,
                      report = link(de_summary$report, "report"), results = link(de_summary$results, "results"),
                      stringsAsFactors = FALSE)
if ("go_status" %in% colnames(de_summary)) de_view$GO <- de_summary$go_status

aligner_label   <- paste(get_kv(index_man, "aligner"), get_kv(index_man, "tool_version"))
reference_label <- if (get_kv(ref_sum, "reference_mode") == "download") {
  paste0("UCSC ", get_kv(ref_sum, "genome_assembly"), " (annotation track ", get_kv(ref_sum, "annotation_track"), ")")
} else {
  paste0("user files (", basename(get_kv(run_settings, "genome_fasta")), ", ", basename(get_kv(run_settings, "gtf")), ")")
}
strand_label <- paste0(get_kv(strand_call, "strandedness"), " (", strand_source,
                       if (nzchar(strand_call[["pooled_forward_fraction"]])) paste0("; forward fraction ", strand_call[["pooled_forward_fraction"]]) else "", ")")
n_reports <- nrow(de_summary)
total_sig <- sum(num(de_summary$significant), na.rm = TRUE)

settings_tbl <- data.frame(
  setting = c("Aligner", "Genome index", "Salmon", "Reference", "Genome source", "Annotation source", "Transcript sequences",
              "Genome build label", "Genome sequences", "Genes in annotation", "Transcripts in annotation",
              "Sequence naming (GTF / genome)", "Organism (GO enrichment)", "Samples", "Library layout",
              "Sample types", "Analyses", "Library strandedness"),
  value = c(aligner_label, get_kv(index_man, "index_source"),
            paste0(get_kv(salmon_idx, "tool_version"), " (index ", get_kv(salmon_idx, "index_source"), ")"),
            reference_label, get_kv(ref_sum, "genome_source"), get_kv(ref_sum, "annotation_source"),
            paste0(get_kv(ref_sum, "transcript_sequences_state"), ", ", fmt_int(get_kv(ref_sum, "transcripts")), " transcripts"),
            get_kv(ref_sum, "genome_build"), fmt_int(ann_stats[["DNA Number of chromosomes"]]),
            fmt_int(ann_stats[["GTF Number of genes"]]), fmt_int(ann_stats[["GTF Number of transcripts"]]),
            paste0(ann_stats[["GTF Naming convention"]], " / ", ann_stats[["DNA Naming convention"]]),
            if (organism == "not recorded") "not set (GO skipped)" else organism,
            get_kv(input_sum, "samples"),
            paste0(get_kv(input_sum, "paired_end_samples"), " paired-end, ", get_kv(input_sum, "single_end_samples"), " single-end"),
            get_kv(input_sum, "sample_types"), get_kv(input_sum, "contrasts"), strand_label),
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
nav a { margin-right: 12px; } code { background: #f3f3f3; padding: 1px 4px; }
.small { color: #666; font-size: 0.85em; }
"

notes_block <- if (length(notes) == 0) {
  "<p>No warnings were recorded by the earlier steps.</p>"
} else {
  paste0("<div class=\"notes\"><ul>", paste0("<li>", esc(notes), "</li>", collapse = ""), "</ul></div>")
}

collated <- list.files(file.path("outputs", "differential_expression"), pattern = "^collated.*\\.deseq_results\\.tsv$",
                       recursive = TRUE, full.names = TRUE)
files_list <- c(
  link(file.path("outputs", "counts", "raw_counts", aligner, "counts.tsv"), "Gene counts (summarizeOverlaps)"),
  link(file.path("outputs", "counts", "normalized", aligner, "deseq_normalized_counts.tsv"), "Normalized gene counts"),
  link(file.path("outputs", "counts", "raw_counts", "salmon", "counts_from_SALMON.genes.tsv"), "Salmon gene counts"),
  link(file.path("outputs", "counts", "raw_counts", "salmon", "counts_from_SALMON.transcripts.tsv"), "Salmon transcript counts"),
  link(file.path("outputs", "counts", "normalized", "salmon", "TPM_counts_from_SALMON.genes.tsv"), "Salmon gene TPM"),
  link(file.path("outputs", "counts", "normalized", "salmon", "TPM_counts_from_SALMON.transcripts.tsv"), "Salmon transcript TPM"),
  vapply(collated, function(p) link(p, paste0("Collated results: ", basename(p))), character(1)),
  link(file.path("outputs", "differential_expression", "de_summary.tsv"), "Summary of all differential expression reports"),
  link(src_path("multiqc"), "MultiQC report"),
  link(src_path("annotation_stats"), "Annotation check statistics"),
  link(file.path("outputs", "reference", "annotations.tgz"), "Archive of the annotation files"),
  link(src_path("validation_report"), "Validation report")
)
bam_note <- paste0("Sorted, indexed BAM files are in <code>outputs/alignments/</code> and coverage tracks in <code>outputs/coverage/", aligner, "/</code>.")

html <- c(
  "<!doctype html>", "<html>", "<head>", "<meta charset=\"utf-8\">", paste0("<title>", REPORT_TITLE, "</title>"),
  paste0("<style>", style, "</style>"), "</head>", "<body>",
  paste0("<h1>", REPORT_TITLE, "</h1>"),
  "<nav><a href=\"#summary\">Summary</a><a href=\"#setup\">Setup</a><a href=\"#qc\">Read and alignment QC</a><a href=\"#expression\">Expression</a><a href=\"#de\">Differential expression</a><a href=\"#files\">Files</a></nav>",
  "<h2 id=\"summary\">Summary</h2>",
  "<div class=\"cards\">",
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "samples")), "</div>samples</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(input_sum, "contrasts")), "</div>analyses</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", n_reports, "</div>differential expression reports</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(aligner_label), "</div>aligner</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", esc(get_kv(strand_call, "strandedness")), "</div>strandedness</div>"),
  paste0("<div class=\"card\"><div class=\"value\">", length(notes), "</div>notes</div>"),
  "</div>",
  "<h3>Notes</h3>", notes_block,
  "<h2 id=\"setup\">Setup</h2>", html_table(settings_tbl),
  "<h3>Samples</h3>", html_table(sample_view),
  "<h2 id=\"qc\">Read and alignment QC</h2>",
  paste0("<p>The full quality-control summary is in the ", link(src_path("multiqc"), "MultiQC report"),
         ". Shaded cells fall below the thresholds stated under each table.</p>"),
  "<h3>Trimming and filtering (fastp)</h3>", html_table(fastp_view, fastp_flags),
  paste0("<p class=\"small\">Reads are counted as pairs for paired-end samples. Shaded: fewer than ", HIGHLIGHT_RETENTION_PERCENT, "% of reads retained.</p>"),
  "<h3>Alignment</h3>", html_table(align_view, align_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_MAPPED_PERCENT, "% of reads mapped. ", bam_note, "</p>"),
  "<h3>Library strandedness</h3>", html_table(strand_view),
  "<p class=\"small\">The forward fraction is the share of informative reads on the strand of their gene; about 0.5 means an unstranded library.</p>",
  "<h3>Gene counting</h3>", html_table(count_view, count_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_ASSIGNED_PERCENT, "% of mapped alignments assigned to genes. secondary_alignments_percent is the share of alignments that belong to multi-mapping reads; as in PiGx, they are counted.</p>"),
  "<h3>Salmon</h3>", html_table(salmon_view, salmon_flags),
  paste0("<p class=\"small\">Shaded: fewer than ", HIGHLIGHT_SALMON_PERCENT, "% of reads mapped.</p>"),
  "<h2 id=\"expression\">Expression</h2>",
  "<h3>Size factors (DESeq2, gene counts)</h3>", html_table(size_view),
  "<h3>Coverage tracks</h3>", html_table(coverage_view, raw_cols = c("all_reads", "forward", "reverse")),
  "<p class=\"small\">Raw per-base depth from megadepth. The forward and reverse tracks follow the detected strandedness; for an unspecific library they show the alignment strand.</p>",
  "<h2 id=\"de\">Differential expression</h2>",
  paste0("<p>Each report holds the DESeq2 results, diagnostic plots and GO term enrichment of one analysis. ",
         total_sig, " significant results in total (adjusted p-value below 0.05, summed over all reports).</p>"),
  html_table(de_view, raw_cols = c("report", "results")),
  "<h2 id=\"files\">Files</h2>",
  paste0("<ul>", paste0("<li>", files_list, "</li>", collapse = ""), "</ul>"),
  paste0("<p>", bam_note, "</p>"),
  "</body>", "</html>"
)
writeLines(html, REPORT_FILE)
outputs_written <- c(outputs_written, REPORT_FILE)

counts[["Samples"]] <- nrow(samples)
counts[["Analyses"]] <- get_kv(input_sum, "contrasts")
counts[["Reports linked"]] <- n_reports
counts[["Notes flagged"]] <- length(notes)
counts[["Report size (MB)"]] <- round(file.size(REPORT_FILE) / 1024^2, 2)

finish("PASS")