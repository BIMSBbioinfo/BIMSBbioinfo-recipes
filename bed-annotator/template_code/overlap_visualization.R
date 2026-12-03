#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME       <- "Overlap Visualization"
SUMMARY_FILE    <- file.path("outputs", "annotation_results", "summary_by_file.tsv")
SOURCE_FILE     <- file.path("data", "processed", "annotation_source.tsv")
OUT_DIR         <- file.path("outputs", "overlap_plots")
PNG_FILE        <- file.path(OUT_DIR, "overlap_percentages.png")
PDF_FILE        <- file.path(OUT_DIR, "overlap_percentages.pdf")
CSV_FILE        <- file.path(OUT_DIR, "overlap_percentages.csv")
REQUIRED_COLUMNS <- c("file", "category", "percent")
CATEGORY_LEVELS <- c("TSS", "exon", "intron", "other")
CATEGORY_COLORS <- c(TSS = "#d95f02", exon = "#1b9e77", intron = "#7570b3", other = "#666666")
Y_BREAKS        <- c(0, 25, 50, 75, 100)
Y_LIMIT_MAX     <- 108
BAR_WIDTH       <- 0.7
LABEL_SIZE      <- 3.5
BASE_FONT_SIZE  <- 12
PLOT_WIDTH      <- 6
PLOT_HEIGHT     <- 4.5
PLOT_DPI        <- 300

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
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so stale figures are never mistaken for current ones.
unlink(list.files(OUT_DIR, full.names = TRUE))

if (!file.exists(SOURCE_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SOURCE_FILE, ". Run the Prepare Annotation node first."))
  finish("FAIL")
}
source_tbl <- tryCatch(
  utils::read.delim(SOURCE_FILE, stringsAsFactors = FALSE, quote = "", comment.char = "",
                    na.strings = character(0)),
  error = function(e) NULL
)
if (is.null(source_tbl) || !all(c("field", "value") %in% colnames(source_tbl))) {
  log_errors <- c(log_errors, paste0(SOURCE_FILE, " could not be read or has an unexpected layout."))
  finish("FAIL")
}
get_source <- function(key) {
  v <- source_tbl$value[source_tbl$field == key]
  if (length(v) == 1 && nzchar(v)) v else NA_character_
}
assembly_label    <- get_source("assembly_label")
annotation_detail <- get_source("source_detail")
if (is.na(assembly_label)) {
  log_errors <- c(log_errors, paste0("No assembly label recorded in ", SOURCE_FILE, ". Re-run Prepare Annotation."))
  finish("FAIL")
}
if (is.na(annotation_detail)) annotation_detail <- "not recorded"

if (!file.exists(SUMMARY_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SUMMARY_FILE, ". Run the Transcript Overlap node first."))
  finish("FAIL")
}
summary_df <- tryCatch(
  utils::read.delim(SUMMARY_FILE, stringsAsFactors = FALSE, quote = "", comment.char = "",
                    na.strings = character(0)),
  error = function(e) NULL
)
if (is.null(summary_df) || nrow(summary_df) == 0) {
  log_errors <- c(log_errors, paste0(SUMMARY_FILE, " could not be read or is empty."))
  finish("FAIL")
}
missing_cols <- setdiff(REQUIRED_COLUMNS, colnames(summary_df))
if (length(missing_cols) > 0) {
  log_errors <- c(log_errors, paste0("Missing required columns in ", SUMMARY_FILE, ": ",
                                     paste(sort(missing_cols), collapse = ", ")))
  finish("FAIL")
}

summary_df$percent <- suppressWarnings(as.numeric(summary_df$percent))
if (any(is.na(summary_df$percent))) {
  log_errors <- c(log_errors, "Non-numeric values found in the 'percent' column of the summary table.")
  finish("FAIL")
}

src_files <- unique(summary_df$file)
if (length(src_files) != 1) {
  log_errors <- c(log_errors, paste0("Expected a summary for exactly one input file; found ", length(src_files), "."))
  finish("FAIL")
}

unknown_cats <- setdiff(unique(summary_df$category), CATEGORY_LEVELS)
if (length(unknown_cats) > 0) {
  log_warnings <- c(log_warnings, paste0("Categories not in the expected set were ignored: ",
                                         paste(unknown_cats, collapse = ", ")))
}

# Categories missing from the summary are plotted as 0, as in the original.
plot_df <- data.frame(
  category = factor(CATEGORY_LEVELS, levels = CATEGORY_LEVELS),
  percent = vapply(CATEGORY_LEVELS, function(cat) sum(summary_df$percent[summary_df$category == cat]), numeric(1)),
  stringsAsFactors = FALSE
)
total_intervals <- if ("total_intervals" %in% colnames(summary_df)) unique(summary_df$total_intervals)[1] else NA

wide <- data.frame(file = src_files, stringsAsFactors = FALSE)
for (cat in CATEGORY_LEVELS) wide[[cat]] <- plot_df$percent[plot_df$category == cat]
write.csv(wide, CSV_FILE, row.names = FALSE)
outputs_written <- c(outputs_written, CSV_FILE)

caption_text <- paste0(
  "Annotation: ", annotation_detail, " | Source: ", src_files,
  if (!is.na(total_intervals)) paste0(" | ", total_intervals, " intervals annotated") else "",
  "\nEach interval is counted once (priority: TSS > exon > intron > other)"
)

p <- ggplot(plot_df, aes(x = category, y = percent, fill = category)) +
  geom_col(width = BAR_WIDTH) +
  geom_text(aes(label = sprintf("%.2f%%", percent)), vjust = -0.4, size = LABEL_SIZE) +
  scale_fill_manual(values = CATEGORY_COLORS, guide = "none") +
  scale_y_continuous(breaks = Y_BREAKS) +
  coord_cartesian(ylim = c(0, Y_LIMIT_MAX)) +
  labs(title = paste0("BED annotation overlap (", assembly_label, ")"),
       subtitle = "Percent of intervals assigned to TSS, exon, intron, or other",
       x = NULL, y = "Percent of intervals", caption = caption_text) +
  theme_minimal(base_size = BASE_FONT_SIZE)

save_error <- tryCatch({
  ggsave(PNG_FILE, p, width = PLOT_WIDTH, height = PLOT_HEIGHT, dpi = PLOT_DPI)
  outputs_written <- c(outputs_written, PNG_FILE)
  ggsave(PDF_FILE, p, width = PLOT_WIDTH, height = PLOT_HEIGHT)
  outputs_written <- c(outputs_written, PDF_FILE)
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(save_error)) {
  log_errors <- c(log_errors, paste0("Could not save the figure: ", save_error))
  finish("FAIL")
}

counts[["Assembly label"]]    <- assembly_label
counts[["Annotation source"]] <- annotation_detail
counts[["Source file"]]       <- src_files
for (i in seq_len(nrow(plot_df))) {
  counts[[paste0("Category ", plot_df$category[i])]] <- paste0(plot_df$percent[i], "%")
}

finish("PASS")