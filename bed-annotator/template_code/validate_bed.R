#!/usr/bin/env Rscript

suppressWarnings(suppressPackageStartupMessages(library(jsonlite)))

# Internal defaults (not exposed in the Data Input node)
NODE_NAME      <- "Validate BED"
INPUT_JSON     <- "input.json"
REPORT_DIR     <- file.path("outputs", "validation_reports")
REPORT_FILE    <- file.path(REPORT_DIR, "validation_report.csv")
PROCESSED_DIR  <- file.path("data", "processed")
VALIDATED_FILE <- file.path(PROCESSED_DIR, "validated_intervals.tsv")
SKIP_LINE_PREFIXES <- c("track", "browser", "#")
INTEGER_PATTERN    <- "^-?[0-9]+$"
MAX_ISSUES_PRINTED <- 3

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
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
unlink(list.files(REPORT_DIR, full.names = TRUE))
unlink(VALIDATED_FILE)

inputs <- tryCatch(jsonlite::fromJSON(INPUT_JSON), error = function(e) NULL)
if (is.null(inputs)) {
  log_errors <- c(log_errors, "Could not read input.json from the working directory.")
  finish("FAIL")
}

if (!("BED_FILE" %in% names(inputs))) {
  log_errors <- c(log_errors, paste0("Variable BED_FILE not found in input.json. Variables present: ",
                                     paste(names(inputs), collapse = ", ")))
  finish("FAIL")
}
bed_file <- trimws(as.character(unlist(inputs[["BED_FILE"]])))
bed_file <- bed_file[!is.na(bed_file) & nzchar(bed_file)]
if (length(bed_file) == 0) {
  log_errors <- c(log_errors, "BED_FILE is empty. Enter the filename of the BED file located in the recipe root.")
  finish("FAIL")
}
if (length(bed_file) > 1) {
  log_errors <- c(log_errors, paste0("BED_FILE must contain exactly one filename; found ",
                                     length(bed_file), ": ", paste(bed_file, collapse = " | ")))
  finish("FAIL")
}

make_issues <- function(row, severity, issue) {
  data.frame(row = row, severity = severity, issue = issue, stringsAsFactors = FALSE)
}

validate_bed_file <- function(path) {
  empty_valid <- data.frame(line = integer(0), chrom = character(0),
                            start = numeric(0), end = numeric(0),
                            stringsAsFactors = FALSE)
  early <- function(msg) {
    list(issues = make_issues(NA_integer_, "ERROR", msg), valid = empty_valid,
         n_lines = 0L, n_records = 0L)
  }

  if (!file.exists(path)) return(early(paste0("BED file not found in the working directory: ", path)))

  lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) e)
  if (inherits(lines, "error")) return(early(paste0("BED read failed: ", conditionMessage(lines))))
  if (length(lines) == 0) return(early("BED file contains no intervals"))

  lines   <- iconv(lines, from = "UTF-8", to = "UTF-8", sub = "byte")
  trimmed <- trimws(lines)
  is_skip <- !nzchar(trimmed)
  for (p in SKIP_LINE_PREFIXES) is_skip <- is_skip | startsWith(trimmed, p)

  rec_idx <- which(!is_skip)
  if (length(rec_idx) == 0) return(early("BED file contains no intervals"))

  recs  <- trimmed[rec_idx]
  parts <- strsplit(recs, "\t", fixed = TRUE)
  few   <- lengths(parts) < 3
  if (any(few)) parts[few] <- strsplit(recs[few], "[[:space:]]+")

  issues <- list()
  has3   <- lengths(parts) >= 3
  if (any(!has3)) {
    issues[[length(issues) + 1]] <- make_issues(rec_idx[!has3], "ERROR", "Fewer than 3 BED columns")
  }

  idx     <- rec_idx[has3]
  p3      <- parts[has3]
  chrom   <- trimws(vapply(p3, function(x) x[1], character(1)))
  start_s <- trimws(vapply(p3, function(x) x[2], character(1)))
  end_s   <- trimws(vapply(p3, function(x) x[3], character(1)))

  coord_ok <- grepl(INTEGER_PATTERN, start_s) & grepl(INTEGER_PATTERN, end_s)
  start_n  <- suppressWarnings(as.numeric(start_s))
  end_n    <- suppressWarnings(as.numeric(end_s))

  miss_chr <- !nzchar(chrom)
  negative <- coord_ok & start_n < 0
  inverted <- coord_ok & start_n >= end_n

  add <- function(mask, severity, text) {
    if (any(mask)) {
      msg <- if (length(text) == 1) text else text[mask]
      issues[[length(issues) + 1]] <<- make_issues(idx[mask], severity, msg)
    }
  }
  add(miss_chr,  "ERROR",   "Missing chromosome")
  add(!coord_ok, "ERROR",   "Missing or invalid start/end coordinate")
  add(negative,  "ERROR",   "Negative start coordinate")
  add(inverted,  "ERROR",   "Start >= End")

  ok    <- !miss_chr & coord_ok & !negative & !inverted
  valid <- data.frame(line = idx[ok], chrom = chrom[ok],
                      start = start_n[ok], end = end_n[ok],
                      stringsAsFactors = FALSE)

  all_issues <- if (length(issues) > 0) do.call(rbind, issues) else make_issues(integer(0), character(0), character(0))
  all_issues <- all_issues[order(all_issues$row, na.last = TRUE), , drop = FALSE]

  list(issues = all_issues, valid = valid,
       n_lines = length(lines), n_records = length(rec_idx))
}

res      <- validate_bed_file(bed_file)
iss      <- res$issues
n_valid  <- nrow(res$valid)
n_drop   <- res$n_records - n_valid

report <- if (nrow(iss) == 0) {
  data.frame(row = "", severity = "", issue = "No issues found", stringsAsFactors = FALSE)
} else {
  data.frame(row = ifelse(is.na(iss$row), "NA", as.character(iss$row)),
             severity = iss$severity, issue = iss$issue, stringsAsFactors = FALSE)
}
write.csv(report, REPORT_FILE, row.names = FALSE)
outputs_written <- c(outputs_written, REPORT_FILE)

counts[["Input file"]]        <- bed_file
counts[["Intervals read"]]    <- res$n_records
counts[["Intervals valid"]]   <- n_valid
counts[["Intervals dropped"]] <- n_drop

status <- "PASS"
if (n_valid == 0) {
  status <- "FAIL"
  examples <- unique(head(iss$issue[iss$severity == "ERROR"], MAX_ISSUES_PRINTED))
  log_errors <- c(log_errors, paste0("No valid intervals found in ", bed_file, ". ",
                                     paste(examples, collapse = "; ")))
} else {
  if (n_drop > 0) {
    log_warnings <- c(log_warnings, paste0(n_drop, " of ", res$n_records,
                                           " intervals dropped (see ", REPORT_FILE, ")"))
  }
  validated <- cbind(file = bed_file, res$valid, stringsAsFactors = FALSE)
  validated$start <- formatC(validated$start, format = "f", digits = 0)
  validated$end   <- formatC(validated$end,   format = "f", digits = 0)
  write.table(validated, VALIDATED_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  outputs_written <- c(outputs_written, VALIDATED_FILE)
}

finish(status)