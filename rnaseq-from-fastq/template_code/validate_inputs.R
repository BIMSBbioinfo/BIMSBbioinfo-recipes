#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Validate Inputs"
INPUT_JSON        <- "input.json"
PROCESSED_DIR     <- file.path("data", "processed")
REPORT_DIR        <- file.path("outputs", "validation")
SAMPLE_TABLE_FILE <- file.path(PROCESSED_DIR, "sample_table.tsv")
CONTRASTS_FILE    <- file.path(PROCESSED_DIR, "contrasts.tsv")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
REPORT_FILE       <- file.path(REPORT_DIR, "validation_report.csv")
SUMMARY_FILE      <- file.path(REPORT_DIR, "input_summary.tsv")
SUPPORTED_ALIGNERS        <- c("hisat2", "star")
SAMPLE_REQUIRED_COLUMNS   <- c("name", "reads", "sample_type")
SAMPLE_RESERVED_COLUMNS   <- c("name", "reads", "reads2", "sample_type")
CONTRAST_REQUIRED_COLUMNS <- c("contrast_name", "case", "control")
SAFE_NAME_PATTERN      <- "^[A-Za-z0-9_.-]+$"
COVARIATE_NAME_PATTERN <- "^[A-Za-z][A-Za-z0-9_.]*$"
ASSEMBLY_PATTERN       <- "^[A-Za-z][A-Za-z0-9_.-]*$"
MAX_ISSUES_PER_TYPE  <- 50
MAX_MESSAGES_PRINTED <- 5

log_warnings    <- character(0)
log_errors      <- character(0)
outputs_written <- character(0)
counts          <- list()
totals          <- list()

finish <- function(status) {
  n_warn <- if (!is.null(totals$warnings)) totals$warnings else length(log_warnings)
  n_err  <- if (!is.null(totals$errors)) totals$errors else length(log_errors)
  cat(NODE_NAME, " node complete.\n", sep = "")
  cat("Status: ", status, "\n", sep = "")
  for (nm in names(counts)) cat(nm, ": ", counts[[nm]], "\n", sep = "")
  cat("Warnings: ", n_warn, "\n", sep = "")
  for (w in log_warnings) cat("  [warning] ", w, "\n", sep = "")
  cat("Errors: ", n_err, "\n", sep = "")
  for (e in log_errors) cat("  [error] ", e, "\n", sep = "")
  cat("Outputs written: ", length(outputs_written), "\n", sep = "")
  for (o in outputs_written) cat("  [output] ", o, "\n", sep = "")
  if (status != "PASS") quit(save = "no", status = 1)
}

dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
unlink(list.files(REPORT_DIR, full.names = TRUE))
unlink(c(SAMPLE_TABLE_FILE, CONTRASTS_FILE, SETTINGS_FILE))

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

inputs <- tryCatch(jsonlite::fromJSON(INPUT_JSON), error = function(e) NULL)
if (is.null(inputs)) {
  log_errors <- c(log_errors, "Could not read input.json from the working directory.")
  finish("FAIL")
}

issues <- list()
add_issue <- function(severity, item, message) {
  issues[[length(issues) + 1]] <<- data.frame(severity = severity, item = item,
                                               message = message, stringsAsFactors = FALSE)
}
# Adds one issue per row (capped per call), e.g. for sample sheet rows.
add_row_issues <- function(rows, severity, source, message) {
  if (length(rows) == 0) return(invisible(NULL))
  msgs  <- if (length(message) == 1) rep(message, length(rows)) else message
  shown <- seq_len(min(length(rows), MAX_ISSUES_PER_TYPE))
  for (k in shown) add_issue(severity, paste0(source, " ", rows[k]), msgs[k])
  if (length(rows) > length(shown)) {
    add_issue(severity, source, paste0(msgs[1], " (", length(rows) - length(shown), " more not listed)"))
  }
  invisible(NULL)
}

get_value <- function(key) {
  v <- trimws(as.character(unlist(inputs[[key]])))
  v[!is.na(v) & nzchar(v)]
}

# Returns the filename for a file-type input, or NULL after recording the problem.
check_file_input <- function(key, allow_gz = TRUE) {
  v <- get_value(key)
  if (length(v) == 0) {
    add_issue("ERROR", key, "No value provided. Enter the filename of the file in the recipe root.")
    return(NULL)
  }
  if (length(v) > 1) {
    add_issue("ERROR", key, paste0("Exactly one file is expected; found ", length(v), "."))
    return(NULL)
  }
  if (!file.exists(v)) {
    add_issue("ERROR", key, paste0("File not found in the working directory: ", v))
    return(NULL)
  }
  if (dir.exists(v)) {
    add_issue("ERROR", key, paste0("Expected a file but found a directory: ", v))
    return(NULL)
  }
  if (!allow_gz && grepl("\\.gz$", v, ignore.case = TRUE)) {
    add_issue("ERROR", key, paste0("Compressed (.gz) files are not supported for this input; decompress it first: ", v))
    return(NULL)
  }
  v
}

exists_file <- function(p) nzchar(p) & file.exists(p) & !dir.exists(p)

read_table <- function(path, sep, quote) {
  tryCatch({
    df <- utils::read.table(path, header = TRUE, sep = sep, quote = quote, comment.char = "",
                            colClasses = "character", na.strings = character(0),
                            check.names = FALSE, stringsAsFactors = FALSE, fill = TRUE,
                            blank.lines.skip = TRUE, fileEncoding = "UTF-8-BOM")
    colnames(df) <- trimws(colnames(df))
    df[] <- lapply(df, trimws)
    df
  }, error = function(e) e)
}

sample_sheet_path <- check_file_input("SAMPLE_SHEET")
contrasts_path    <- check_file_input("CONTRASTS")

aligner_value <- tolower(get_value("ALIGNER"))
aligner <- NA_character_
if (length(aligner_value) != 1) {
  add_issue("ERROR", "ALIGNER", paste0("Exactly one aligner is expected (", paste(SUPPORTED_ALIGNERS, collapse = " or "), ")."))
} else if (!(aligner_value %in% SUPPORTED_ALIGNERS)) {
  add_issue("ERROR", "ALIGNER", paste0("Unsupported aligner '", aligner_value, "'. Use ", paste(SUPPORTED_ALIGNERS, collapse = " or "), "."))
} else {
  aligner <- aligner_value
}

# Reference genome request
# Either GENOME_FASTA and GTF together (custom reference), or a UCSC assembly name
# (download). The files themselves are checked by the Prepare Reference node.
fasta_given    <- length(get_value("GENOME_FASTA")) > 0
gtf_given      <- length(get_value("GTF")) > 0
assembly_value <- get_value("GENOME_ASSEMBLY")
reference_mode <- NA_character_
genome_assembly <- ""
genome_fasta_path <- ""
gtf_path <- ""
if (fasta_given != gtf_given) {
  add_issue("ERROR", if (fasta_given) "GTF" else "GENOME_FASTA",
            "GENOME_FASTA and GTF must be provided together, because the annotation has to match the genome. Provide both or neither.")
} else if (fasta_given && gtf_given) {
  fasta_check <- check_file_input("GENOME_FASTA", allow_gz = FALSE)
  gtf_check   <- check_file_input("GTF", allow_gz = FALSE)
  if (!is.null(fasta_check) && !is.null(gtf_check)) {
    reference_mode    <- "custom"
    genome_fasta_path <- fasta_check
    gtf_path          <- gtf_check
  }
  if (length(assembly_value) > 0) {
    add_issue("WARNING", "GENOME_ASSEMBLY", "Ignored because GENOME_FASTA and GTF are provided.")
  }
} else if (length(assembly_value) == 0) {
  add_issue("ERROR", "GENOME_ASSEMBLY", "Provide a UCSC assembly name (for example hg38, mm10 or dm6), or both GENOME_FASTA and GTF.")
} else if (length(assembly_value) > 1) {
  add_issue("ERROR", "GENOME_ASSEMBLY", paste0("Exactly one assembly name is expected; found ", length(assembly_value), "."))
} else if (!grepl(ASSEMBLY_PATTERN, assembly_value)) {
  add_issue("ERROR", "GENOME_ASSEMBLY", paste0("Not a valid assembly name (letters, digits, '_', '.', '-'; starting with a letter): ", assembly_value))
} else {
  reference_mode  <- "download"
  genome_assembly <- assembly_value
}

# Sample sheet
ss <- NULL
cov_cols <- character(0)
if (!is.null(sample_sheet_path)) {
  ss_read <- read_table(sample_sheet_path, ",", "\"")
  if (inherits(ss_read, "error")) {
    add_issue("ERROR", "SAMPLE_SHEET", paste0("Could not parse the sample sheet: ", conditionMessage(ss_read)))
  } else {
    missing_cols <- setdiff(SAMPLE_REQUIRED_COLUMNS, colnames(ss_read))
    dup_cols     <- unique(colnames(ss_read)[duplicated(colnames(ss_read))])
    if (length(missing_cols) > 0) {
      add_issue("ERROR", "SAMPLE_SHEET", paste0("Missing required column(s): ", paste(missing_cols, collapse = ", ")))
    } else if (length(dup_cols) > 0) {
      add_issue("ERROR", "SAMPLE_SHEET", paste0("Duplicated column name(s): ", paste(dup_cols, collapse = ", ")))
    } else if (nrow(ss_read) == 0) {
      add_issue("ERROR", "SAMPLE_SHEET", "The sample sheet contains no samples.")
    } else {
      ss <- ss_read
    }
  }
}

if (!is.null(ss)) {
  n        <- nrow(ss)
  file_row <- seq_len(n) + 1L
  name     <- ss$name
  reads    <- ss$reads
  reads2   <- if ("reads2" %in% colnames(ss)) ss$reads2 else rep("", n)

  add_row_issues(file_row[!nzchar(name)], "ERROR", "SAMPLE_SHEET row", "Missing sample name")
  named <- nzchar(name)
  dup   <- named & (duplicated(name) | duplicated(name, fromLast = TRUE))
  add_row_issues(file_row[dup], "ERROR", "SAMPLE_SHEET row", paste0("Duplicate sample name: ", name[dup]))
  bad_chars <- named & !grepl(SAFE_NAME_PATTERN, name)
  add_row_issues(file_row[bad_chars], "ERROR", "SAMPLE_SHEET row",
                 paste0("Sample name has unsupported characters (use letters, digits, '_', '.', '-'): ", name[bad_chars]))

  add_row_issues(file_row[!nzchar(reads)], "ERROR", "SAMPLE_SHEET row", "Missing reads file")
  r1_missing <- nzchar(reads) & !exists_file(reads)
  add_row_issues(file_row[r1_missing], "ERROR", "SAMPLE_SHEET row", paste0("Reads file not found: ", reads[r1_missing]))
  r2_missing <- nzchar(reads2) & !exists_file(reads2)
  add_row_issues(file_row[r2_missing], "ERROR", "SAMPLE_SHEET row", paste0("Second reads file not found: ", reads2[r2_missing]))
  same_file <- nzchar(reads2) & reads == reads2
  add_row_issues(file_row[same_file], "ERROR", "SAMPLE_SHEET row", "reads and reads2 point to the same file")
  add_row_issues(file_row[!nzchar(ss$sample_type)], "ERROR", "SAMPLE_SHEET row", "Missing sample_type")
  n_paired_sheet <- sum(nzchar(reads2))
  if (n_paired_sheet > 0 && n_paired_sheet < n) {
    add_issue("WARNING", "SAMPLE_SHEET", paste0("Mixed library layout: ", n_paired_sheet, " paired-end and ",
                                                n - n_paired_sheet, " single-end samples."))
  }

  # A mate file next to a reads file whose reads2 is empty usually means a paired-end sample was listed as single-end.
  find_mate <- function(path) {
    base <- basename(path)
    candidates <- unique(c(sub("_R1", "_R2", base, fixed = TRUE),
                           sub(".R1.", ".R2.", base, fixed = TRUE),
                           sub("_1\\.(fastq|fq)", "_2.\\1", base)))
    candidates <- candidates[candidates != base]
    hit <- candidates[file.exists(file.path(dirname(path), candidates))]
    if (length(hit) > 0) hit[1] else ""
  }
  no_mate_listed <- nzchar(reads) & !nzchar(reads2)
  mates <- rep("", n)
  mates[no_mate_listed] <- vapply(reads[no_mate_listed], find_mate, character(1))
  has_mate <- nzchar(mates)
  add_row_issues(file_row[has_mate], "WARNING", "SAMPLE_SHEET row",
                 paste0("reads2 is empty, but a matching mate file exists next to the reads file: ", mates[has_mate],
                        ". If this sample is paired-end, enter it in reads2."))

  cov_cols <- setdiff(colnames(ss), SAMPLE_RESERVED_COLUMNS)
  cov_cols <- cov_cols[nzchar(cov_cols)]
}

# Contrasts
contrasts_out <- NULL
if (!is.null(contrasts_path)) {
  ct <- read_table(contrasts_path, "\t", "")
  if (inherits(ct, "error")) {
    add_issue("ERROR", "CONTRASTS", paste0("Could not parse the contrast table: ", conditionMessage(ct)))
  } else {
    ct_missing <- setdiff(CONTRAST_REQUIRED_COLUMNS, colnames(ct))
    if (length(ct_missing) > 0) {
      add_issue("ERROR", "CONTRASTS", paste0("Missing required column(s): ", paste(ct_missing, collapse = ", ")))
    } else if (nrow(ct) == 0) {
      add_issue("ERROR", "CONTRASTS", "The contrast table contains no rows.")
    } else if (!is.null(ss)) {
      m        <- nrow(ct)
      ct_row   <- seq_len(m) + 1L
      cname    <- ct$contrast_name
      case     <- ct$case
      control  <- ct$control
      cov_text <- if ("covariates" %in% colnames(ct)) ct$covariates else rep("", m)
      groups   <- unique(ss$sample_type)

      add_row_issues(ct_row[!nzchar(cname)], "ERROR", "CONTRASTS row", "Missing contrast_name")
      cdup <- nzchar(cname) & (duplicated(cname) | duplicated(cname, fromLast = TRUE))
      add_row_issues(ct_row[cdup], "ERROR", "CONTRASTS row", paste0("Duplicate contrast_name: ", cname[cdup]))
      cbad <- nzchar(cname) & !grepl(SAFE_NAME_PATTERN, cname)
      add_row_issues(ct_row[cbad], "ERROR", "CONTRASTS row",
                     paste0("contrast_name has unsupported characters (use letters, digits, '_', '.', '-'): ", cname[cbad]))
      add_row_issues(ct_row[!nzchar(case)], "ERROR", "CONTRASTS row", "Missing case")
      add_row_issues(ct_row[!nzchar(control)], "ERROR", "CONTRASTS row", "Missing control")
      case_bad <- nzchar(case) & !(case %in% groups)
      add_row_issues(ct_row[case_bad], "ERROR", "CONTRASTS row",
                     paste0("case '", case[case_bad], "' is not a sample_type value in the sample sheet"))
      ctrl_bad <- nzchar(control) & !(control %in% groups)
      add_row_issues(ct_row[ctrl_bad], "ERROR", "CONTRASTS row",
                     paste0("control '", control[ctrl_bad], "' is not a sample_type value in the sample sheet"))
      same <- nzchar(case) & case == control
      add_row_issues(ct_row[same], "ERROR", "CONTRASTS row", "case and control are the same group")

      design <- character(m)
      covs_joined <- character(m)
      for (i in seq_len(m)) {
        covs <- trimws(unlist(strsplit(cov_text[i], ",", fixed = TRUE)))
        covs <- covs[nzchar(covs)]
        covs_joined[i] <- paste(covs, collapse = ",")
        item <- paste0("CONTRASTS row ", ct_row[i])

        unknown  <- setdiff(covs, cov_cols)
        reserved <- intersect(covs, SAMPLE_RESERVED_COLUMNS)
        if (length(reserved) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) cannot be reserved sample sheet columns: ", paste(reserved, collapse = ", ")))
        }
        unknown <- setdiff(unknown, reserved)
        if (length(unknown) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) not found as sample sheet columns: ", paste(unknown, collapse = ", ")))
        }
        bad_names <- covs[!grepl(COVARIATE_NAME_PATTERN, covs)]
        if (length(bad_names) > 0) {
          add_issue("ERROR", item, paste0("Covariate column name(s) must start with a letter and contain only letters, digits, '_' or '.': ",
                                          paste(bad_names, collapse = ", ")))
        }
        if (anyDuplicated(covs) > 0) add_issue("ERROR", item, "A covariate is listed more than once.")

        usable <- covs[covs %in% cov_cols & grepl(COVARIATE_NAME_PATTERN, covs)]
        usable <- unique(usable)
        empties <- usable[vapply(usable, function(v) any(!nzchar(ss[[v]])), logical(1))]
        if (length(empties) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) with empty values in the sample sheet: ", paste(empties, collapse = ", ")))
        }
        single  <- usable[vapply(usable, function(v) length(unique(ss[[v]])) < 2, logical(1))]
        if (length(single) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) with only one distinct value: ", paste(single, collapse = ", ")))
        }

        design[i] <- paste("~", paste(c(covs, "sample_type"), collapse = " + "))

        design_ready <- length(covs) == length(usable) && length(empties) == 0 && length(single) == 0 &&
          length(unique(ss$sample_type)) >= 2
        if (design_ready) {
          df <- ss[, c(usable, "sample_type"), drop = FALSE]
          df[] <- lapply(df, factor)
          X <- tryCatch(stats::model.matrix(stats::as.formula(design[i]), data = df), error = function(e) NULL)
          if (is.null(X)) {
            add_issue("ERROR", item, paste0("The design '", design[i], "' could not be built from the sample sheet."))
          } else {
            r <- qr(X)$rank
            if (r < ncol(X)) {
              add_issue("ERROR", item, paste0("The design '", design[i],
                        "' is not full rank: covariates are confounded with each other or with sample_type."))
            } else if (nrow(X) <= r) {
              add_issue("ERROR", item, paste0("The design '", design[i],
                        "' leaves no residual degrees of freedom: replicates are needed."))
            }
          }
        }

        if (nzchar(case[i]) && case[i] %in% groups && sum(ss$sample_type == case[i]) < 2) {
          add_issue("WARNING", item, paste0("Group '", case[i], "' has only one sample."))
        }
        if (nzchar(control[i]) && control[i] %in% groups && sum(ss$sample_type == control[i]) < 2) {
          add_issue("WARNING", item, paste0("Group '", control[i], "' has only one sample."))
        }
      }
      contrasts_out <- data.frame(contrast_name = cname, case = case, control = control,
                                  covariates = covs_joined, design_formula = design,
                                  stringsAsFactors = FALSE)
    }
  }
}

# Report and outputs
report <- if (length(issues) == 0) {
  data.frame(severity = "OK", item = "all", message = "No issues found", stringsAsFactors = FALSE)
} else {
  do.call(rbind, issues)
}
write.csv(report, REPORT_FILE, row.names = FALSE)
outputs_written <- c(outputs_written, REPORT_FILE)

err_rows  <- report[report$severity == "ERROR", , drop = FALSE]
warn_rows <- report[report$severity == "WARNING", , drop = FALSE]
totals$errors   <- nrow(err_rows)
totals$warnings <- nrow(warn_rows)

format_rows <- function(rows) {
  if (nrow(rows) == 0) return(character(0))
  shown <- seq_len(min(nrow(rows), MAX_MESSAGES_PRINTED))
  out <- paste0(rows$item[shown], ": ", rows$message[shown])
  if (nrow(rows) > length(shown)) {
    out <- c(out, paste0("(+", nrow(rows) - length(shown), " more, see ", REPORT_FILE, ")"))
  }
  out
}
log_errors   <- format_rows(err_rows)
log_warnings <- format_rows(warn_rows)

counts[["Aligner"]] <- if (is.na(aligner)) "not set" else aligner
counts[["Reference"]] <- if (is.na(reference_mode)) "not set" else if (reference_mode == "download") {
  paste0("download (UCSC ", genome_assembly, ")")
} else {
  paste0("custom files (", genome_fasta_path, ", ", gtf_path, ")")
}
if (!is.null(ss)) {
  paired <- sum(nzchar(if ("reads2" %in% colnames(ss)) ss$reads2 else rep("", nrow(ss))))
  counts[["Samples"]]      <- nrow(ss)
  counts[["Paired-end / single-end"]] <- paste0(paired, " / ", nrow(ss) - paired)
  counts[["Sample types"]] <- paste(unique(ss$sample_type), collapse = ", ")
  counts[["Covariate columns available"]] <- if (length(cov_cols) > 0) paste(cov_cols, collapse = ", ") else "none"
}
if (!is.null(contrasts_out)) counts[["Contrasts"]] <- nrow(contrasts_out)

if (nrow(err_rows) > 0) finish("FAIL")

sample_table <- data.frame(
  sample = ss$name, read1 = ss$reads,
  read2 = if ("reads2" %in% colnames(ss)) ss$reads2 else rep("", nrow(ss)),
  stringsAsFactors = FALSE
)
sample_table$paired_end  <- ifelse(nzchar(sample_table$read2), "yes", "no")
sample_table$sample_type <- ss$sample_type
if (length(cov_cols) > 0) sample_table <- cbind(sample_table, ss[, cov_cols, drop = FALSE])

run_settings <- data.frame(
  setting = c("aligner", "reference_mode", "genome_assembly", "genome_fasta", "gtf"),
  value   = c(aligner, reference_mode, genome_assembly, genome_fasta_path, gtf_path),
  stringsAsFactors = FALSE
)

write.table(sample_table, SAMPLE_TABLE_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(contrasts_out, CONTRASTS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(run_settings, SETTINGS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SAMPLE_TABLE_FILE, CONTRASTS_FILE, SETTINGS_FILE)

summary_tbl <- data.frame(
  metric = c("aligner", "reference_mode", "genome_assembly", "samples", "paired_end_samples",
             "single_end_samples", "sample_types", "contrasts", "warnings"),
  value  = c(aligner, reference_mode, genome_assembly, nrow(sample_table),
             sum(sample_table$paired_end == "yes"), sum(sample_table$paired_end == "no"),
             paste(unique(sample_table$sample_type), collapse = ","), nrow(contrasts_out), nrow(warn_rows)),
  stringsAsFactors = FALSE
)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

finish("PASS")