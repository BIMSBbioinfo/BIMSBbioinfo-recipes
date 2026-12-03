#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Validate Inputs"
INPUT_JSON        <- "input.json"
PROCESSED_DIR     <- file.path("data", "processed")
REPORT_DIR        <- file.path("outputs", "validation")
COUNTS_FILE       <- file.path(PROCESSED_DIR, "counts.tsv")
CONTRASTS_FILE    <- file.path(PROCESSED_DIR, "contrasts.tsv")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
COLDATA_FILE      <- file.path(PROCESSED_DIR, "colData.tsv")
REPORT_FILE       <- file.path(REPORT_DIR, "validation_report.csv")
SUMMARY_FILE      <- file.path(REPORT_DIR, "input_summary.tsv")
SAMPLE_REQUIRED_COLUMNS   <- c("name", "sample_type")
SAMPLE_RESERVED_COLUMNS   <- c("name", "reads", "reads2", "sample_type")
CONTRAST_REQUIRED_COLUMNS <- c("contrast_name", "case", "control")
SAFE_NAME_PATTERN      <- "^[A-Za-z0-9_.-]+$"
COVARIATE_NAME_PATTERN <- "^[A-Za-z][A-Za-z0-9_.]*$"
ORGANISM_PATTERN       <- "^[a-z][a-z0-9_]*$"
MIN_SAMPLES            <- 2
# Below this share of count-matrix identifiers found in the GTF, gene names are mostly missing.
MIN_GTF_MATCH_FRACTION <- 0.1
GTF_CHUNK_LINES        <- 200000L
MAX_ISSUES_PER_TYPE  <- 50
MAX_MESSAGES_PRINTED <- 5
options(scipen = 999)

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
unlink(c(COUNTS_FILE, CONTRASTS_FILE, SETTINGS_FILE, COLDATA_FILE))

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
  if (!allow_gz && grepl("\\.(gz|bz2|xz)$", v, ignore.case = TRUE)) {
    add_issue("ERROR", key, paste0("Compressed (.gz, .bz2 or .xz) files are not supported for this input; decompress it first: ", v))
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
    n_trimmed <- sum(vapply(df, function(x) sum(x != trimws(x)), numeric(1)))
    df[] <- lapply(df, trimws)
    attr(df, "n_trimmed") <- n_trimmed
    df
  }, error = function(e) e)
}

count_matrix_path <- check_file_input("COUNT_MATRIX")
sample_sheet_path <- check_file_input("SAMPLE_SHEET")
contrasts_path    <- check_file_input("CONTRASTS")

# Count matrix: genes in rows, samples in columns, tab- or comma-delimited. A header with one field fewer
# than the rows (the layout R writes with row names) is accepted, and so are quoted fields.
unquote <- function(x) gsub("^\"|\"$", "", trimws(x))
cm <- NULL
if (!is.null(count_matrix_path)) {
  first_line <- tryCatch(readLines(count_matrix_path, n = 1, warn = FALSE), error = function(e) character(0))
  sep <- if (length(first_line) == 0) NA_character_ else if (grepl("\t", first_line, fixed = TRUE)) "\t" else if (grepl(",", first_line, fixed = TRUE)) "," else NA_character_
  if (is.na(sep)) {
    add_issue("ERROR", "COUNT_MATRIX", "The file is empty, or its columns are separated by neither tabs nor commas.")
  } else {
    raw <- tryCatch(
      utils::read.table(count_matrix_path, header = FALSE, sep = sep, quote = "", comment.char = "",
                        colClasses = "character", na.strings = character(0), check.names = FALSE,
                        stringsAsFactors = FALSE, fill = TRUE, blank.lines.skip = TRUE, fileEncoding = "UTF-8-BOM"),
      error = function(e) e)
    if (inherits(raw, "error")) {
      add_issue("ERROR", "COUNT_MATRIX", paste0("Could not parse the count matrix: ", conditionMessage(raw)))
    } else if (nrow(raw) < 2 || ncol(raw) < 2) {
      add_issue("ERROR", "COUNT_MATRIX", "The count matrix needs a header line, at least one gene row, and a gene identifier column plus at least one sample column.")
    } else {
      header <- unquote(as.character(unlist(raw[1, ])))
      if (!nzchar(header[length(header)]) && all(nzchar(header[-length(header)]))) {
        header <- c("gene_id", header[-length(header)])
      }
      body <- raw[-1, , drop = FALSE]
      cm <- list(ids = unquote(body[[1]]), samples = header[-1], values = as.matrix(body[, -1, drop = FALSE]))
    }
  }
}

counts_numeric <- NULL
n_rounded <- 0
if (!is.null(cm)) {
  ids <- cm$ids
  smp <- cm$samples
  empty_ids <- which(!nzchar(ids))
  add_row_issues(empty_ids + 1L, "ERROR", "COUNT_MATRIX row", "Missing gene identifier")
  dup_ids <- unique(ids[nzchar(ids) & duplicated(ids)])
  if (length(dup_ids) > 0) {
    add_issue("ERROR", "COUNT_MATRIX", paste0(length(dup_ids), " gene identifier(s) occur more than once, for example: ",
                                              paste(head(dup_ids, 3), collapse = ", ")))
  }
  if (any(!nzchar(smp))) add_issue("ERROR", "COUNT_MATRIX", "The header has an empty sample name.")
  dup_smp <- unique(smp[nzchar(smp) & duplicated(smp)])
  if (length(dup_smp) > 0) add_issue("ERROR", "COUNT_MATRIX", paste0("Duplicated sample name(s) in the header: ", paste(dup_smp, collapse = ", ")))

  vals <- matrix(suppressWarnings(as.numeric(unquote(cm$values))), nrow = nrow(cm$values))
  n_bad <- sum(is.na(vals))
  if (n_bad > 0) {
    bad_at <- which(is.na(vals), arr.ind = TRUE)[1, ]
    add_issue("ERROR", "COUNT_MATRIX", paste0(n_bad, " value(s) are missing or not numbers, for example gene ", ids[bad_at[1]],
                                              ", sample ", smp[bad_at[2]], ": '", cm$values[bad_at[1], bad_at[2]], "'."))
  } else if (any(vals < 0)) {
    add_issue("ERROR", "COUNT_MATRIX", paste0(sum(vals < 0), " value(s) are negative; raw counts cannot be negative."))
  } else {
    non_integer <- vals != round(vals)
    n_nonzero <- sum(vals > 0)
    if (any(non_integer)) {
      n_rounded <- sum(non_integer)
      add_issue("WARNING", "COUNT_MATRIX", paste0(round(100 * n_rounded / max(n_nonzero, 1)), "% of the non-zero values are not integers and were rounded. ",
                                                  "They must be raw or estimated counts, not normalized values such as TPM, FPKM or CPM."))
    }
    col_sums <- colSums(vals)
    if (length(col_sums) > 0 && all(abs(col_sums - 1e6) / 1e6 < 0.01)) {
      add_issue("WARNING", "COUNT_MATRIX", "All sample totals are close to one million, which suggests TPM or CPM values instead of raw counts.")
    }
    zero_samples <- smp[col_sums == 0]
    if (length(zero_samples) > 0) {
      add_issue("ERROR", "COUNT_MATRIX", paste0("Sample(s) without any counts: ", paste(zero_samples, collapse = ", ")))
    }
    counts_numeric <- round(vals)
    rownames(counts_numeric) <- ids
    colnames(counts_numeric) <- smp
  }
}

# Sample sheet
ss <- NULL
cov_cols <- character(0)
if (!is.null(sample_sheet_path)) {
  ss_read <- read_table(sample_sheet_path, ",", "\"")
  if (inherits(ss_read, "error")) {
    add_issue("ERROR", "SAMPLE_SHEET", paste0("Could not parse the sample sheet: ", conditionMessage(ss_read)))
  } else {
    if (isTRUE(attr(ss_read, "n_trimmed") > 0)) {
      add_issue("WARNING", "SAMPLE_SHEET", paste0(attr(ss_read, "n_trimmed"),
                " value(s) had leading or trailing spaces, which were removed."))
    }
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
  add_row_issues(file_row[!nzchar(name)], "ERROR", "SAMPLE_SHEET row", "Missing sample name")
  named <- nzchar(name)
  dup   <- named & (duplicated(name) | duplicated(name, fromLast = TRUE))
  add_row_issues(file_row[dup], "ERROR", "SAMPLE_SHEET row", paste0("Duplicate sample name: ", name[dup]))
  bad_chars <- named & !grepl(SAFE_NAME_PATTERN, name)
  add_row_issues(file_row[bad_chars], "ERROR", "SAMPLE_SHEET row",
                 paste0("Sample name has unsupported characters (use letters, digits, '_', '.', '-'): ", name[bad_chars]))
  add_row_issues(file_row[!nzchar(ss$sample_type)], "ERROR", "SAMPLE_SHEET row", "Missing sample_type")
  if (n < MIN_SAMPLES) {
    add_issue("ERROR", "SAMPLE_SHEET", paste0("At least ", MIN_SAMPLES, " samples are needed for differential expression."))
  }
  cov_cols <- setdiff(colnames(ss), SAMPLE_RESERVED_COLUMNS)
  cov_cols <- cov_cols[nzchar(cov_cols)]
}

# The samples of the sheet must be columns of the count matrix; further columns are left out.
n_dropped <- 0
if (!is.null(ss) && !is.null(counts_numeric)) {
  not_in_matrix <- setdiff(ss$name, colnames(counts_numeric))
  if (length(not_in_matrix) > 0) {
    add_issue("ERROR", "SAMPLE_SHEET", paste0(length(not_in_matrix), " sample(s) of the sheet are not columns of the count matrix: ",
                                              paste(head(not_in_matrix, 5), collapse = ", "),
                                              if (length(not_in_matrix) > 5) ", ..." else ""))
  }
  not_in_sheet <- setdiff(colnames(counts_numeric), ss$name)
  n_dropped <- length(not_in_sheet)
  if (n_dropped > 0) {
    add_issue("WARNING", "COUNT_MATRIX", paste0(n_dropped, " column(s) of the count matrix are not in the sample sheet and are left out: ",
                                                paste(head(not_in_sheet, 5), collapse = ", "),
                                                if (n_dropped > 5) ", ..." else ""))
  }
}

# Contrasts
# Each analysis compares the samples of the case group(s) with those of the control group(s)
# and uses only these samples, with the design ~ covariates + condition.
contrasts_out <- NULL
split_groups <- function(x) {
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}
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
      m         <- nrow(ct)
      ct_row    <- seq_len(m) + 1L
      cname     <- ct$contrast_name
      case_txt  <- ct$case
      ctrl_txt  <- ct$control
      cov_text  <- if ("covariates" %in% colnames(ct)) ct$covariates else rep("", m)
      desc_text <- if ("description" %in% colnames(ct)) ct$description else rep("", m)
      groups    <- unique(ss$sample_type)

      add_row_issues(ct_row[!nzchar(cname)], "ERROR", "CONTRASTS row", "Missing contrast_name")
      cdup <- nzchar(cname) & (duplicated(cname) | duplicated(cname, fromLast = TRUE))
      add_row_issues(ct_row[cdup], "ERROR", "CONTRASTS row", paste0("Duplicate contrast_name: ", cname[cdup]))
      cbad <- nzchar(cname) & !grepl(SAFE_NAME_PATTERN, cname)
      add_row_issues(ct_row[cbad], "ERROR", "CONTRASTS row",
                     paste0("contrast_name has unsupported characters (use letters, digits, '_', '.', '-'): ", cname[cbad]))

      design <- character(m)
      covs_joined <- character(m)
      case_clean  <- character(m)
      ctrl_clean  <- character(m)
      for (i in seq_len(m)) {
        item  <- paste0("CONTRASTS row ", ct_row[i])
        cases <- split_groups(case_txt[i])
        ctrls <- split_groups(ctrl_txt[i])
        case_clean[i] <- paste(cases, collapse = ",")
        ctrl_clean[i] <- paste(ctrls, collapse = ",")
        if (length(cases) == 0) add_issue("ERROR", item, "Missing case")
        if (length(ctrls) == 0) add_issue("ERROR", item, "Missing control")
        bad_case <- setdiff(cases, groups)
        bad_ctrl <- setdiff(ctrls, groups)
        if (length(bad_case) > 0) add_issue("ERROR", item, paste0("case group(s) not found as sample_type values in the sample sheet: ", paste(bad_case, collapse = ", ")))
        if (length(bad_ctrl) > 0) add_issue("ERROR", item, paste0("control group(s) not found as sample_type values in the sample sheet: ", paste(bad_ctrl, collapse = ", ")))
        overlap <- intersect(cases, ctrls)
        if (length(overlap) > 0) add_issue("ERROR", item, paste0("The same group is listed as case and as control: ", paste(overlap, collapse = ", ")))

        covs <- split_groups(cov_text[i])
        covs_joined[i] <- paste(covs, collapse = ",")
        reserved <- intersect(covs, SAMPLE_RESERVED_COLUMNS)
        if (length(reserved) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) cannot be reserved sample sheet columns: ", paste(reserved, collapse = ", ")))
        }
        unknown <- setdiff(setdiff(covs, cov_cols), reserved)
        if (length(unknown) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) not found as sample sheet columns: ", paste(unknown, collapse = ", ")))
        }
        bad_names <- covs[!grepl(COVARIATE_NAME_PATTERN, covs)]
        if (length(bad_names) > 0) {
          add_issue("ERROR", item, paste0("Covariate column name(s) must start with a letter and contain only letters, digits, '_' or '.': ",
                                          paste(bad_names, collapse = ", ")))
        }
        if (anyDuplicated(covs) > 0) add_issue("ERROR", item, "A covariate is listed more than once.")

        design[i] <- paste("~", paste(c(covs, "condition"), collapse = " + "))

        # The design is checked on the compared samples only.
        in_case <- ss$sample_type %in% cases
        in_ctrl <- ss$sample_type %in% ctrls
        used    <- in_case | in_ctrl
        usable  <- unique(covs[covs %in% cov_cols & grepl(COVARIATE_NAME_PATTERN, covs)])
        sub_ss  <- ss[used, , drop = FALSE]
        empties <- usable[vapply(usable, function(v) any(!nzchar(sub_ss[[v]])), logical(1))]
        single  <- usable[vapply(usable, function(v) length(unique(sub_ss[[v]])) < 2, logical(1))]
        if (length(empties) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) with empty values among the compared samples: ", paste(empties, collapse = ", ")))
        }
        if (length(single) > 0) {
          add_issue("ERROR", item, paste0("Covariate(s) with only one distinct value among the compared samples: ", paste(single, collapse = ", ")))
        }
        n_case <- sum(in_case)
        n_ctrl <- sum(in_ctrl)
        if (n_case > 0 && n_ctrl > 0 && length(overlap) == 0 &&
            length(covs) == length(usable) && length(empties) == 0 && length(single) == 0) {
          df <- sub_ss[, usable, drop = FALSE]
          df[] <- lapply(df, factor)
          df$condition <- factor(ifelse(in_case[used], "case", "control"), levels = c("control", "case"))
          X <- tryCatch(stats::model.matrix(stats::as.formula(design[i]), data = df), error = function(e) NULL)
          if (is.null(X)) {
            add_issue("ERROR", item, paste0("The design '", design[i], "' could not be built from the sample sheet."))
          } else {
            r <- qr(X)$rank
            if (r < ncol(X)) {
              add_issue("ERROR", item, paste0("The design '", design[i],
                        "' is not full rank: covariates are confounded with each other or with the case/control comparison."))
            } else if (nrow(X) <= r) {
              add_issue("ERROR", item, paste0("The design '", design[i],
                        "' leaves no residual degrees of freedom: replicates are needed."))
            }
          }
        }
        if (n_case == 1) add_issue("WARNING", item, "The case group has only one sample.")
        if (n_ctrl == 1) add_issue("WARNING", item, "The control group has only one sample.")
      }
      # Quotes are replaced in the description, as in PiGx, because it is passed to the report script.
      desc_clean <- gsub("['\"]", ".", desc_text)
      desc_clean[!nzchar(desc_clean)] <- cname[!nzchar(desc_clean)]
      contrasts_out <- data.frame(contrast_name = cname, case = case_clean, control = ctrl_clean,
                                  covariates = covs_joined, description = desc_clean, design_formula = design,
                                  stringsAsFactors = FALSE)
    }
  }
}


# Gene annotation (optional): only used to add gene names to the results
gtf_value <- get_value("GTF")
gtf_path <- ""
gtf_note <- "not provided, gene identifiers are used as names"
if (length(gtf_value) > 0) {
  gtf_check <- check_file_input("GTF", allow_gz = FALSE)
  if (!is.null(gtf_check)) {
    gtf_path <- gtf_check
    scan_ids <- function(path) {
      con <- file(path, "r")
      on.exit(close(con))
      res <- list(genes = character(0), transcripts = character(0), n_transcript = 0, n_with_name = 0, bad = 0)
      value_of <- function(attributes, key) {
        pattern <- paste0('(^|[ ;])', key, ' "([^"]*)"')
        hit <- regexpr(pattern, attributes, perl = TRUE)
        out <- rep(NA_character_, length(attributes))
        found <- hit > 0
        out[found] <- sub(pattern, "\\2", regmatches(attributes, hit), perl = TRUE)
        out
      }
      repeat {
        lines <- readLines(con, n = GTF_CHUNK_LINES, warn = FALSE)
        if (length(lines) == 0) break
        lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
        ok <- grepl("^([^\t]*\t){8}", lines)
        res$bad <- res$bad + sum(!ok)
        lines <- lines[ok]
        if (length(lines) == 0) next
        attrs <- sub("^([^\t]*\t){8}", "", lines)
        type  <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*$", "\\1", lines)
        g <- value_of(attrs, "gene_id")
        t <- value_of(attrs, "transcript_id")
        res$genes       <- union(res$genes, unique(g[!is.na(g)]))
        res$transcripts <- union(res$transcripts, unique(t[!is.na(t)]))
        is_tx <- type == "transcript"
        res$n_transcript <- res$n_transcript + sum(is_tx)
        res$n_with_name  <- res$n_with_name + sum(is_tx & !is.na(value_of(attrs, "gene_name")))
      }
      res
    }
    gtf_ids <- scan_ids(gtf_path)
    if (gtf_ids$bad > 0) {
      add_issue("ERROR", "GTF", paste0(gtf_ids$bad, " line(s) do not have the nine tab-separated columns of a GTF file."))
    } else if (length(gtf_ids$genes) == 0) {
      add_issue("ERROR", "GTF", "No gene_id attributes were found; the file does not look like a GTF annotation.")
    } else {
      gtf_note <- "provided"
      if (!is.null(counts_numeric)) {
        matched <- max(sum(rownames(counts_numeric) %in% gtf_ids$genes), sum(rownames(counts_numeric) %in% gtf_ids$transcripts))
        if (matched < MIN_GTF_MATCH_FRACTION * nrow(counts_numeric)) {
          add_issue("WARNING", "GTF", paste0("Only ", matched, " of the ", nrow(counts_numeric),
                    " gene identifiers of the count matrix are found in the GTF, so gene names will be mostly missing."))
        }
      }
      if (gtf_ids$n_transcript == 0) {
        add_issue("WARNING", "GTF", "The GTF has no transcript features, so no gene names can be added to the results.")
      } else if (gtf_ids$n_with_name == 0) {
        add_issue("WARNING", "GTF", "The transcript features of the GTF have no gene_name attribute, so no gene names can be added to the results.")
      }
    }
  }
}

# Organism (optional): only used for GO term enrichment
organism_value <- tolower(get_value("ORGANISM"))
organism <- ""
if (length(organism_value) > 1) {
  add_issue("ERROR", "ORGANISM", "Exactly one organism is expected.")
} else if (length(organism_value) == 1) {
  if (!grepl(ORGANISM_PATTERN, organism_value)) {
    add_issue("ERROR", "ORGANISM", paste0("Not a valid organism name (lowercase letters, digits and '_', for example hsapiens): ", organism_value))
  } else {
    organism <- organism_value
  }
} else {
  add_issue("WARNING", "ORGANISM", "ORGANISM is empty, so GO term enrichment will be skipped. Provide it (for example hsapiens, mmusculus or dmelanogaster) to include it.")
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

if (!is.null(counts_numeric)) {
  counts[["Count matrix"]] <- paste0(format(nrow(counts_numeric), big.mark = ",", trim = TRUE), " genes x ", ncol(counts_numeric), " columns")
}
if (!is.null(ss)) {
  counts[["Samples in the sheet"]] <- nrow(ss)
  counts[["Sample types"]] <- paste(unique(ss$sample_type), collapse = ", ")
  counts[["Covariate columns available"]] <- if (length(cov_cols) > 0) paste(cov_cols, collapse = ", ") else "none"
}
if (!is.null(contrasts_out)) counts[["Contrasts"]] <- nrow(contrasts_out)
counts[["Gene annotation (GTF)"]] <- gtf_note
counts[["Organism (GO enrichment)"]] <- if (nzchar(organism)) organism else "not set, GO enrichment skipped"

if (nrow(err_rows) > 0) finish("FAIL")

# Counts of the samples in the sheet, in the order of the sheet, in the layout PiGx writes (row names, no quotes)
counts_out <- counts_numeric[, ss$name, drop = FALSE]
storage.mode(counts_out) <- "integer"
write.table(counts_out, COUNTS_FILE, sep = "\t", quote = FALSE)

# Same table as PiGx's translate_sample_sheet_for_report.R: sample names as row names, the sample
# sheet columns except those containing "name" or "reads", and a "group" column equal to sample_type.
col_data <- as.data.frame(ss, stringsAsFactors = FALSE, check.names = FALSE)
rownames(col_data) <- col_data$name
col_data$group <- col_data$sample_type
col_data <- col_data[colnames(col_data)[-grep("name|reads", colnames(col_data))]]
write.table(col_data, COLDATA_FILE, sep = "\t")

write.table(contrasts_out, CONTRASTS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
run_settings <- data.frame(
  setting = c("count_matrix", "gtf", "organism"),
  value   = c(count_matrix_path, gtf_path, organism),
  stringsAsFactors = FALSE
)
write.table(run_settings, SETTINGS_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, COUNTS_FILE, COLDATA_FILE, CONTRASTS_FILE, SETTINGS_FILE)

lib_sizes <- colSums(counts_out)
summary_tbl <- data.frame(
  metric = c("genes", "samples", "samples_left_out", "genes_without_counts", "values_rounded", "smallest_library", "largest_library",
             "sample_types", "contrasts", "gtf", "organism", "warnings"),
  value  = c(nrow(counts_out), ncol(counts_out), n_dropped, sum(rowSums(counts_out) == 0), n_rounded,
             min(lib_sizes), max(lib_sizes), paste(unique(ss$sample_type), collapse = ","), nrow(contrasts_out),
             gtf_path, organism, nrow(warn_rows)),
  stringsAsFactors = FALSE
)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

counts[["Genes without counts in any sample"]] <- format(sum(rowSums(counts_out) == 0), big.mark = ",", trim = TRUE)

finish("PASS")