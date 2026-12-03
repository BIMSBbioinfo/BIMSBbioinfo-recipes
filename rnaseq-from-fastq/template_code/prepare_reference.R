#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Prepare Reference"
PROCESSED_DIR     <- file.path("data", "processed")
CACHE_DIR         <- file.path("data", "cached", "reference")
REPORT_DIR        <- file.path("outputs", "reference")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
GENOME_SEQ_FILE   <- file.path(PROCESSED_DIR, "genome_sequences.tsv")
REPORT_FILE       <- file.path(REPORT_DIR, "reference_check_report.csv")
SUMMARY_FILE      <- file.path(REPORT_DIR, "reference_summary.tsv")
UCSC_BASE_URL     <- "https://hgdownload.soe.ucsc.edu/goldenPath"
FASTA_URL_TEMPLATES <- c("{base}/{assembly}/bigZips/{assembly}.fa.gz")
GTF_URL_TEMPLATES   <- c("{base}/{assembly}/bigZips/genes/{assembly}.{track}.gtf.gz",
                         "{base}/{assembly}/bigZips/genes/{track}.gtf.gz")
GTF_TRACK_PREFERENCE     <- c("knownGene", "ncbiRefSeq", "refGene", "ensGene")
DOWNLOAD_TIMEOUT_SECONDS <- 3600
DECOMPRESS_CHUNK_BYTES   <- 8e6
# Certificate stores tried when R/libcurl has none configured (some conda environments lack one).
CA_BUNDLE_CANDIDATES <- c("/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt",
                          "/etc/ssl/ca-bundle.pem", "/etc/ssl/cert.pem")
GENE_ID_PATTERN     <- 'gene_id "([^"]+)"'
MAX_ISSUES_PER_TYPE <- 50
GTF_CHUNK_LINES     <- 200000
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
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
# The download cache is intentionally kept.
unlink(list.files(REPORT_DIR, full.names = TRUE))
unlink(c(MANIFEST_FILE, GENOME_SEQ_FILE))

lib_error <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    library(Biostrings)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

if (!file.exists(SETTINGS_FILE)) {
  log_errors <- c(log_errors, paste0("Missing ", SETTINGS_FILE, ". Run the Validate Inputs node first."))
  finish("FAIL")
}
settings_tbl <- tryCatch(
  utils::read.delim(SETTINGS_FILE, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "", stringsAsFactors = FALSE),
  error = function(e) NULL
)
if (is.null(settings_tbl) || !all(c("setting", "value") %in% colnames(settings_tbl))) {
  log_errors <- c(log_errors, paste0(SETTINGS_FILE, " could not be read. Re-run Validate Inputs."))
  finish("FAIL")
}
get_setting <- function(key) {
  v <- settings_tbl$value[settings_tbl$setting == key]
  if (length(v) == 1) v else ""
}

issues <- list()
add_issue <- function(severity, item, message) {
  issues[[length(issues) + 1]] <<- data.frame(severity = severity, item = item,
                                               message = message, stringsAsFactors = FALSE)
}

# Caps the number of issues listed per issue type, counted across chunks (used for the streamed GTF).
cap_state <- new.env()
add_capped <- function(key, rows, severity, source, message) {
  if (length(rows) == 0) return(invisible(NULL))
  msgs  <- if (length(message) == 1) rep(message, length(rows)) else message
  state <- cap_state[[key]]
  shown <- if (is.null(state)) 0L else state$shown
  total <- if (is.null(state)) 0L else state$total
  take  <- seq_len(min(max(0L, MAX_ISSUES_PER_TYPE - shown), length(rows)))
  for (k in take) add_issue(severity, paste0(source, " ", rows[k]), msgs[k])
  cap_state[[key]] <- list(shown = shown + length(take), total = total + length(rows),
                           severity = severity, source = source, message = msgs[1])
  invisible(NULL)
}
flush_caps <- function() {
  for (key in ls(cap_state)) {
    st <- cap_state[[key]]
    if (st$total > st$shown) {
      add_issue(st$severity, st$source, paste0(st$message, " (", st$total - st$shown, " more not listed)"))
    }
  }
}


fill_url <- function(template, assembly, track = "") {
  u <- gsub("{base}", UCSC_BASE_URL, template, fixed = TRUE)
  u <- gsub("{assembly}", assembly, u, fixed = TRUE)
  gsub("{track}", track, u, fixed = TRUE)
}

download_to <- function(url, dest) {
  part   <- paste0(dest, ".part")
  reason <- ""
  ok <- tryCatch({
    withCallingHandlers(
      utils::download.file(url, part, mode = "wb", quiet = TRUE),
      warning = function(w) {
        reason <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    )
    file.exists(part) && file.size(part) > 0
  }, error = function(e) {
    if (!nzchar(reason)) reason <<- conditionMessage(e)
    FALSE
  })
  reason <- sub("^cannot open URL '[^']*'[: ]*", "", reason)
  if (!ok) {
    unlink(part)
    return(list(ok = FALSE, reason = reason))
  }
  list(ok = file.rename(part, dest), reason = "")
}

gunzip_file <- function(gz, out) {
  part <- paste0(out, ".part")
  cin  <- gzfile(gz, "rb")
  cout <- file(part, "wb")
  ok <- tryCatch({
    repeat {
      chunk <- readBin(cin, "raw", DECOMPRESS_CHUNK_BYTES)
      if (length(chunk) == 0) break
      writeBin(chunk, cout)
    }
    TRUE
  }, error = function(e) FALSE, finally = {
    close(cin)
    close(cout)
  })
  if (!ok) {
    unlink(part)
    return(FALSE)
  }
  file.rename(part, out)
}

# Returns the best cached GTF, or downloads the first available track.
fetch_gtf <- function(assembly, cache_dir) {
  for (track in GTF_TRACK_PREFERENCE) {
    target <- file.path(cache_dir, paste0(assembly, ".", track, ".gtf"))
    if (file.exists(target) && file.size(target) > 0) {
      return(list(path = target, track = track, source = "cache", url = ""))
    }
  }
  tried <- character(0)
  for (track in GTF_TRACK_PREFERENCE) {
    target <- file.path(cache_dir, paste0(assembly, ".", track, ".gtf"))
    for (tpl in GTF_URL_TEMPLATES) {
      url <- fill_url(tpl, assembly, track)
      gz  <- paste0(target, ".gz")
      dl <- download_to(url, gz)
      if (dl$ok && gunzip_file(gz, target)) {
        unlink(gz)
        return(list(path = target, track = track, source = "download", url = url))
      }
      unlink(gz)
      tried <- c(tried, paste0(url, " (", if (dl$ok) "could not be unzipped" else dl$reason, ")"))
    }
  }
  list(path = NULL, tried = tried)
}

fetch_fasta <- function(assembly, cache_dir) {
  target <- file.path(cache_dir, paste0(assembly, ".fa"))
  if (file.exists(target) && file.size(target) > 0) {
    return(list(path = target, source = "cache", url = ""))
  }
  tried <- character(0)
  for (tpl in FASTA_URL_TEMPLATES) {
    url <- fill_url(tpl, assembly)
    gz  <- paste0(target, ".gz")
    dl <- download_to(url, gz)
    if (dl$ok && gunzip_file(gz, target)) {
      unlink(gz)
      return(list(path = target, source = "download", url = url))
    }
    unlink(gz)
    tried <- c(tried, paste0(url, " (", if (dl$ok) "could not be unzipped" else dl$reason, ")"))
  }
  list(path = NULL, tried = tried)
}

reference_mode  <- get_setting("reference_mode")
genome_assembly <- get_setting("genome_assembly")
genome_fasta_path <- NULL
gtf_path          <- NULL
annotation_track  <- ""
genome_source     <- ""
annotation_source <- ""
fetch_state       <- ""

if (reference_mode == "custom") {
  genome_fasta_path <- get_setting("genome_fasta")
  gtf_path          <- get_setting("gtf")
  genome_source     <- paste0("user file: ", genome_fasta_path)
  annotation_source <- paste0("user file: ", gtf_path)
  fetch_state       <- "user files"
  for (p in c(genome_fasta_path, gtf_path)) {
    if (!nzchar(p) || !file.exists(p) || dir.exists(p)) {
      log_errors <- c(log_errors, paste0("Reference file not found in the working directory: ", p))
      finish("FAIL")
    }
  }
} else if (reference_mode == "download") {
  options(timeout = max(getOption("timeout"), DOWNLOAD_TIMEOUT_SECONDS))
  # Use the operating system's certificate store unless one is already configured.
  if (!nzchar(Sys.getenv("CURL_CA_BUNDLE")) && !nzchar(Sys.getenv("SSL_CERT_FILE"))) {
    ca_bundle <- CA_BUNDLE_CANDIDATES[file.exists(CA_BUNDLE_CANDIDATES)]
    if (length(ca_bundle) > 0) Sys.setenv(CURL_CA_BUNDLE = ca_bundle[1])
  }
  cache_dir <- file.path(CACHE_DIR, genome_assembly)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  gtf_res <- fetch_gtf(genome_assembly, cache_dir)
  if (is.null(gtf_res$path)) {
    log_errors <- c(log_errors, paste0(
      "No gene annotation could be downloaded for '", genome_assembly, "' from UCSC. Tried: ",
      paste(gtf_res$tried, collapse = "; "),
      ". Check the assembly name and internet access, or provide GENOME_FASTA and GTF."))
    finish("FAIL")
  }
  fasta_res <- fetch_fasta(genome_assembly, cache_dir)
  if (is.null(fasta_res$path)) {
    log_errors <- c(log_errors, paste0(
      "The genome sequence could not be downloaded for '", genome_assembly, "' from UCSC. Tried: ",
      paste(fasta_res$tried, collapse = "; "),
      ". Check the assembly name and internet access, or provide GENOME_FASTA and GTF."))
    finish("FAIL")
  }
  gtf_path          <- gtf_res$path
  genome_fasta_path <- fasta_res$path
  annotation_track  <- gtf_res$track
  genome_source     <- if (nzchar(fasta_res$url)) fasta_res$url else paste0("cache: ", fasta_res$path)
  annotation_source <- if (nzchar(gtf_res$url)) gtf_res$url else paste0("cache: ", gtf_res$path)
  fetch_state       <- if (fasta_res$source == "cache" && gtf_res$source == "cache") "cache" else "downloaded"
} else {
  log_errors <- c(log_errors, paste0("Unexpected reference_mode '", reference_mode, "' in ", SETTINGS_FILE, ". Re-run Validate Inputs."))
  finish("FAIL")
}

# Genome FASTA
genome_seq <- NULL
if (!is.null(genome_fasta_path)) {
  fa_len <- tryCatch(Biostrings::fasta.seqlengths(genome_fasta_path, seqtype = "B", use.names = TRUE),
                     error = function(e) e)
  if (inherits(fa_len, "error")) {
    add_issue("ERROR", "GENOME_FASTA", paste0("Could not read the FASTA: ", conditionMessage(fa_len)))
  } else if (length(fa_len) == 0) {
    add_issue("ERROR", "GENOME_FASTA", "No FASTA sequence headers found.")
  } else {
    seq_names <- sub("\\s.*$", "", names(fa_len))
    dup_seq   <- unique(seq_names[duplicated(seq_names)])
    if (length(dup_seq) > 0) {
      add_issue("ERROR", "GENOME_FASTA", paste0(length(dup_seq), " duplicated sequence name(s), e.g. ",
                                                paste(head(dup_seq, 5), collapse = ", ")))
    }
    genome_seq <- data.frame(seqname = seq_names, length = as.numeric(fa_len), stringsAsFactors = FALSE)
  }
}

# GTF annotation
gtf_summary <- list(records = NA, sequences = NA, exons = NA, genes = NA)
if (!is.null(gtf_path)) {
  # Streamed in chunks so that large annotations do not have to fit in memory.
  fmt_num  <- function(x) format(x, scientific = FALSE, trim = TRUE)
  n_records <- 0L
  n_exon    <- 0L
  gtf_seqs  <- character(0)
  gene_ids  <- character(0)
  line_offset <- 0L

  con <- tryCatch(file(gtf_path, "r"), error = function(e) e)
  if (inherits(con, "error")) {
    add_issue("ERROR", "GTF", paste0("Could not open the GTF: ", conditionMessage(con)))
  } else {
    read_error <- tryCatch({
      repeat {
        chunk <- readLines(con, n = GTF_CHUNK_LINES, warn = FALSE)
        if (length(chunk) == 0) break
        all_lines   <- line_offset + seq_along(chunk)
        line_offset <- line_offset + length(chunk)
        keep  <- nzchar(chunk) & !startsWith(chunk, "#")
        chunk <- chunk[keep]
        line_no <- all_lines[keep]
        if (length(chunk) == 0) next

        parts <- strsplit(chunk, "\t", fixed = TRUE)
        short <- lengths(parts) < 9
        add_capped("gtf_short", line_no[short], "WARNING", "GTF line", "Fewer than 9 columns; line ignored")
        parts   <- parts[!short]
        line_no <- line_no[!short]
        if (length(parts) == 0) next
        n_records <- n_records + length(parts)

        field   <- function(i) vapply(parts, function(x) x[i], character(1))
        seqname <- field(1)
        feature <- field(3)
        start_n <- suppressWarnings(as.numeric(field(4)))
        end_n   <- suppressWarnings(as.numeric(field(5)))
        attrs   <- field(9)

        bad_int <- is.na(start_n) | is.na(end_n) | start_n != floor(start_n) | end_n != floor(end_n)
        ok_int  <- !bad_int
        add_capped("gtf_int", line_no[bad_int], "ERROR", "GTF line", "Start/end coordinates are not integers")
        add_capped("gtf_low", line_no[ok_int & start_n < 1], "ERROR", "GTF line", "Start coordinate is < 1")
        add_capped("gtf_inv", line_no[ok_int & end_n < start_n], "ERROR", "GTF line", "End coordinate is smaller than start")
        if (!is.null(genome_seq)) {
          len    <- genome_seq$length[match(seqname, genome_seq$seqname)]
          beyond <- ok_int & !is.na(len) & end_n > len
          add_capped("gtf_beyond", line_no[beyond], "ERROR", "GTF line",
                     paste0("End coordinate ", fmt_num(end_n[beyond]), " exceeds the FASTA length ",
                            fmt_num(len[beyond]), " for ", seqname[beyond]))
        }

        gtf_seqs <- union(gtf_seqs, unique(seqname))
        is_exon  <- feature == "exon"
        n_exon   <- n_exon + sum(is_exon)
        if (any(is_exon)) {
          exon_attrs <- attrs[is_exon]
          has_gene   <- grepl(GENE_ID_PATTERN, exon_attrs)
          add_capped("gtf_gene", line_no[is_exon][!has_gene], "ERROR", "GTF line", "Exon feature lacks a gene_id attribute")
          if (any(has_gene)) {
            gene_ids <- union(gene_ids, unique(sub(paste0(".*", GENE_ID_PATTERN, ".*"), "\\1", exon_attrs[has_gene])))
          }
        }
      }
      NULL
    }, error = function(e) conditionMessage(e), finally = close(con))

    if (!is.null(read_error)) {
      add_issue("ERROR", "GTF", paste0("Could not read the GTF: ", read_error))
    } else if (n_records == 0) {
      add_issue("ERROR", "GTF", "The GTF contains no feature records.")
    } else {
      if (!is.null(genome_seq)) {
        missing_in_fasta <- setdiff(gtf_seqs, genome_seq$seqname)
        if (length(missing_in_fasta) > 0) {
          add_issue("ERROR", "GTF/FASTA", paste0(
            length(missing_in_fasta), " GTF sequence name(s) not found in the FASTA, e.g. ",
            paste(head(missing_in_fasta, 5), collapse = ", "),
            ". Check that both files use the same chromosome naming style (for example chr1 versus 1)."))
        }
        unused_fasta <- setdiff(genome_seq$seqname, gtf_seqs)
        if (length(unused_fasta) > 0) {
          add_issue("WARNING", "GTF/FASTA", paste0(length(unused_fasta), " FASTA sequence(s) have no annotation, e.g. ",
                                                   paste(head(unused_fasta, 5), collapse = ", ")))
        }
      }
      if (n_exon == 0) {
        add_issue("ERROR", "GTF", "No exon features found.")
      } else if (length(gene_ids) == 0) {
        add_issue("ERROR", "GTF", "No gene_id attributes found on exon features.")
      }
      gtf_summary <- list(records = n_records, sequences = length(gtf_seqs), exons = n_exon, genes = length(gene_ids))
    }
  }
  flush_caps()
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

counts[["Reference"]] <- if (reference_mode == "download") {
  paste0("UCSC ", genome_assembly, " (", fetch_state, ")")
} else {
  "custom files"
}
if (nzchar(annotation_track)) counts[["Annotation track"]] <- annotation_track
if (!is.null(genome_seq)) {
  counts[["Genome sequences"]] <- nrow(genome_seq)
  counts[["Genome size (bp)"]] <- format(sum(genome_seq$length), scientific = FALSE, trim = TRUE)
}
if (!is.na(gtf_summary$exons)) {
  counts[["GTF exon features"]] <- gtf_summary$exons
  counts[["Genes (from exon gene_id)"]] <- gtf_summary$genes
}

if (nrow(err_rows) > 0) finish("FAIL")

genome_seq_out <- genome_seq
genome_seq_out$length <- formatC(genome_seq_out$length, format = "f", digits = 0)
write.table(genome_seq_out, GENOME_SEQ_FILE, sep = "\t", quote = FALSE, row.names = FALSE)

fasta_md5 <- unname(tools::md5sum(genome_fasta_path))
gtf_md5   <- unname(tools::md5sum(gtf_path))
manifest <- data.frame(
  setting = c("reference_mode", "genome_assembly", "genome_fasta", "gtf", "genome_fasta_md5", "gtf_md5",
              "genome_source", "annotation_source", "annotation_track"),
  value   = c(reference_mode, genome_assembly, genome_fasta_path, gtf_path, fasta_md5, gtf_md5,
              genome_source, annotation_source, annotation_track),
  stringsAsFactors = FALSE
)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE, GENOME_SEQ_FILE)

summary_tbl <- data.frame(
  metric = c("reference_mode", "genome_assembly", "annotation_track", "genome_source", "annotation_source",
             "genome_sequences", "genome_size_bp", "gtf_records", "gtf_sequences", "gtf_exon_features",
             "genes_from_exon_gene_id", "warnings"),
  value  = c(reference_mode, genome_assembly, annotation_track, genome_source, annotation_source,
             nrow(genome_seq), format(sum(genome_seq$length), scientific = FALSE, trim = TRUE),
             gtf_summary$records, gtf_summary$sequences, gtf_summary$exons, gtf_summary$genes,
             nrow(warn_rows)),
  stringsAsFactors = FALSE
)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

finish("PASS")