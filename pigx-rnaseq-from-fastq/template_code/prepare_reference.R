#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME         <- "Prepare Reference"
PROCESSED_DIR     <- file.path("data", "processed")
CACHE_DIR         <- file.path("data", "cached", "reference")
CDNA_CACHE_DIR    <- file.path(CACHE_DIR, "derived_cdna")
REF_DIR           <- file.path(PROCESSED_DIR, "reference")
REPORT_DIR        <- file.path("outputs", "reference")
SETTINGS_FILE     <- file.path(PROCESSED_DIR, "run_settings.tsv")
MANIFEST_FILE     <- file.path(PROCESSED_DIR, "reference_manifest.tsv")
SUMMARY_FILE      <- file.path(REPORT_DIR, "reference_summary.tsv")
GFFREAD_LOG       <- file.path(REPORT_DIR, "gffread.log")
UCSC_BASE_URL     <- "https://hgdownload.soe.ucsc.edu/goldenPath"
FASTA_URL_TEMPLATES <- c("{base}/{assembly}/bigZips/{assembly}.fa.gz")
GTF_URL_TEMPLATES   <- c("{base}/{assembly}/bigZips/genes/{assembly}.{track}.gtf.gz",
                         "{base}/{assembly}/bigZips/genes/{track}.gtf.gz")
GTF_TRACK_PREFERENCE     <- c("knownGene", "ncbiRefSeq", "refGene", "ensGene")
DOWNLOAD_TIMEOUT_SECONDS <- 3600
DECOMPRESS_CHUNK_BYTES   <- 8e6
# Transcript sequences are extracted from the genome and the GTF with gffread when none are given.
GFFREAD_EXECUTABLE <- "gffread"
# Certificate stores tried when R/libcurl has none configured (some conda environments lack one).
CA_BUNDLE_CANDIDATES <- c("/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt",
                          "/etc/ssl/ca-bundle.pem", "/etc/ssl/cert.pem")
MAX_MESSAGES_PRINTED <- 5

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

dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CDNA_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
# The download and transcript caches are intentionally kept.
unlink(list.files(REPORT_DIR, full.names = TRUE))
unlink(MANIFEST_FILE)
unlink(REF_DIR, recursive = TRUE)
dir.create(REF_DIR, recursive = TRUE, showWarnings = FALSE)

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
organism        <- get_setting("organism")
cdna_given      <- get_setting("cdna_fasta")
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
  for (p in c(genome_fasta_path, gtf_path, if (nzchar(cdna_given)) cdna_given)) {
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

md5_genome <- unname(tools::md5sum(genome_fasta_path))
md5_gtf    <- unname(tools::md5sum(gtf_path))

safe_label <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)
genome_build <- if (reference_mode == "download") safe_label(genome_assembly) else
  safe_label(tools::file_path_sans_ext(basename(genome_fasta_path)))

# Transcript sequences: the user's file, or extracted from the genome and the GTF
count_sequences <- function(path) {
  con <- file(path, "r")
  on.exit(close(con))
  n <- 0L
  repeat {
    lines <- readLines(con, n = 200000L, warn = FALSE)
    if (length(lines) == 0) break
    n <- n + sum(startsWith(lines, ">"))
  }
  n
}
if (nzchar(cdna_given)) {
  cdna_path   <- cdna_given
  cdna_source <- paste0("user file: ", cdna_given)
  cdna_state  <- "user file"
  md5_cdna    <- unname(tools::md5sum(cdna_path))
} else {
  if (!nzchar(Sys.which(GFFREAD_EXECUTABLE))) {
    log_errors <- c(log_errors, paste0("Required tool '", GFFREAD_EXECUTABLE,
                                       "' was not found in this node's environment (conda package: gffread)."))
    finish("FAIL")
  }
  cdna_path <- file.path(CDNA_CACHE_DIR, paste0(substr(md5_genome, 1, 12), "_", substr(md5_gtf, 1, 12), ".cdna.fa"))
  cdna_source <- paste0("extracted from the genome and GTF with gffread (", Sys.which(GFFREAD_EXECUTABLE), ")")
  if (file.exists(cdna_path) && file.size(cdna_path) > 0) {
    cdna_state <- "cache"
  } else {
    part <- paste0(cdna_path, ".part")
    status <- system2(GFFREAD_EXECUTABLE, c("-w", shQuote(part), "-g", shQuote(genome_fasta_path), shQuote(gtf_path)),
                      stdout = FALSE, stderr = GFFREAD_LOG)
    if (!identical(as.integer(status), 0L) || !file.exists(part) || file.size(part) == 0) {
      unlink(part)
      tail_log <- if (file.exists(GFFREAD_LOG)) utils::tail(readLines(GFFREAD_LOG, warn = FALSE), 3) else character(0)
      log_errors <- c(log_errors, paste0("gffread could not extract transcript sequences from the genome and the GTF. ",
                                         paste(tail_log, collapse = " "),
                                         " Check that the GTF has exon features and that its sequence names match the genome."))
      outputs_written <- c(outputs_written, GFFREAD_LOG)
      finish("FAIL")
    }
    file.rename(part, cdna_path)
    cdna_state <- "extracted"
    outputs_written <- c(outputs_written, GFFREAD_LOG)
  }
  cdna_cached <- cdna_path
  cdna_path   <- file.path(REF_DIR, paste0(genome_build, ".cdna.fa"))
  if (!file.copy(cdna_cached, cdna_path, overwrite = TRUE)) {
    log_errors <- c(log_errors, paste0("Could not write ", cdna_path, ". Check the free disk space."))
    finish("FAIL")
  }
  md5_cdna <- unname(tools::md5sum(cdna_path))
}
n_transcripts <- count_sequences(cdna_path)
if (is.na(n_transcripts) || n_transcripts == 0) {
  log_errors <- c(log_errors, paste0("No transcript sequences were found in ", cdna_path, "."))
  finish("FAIL")
}

manifest <- data.frame(
  setting = c("reference_mode", "genome_assembly", "genome_build", "organism", "annotation_track",
          "genome_fasta", "gtf", "cdna_fasta", "genome_fasta_md5", "gtf_md5", "cdna_fasta_md5",
          "genome_source", "annotation_source", "cdna_source"),
  value = c(reference_mode, genome_assembly, genome_build, organism, annotation_track,
            genome_fasta_path, gtf_path, cdna_path, md5_genome, md5_gtf, md5_cdna,
            genome_source, annotation_source, cdna_source),
  stringsAsFactors = FALSE
)
write.table(manifest, MANIFEST_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, MANIFEST_FILE)

summary_tbl <- data.frame(
  metric = c("reference_mode", "genome_assembly", "genome_build", "organism", "annotation_track",
             "genome_source", "annotation_source", "transcript_sequences", "transcript_sequences_state",
             "transcripts", "genome_size_mb", "gtf_size_mb"),
  value  = c(reference_mode, genome_assembly, genome_build, organism, annotation_track,
             genome_source, annotation_source, cdna_source, cdna_state, n_transcripts,
             round(file.size(genome_fasta_path) / 1e6, 1), round(file.size(gtf_path) / 1e6, 1)),
  stringsAsFactors = FALSE
)
write.table(summary_tbl, SUMMARY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SUMMARY_FILE)

counts[["Reference"]] <- if (reference_mode == "download") {
  paste0("UCSC ", genome_assembly, " (", fetch_state, ")")
} else {
  paste0("user files (", genome_fasta_path, ", ", gtf_path, ")")
}
if (nzchar(annotation_track)) counts[["Annotation track"]] <- annotation_track
counts[["Genome build label"]] <- genome_build
counts[["Transcript sequences"]] <- paste0(cdna_state, ", ", format(n_transcripts, big.mark = ","), " transcripts")
counts[["Organism (GO enrichment)"]] <- if (nzchar(organism)) organism else "not set, GO enrichment skipped"

finish("PASS")