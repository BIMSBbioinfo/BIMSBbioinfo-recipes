#!/usr/bin/env Rscript

# Internal defaults (not exposed in the Data Input node)
NODE_NAME      <- "Prepare Annotation"
INPUT_JSON     <- "input.json"
PROCESSED_DIR  <- file.path("data", "processed")
CACHE_DIR      <- file.path("data", "cached")
RANGES_FILE    <- file.path(PROCESSED_DIR, "annotation_ranges.rds")
SOURCE_FILE    <- file.path(PROCESSED_DIR, "annotation_source.tsv")
TSS_UPSTREAM   <- 1000
TSS_DOWNSTREAM <- 0

# Assemblies with a bundled annotation package. Others are downloaded from UCSC.
BUNDLED_PACKAGES <- c(
  hg38 = "TxDb.Hsapiens.UCSC.hg38.knownGene",
  hg19 = "TxDb.Hsapiens.UCSC.hg19.knownGene",
  mm10 = "TxDb.Mmusculus.UCSC.mm10.knownGene",
  mm39 = "TxDb.Mmusculus.UCSC.mm39.knownGene"
)
# UCSC tracks tried in this order when downloading.
UCSC_TRACK_PREFERENCE <- c("knownGene", "refGene", "ncbiRefSeq", "ensGene")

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
  suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
    library(GenomicFeatures)
    library(GenomicRanges)
    library(IRanges)
    library(GenomeInfoDb)
  }))
  NULL
}, error = function(e) conditionMessage(e))
if (!is.null(lib_error)) {
  log_errors <- c(log_errors, paste0("A required R package failed to load: ", lib_error))
  finish("FAIL")
}

dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# Remove outputs of earlier runs first, so a failed run never leaves stale results behind.
# The download cache is intentionally kept.
unlink(c(RANGES_FILE, SOURCE_FILE))

inputs <- tryCatch(jsonlite::fromJSON(INPUT_JSON), error = function(e) NULL)
if (is.null(inputs)) {
  log_errors <- c(log_errors, "Could not read input.json from the working directory.")
  finish("FAIL")
}

# CUSTOM_ANNOTATION_FILE is optional: missing or empty means "not provided".
custom_file <- trimws(as.character(unlist(inputs[["CUSTOM_ANNOTATION_FILE"]])))
custom_file <- custom_file[!is.na(custom_file) & nzchar(custom_file)]
if (length(custom_file) > 1) {
  log_errors <- c(log_errors, "CUSTOM_ANNOTATION_FILE must contain at most one filename.")
  finish("FAIL")
}
if (length(custom_file) == 1 && !file.exists(custom_file)) {
  log_errors <- c(log_errors, paste0("CUSTOM_ANNOTATION_FILE not found in the working directory: ", custom_file))
  finish("FAIL")
}
use_custom <- length(custom_file) == 1

# GENOME_ASSEMBLY is required unless a custom annotation is provided. With a
# custom annotation the assembly name is ignored and the file name is the label.
genome <- trimws(as.character(unlist(inputs[["GENOME_ASSEMBLY"]])))
genome <- genome[!is.na(genome) & nzchar(genome)]
if (use_custom) {
  genome <- basename(custom_file)
} else if (length(genome) != 1) {
  log_errors <- c(log_errors, paste0("GENOME_ASSEMBLY must contain exactly one assembly name (e.g. hg38); found ",
                                     length(genome), ": ", paste(genome, collapse = " | ")))
  finish("FAIL")
}

load_bundled_txdb <- function(assembly) {
  suppressPackageStartupMessages(
    switch(assembly,
      hg38 = { library(TxDb.Hsapiens.UCSC.hg38.knownGene); TxDb.Hsapiens.UCSC.hg38.knownGene },
      hg19 = { library(TxDb.Hsapiens.UCSC.hg19.knownGene); TxDb.Hsapiens.UCSC.hg19.knownGene },
      mm10 = { library(TxDb.Mmusculus.UCSC.mm10.knownGene); TxDb.Mmusculus.UCSC.mm10.knownGene },
      mm39 = { library(TxDb.Mmusculus.UCSC.mm39.knownGene); TxDb.Mmusculus.UCSC.mm39.knownGene },
      stop("no bundled annotation package for ", assembly)
    )
  )
}

build_txdb_from_ucsc <- function(assembly) {
  suppressWarnings(suppressPackageStartupMessages({
    library(txdbmaker)
    library(RMariaDB)
  }))
  safe_name <- gsub("[^A-Za-z0-9._-]", "_", assembly)
  errors <- character(0)
  for (track in UCSC_TRACK_PREFERENCE) {
    cache_path <- file.path(CACHE_DIR, paste0("txdb_", safe_name, "_", track, ".sqlite"))
    if (file.exists(cache_path)) {
      cached <- tryCatch(AnnotationDbi::loadDb(cache_path), error = function(e) NULL)
      if (!is.null(cached)) return(list(txdb = cached, track = track, cached = TRUE))
    }
    # The "UCSC data anomaly" warning concerns CDS lengths; this recipe uses only
    # transcript, exon and intron coordinates. Other warnings are passed through.
    txdb <- tryCatch(
      withCallingHandlers(
        suppressMessages(makeTxDbFromUCSC(genome = assembly, tablename = track)),
        warning = function(w) {
          if (grepl("UCSC data anomaly", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        errors <<- c(errors, paste0(track, ": ", conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(txdb)) {
      tryCatch(AnnotationDbi::saveDb(txdb, cache_path), error = function(e) NULL)
      return(list(txdb = txdb, track = track, cached = FALSE))
    }
  }
  stop("no UCSC annotation track could be downloaded for '", assembly, "'. Tried: ",
       paste(errors, collapse = " | "))
}

build_txdb_from_custom <- function(path) {
  suppressWarnings(suppressPackageStartupMessages(library(txdbmaker)))
  suppressMessages(makeTxDbFromGFF(path, format = "auto"))
}

txdb          <- NULL
source_type   <- NA_character_
source_detail <- NA_character_
custom_md5    <- NA_character_

if (use_custom) {
  source_type   <- "custom_file"
  source_detail <- basename(custom_file)
  custom_md5    <- unname(tools::md5sum(custom_file))
  txdb <- tryCatch(build_txdb_from_custom(custom_file), error = function(e) {
    log_errors <<- c(log_errors, paste0("Could not build an annotation from ", custom_file,
                                        ": ", conditionMessage(e)))
    NULL
  })
} else if (tolower(genome) %in% names(BUNDLED_PACKAGES)) {
  pkg           <- BUNDLED_PACKAGES[[tolower(genome)]]
  source_type   <- "bundled_package"
  source_detail <- pkg
  txdb <- tryCatch(load_bundled_txdb(tolower(genome)), error = function(e) {
    log_errors <<- c(log_errors, paste0("Could not load bundled annotation package ", pkg, ": ",
                                        conditionMessage(e), " (conda package: bioconductor-", tolower(pkg), ")"))
    NULL
  })
} else {
  source_type <- "ucsc_download"
  res <- tryCatch(build_txdb_from_ucsc(genome), error = function(e) {
    log_errors <<- c(log_errors, paste0("Could not obtain an annotation for '", genome, "': ",
                                        conditionMessage(e),
                                        ". Downloads need access to the UCSC database server and the txdbmaker and RMariaDB packages;",
                                        " alternatively provide CUSTOM_ANNOTATION_FILE."))
    NULL
  })
  if (!is.null(res)) {
    txdb <- res$txdb
    source_detail <- paste0("UCSC ", res$track, if (res$cached) " (cached)" else "")
  }
}
if (is.null(txdb)) finish("FAIL")

tx    <- transcripts(txdb)
n_tx  <- length(tx)
if (n_tx == 0) {
  log_errors <- c(log_errors, "The annotation contains no transcripts.")
  finish("FAIL")
}
n_nostrand <- sum(as.character(strand(tx)) == "*")
if (n_nostrand == n_tx) {
  log_errors <- c(log_errors, "No transcript has strand information; TSS windows cannot be defined.")
  finish("FAIL")
} else if (n_nostrand > 0) {
  log_warnings <- c(log_warnings, paste0(n_nostrand, " of ", n_tx,
                                         " transcripts have no strand; their TSS windows are treated as + strand."))
}

# Promoter windows can extend past chromosome ends; the resulting
# out-of-bound warnings are expected and handled in the overlap step.
suppressWarnings({
  n_exons       <- length(exons(txdb))
  exon_ranges   <- reduce(exons(txdb))
  intron_ranges <- reduce(unlist(intronsByTranscript(txdb), use.names = FALSE))
  tss_ranges    <- reduce(promoters(tx, upstream = TSS_UPSTREAM, downstream = TSS_DOWNSTREAM))
})
if (length(exon_ranges) == 0) {
  log_errors <- c(log_errors, "The annotation contains no exons.")
  finish("FAIL")
}
if (length(intron_ranges) == 0) {
  log_warnings <- c(log_warnings, "The annotation defines no introns; no interval can be assigned to 'intron'.")
}

si <- seqinfo(txdb)
lengths_available <- !anyNA(seqlengths(si))
if (!lengths_available) {
  log_warnings <- c(log_warnings, "Chromosome lengths are not available in this annotation; out-of-bounds trimming will be skipped.")
}

saveRDS(list(exon = exon_ranges, intron = intron_ranges, tss = tss_ranges, seqinfo = si,
             assembly = genome, source_type = source_type, source_detail = source_detail),
        RANGES_FILE)
outputs_written <- c(outputs_written, RANGES_FILE)

source_tbl <- data.frame(
  field = c("assembly_label", "source_type", "source_detail", "annotation_file_md5",
            "transcripts", "exons", "chromosomes_with_transcripts", "chromosome_lengths_available",
            "tss_window_upstream_bp", "tss_window_downstream_bp"),
  value = c(genome, source_type, source_detail, ifelse(is.na(custom_md5), "", custom_md5),
            n_tx, n_exons, length(seqlevelsInUse(tx)), lengths_available,
            TSS_UPSTREAM, TSS_DOWNSTREAM),
  stringsAsFactors = FALSE
)
write.table(source_tbl, SOURCE_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
outputs_written <- c(outputs_written, SOURCE_FILE)

counts[[if (use_custom) "Assembly label" else "Genome assembly"]] <- genome
counts[["Annotation source"]] <- paste0(source_type, " - ", source_detail)
counts[["Transcripts"]]       <- n_tx
counts[["Exons"]]             <- n_exons
counts[["Reduced exon / intron / TSS ranges"]] <- paste(length(exon_ranges), length(intron_ranges), length(tss_ranges), sep = " / ")
counts[["Chromosomes with transcripts"]] <- length(seqlevelsInUse(tx))

finish("PASS")