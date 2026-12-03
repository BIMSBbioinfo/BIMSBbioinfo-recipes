#!/usr/bin/env Rscript
# Generates a small synthetic bulk RNA-seq dataset for testing the PiGx RNAseq recipe:
# genome FASTA, gene annotation GTF, cDNA FASTA, gzipped FASTQ files, sample sheet,
# contrast table, a table of the true differential expression, and test_input.json
# with values for the Data Input variables.
#
# Without arguments it writes a paired-end, unstranded dataset with two groups. Variants:
#   Rscript generate_test_data_pigx.R --layout single --strandedness reverse --groups three
#   --layout        paired (default) or single
#   --strandedness  unstranded (default), forward (read 1 is sense) or reverse (read 1 is antisense)
#   --groups        two (default: control, treated) or three (control, treatedA, treatedB)
#   --aligner       hisat2 (default) or star
# The organism is a placeholder: the genes are synthetic, so GO term enrichment finds nothing.

suppressWarnings(suppressPackageStartupMessages(library(jsonlite)))

# Test data settings
SEED          <- 42
N_GENES       <- 300
N_CHROMOSOMES <- 2
READ_LENGTH   <- 75
OUT_PREFIX    <- "test_"

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default, allowed) {
  hit <- which(args == paste0("--", name))
  value <- if (length(hit) == 1 && length(args) > hit) args[hit + 1] else default
  if (!(value %in% allowed)) stop("--", name, " must be one of: ", paste(allowed, collapse = ", "))
  value
}
LAYOUT       <- get_arg("layout", "paired", c("paired", "single"))
STRANDEDNESS <- get_arg("strandedness", "unstranded", c("unstranded", "forward", "reverse"))
ALIGNER      <- get_arg("aligner", "hisat2", c("hisat2", "star"))
DESIGN       <- get_arg("groups", "two", c("two", "three"))
PAIRED_END   <- LAYOUT == "paired"
SAMPLES <- if (DESIGN == "two") {
  data.frame(
    name        = c("ctrl1", "ctrl2", "ctrl3", "trt1", "trt2", "trt3"),
    sample_type = c("control", "control", "control", "treated", "treated", "treated"),
    batch       = c("b1", "b2", "b1", "b2", "b1", "b2"),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    name        = c("ctrl1", "ctrl2", "ctrl3", "trtA1", "trtA2", "trtA3", "trtB1", "trtB2", "trtB3"),
    sample_type = rep(c("control", "treatedA", "treatedB"), each = 3),
    batch       = c("b1", "b2", "b1", "b2", "b1", "b2", "b1", "b2", "b1"),
    stringsAsFactors = FALSE
  )
}
ORGANISM <- "hsapiens"
LOG_MEAN_EXPRESSION <- 4
SD_LOG_EXPRESSION   <- 1
N_UP                <- 30
N_DOWN              <- 30
FOLD_CHANGE         <- 4
BATCH_EFFECT_SD     <- 0.3
NB_SIZE             <- 20
FRAGMENT_MEAN       <- 220
FRAGMENT_SD         <- 40
FRAGMENT_MIN        <- 30
BAD_TAIL_FRACTION   <- 0.05
ADAPTER_R1 <- "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 <- "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

f_genome    <- paste0(OUT_PREFIX, "genome.fa")
f_gtf       <- paste0(OUT_PREFIX, "annotation.gtf")
f_cdna      <- paste0(OUT_PREFIX, "cdna.fa")
f_samples   <- paste0(OUT_PREFIX, "sample_sheet.csv")
f_contrasts <- paste0(OUT_PREFIX, "contrasts.tsv")
f_truth     <- paste0(OUT_PREFIX, "true_de_genes.tsv")
f_input     <- "test_input.json"

set.seed(SEED)

rand_dna <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
revcomp <- function(x) {
  y <- chartr("ACGTacgt", "TGCAtgca", x)
  vapply(strsplit(y, NULL), function(s) paste(rev(s), collapse = ""), character(1))
}

# ---- Genes laid out along the chromosomes -----------------------------------
chr_names <- paste0("chr", seq_len(N_CHROMOSOMES))
per_chr   <- ceiling(N_GENES / N_CHROMOSOMES)
chr_len   <- setNames(integer(N_CHROMOSOMES), chr_names)
genes     <- vector("list", N_GENES)
gid <- 0L
for (ci in seq_len(N_CHROMOSOMES)) {
  pos <- 2000L
  for (j in seq_len(per_chr)) {
    gid <- gid + 1L
    if (gid > N_GENES) break
    n_ex   <- sample(2:4, 1)
    ex_len <- sample(150:400, n_ex, replace = TRUE)
    in_len <- sample(150:500, n_ex - 1, replace = TRUE)
    starts <- pos + c(0L, cumsum(ex_len[-n_ex] + in_len))
    ends   <- starts + ex_len - 1L
    genes[[gid]] <- list(id = sprintf("GENE%04d", gid), chr = chr_names[ci],
                         strand = sample(c("+", "-"), 1), starts = starts, ends = ends)
    pos <- max(ends) + sample(1000:3000, 1)
  }
  chr_len[ci] <- pos + 2000L
}
genes <- genes[seq_len(N_GENES)]

chr_seq <- vapply(chr_len, rand_dna, character(1))
names(chr_seq) <- chr_names

tx_seqs <- vapply(genes, function(g) {
  exons <- substring(chr_seq[[g$chr]], g$starts, g$ends)
  tx    <- paste(exons, collapse = "")
  if (g$strand == "-") revcomp(tx) else tx
}, character(1))
names(tx_seqs) <- vapply(genes, function(g) g$id, character(1))
tx_len <- nchar(tx_seqs)

# ---- Genome FASTA and GTF ---------------------------------------------------
fasta_lines <- character(0)
for (nm in chr_names) {
  s  <- chr_seq[[nm]]
  st <- seq(1L, nchar(s), by = 60L)
  fasta_lines <- c(fasta_lines, paste0(">", nm), substring(s, st, pmin(st + 59L, nchar(s))))
}
writeLines(fasta_lines, f_genome)

gtf_lines <- character(0)
for (g in genes) {
  attr_g <- sprintf('gene_id "%s"; gene_name "%s";', g$id, g$id)
  attr_t <- sprintf('gene_id "%s"; transcript_id "%s.1"; gene_name "%s";', g$id, g$id, g$id)
  gtf_lines <- c(
    gtf_lines,
    paste(g$chr, "test", "gene", min(g$starts), max(g$ends), ".", g$strand, ".", attr_g, sep = "\t"),
    paste(g$chr, "test", "transcript", min(g$starts), max(g$ends), ".", g$strand, ".", attr_t, sep = "\t"),
    paste(g$chr, "test", "exon", g$starts, g$ends, ".", g$strand, ".",
          sprintf('%s exon_number "%d";', attr_t, seq_along(g$starts)), sep = "\t")
  )
}
writeLines(gtf_lines, f_gtf)

cdna_lines <- character(0)
for (g in genes) {
  s_tx <- tx_seqs[[g$id]]
  st   <- seq(1L, nchar(s_tx), by = 60L)
  cdna_lines <- c(cdna_lines, sprintf(">%s.1 cdna gene:%s", g$id, g$id),
                  substring(s_tx, st, pmin(st + 59L, nchar(s_tx))))
}
writeLines(cdna_lines, f_cdna)

# ---- Expression levels, differential expression and batch effect -----------
base_mean  <- exp(rnorm(N_GENES, mean = LOG_MEAN_EXPRESSION, sd = SD_LOG_EXPRESSION))
candidates <- order(base_mean, decreasing = TRUE)[seq_len(N_GENES %/% 2)]
de_genes   <- sample(candidates, N_UP + N_DOWN)
true_lfc   <- numeric(N_GENES)
true_lfc[de_genes[seq_len(N_UP)]]                 <-  log2(FOLD_CHANGE)
true_lfc[de_genes[N_UP + seq_len(N_DOWN)]]        <- -log2(FOLD_CHANGE)
batch_effect <- rnorm(N_GENES, mean = 0, sd = BATCH_EFFECT_SD)
size_factor  <- runif(nrow(SAMPLES), 0.8, 1.2)

truth <- data.frame(gene_id = names(tx_seqs), base_mean = round(base_mean, 2),
                    true_log2FC_treated_vs_control = true_lfc, stringsAsFactors = FALSE)
write.table(truth, f_truth, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Reads ------------------------------------------------------------------
FILLER <- rand_dna(READ_LENGTH)

add_quality <- function(reads) {
  n   <- length(reads)
  mat <- matrix(unlist(strsplit(reads, NULL)), nrow = n, byrow = TRUE)
  pos <- seq_len(READ_LENGTH)
  q   <- matrix(round(rnorm(n * READ_LENGTH, mean = rep(38 - 0.15 * pos, each = n), sd = 3)), nrow = n)
  q   <- pmin(pmax(q, 2), 40)
  bad <- runif(n) < BAD_TAIL_FRACTION
  tail_pos <- (READ_LENGTH - 19L):READ_LENGTH
  q[bad, tail_pos] <- 8
  err <- matrix(runif(n * READ_LENGTH) < 10^(-q / 10), nrow = n)
  mat[err] <- sample(c("A", "C", "G", "T"), sum(err), replace = TRUE)
  list(seq  = apply(mat, 1, paste, collapse = ""),
       qual = apply(q, 1, function(r) rawToChar(as.raw(as.integer(r) + 33L))))
}

write_fastq <- function(path, ids, seqs, quals) {
  con <- gzfile(path, "w")
  on.exit(close(con))
  writeLines(as.vector(rbind(ids, seqs, rep("+", length(ids)), quals)), con)
}

reads_per_sample <- integer(nrow(SAMPLES))
reads1 <- character(nrow(SAMPLES))
reads2 <- character(nrow(SAMPLES))
for (k in seq_len(nrow(SAMPLES))) {
  mu <- base_mean * size_factor[k] *
    (if (SAMPLES$sample_type[k] != "control") 2^true_lfc else 1) *
    exp(batch_effect * (SAMPLES$batch[k] == "b2"))
  counts   <- rnbinom(N_GENES, mu = mu, size = NB_SIZE)
  gene_idx <- sample(rep(seq_len(N_GENES), counts))
  n        <- length(gene_idx)
  reads_per_sample[k] <- n

  flen <- round(rnorm(n, FRAGMENT_MEAN, FRAGMENT_SD))
  flen <- pmin(pmax(flen, FRAGMENT_MIN), tx_len[gene_idx])
  a    <- floor(runif(n) * (tx_len[gene_idx] - flen + 1)) + 1
  frag <- substring(tx_seqs[gene_idx], a, a + flen - 1)

  r1   <- substr(paste0(frag, ADAPTER_R1, FILLER), 1, READ_LENGTH)
  r2   <- substr(paste0(revcomp(frag), ADAPTER_R2, FILLER), 1, READ_LENGTH)
  swap <- if (STRANDEDNESS == "unstranded") runif(n) < 0.5 else rep(STRANDEDNESS == "reverse", n)
  m1   <- ifelse(swap, r2, r1)
  m2   <- ifelse(swap, r1, r2)

  name <- SAMPLES$name[k]
  reads1[k] <- paste0(OUT_PREFIX, name, "_R1.fastq.gz")
  q1 <- add_quality(m1)
  write_fastq(reads1[k], sprintf("@%s.%d 1:N:0:0", name, seq_len(n)), q1$seq, q1$qual)
  if (PAIRED_END) {
    reads2[k] <- paste0(OUT_PREFIX, name, "_R2.fastq.gz")
    q2 <- add_quality(m2)
    write_fastq(reads2[k], sprintf("@%s.%d 2:N:0:0", name, seq_len(n)), q2$seq, q2$qual)
  }
}

# ---- Sample sheet, contrasts and Data Input values --------------------------
sample_sheet <- data.frame(name = SAMPLES$name, reads = reads1, reads2 = reads2,
                           sample_type = SAMPLES$sample_type, batch = SAMPLES$batch,
                           stringsAsFactors = FALSE)
write.table(sample_sheet, f_samples, sep = ",", quote = FALSE, row.names = FALSE)

contrasts <- if (DESIGN == "two") {
  data.frame(
    contrast_name = c("treated_vs_control_batch", "treated_vs_control"),
    case          = c("treated", "treated"),
    control       = c("control", "control"),
    covariates    = c("batch", ""),
    description   = c("Treated versus control, adjusted for batch", "Treated versus control"),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    contrast_name = c("treatedA_vs_control", "treatedB_vs_control", "treated_any_vs_control"),
    case          = c("treatedA", "treatedB", "treatedA,treatedB"),
    control       = c("control", "control", "control"),
    covariates    = c("", "", "batch"),
    description   = c("Treatment A versus control", "Treatment B versus control",
                      "Both treatments versus control, adjusted for batch"),
    stringsAsFactors = FALSE
  )
}
write.table(contrasts, f_contrasts, sep = "\t", quote = FALSE, row.names = FALSE)

jsonlite::write_json(
  list(SAMPLE_SHEET = f_samples, CONTRASTS = f_contrasts, ALIGNER = ALIGNER,
       GENOME_ASSEMBLY = "", GENOME_FASTA = f_genome, GTF = f_gtf,
       CDNA_FASTA = f_cdna, ORGANISM = ORGANISM),
  f_input, pretty = TRUE, auto_unbox = TRUE
)

cat("Test data written to the working directory.\n")
cat("Genome: ", sum(chr_len), " bp on ", N_CHROMOSOMES, " chromosomes; ", N_GENES, " genes.\n", sep = "")
cat("Samples: ", nrow(SAMPLES), " (", if (PAIRED_END) "paired-end" else "single-end", ", ", STRANDEDNESS, "), ",
    min(reads_per_sample), " to ", max(reads_per_sample), " reads each.\n", sep = "")
cat("Groups: ", paste(unique(SAMPLES$sample_type), collapse = ", "), ".\n", sep = "")
cat("True DE genes (every treated group vs control): ", N_UP, " up, ", N_DOWN, " down; see ", f_truth, ".\n", sep = "")
cat("Data Input values written to ", f_input, ".\n", sep = "")