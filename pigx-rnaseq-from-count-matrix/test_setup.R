#!/usr/bin/env Rscript
# Generates a small synthetic dataset for testing the RNAseq from count matrix recipe:
# a gene count matrix, a sample sheet, a contrast table, a gene annotation (GTF), a table of the
# true differential expression, and test_input.json with values for the Data Input variables.
#
# Without arguments it writes a tab-delimited matrix with two groups. Variants:
#   Rscript generate_test_data_counts.R --groups three --format csv
#   --groups  two (default: control, treated) or three (control, treatedA, treatedB)
#   --format  tsv (default) or csv (comma-delimited, with quoted fields)
# The organism is a placeholder: the genes are synthetic, so GO term enrichment finds nothing.

suppressWarnings(suppressPackageStartupMessages(library(jsonlite)))

# Test data settings
SEED          <- 42
N_GENES       <- 1000
N_CHROMOSOMES <- 2
OUT_PREFIX    <- "test_"

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default, allowed) {
  hit <- which(args == paste0("--", name))
  value <- if (length(hit) == 1 && length(args) > hit) args[hit + 1] else default
  if (!(value %in% allowed)) stop("--", name, " must be one of: ", paste(allowed, collapse = ", "))
  value
}
DESIGN <- get_arg("groups", "two", c("two", "three"))
FORMAT <- get_arg("format", "tsv", c("tsv", "csv"))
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
LOG_MEAN_EXPRESSION <- 5
SD_LOG_EXPRESSION   <- 1.2
N_UP                <- 30
N_DOWN              <- 30
FOLD_CHANGE         <- 4
BATCH_EFFECT_SD     <- 0.3
NB_SIZE             <- 20

f_matrix    <- paste0(OUT_PREFIX, "count_matrix.", FORMAT)
f_gtf       <- paste0(OUT_PREFIX, "annotation.gtf")
f_samples   <- paste0(OUT_PREFIX, "sample_sheet.csv")
f_contrasts <- paste0(OUT_PREFIX, "contrasts.tsv")
f_truth     <- paste0(OUT_PREFIX, "true_de_genes.tsv")
f_input     <- "test_input.json"

set.seed(SEED)

# ---- Gene annotation: genes laid out along the chromosomes ------------------
chr_names <- paste0("chr", seq_len(N_CHROMOSOMES))
per_chr   <- ceiling(N_GENES / N_CHROMOSOMES)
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
    genes[[gid]] <- list(id = sprintf("GENE%04d", gid), name = sprintf("SYM%04d", gid), chr = chr_names[ci],
                         strand = sample(c("+", "-"), 1), starts = starts, ends = ends)
    pos <- max(ends) + sample(1000:3000, 1)
  }
}
genes <- genes[seq_len(N_GENES)]
gene_ids <- vapply(genes, function(g) g$id, character(1))

gtf_lines <- character(0)
for (g in genes) {
  attr_g <- sprintf('gene_id "%s"; gene_name "%s";', g$id, g$name)
  attr_t <- sprintf('gene_id "%s"; transcript_id "%s.1"; gene_name "%s";', g$id, g$id, g$name)
  gtf_lines <- c(
    gtf_lines,
    paste(g$chr, "test", "gene", min(g$starts), max(g$ends), ".", g$strand, ".", attr_g, sep = "\t"),
    paste(g$chr, "test", "transcript", min(g$starts), max(g$ends), ".", g$strand, ".", attr_t, sep = "\t"),
    paste(g$chr, "test", "exon", g$starts, g$ends, ".", g$strand, ".",
          sprintf('%s exon_number "%d";', attr_t, seq_along(g$starts)), sep = "\t")
  )
}
writeLines(gtf_lines, f_gtf)

# ---- Expression levels, differential expression and batch effect ------------
base_mean  <- exp(rnorm(N_GENES, mean = LOG_MEAN_EXPRESSION, sd = SD_LOG_EXPRESSION))
candidates <- order(base_mean, decreasing = TRUE)[seq_len(N_GENES %/% 2)]
de_genes   <- sample(candidates, N_UP + N_DOWN)
true_lfc   <- numeric(N_GENES)
true_lfc[de_genes[seq_len(N_UP)]]          <-  log2(FOLD_CHANGE)
true_lfc[de_genes[N_UP + seq_len(N_DOWN)]] <- -log2(FOLD_CHANGE)
batch_effect <- rnorm(N_GENES, mean = 0, sd = BATCH_EFFECT_SD)
size_factor  <- runif(nrow(SAMPLES), 0.8, 1.2)

truth <- data.frame(gene_id = gene_ids, base_mean = round(base_mean, 2),
                    true_log2FC_treated_vs_control = true_lfc, stringsAsFactors = FALSE)
write.table(truth, f_truth, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Count matrix: negative binomial counts, genes in rows, samples in columns
count_cols <- lapply(seq_len(nrow(SAMPLES)), function(k) {
  mu <- base_mean * size_factor[k] *
    (if (SAMPLES$sample_type[k] != "control") 2^true_lfc else 1) *
    exp(batch_effect * (SAMPLES$batch[k] == "b2"))
  rnbinom(N_GENES, mu = mu, size = NB_SIZE)
})
count_matrix <- data.frame(gene_id = gene_ids, do.call(cbind, count_cols), stringsAsFactors = FALSE)
colnames(count_matrix) <- c("gene_id", SAMPLES$name)
if (FORMAT == "tsv") {
  write.table(count_matrix, f_matrix, sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  write.csv(count_matrix, f_matrix, row.names = FALSE)
}

# ---- Sample sheet, contrasts and Data Input values --------------------------
write.table(SAMPLES, f_samples, sep = ",", quote = FALSE, row.names = FALSE)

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
  list(COUNT_MATRIX = f_matrix, SAMPLE_SHEET = f_samples, CONTRASTS = f_contrasts,
       GTF = f_gtf, ORGANISM = ORGANISM),
  f_input, pretty = TRUE, auto_unbox = TRUE
)

lib_sizes <- colSums(count_matrix[, -1])
cat("Test data written to the working directory.\n")
cat("Count matrix: ", N_GENES, " genes x ", nrow(SAMPLES), " samples (", FORMAT, "), ",
    min(lib_sizes), " to ", max(lib_sizes), " counts per sample.\n", sep = "")
cat("Groups: ", paste(unique(SAMPLES$sample_type), collapse = ", "), ".\n", sep = "")
cat("True DE genes (every treated group vs control): ", N_UP, " up, ", N_DOWN, " down; see ", f_truth, ".\n", sep = "")
cat("Data Input values written to ", f_input, ".\n", sep = "")