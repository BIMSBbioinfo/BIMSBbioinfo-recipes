#!/usr/bin/env Rscript
# Writes test_input.json with values for the Data Input variables of the PocketVina docking recipe.
# No input files are needed: the proteins are resolved by name and the molecules are resolved
# through PubChem when the recipe runs. Variants:
#   Rscript generate_test_data_pocketvina.R --proteins "EGFR,ABL1" --molecules "imatinib,gefitinib"
#   --proteins   gene symbols, protein names, UniProt accessions, PDB IDs or structure file names, separated by commas
#   --molecules  drug names, PubChem or ChEMBL IDs or SMILES, separated by commas
#   --species    species name or NCBI taxonomy ID (default Homo sapiens)

suppressWarnings(suppressPackageStartupMessages(library(jsonlite)))

# Test data settings
DEFAULT_PROTEINS  <- "EGFR"
DEFAULT_MOLECULES <- "osimertinib,gefitinib,erlotinib,lapatinib,afatinib"
DEFAULT_SPECIES   <- "Homo sapiens"
OUT_FILE          <- "test_input.json"

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  hit <- which(args == paste0("--", name))
  if (length(hit) == 1 && length(args) > hit) args[hit + 1] else default
}

values <- list(
  PROTEINS  = get_arg("proteins", DEFAULT_PROTEINS),
  MOLECULES = get_arg("molecules", DEFAULT_MOLECULES),
  SPECIES   = get_arg("species", DEFAULT_SPECIES)
)
jsonlite::write_json(values, OUT_FILE, pretty = TRUE, auto_unbox = TRUE)

count_items <- function(text) length(strsplit(text, ",")[[1]])
cat("Data Input values written to ", OUT_FILE, ".\n", sep = "")
cat(count_items(values$PROTEINS), " protein(s), ", count_items(values$MOLECULES), " molecule(s), species ", values$SPECIES, ".\n", sep = "")