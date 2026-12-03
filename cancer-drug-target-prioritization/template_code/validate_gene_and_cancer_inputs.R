#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required but is not installed.", call. = FALSE)
}

# ---------------------------------------------------------------------
# Workflow project structure
# ---------------------------------------------------------------------

project_dirs <- c(
  "config",
  "data/raw",
  "data/cached",
  "data/cached/depmap",
  "data/cached/gdc",
  "data/cached/expression",
  "data/cached/open_targets",
  "data/cached/chembl",
  "data/cached/literature",
  "data/processed",
  "src/identifiers",
  "src/depmap",
  "src/gdc",
  "src/expression",
  "src/open_targets",
  "src/chembl",
  "src/literature",
  "src/scoring",
  "src/reporting",
  "prompts/literature_extraction",
  "tests",
  "notebooks",
  "outputs"
)

for (d in project_dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

RAW_INPUT_REQUEST <- "data/raw/input_request.json"
RAW_INPUT_GENES <- "data/raw/input_genes.tsv"

VALIDATED_TARGETS <- "data/processed/validated_targets.tsv"
VALIDATED_SYMBOLS <- "data/processed/validated_gene_symbols.txt"
VALIDATED_CONTEXT <- "data/processed/validated_cancer_context.json"
INPUT_FILE_MANIFEST <- "data/processed/input_file_manifest.tsv"
SOURCE_RELEASES_VALIDATED <- "data/processed/source_releases_validated.tsv"
VALIDATION_ISSUES <- "data/processed/validation_issues.csv"
VALIDATION_SUMMARY <- "data/processed/validation_summary.json"

INPUT_VALIDATION_REPORT <- "outputs/input_validation_report.html"

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

issues <- list()

add_issue <- function(level, source, item, message) {
  issues[[length(issues) + 1]] <<- data.frame(
    level = level,
    source = source,
    item = as.character(item),
    message = message,
    stringsAsFactors = FALSE
  )
}

scalar <- function(x, default = "") {
  if (is.null(x)) {
    return(default)
  }
  if (length(x) == 0) {
    return(default)
  }
  if (is.list(x) && !is.data.frame(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) {
        return(scalar(x[[key]], default))
      }
    }
    return(default)
  }
  as.character(x[[1]])
}

get_input_value <- function(inputs, key, default = "") {
  if (!is.null(inputs[[key]])) {
    return(scalar(inputs[[key]], default))
  }
  default
}

norm_text <- function(x) {
  trimws(as.character(x))
}

normalize_gene_key <- function(x) {
  toupper(trimws(as.character(x)))
}

normalize_modality <- function(x) {
  raw <- tolower(trimws(as.character(x)))
  raw <- gsub("[ -]+", "_", raw)

  if (raw %in% c("", "none", "any", "all", "not_specified", "unspecified")) {
    return("any")
  }
  if (raw %in% c("small_molecule", "small_molecule_inhibitor", "inhibitor", "drug")) {
    return("small_molecule")
  }
  if (raw %in% c("degrader", "protein_degrader", "protac", "molecular_glue")) {
    return("protein_degrader")
  }
  if (raw %in% c("antibody", "monoclonal_antibody", "mab")) {
    return("antibody")
  }
  if (raw %in% c("adc", "antibody_drug_conjugate")) {
    return("antibody_drug_conjugate")
  }
  if (raw %in% c("car_t", "cart", "car-t")) {
    return("car_t")
  }
  if (raw %in% c("bispecific", "bispecific_antibody")) {
    return("bispecific_antibody")
  }
  if (raw %in% c("tcr", "tcr_t", "tcr_therapy")) {
    return("tcr")
  }
  if (raw %in% c("neoantigen", "neoantigens")) {
    return("neoantigen")
  }
  if (raw %in% c("rna", "rna_therapy", "sirna", "antisense")) {
    return("rna_therapy")
  }
  if (raw %in% c("gene_therapy")) {
    return("gene_therapy")
  }

  raw
}

detect_delimiter <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  if (length(first) == 0) {
    return("\t")
  }
  if (grepl("\t", first)) {
    return("\t")
  }
  if (grepl(",", first)) {
    return(",")
  }
  "\t"
}

read_table_file <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "FILE", path, paste0("Required file does not exist: ", path))
    }
    return(data.frame())
  }

  delim <- detect_delimiter(path)

  tryCatch(
    read.table(
      path,
      sep = delim,
      header = TRUE,
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE,
      check.names = FALSE,
      fill = TRUE
    ),
    error = function(e) {
      add_issue("ERROR", "FILE", path, paste0("Could not read table: ", conditionMessage(e)))
      data.frame()
    }
  )
}

write_tsv <- function(path, rows, fieldnames = NULL) {
  if (is.data.frame(rows)) {
    df <- rows
  } else if (is.list(rows)) {
    if (length(rows) == 0) {
      if (is.null(fieldnames)) {
        df <- data.frame()
      } else {
        df <- as.data.frame(setNames(rep(list(character()), length(fieldnames)), fieldnames))
      }
    } else {
      if (is.null(fieldnames)) {
        fieldnames <- unique(unlist(lapply(rows, names)))
      }
      df <- do.call(
        rbind,
        lapply(rows, function(row) {
          as.data.frame(
            as.list(setNames(
              vapply(fieldnames, function(f) scalar(row[[f]], ""), character(1)),
              fieldnames
            )),
            stringsAsFactors = FALSE
          )
        })
      )
    }
  } else {
    df <- data.frame()
  }

  if (!is.null(fieldnames)) {
    for (f in fieldnames) {
      if (!f %in% names(df)) {
        df[[f]] <- ""
      }
    }
    df <- df[, fieldnames, drop = FALSE]
  }

  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
}

write_csv <- function(path, rows, fieldnames = NULL) {
  if (is.data.frame(rows)) {
    df <- rows
  } else if (is.list(rows)) {
    if (length(rows) == 0) {
      df <- data.frame()
    } else {
      if (is.null(fieldnames)) {
        fieldnames <- unique(unlist(lapply(rows, names)))
      }
      df <- do.call(
        rbind,
        lapply(rows, function(row) {
          as.data.frame(
            as.list(setNames(
              vapply(fieldnames, function(f) scalar(row[[f]], ""), character(1)),
              fieldnames
            )),
            stringsAsFactors = FALSE
          )
        })
      )
    }
  } else {
    df <- data.frame()
  }

  if (!is.null(fieldnames) && length(fieldnames) > 0) {
    for (f in fieldnames) {
      if (!f %in% names(df)) {
        df[[f]] <- ""
      }
    }
    df <- df[, fieldnames, drop = FALSE]
  }

  write.csv(df, file = path, row.names = FALSE, quote = TRUE)
}

first_existing_field <- function(df, candidates) {
  for (candidate in candidates) {
    if (candidate %in% colnames(df)) {
      return(candidate)
    }
  }
  NA_character_
}

existing_fields <- function(df, candidates) {
  candidates[candidates %in% colnames(df)]
}

pick <- function(row, names, default = "") {
  for (name in names) {
    if (!is.null(row[[name]]) && !is.na(row[[name]]) && trimws(as.character(row[[name]])) != "") {
      return(trimws(as.character(row[[name]])))
    }
  }
  default
}

split_aliases <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x) || trimws(as.character(x)) == "") {
    return(character())
  }

  raw <- as.character(x)
  parts <- unlist(strsplit(raw, "[|;,]"))
  parts <- trimws(parts)
  parts[parts != ""]
}

json_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", "\\\\n", x)
  x
}

yaml_scalar <- function(x) {
  if (is.null(x)) {
    return("null")
  }
  if (is.logical(x)) {
    return(ifelse(isTRUE(x), "true", "false"))
  }
  if (is.numeric(x)) {
    return(as.character(x))
  }

  s <- as.character(x)
  if (s == "") {
    return("\"\"")
  }
  if (grepl("[:#\\[\\]\\{\\},&*]|^[-?]|\\s$", s) || grepl("^\\s", s)) {
    s <- gsub("\"", "\\\"", s)
    return(paste0("\"", s, "\""))
  }
  s
}

json_to_yaml_lines <- function(x, indent = 0) {
  prefix <- paste(rep(" ", indent), collapse = "")
  lines <- character()

  if (is.data.frame(x)) {
    x <- lapply(seq_len(nrow(x)), function(i) as.list(x[i, , drop = FALSE]))
  }

  if (is.list(x) && !is.null(names(x)) && any(names(x) != "")) {
    for (key in names(x)) {
      value <- x[[key]]
      if (is.list(value) && length(value) > 0) {
        lines <- c(lines, paste0(prefix, key, ":"))
        lines <- c(lines, json_to_yaml_lines(value, indent + 2))
      } else if (length(value) > 1) {
        lines <- c(lines, paste0(prefix, key, ":"))
        for (v in value) {
          lines <- c(lines, paste0(prefix, "  - ", yaml_scalar(v)))
        }
      } else {
        lines <- c(lines, paste0(prefix, key, ": ", yaml_scalar(value)))
      }
    }
  } else if (is.list(x)) {
    for (value in x) {
      if (is.list(value)) {
        lines <- c(lines, paste0(prefix, "-"))
        lines <- c(lines, json_to_yaml_lines(value, indent + 2))
      } else {
        lines <- c(lines, paste0(prefix, "- ", yaml_scalar(value)))
      }
    }
  } else {
    lines <- c(lines, paste0(prefix, yaml_scalar(x)))
  }

  lines
}

copy_or_convert_config <- function(source, destination, input_name) {
  if (!file.exists(source)) {
    add_issue("ERROR", input_name, source, paste0("Required configuration file does not exist: ", source))
    return(FALSE)
  }

  ext <- tolower(tools::file_ext(source))

  ok <- tryCatch({
    if (input_name == "SCORING_CONFIG" && ext == "json") {
      parsed <- jsonlite::fromJSON(source, simplifyVector = FALSE)
      yaml_lines <- json_to_yaml_lines(parsed)
      writeLines(yaml_lines, con = destination, useBytes = TRUE)
    } else {
      file.copy(source, destination, overwrite = TRUE)
    }
    TRUE
  }, error = function(e) {
    add_issue(
      "ERROR",
      input_name,
      source,
      paste0("Could not copy or convert configuration file: ", conditionMessage(e))
    )
    FALSE
  })

  ok
}

status_from_issues <- function(issues_df) {
  if (nrow(issues_df) == 0) {
    return("PASS")
  }
  if (any(issues_df$level == "ERROR")) {
    return("FAIL")
  }
  if (any(issues_df$level == "WARNING")) {
    return("WARNING")
  }
  "PASS"
}

escape_html <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

parse_gene_string <- function(x) {
  x <- gsub("[\r\n\t,;]+", "\n", as.character(x))
  genes <- trimws(unlist(strsplit(x, "\n")))
  genes[genes != ""]
}

read_gene_inputs <- function(gene_input) {
  gene_input <- trimws(as.character(gene_input))

  if (file.exists(gene_input)) {
    lines <- readLines(gene_input, warn = FALSE)
    lines <- trimws(lines)
    lines <- lines[lines != ""]
    if (length(lines) == 0) {
      return(data.frame(
        input_order = integer(),
        original_input = character(),
        normalized_input = character(),
        source_gene_column = character(),
        stringsAsFactors = FALSE
      ))
    }

    first <- lines[1]
    lower_first <- tolower(first)

    has_header <- grepl("gene|symbol|target", lower_first)
    has_delimiter <- grepl("\t|,", first)

    if (has_header && has_delimiter) {
      gene_table <- read_table_file(gene_input, required = TRUE)
      gene_col <- first_existing_field(
        gene_table,
        c("gene", "gene_symbol", "symbol", "target", "target_gene", "input_gene", "approved_symbol")
      )

      if (is.na(gene_col)) {
        add_issue(
          "ERROR",
          "GENE_LIST",
          gene_input,
          "Gene list table must contain one of: gene, gene_symbol, symbol, target, target_gene, input_gene, approved_symbol."
        )
        genes <- character()
      } else {
        genes <- trimws(as.character(gene_table[[gene_col]]))
        genes <- genes[genes != ""]
      }
    } else if (has_header && !has_delimiter && length(lines) > 1) {
      genes <- lines[-1]
      gene_col <- "line"
    } else {
      genes <- unlist(lapply(lines, parse_gene_string))
      gene_col <- "line"
    }
  } else {
    genes <- parse_gene_string(gene_input)
    gene_col <- "GENE_LIST"
  }

  data.frame(
    input_order = seq_along(genes),
    original_input = genes,
    normalized_input = normalize_gene_key(genes),
    source_gene_column = gene_col,
    stringsAsFactors = FALSE
  )
}

is_true_value <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "t", "yes", "y", "1", "protein_coding", "protein-coding")
}

protein_coding_status_from_row <- function(row, type_col, coding_col) {
  if (!is.na(coding_col)) {
    coding_value <- pick(row, coding_col)
    if (coding_value != "") {
      if (is_true_value(coding_value)) {
        return("protein_coding")
      }
      return("not_protein_coding")
    }
  }

  if (!is.na(type_col)) {
    gene_type <- tolower(pick(row, type_col))
    if (grepl("protein", gene_type)) {
      return("protein_coding")
    }
    if (gene_type != "") {
      return("not_protein_coding")
    }
  }

  "unknown"
}

# ---------------------------------------------------------------------
# Read input.json
# ---------------------------------------------------------------------

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

inputs <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

gene_list_input <- get_input_value(inputs, "GENE_LIST", "input/targets/candidate_targets.tsv")
cancer_type <- norm_text(get_input_value(inputs, "CANCER_TYPE", "lung adenocarcinoma"))
raw_modality <- norm_text(get_input_value(inputs, "TREATMENT_MODALITY", "any"))
requested_modality <- normalize_modality(raw_modality)
scoring_profile_version <- norm_text(get_input_value(inputs, "SCORING_PROFILE_VERSION", "default"))

if (scoring_profile_version == "") {
  scoring_profile_version <- "default"
}

supported_modalities <- c(
  "any",
  "small_molecule",
  "protein_degrader",
  "antibody",
  "antibody_drug_conjugate"
)

deferred_modalities <- c(
  "car_t",
  "bispecific_antibody",
  "tcr",
  "neoantigen",
  "rna_therapy",
  "gene_therapy",
  "cell_therapy"
)

if (!requested_modality %in% c(supported_modalities, deferred_modalities)) {
  add_issue(
    "WARNING",
    "TREATMENT_MODALITY",
    raw_modality,
    paste0("Unrecognized modality. Continuing with normalized value: ", requested_modality)
  )
}

if (requested_modality %in% deferred_modalities) {
  add_issue(
    "ERROR",
    "TREATMENT_MODALITY",
    raw_modality,
    paste0(
      "The requested modality requires a later modality-specific branch and is outside the current workflow scope: ",
      requested_modality
    )
  )
}

if (cancer_type == "") {
  add_issue("ERROR", "CANCER_TYPE", "", "Cancer type is required.")
}

# ---------------------------------------------------------------------
# Required files
# ---------------------------------------------------------------------

required_files <- list(
  SCORING_CONFIG = list(
    path = get_input_value(inputs, "SCORING_CONFIG", "input/config/scoring_config.json"),
    project_location = "config/scoring_config.yaml"
  ),
  CANCER_MAPPINGS = list(
    path = get_input_value(inputs, "CANCER_MAPPINGS", "input/config/cancer_mappings.tsv"),
    project_location = "config/cancer_mappings.tsv"
  ),
  CRITICAL_TISSUES = list(
    path = get_input_value(inputs, "CRITICAL_TISSUES", "input/config/critical_tissues.tsv"),
    project_location = "config/critical_tissues.tsv"
  ),
  MECHANISM_RULES = list(
    path = get_input_value(inputs, "MECHANISM_RULES", "input/config/mechanism_rules.tsv"),
    project_location = "config/mechanism_rules.tsv"
  ),
  LITERATURE_EXTRACTION_SCHEMA = list(
    path = get_input_value(inputs, "LITERATURE_EXTRACTION_SCHEMA", "input/config/literature_extraction_schema.json"),
    project_location = "prompts/literature_extraction/literature_extraction_schema.json"
  ),
  HGNC_REFERENCE = list(
    path = get_input_value(inputs, "HGNC_REFERENCE", "input/reference/hgnc_reference.tsv"),
    project_location = "data/raw/hgnc_reference.tsv"
  ),
  SOURCE_RELEASES = list(
    path = get_input_value(inputs, "SOURCE_RELEASES", "input/reference/source_releases.tsv"),
    project_location = "data/raw/source_releases.tsv"
  ),
  DEPMAP_CELL_METADATA = list(
    path = get_input_value(inputs, "DEPMAP_CELL_METADATA", "input/depmap/depmap_cell_metadata.tsv"),
    project_location = "data/cached/depmap/depmap_cell_metadata.tsv"
  ),
  DEPMAP_GENE_EFFECT = list(
    path = get_input_value(inputs, "DEPMAP_GENE_EFFECT", "input/depmap/depmap_gene_effect.tsv"),
    project_location = "data/cached/depmap/depmap_gene_effect.tsv"
  ),
  DEPMAP_DEPENDENCY_PROBABILITY = list(
    path = get_input_value(inputs, "DEPMAP_DEPENDENCY_PROBABILITY", "input/depmap/depmap_dependency_probability.tsv"),
    project_location = "data/cached/depmap/depmap_dependency_probability.tsv"
  ),
  DEPMAP_COMMON_ESSENTIALS = list(
    path = get_input_value(inputs, "DEPMAP_COMMON_ESSENTIALS", "input/depmap/common_essential_genes.tsv"),
    project_location = "data/cached/depmap/common_essential_genes.tsv"
  ),
  TCGA_GDC_PATIENT_GENOMICS = list(
    path = get_input_value(inputs, "TCGA_GDC_PATIENT_GENOMICS", "input/gdc/tcga_gdc_patient_genomics.tsv"),
    project_location = "data/cached/gdc/tcga_gdc_patient_genomics.tsv"
  ),
  TUMOR_NORMAL_RNA = list(
    path = get_input_value(inputs, "TUMOR_NORMAL_RNA", "input/expression/tumor_normal_rna.tsv"),
    project_location = "data/cached/expression/tumor_normal_rna.tsv"
  ),
  NORMAL_TISSUE_SAFETY = list(
    path = get_input_value(inputs, "NORMAL_TISSUE_SAFETY", "input/safety/normal_tissue_protein_safety.tsv"),
    project_location = "data/cached/expression/normal_tissue_protein_safety.tsv"
  ),
  OPEN_TARGETS_EVIDENCE = list(
    path = get_input_value(inputs, "OPEN_TARGETS_EVIDENCE", "input/open_targets/open_targets_evidence.tsv"),
    project_location = "data/cached/open_targets/open_targets_evidence.tsv"
  ),
  CHEMBL_ACTIVITY = list(
    path = get_input_value(inputs, "CHEMBL_ACTIVITY", "input/chembl/chembl_activity.tsv"),
    project_location = "data/cached/chembl/chembl_activity.tsv"
  ),
  PUBMED_RETRIEVAL_QUERIES = list(
    path = get_input_value(inputs, "PUBMED_RETRIEVAL_QUERIES", "input/literature/pubmed_retrieval_queries.tsv"),
    project_location = "data/cached/literature/pubmed_retrieval_queries.tsv"
  ),
  PUBMED_LITERATURE_CACHE = list(
    path = get_input_value(inputs, "PUBMED_LITERATURE_CACHE", "input/literature/pubmed_literature_cache.tsv"),
    project_location = "data/cached/literature/pubmed_literature_cache.tsv"
  ),
  BENCHMARK_TARGET_SET = list(
    path = get_input_value(inputs, "BENCHMARK_TARGET_SET", "input/benchmarks/benchmark_target_set.tsv"),
    project_location = "tests/benchmark_target_set.tsv"
  )
)

manifest_rows <- list()

for (input_name in names(required_files)) {
  source_path <- required_files[[input_name]]$path
  destination <- required_files[[input_name]]$project_location
  exists <- file.exists(source_path)

  if (!exists) {
    add_issue("ERROR", input_name, source_path, paste0("Required input file does not exist: ", source_path))
  } else {
    if (input_name %in% c("SCORING_CONFIG", "CANCER_MAPPINGS", "CRITICAL_TISSUES", "MECHANISM_RULES", "LITERATURE_EXTRACTION_SCHEMA")) {
      copy_or_convert_config(source_path, destination, input_name)
    } else {
      ok <- tryCatch(
        file.copy(source_path, destination, overwrite = TRUE),
        error = function(e) {
          add_issue("ERROR", input_name, source_path, paste0("Could not copy input file: ", conditionMessage(e)))
          FALSE
        }
      )
      if (!isTRUE(ok)) {
        add_issue("ERROR", input_name, source_path, paste0("Could not copy input file to ", destination))
      }
    }
  }

  manifest_rows[[length(manifest_rows) + 1]] <- data.frame(
    input_name = input_name,
    input_path = source_path,
    exists = ifelse(exists, "yes", "no"),
    size_bytes = ifelse(exists, as.character(file.info(source_path)$size), ""),
    project_location = destination,
    stringsAsFactors = FALSE
  )
}

manifest_df <- do.call(rbind, manifest_rows)
write_tsv(INPUT_FILE_MANIFEST, manifest_df)

# ---------------------------------------------------------------------
# Raw request record
# ---------------------------------------------------------------------

input_request <- list(
  gene_list_input = gene_list_input,
  requested_cancer_type = cancer_type,
  requested_modality_raw = raw_modality,
  requested_modality_normalized = requested_modality,
  scoring_profile_version = scoring_profile_version,
  workflow_scope = list(
    supported_gene_scope = "protein_coding_human_genes",
    supported_cancer_scope = "TCGA cancer types and DepMap cancer lineages",
    supported_modalities = supported_modalities,
    deferred_modalities = deferred_modalities,
    ranking_method = "transparent_rule_based"
  ),
  input_json = inputs
)

writeLines(
  jsonlite::toJSON(input_request, pretty = TRUE, auto_unbox = TRUE, null = "null"),
  con = RAW_INPUT_REQUEST
)

# ---------------------------------------------------------------------
# Gene input parsing
# ---------------------------------------------------------------------

candidate_rows <- read_gene_inputs(gene_list_input)

if (nrow(candidate_rows) == 0) {
  add_issue("ERROR", "GENE_LIST", gene_list_input, "No target genes were found.")
}

write_tsv(
  RAW_INPUT_GENES,
  candidate_rows,
  c("input_order", "original_input", "normalized_input", "source_gene_column")
)

# ---------------------------------------------------------------------
# Cancer mapping check
# ---------------------------------------------------------------------

cancer_mapping_path <- required_files$CANCER_MAPPINGS$path
cancer_mapping <- read_table_file(cancer_mapping_path, required = TRUE)

matched_cancer <- data.frame()

if (nrow(cancer_mapping) > 0) {
  cancer_name_cols <- existing_fields(
    cancer_mapping,
    c("requested_cancer_type", "cancer_type", "normalized_cancer_name", "cancer_name")
  )

  if (length(cancer_name_cols) == 0) {
    add_issue("ERROR", "CANCER_MAPPINGS", cancer_mapping_path, "Cancer mapping table has no recognizable cancer-name column.")
  } else {
    matches <- rep(FALSE, nrow(cancer_mapping))
    for (col in cancer_name_cols) {
      matches <- matches | tolower(trimws(cancer_mapping[[col]])) == tolower(cancer_type)
    }

    if (!any(matches)) {
      add_issue(
        "ERROR",
        "CANCER_TYPE",
        cancer_type,
        "Requested cancer type was not found in the reviewed cancer mapping table."
      )
    } else {
      matched_cancer <- cancer_mapping[which(matches)[1], , drop = FALSE]
    }
  }
}

# ---------------------------------------------------------------------
# HGNC validation
# ---------------------------------------------------------------------

hgnc_path <- required_files$HGNC_REFERENCE$path
hgnc <- read_table_file(hgnc_path, required = TRUE)

validated_targets <- list()
seen_approved_symbols <- character()

if (nrow(hgnc) > 0 && nrow(candidate_rows) > 0) {
  approved_col <- first_existing_field(hgnc, c("approved_symbol", "symbol", "hgnc_symbol", "gene_symbol"))
  hgnc_id_col <- first_existing_field(hgnc, c("hgnc_id", "HGNC ID", "hgnc"))
  ensembl_col <- first_existing_field(hgnc, c("ensembl_gene_id", "ensembl_id", "ensembl"))
  entrez_col <- first_existing_field(hgnc, c("entrez_gene_id", "entrez_id", "entrez"))
  name_col <- first_existing_field(hgnc, c("gene_name", "name", "approved_name"))
  type_col <- first_existing_field(hgnc, c("gene_type", "locus_type", "locus_group"))
  coding_col <- first_existing_field(hgnc, c("is_protein_coding", "protein_coding", "protein_coding_status"))

  alias_cols <- existing_fields(
    hgnc,
    c(
      "alias_symbol",
      "alias_symbols",
      "aliases",
      "alias",
      "previous_symbols",
      "previous_symbol",
      "prev_symbol",
      "prev_symbols",
      "hgnc_alias_symbol",
      "hgnc_previous_symbol"
    )
  )

  family_col <- first_existing_field(hgnc, c("target_family", "gene_family", "family"))
  benchmark_class_col <- first_existing_field(hgnc, c("benchmark_class"))
  benchmark_note_col <- first_existing_field(hgnc, c("benchmark_note"))

  if (is.na(approved_col)) {
    add_issue("ERROR", "HGNC_REFERENCE", hgnc_path, "HGNC reference must contain an approved symbol column.")
  } else {
    hgnc_rows <- lapply(seq_len(nrow(hgnc)), function(i) as.list(hgnc[i, , drop = FALSE]))

    approved_lookup <- list()
    alias_lookup <- list()

    for (row in hgnc_rows) {
      approved_symbol <- pick(row, approved_col)
      if (approved_symbol == "") {
        next
      }

      approved_lookup[[normalize_gene_key(approved_symbol)]] <- row

      all_aliases <- character()
      for (alias_col in alias_cols) {
        all_aliases <- c(all_aliases, split_aliases(row[[alias_col]]))
      }

      all_aliases <- unique(all_aliases)

      for (alias in all_aliases) {
        key <- normalize_gene_key(alias)
        if (key == "") {
          next
        }
        if (is.null(alias_lookup[[key]])) {
          alias_lookup[[key]] <- list()
        }
        alias_lookup[[key]][[length(alias_lookup[[key]]) + 1]] <- row
      }
    }

    for (i in seq_len(nrow(candidate_rows))) {
      original_gene <- candidate_rows$original_input[i]
      normalized_input <- candidate_rows$normalized_input[i]

      hgnc_row <- NULL
      mapping_status <- ""
      mapping_warning <- ""

      if (!is.null(approved_lookup[[normalized_input]])) {
        hgnc_row <- approved_lookup[[normalized_input]]
        mapping_status <- "approved_symbol"
      } else if (!is.null(alias_lookup[[normalized_input]])) {
        alias_rows <- alias_lookup[[normalized_input]]
        alias_symbols <- unique(vapply(alias_rows, function(row) pick(row, approved_col), character(1)))
        alias_symbols <- alias_symbols[alias_symbols != ""]

        if (length(alias_symbols) == 1) {
          hgnc_row <- alias_rows[[1]]
          mapping_status <- "unique_alias"
          mapping_warning <- "Input gene was mapped through a unique HGNC alias or previous symbol."
        } else {
          add_issue(
            "ERROR",
            "GENE_LIST",
            original_gene,
            paste0(
              "Ambiguous HGNC alias maps to multiple approved symbols: ",
              paste(alias_symbols, collapse = ", ")
            )
          )
          next
        }
      } else {
        add_issue(
          "ERROR",
          "GENE_LIST",
          original_gene,
          "Gene symbol was not found in the HGNC approved-symbol, alias, or previous-symbol reference."
        )
        next
      }

      approved_symbol <- pick(hgnc_row, approved_col)
      protein_status <- protein_coding_status_from_row(hgnc_row, type_col, coding_col)
      gene_type <- if (!is.na(type_col)) pick(hgnc_row, type_col) else protein_status

      if (protein_status == "not_protein_coding") {
        add_issue(
          "ERROR",
          "GENE_LIST",
          original_gene,
          paste0("Gene is outside the workflow scope because it is not protein-coding: ", approved_symbol)
        )
      }

      if (protein_status == "unknown") {
        add_issue(
          "ERROR",
          "HGNC_REFERENCE",
          approved_symbol,
          "Protein-coding status could not be determined from the HGNC reference."
        )
      }

      if (approved_symbol %in% seen_approved_symbols) {
        add_issue(
          "WARNING",
          "GENE_LIST",
          original_gene,
          paste0("Duplicate input maps to already retained target: ", approved_symbol)
        )
        next
      }

      seen_approved_symbols <- c(seen_approved_symbols, approved_symbol)

      validated_targets[[length(validated_targets) + 1]] <- data.frame(
        input_order = candidate_rows$input_order[i],
        original_input = original_gene,
        normalized_input = normalized_input,
        approved_hgnc_symbol = approved_symbol,
        hgnc_id = if (!is.na(hgnc_id_col)) pick(hgnc_row, hgnc_id_col) else "",
        ensembl_gene_id = if (!is.na(ensembl_col)) pick(hgnc_row, ensembl_col) else "",
        entrez_gene_id = if (!is.na(entrez_col)) pick(hgnc_row, entrez_col) else "",
        gene_name = if (!is.na(name_col)) pick(hgnc_row, name_col) else "",
        gene_type = gene_type,
        protein_coding_status = protein_status,
        mapping_status = mapping_status,
        mapping_warning = mapping_warning,
        target_family = if (!is.na(family_col)) pick(hgnc_row, family_col) else "",
        benchmark_class = if (!is.na(benchmark_class_col)) pick(hgnc_row, benchmark_class_col) else "",
        benchmark_note = if (!is.na(benchmark_note_col)) pick(hgnc_row, benchmark_note_col) else "",
        requested_modality = requested_modality,
        cancer_type = cancer_type,
        scoring_profile_version = scoring_profile_version,
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(validated_targets) == 0) {
  add_issue("ERROR", "GENE_LIST", gene_list_input, "No valid protein-coding target genes remain after validation.")
}

validated_fields <- c(
  "input_order",
  "original_input",
  "normalized_input",
  "approved_hgnc_symbol",
  "hgnc_id",
  "ensembl_gene_id",
  "entrez_gene_id",
  "gene_name",
  "gene_type",
  "protein_coding_status",
  "mapping_status",
  "mapping_warning",
  "target_family",
  "benchmark_class",
  "benchmark_note",
  "requested_modality",
  "cancer_type",
  "scoring_profile_version"
)

validated_df <- if (length(validated_targets) > 0) {
  do.call(rbind, validated_targets)
} else {
  as.data.frame(setNames(rep(list(character()), length(validated_fields)), validated_fields))
}

write_tsv(VALIDATED_TARGETS, validated_df, validated_fields)
writeLines(validated_df$approved_hgnc_symbol, con = VALIDATED_SYMBOLS)

# ---------------------------------------------------------------------
# Source release validation
# ---------------------------------------------------------------------

source_releases_path <- required_files$SOURCE_RELEASES$path
source_releases <- read_table_file(source_releases_path, required = TRUE)

source_release_rows <- list()

if (nrow(source_releases) > 0) {
  source_col <- first_existing_field(source_releases, c("source_name", "source", "database"))
  version_col <- first_existing_field(source_releases, c("source_version", "release_or_snapshot", "version", "release"))
  access_date_col <- first_existing_field(source_releases, c("access_date", "retrieval_date", "date"))
  access_mode_col <- first_existing_field(source_releases, c("access_mode", "mode"))
  refresh_col <- first_existing_field(source_releases, c("refresh_policy", "refresh"))
  url_col <- first_existing_field(source_releases, c("source_url", "url"))
  notes_col <- first_existing_field(source_releases, c("notes", "note"))

  if (is.na(source_col)) {
    add_issue("WARNING", "SOURCE_RELEASES", source_releases_path, "Source release table has no source-name column.")
  }

  for (i in seq_len(nrow(source_releases))) {
    row <- as.list(source_releases[i, , drop = FALSE])

    source_name <- if (!is.na(source_col)) pick(row, source_col) else paste0("source_", i)
    source_version <- if (!is.na(version_col)) pick(row, version_col) else ""
    access_date <- if (!is.na(access_date_col)) pick(row, access_date_col) else ""
    access_mode <- if (!is.na(access_mode_col)) pick(row, access_mode_col) else ""
    refresh_policy <- if (!is.na(refresh_col)) pick(row, refresh_col) else ""
    source_url <- if (!is.na(url_col)) pick(row, url_col) else ""
    notes <- if (!is.na(notes_col)) pick(row, notes_col) else ""

    if (source_version == "") {
      add_issue("WARNING", "SOURCE_RELEASES", source_name, "Source has no explicit version or release identifier.")
    }
    if (access_date == "") {
      add_issue("WARNING", "SOURCE_RELEASES", source_name, "Source has no explicit access or retrieval date.")
    }

    source_release_rows[[length(source_release_rows) + 1]] <- data.frame(
      source_name = source_name,
      source_version = source_version,
      access_date = access_date,
      access_mode = access_mode,
      refresh_policy = refresh_policy,
      source_file = source_releases_path,
      source_file_exists = "yes",
      source_url = source_url,
      notes = notes,
      source_releases_table = source_releases_path,
      stringsAsFactors = FALSE
    )
  }
}

source_release_fields <- c(
  "source_name",
  "source_version",
  "access_date",
  "access_mode",
  "refresh_policy",
  "source_file",
  "source_file_exists",
  "source_url",
  "notes",
  "source_releases_table"
)

source_release_df <- if (length(source_release_rows) > 0) {
  do.call(rbind, source_release_rows)
} else {
  as.data.frame(setNames(rep(list(character()), length(source_release_fields)), source_release_fields))
}

write_tsv(SOURCE_RELEASES_VALIDATED, source_release_df, source_release_fields)

# ---------------------------------------------------------------------
# Validated cancer context
# ---------------------------------------------------------------------

cancer_context <- list(
  requested_cancer_type = cancer_type,
  requested_modality_raw = raw_modality,
  requested_modality_normalized = requested_modality,
  scoring_profile_version = scoring_profile_version,
  matched_cancer_mapping_available = nrow(matched_cancer) > 0,
  matched_cancer_mapping = if (nrow(matched_cancer) > 0) as.list(matched_cancer[1, , drop = FALSE]) else list()
)

writeLines(
  jsonlite::toJSON(cancer_context, pretty = TRUE, auto_unbox = TRUE, null = "null"),
  con = VALIDATED_CONTEXT
)

# ---------------------------------------------------------------------
# Validation summary
# ---------------------------------------------------------------------

issues_df <- if (length(issues) > 0) {
  do.call(rbind, issues)
} else {
  data.frame(
    level = character(),
    source = character(),
    item = character(),
    message = character(),
    stringsAsFactors = FALSE
  )
}

write_csv(
  VALIDATION_ISSUES,
  issues_df,
  c("level", "source", "item", "message")
)

status <- status_from_issues(issues_df)

summary <- list(
  status = status,
  requested_cancer_type = cancer_type,
  requested_modality_raw = raw_modality,
  requested_modality_normalized = requested_modality,
  scoring_profile_version = scoring_profile_version,
  input_gene_count = nrow(candidate_rows),
  validated_target_count = nrow(validated_df),
  unique_validated_targets = length(unique(validated_df$approved_hgnc_symbol)),
  source_count = nrow(source_release_df),
  warnings = sum(issues_df$level == "WARNING"),
  errors = sum(issues_df$level == "ERROR"),
  project_structure = project_dirs,
  outputs = list(
    raw_input_request = RAW_INPUT_REQUEST,
    raw_input_genes = RAW_INPUT_GENES,
    validated_targets = VALIDATED_TARGETS,
    validated_gene_symbols = VALIDATED_SYMBOLS,
    validated_cancer_context = VALIDATED_CONTEXT,
    input_file_manifest = INPUT_FILE_MANIFEST,
    source_releases_validated = SOURCE_RELEASES_VALIDATED,
    validation_issues = VALIDATION_ISSUES,
    report = INPUT_VALIDATION_REPORT
  )
)

writeLines(
  jsonlite::toJSON(summary, pretty = TRUE, auto_unbox = TRUE, null = "null"),
  con = VALIDATION_SUMMARY
)

# ---------------------------------------------------------------------
# HTML report
# ---------------------------------------------------------------------

issue_rows <- if (nrow(issues_df) == 0) {
  "<tr><td colspan=\"4\">No validation issues detected.</td></tr>"
} else {
  paste(
    apply(issues_df, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["level"]]), "</td>",
        "<td>", escape_html(row[["source"]]), "</td>",
        "<td>", escape_html(row[["item"]]), "</td>",
        "<td>", escape_html(row[["message"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

target_rows <- if (nrow(validated_df) == 0) {
  "<tr><td colspan=\"7\">No validated targets.</td></tr>"
} else {
  paste(
    apply(validated_df, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", escape_html(row[["original_input"]]), "</td>",
        "<td>", escape_html(row[["normalized_input"]]), "</td>",
        "<td>", escape_html(row[["approved_hgnc_symbol"]]), "</td>",
        "<td>", escape_html(row[["hgnc_id"]]), "</td>",
        "<td>", escape_html(row[["ensembl_gene_id"]]), "</td>",
        "<td>", escape_html(row[["entrez_gene_id"]]), "</td>",
        "<td>", escape_html(row[["protein_coding_status"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Input validation</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;line-height:1.45;}",
  "table{border-collapse:collapse;width:100%;margin:16px 0;}",
  "th,td{border:1px solid #ccc;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f3f3f3;}",
  "code{background:#f5f5f5;padding:2px 4px;}",
  "</style></head><body>\n",
  "<h1>Input validation</h1>\n",
  "<p>Status: <strong>", escape_html(status), "</strong></p>\n",
  "<ul>",
  "<li>Requested cancer type: <code>", escape_html(cancer_type), "</code></li>",
  "<li>Requested modality: <code>", escape_html(requested_modality), "</code></li>",
  "<li>Scoring profile version: <code>", escape_html(scoring_profile_version), "</code></li>",
  "<li>Validated targets: <code>", nrow(validated_df), "</code></li>",
  "<li>Warnings: <code>", sum(issues_df$level == "WARNING"), "</code></li>",
  "<li>Errors: <code>", sum(issues_df$level == "ERROR"), "</code></li>",
  "</ul>\n",
  "<h2>Validated targets</h2>\n",
  "<table><thead><tr>",
  "<th>Original input</th>",
  "<th>Normalized input</th>",
  "<th>Approved HGNC symbol</th>",
  "<th>HGNC ID</th>",
  "<th>Ensembl gene ID</th>",
  "<th>Entrez gene ID</th>",
  "<th>Protein-coding status</th>",
  "</tr></thead><tbody>",
  target_rows,
  "</tbody></table>\n",
  "<h2>Validation issues</h2>\n",
  "<table><thead><tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr></thead><tbody>",
  issue_rows,
  "</tbody></table>\n",
  "<h2>Primary outputs</h2>\n",
  "<ul>",
  "<li><a href=\"../data/processed/validated_targets.tsv\">validated_targets.tsv</a></li>",
  "<li><a href=\"../data/processed/validated_cancer_context.json\">validated_cancer_context.json</a></li>",
  "<li><a href=\"../data/processed/input_file_manifest.tsv\">input_file_manifest.tsv</a></li>",
  "<li><a href=\"../data/processed/source_releases_validated.tsv\">source_releases_validated.tsv</a></li>",
  "<li><a href=\"../data/processed/validation_summary.json\">validation_summary.json</a></li>",
  "</ul>\n",
  "</body></html>\n"
)

writeLines(html, con = INPUT_VALIDATION_REPORT)

cat("Validated gene and cancer inputs.\n")
cat("Status:", status, "\n")
cat("Input genes:", nrow(candidate_rows), "\n")
cat("Validated targets:", nrow(validated_df), "\n")
cat("Warnings:", sum(issues_df$level == "WARNING"), "\n")
cat("Errors:", sum(issues_df$level == "ERROR"), "\n")
cat("Outputs written to config/, data/, prompts/, tests/, and outputs/.\n")

if (status == "FAIL") {
  stop(
    paste0(
      "Gene and cancer input validation failed. See ",
      VALIDATION_ISSUES
    ),
    call. = FALSE
  )
}