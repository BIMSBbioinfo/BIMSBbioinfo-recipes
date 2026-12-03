#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

node_version <- "retrieve_gene_set_collections_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cached_dir <- "data/cached/gene_sets"
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cached_dir, recursive = TRUE, showWarnings = FALSE)

trim <- function(x) trimws(as.character(x))

is_blank <- function(x) {
  is.null(x) || length(x) == 0 || is.na(x[1]) || trim(x[1]) == ""
}

path_value <- function(x) {
  if (is.null(x)) return("")
  if (is.list(x)) {
    for (key in c("value", "path", "input", "default")) {
      if (!is.null(x[[key]])) return(path_value(x[[key]]))
    }
    if (length(x) == 1) return(path_value(x[[1]]))
    return("")
  }
  if (length(x) > 1) return(paste(as.character(x), collapse = ","))
  gsub("\\\\", "/", trim(x[1]))
}

read_input_value <- function(config, key, default = "") {
  value <- config[[key]]
  if (is.null(value)) return(default)
  out <- path_value(value)
  if (is_blank(out)) default else out
}

as_int <- function(x, default) {
  y <- suppressWarnings(as.integer(x))
  if (length(y) == 0 || is.na(y)) default else y
}

read_table_auto <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      na.strings = c("", "NA")
    )
  } else {
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = "",
      quote = "",
      na.strings = c("", "NA")
    )
  }
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

df_to_html <- function(df, max_rows = 100) {
  if (is.null(df) || nrow(df) == 0) return("<p>No rows.</p>")
  df <- head(df, max_rows)
  header <- paste0("<tr>", paste0("<th>", html_escape(colnames(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(row) {
    paste0("<tr>", paste0("<td>", html_escape(row), "</td>", collapse = ""), "</tr>")
  })
  paste0("<table><thead>", header, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
}

standardize_symbol <- function(x, gene_id_type) {
  y <- trim(x)
  if (tolower(gene_id_type) %in% c("hgnc_symbol", "gene_symbol", "symbol", "approved_symbol")) {
    y <- toupper(y)
  }
  y
}

issues <- list()

add_issue <- function(severity, check_name, item = "", message = "") {
  issues[[length(issues) + 1]] <<- data.frame(
    severity = severity,
    check_name = check_name,
    item = item,
    message = message,
    stringsAsFactors = FALSE
  )
}

issue_table <- function() {
  if (length(issues) == 0) {
    return(data.frame(
      severity = character(),
      check_name = character(),
      item = character(),
      message = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, issues)
}

parse_collection_list <- function(x) {
  if (is_blank(x)) return(character())
  parts <- unlist(strsplit(as.character(x), "[,;]", perl = TRUE))
  parts <- trim(parts)
  parts[nzchar(parts)]
}

parse_gmt <- function(path, gene_id_type, source_name) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trim(lines))]

  rows <- list()
  members <- list()

  if (length(lines) == 0) {
    add_issue("ERROR", "gmt_nonempty", path, "GMT file is empty.")
    return(list(sets = data.frame(), members = data.frame()))
  }

  for (i in seq_along(lines)) {
    parts <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) {
      add_issue("ERROR", "gmt_format", paste0(path, ":line_", i), "GMT line must contain set name, description, and at least one gene.")
      next
    }

    gene_set_name <- trim(parts[1])
    description <- parts[2]
    raw_members <- trim(parts[-c(1, 2)])
    raw_members <- raw_members[!is.na(raw_members) & raw_members != ""]
    clean_members <- unique(standardize_symbol(raw_members, gene_id_type))

    if (gene_set_name == "") {
      add_issue("ERROR", "gmt_set_name", paste0(path, ":line_", i), "Gene-set name is empty.")
      next
    }

    rows[[length(rows) + 1]] <- data.frame(
      gene_set_id = gene_set_name,
      gene_set_name = gene_set_name,
      gene_set_description = description,
      source = source_name,
      source_detail = path,
      raw_member_count = length(raw_members),
      unique_member_count = length(clean_members),
      stringsAsFactors = FALSE
    )

    if (length(clean_members) > 0) {
      members[[length(members) + 1]] <- data.frame(
        gene_set_id = gene_set_name,
        gene_set_name = gene_set_name,
        gene_symbol = clean_members,
        source = source_name,
        stringsAsFactors = FALSE
      )
    } else {
      add_issue("WARNING", "empty_gene_set", gene_set_name, "Gene set has no usable members after cleaning.")
    }
  }

  set_df <- if (length(rows) == 0) data.frame() else do.call(rbind, rows)
  member_df <- if (length(members) == 0) data.frame() else do.call(rbind, members)

  if (nrow(set_df) > 0) {
    duplicated_sets <- unique(set_df$gene_set_id[duplicated(set_df$gene_set_id)])
    if (length(duplicated_sets) > 0) {
      add_issue("WARNING", "duplicate_gene_set_ids", path, paste("Duplicate gene-set IDs:", paste(duplicated_sets, collapse = ", ")))
    }
  }

  list(sets = set_df, members = member_df)
}

load_msigdb_with_msigdb <- function(collections, species) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    add_issue(
      "WARNING",
      "msigdbr_unavailable",
      "GENE_SET_SOURCE=msigdbr",
      "The msigdbr package is not installed. Use custom_gmt in this environment or install msigdbr."
    )
    return(list(sets = data.frame(), members = data.frame()))
  }

  rows <- list()
  members <- list()

  for (collection in collections) {
    parts <- strsplit(collection, ":", fixed = TRUE)[[1]]
    category <- parts[1]
    subcategory <- if (length(parts) > 1) paste(parts[-1], collapse = ":") else NULL

    m_df <- tryCatch(
      {
        if (is.null(subcategory) || subcategory == "") {
          msigdbr::msigdbr(species = species, category = category)
        } else {
          msigdbr::msigdbr(species = species, category = category, subcategory = subcategory)
        }
      },
      error = function(e) {
        add_issue("ERROR", "msigdbr_retrieval_failed", collection, conditionMessage(e))
        NULL
      }
    )

    if (is.null(m_df) || nrow(m_df) == 0) next

    set_cols <- c("gs_id", "gs_name", "gs_description")
    if (!all(set_cols %in% colnames(m_df)) || !("gene_symbol" %in% colnames(m_df))) {
      add_issue("ERROR", "msigdbr_schema", collection, "msigdbr output did not contain expected columns.")
      next
    }

    set_df <- unique(data.frame(
      gene_set_id = as.character(m_df$gs_id),
      gene_set_name = as.character(m_df$gs_name),
      gene_set_description = as.character(m_df$gs_description),
      source = "msigdbr",
      source_detail = collection,
      raw_member_count = NA_integer_,
      unique_member_count = NA_integer_,
      stringsAsFactors = FALSE
    ))

    member_df <- data.frame(
      gene_set_id = as.character(m_df$gs_id),
      gene_set_name = as.character(m_df$gs_name),
      gene_symbol = standardize_symbol(m_df$gene_symbol, "hgnc_symbol"),
      source = "msigdbr",
      stringsAsFactors = FALSE
    )
    member_df <- unique(member_df[!is.na(member_df$gene_symbol) & member_df$gene_symbol != "", , drop = FALSE])

    rows[[length(rows) + 1]] <- set_df
    members[[length(members) + 1]] <- member_df
  }

  list(
    sets = if (length(rows) == 0) data.frame() else unique(do.call(rbind, rows)),
    members = if (length(members) == 0) data.frame() else unique(do.call(rbind, members))
  )
}

if (!file.exists("input.json")) {
  stop("input.json was not found.", call. = FALSE)
}

config <- jsonlite::fromJSON("input.json", simplifyVector = FALSE)

gene_set_source <- tolower(read_input_value(config, "GENE_SET_SOURCE", "custom_gmt"))
custom_gmt <- read_input_value(config, "CUSTOM_GENE_SETS_GMT")
msigdb_collections_raw <- read_input_value(config, "MSIGDB_COLLECTIONS", "")
species <- read_input_value(config, "SPECIES", "Homo sapiens")
gene_id_type <- read_input_value(config, "GENE_ID_TYPE", "hgnc_symbol")
min_gene_set_size <- as_int(read_input_value(config, "MIN_GENE_SET_SIZE", "5"), 5)
max_gene_set_size <- as_int(read_input_value(config, "MAX_GENE_SET_SIZE", "500"), 500)

selected_path <- file.path(processed_dir, "selected_gene_list.tsv")
background_path <- file.path(processed_dir, "background_gene_universe.tsv")

if (!file.exists(selected_path)) {
  stop("Prepared selected-gene list not found: data/processed/selected_gene_list.tsv", call. = FALSE)
}
if (!file.exists(background_path)) {
  stop("Prepared background gene universe not found: data/processed/background_gene_universe.tsv", call. = FALSE)
}

selected <- read_table_auto(selected_path)
background <- read_table_auto(background_path)

if (!("gene_symbol" %in% colnames(selected))) {
  stop("data/processed/selected_gene_list.tsv must contain gene_symbol.", call. = FALSE)
}
if (!("gene_symbol" %in% colnames(background))) {
  stop("data/processed/background_gene_universe.tsv must contain gene_symbol.", call. = FALSE)
}

selected_genes <- unique(standardize_symbol(selected$gene_symbol, gene_id_type))
selected_genes <- selected_genes[!is.na(selected_genes) & selected_genes != ""]

background_genes <- unique(standardize_symbol(background$gene_symbol, gene_id_type))
background_genes <- background_genes[!is.na(background_genes) & background_genes != ""]

selected_not_background <- setdiff(selected_genes, background_genes)
if (length(selected_not_background) > 0) {
  add_issue(
    "WARNING",
    "selected_not_in_background",
    "selected_gene_list.tsv",
    paste("Selected genes absent from background and ignored for testing:", paste(selected_not_background, collapse = ", "))
  )
  selected_genes <- intersect(selected_genes, background_genes)
}

if (length(selected_genes) == 0) {
  add_issue("ERROR", "selected_gene_count", "selected_gene_list.tsv", "No selected genes remain after intersecting with background.")
}
if (length(background_genes) == 0) {
  add_issue("ERROR", "background_gene_count", "background_gene_universe.tsv", "Background universe is empty.")
}

collection <- list(sets = data.frame(), members = data.frame())
source_version <- ""

if (gene_set_source == "custom_gmt") {
  if (is_blank(custom_gmt)) {
    add_issue("ERROR", "custom_gmt_present", "CUSTOM_GENE_SETS_GMT", "CUSTOM_GENE_SETS_GMT is required when GENE_SET_SOURCE is custom_gmt.")
  } else if (!file.exists(custom_gmt)) {
    add_issue("ERROR", "custom_gmt_exists", custom_gmt, "Custom GMT file does not exist.")
  } else {
    collection <- parse_gmt(custom_gmt, gene_id_type, "custom_gmt")
    source_version <- paste0("custom_gmt:", basename(custom_gmt), ":mtime:", if (file.exists(custom_gmt)) as.character(file.info(custom_gmt)$mtime) else "missing")
  }
} else if (gene_set_source == "msigdbr") {
  collections <- parse_collection_list(msigdb_collections_raw)
  if (length(collections) == 0) {
    add_issue("ERROR", "msigdb_collections_present", "MSIGDB_COLLECTIONS", "No MSigDB collections were specified.")
  } else {
    collection <- load_msigdb_with_msigdb(collections, species)
    source_version <- paste0("msigdbr:", as.character(utils::packageVersion("msigdbr")))
  }
} else if (gene_set_source == "gseapy") {
  add_issue(
    "ERROR",
    "gseapy_source_not_supported_in_r_node",
    "GENE_SET_SOURCE=gseapy",
    "This R node cannot retrieve gseapy collections. Use GENE_SET_SOURCE=custom_gmt or msigdbr."
  )
} else {
  add_issue("ERROR", "gene_set_source_allowed", gene_set_source, "Unsupported gene-set source.")
}

sets <- collection$sets
members <- collection$members

if (nrow(sets) == 0 || nrow(members) == 0) {
  add_issue("ERROR", "gene_sets_loaded", gene_set_source, "No gene sets were loaded.")
} else {
  members$gene_symbol <- standardize_symbol(members$gene_symbol, gene_id_type)
  members <- unique(members[!is.na(members$gene_symbol) & members$gene_symbol != "", , drop = FALSE])

  members$in_background_universe <- members$gene_symbol %in% background_genes
  members$in_selected_gene_list <- members$gene_symbol %in% selected_genes

  testable_members <- members[members$in_background_universe, , drop = FALSE]

  if (nrow(testable_members) == 0) {
    add_issue("ERROR", "gene_set_background_overlap", gene_set_source, "No gene-set members overlap the tested background universe.")
  }

  raw_counts <- aggregate(
    gene_symbol ~ gene_set_id,
    data = members,
    FUN = function(x) length(unique(x))
  )
  colnames(raw_counts)[2] <- "raw_unique_member_count"

  background_counts <- aggregate(
    gene_symbol ~ gene_set_id,
    data = testable_members,
    FUN = function(x) length(unique(x))
  )
  colnames(background_counts)[2] <- "background_overlap_count"

  selected_counts <- aggregate(
    gene_symbol ~ gene_set_id,
    data = testable_members[testable_members$in_selected_gene_list, , drop = FALSE],
    FUN = function(x) length(unique(x))
  )
  colnames(selected_counts)[2] <- "selected_overlap_count"

  set_audit <- merge(sets, raw_counts, by = "gene_set_id", all.x = TRUE)
  set_audit <- merge(set_audit, background_counts, by = "gene_set_id", all.x = TRUE)
  set_audit <- merge(set_audit, selected_counts, by = "gene_set_id", all.x = TRUE)

  set_audit$raw_unique_member_count[is.na(set_audit$raw_unique_member_count)] <- 0
  set_audit$background_overlap_count[is.na(set_audit$background_overlap_count)] <- 0
  set_audit$selected_overlap_count[is.na(set_audit$selected_overlap_count)] <- 0

  set_audit$selected_gene_count <- length(selected_genes)
  set_audit$background_gene_count <- length(background_genes)

  set_audit$passes_min_size <- set_audit$background_overlap_count >= min_gene_set_size
  set_audit$passes_max_size <- set_audit$background_overlap_count <= max_gene_set_size
  set_audit$passes_size_filter <- set_audit$passes_min_size & set_audit$passes_max_size

  set_audit$filter_reason <- ""
  set_audit$filter_reason[!set_audit$passes_min_size] <- "below_min_background_overlap"
  set_audit$filter_reason[set_audit$passes_min_size & !set_audit$passes_max_size] <- "above_max_background_overlap"
  set_audit$filter_reason[set_audit$passes_size_filter] <- "retained_for_testing"

  retained_set_ids <- set_audit$gene_set_id[set_audit$passes_size_filter]
  test_ready_members <- testable_members[testable_members$gene_set_id %in% retained_set_ids, , drop = FALSE]

  if (length(retained_set_ids) == 0) {
    add_issue("ERROR", "no_gene_sets_pass_size_filter", gene_set_source, "No gene sets passed the configured min/max background-overlap filters.")
  } else if (any(!set_audit$passes_size_filter)) {
    add_issue(
      "WARNING",
      "gene_sets_filtered_by_size",
      gene_set_source,
      paste(sum(!set_audit$passes_size_filter), "gene sets were filtered by min/max background-overlap size.")
    )
  }

  if (any(set_audit$selected_overlap_count == 0 & set_audit$passes_size_filter)) {
    add_issue(
      "WARNING",
      "testable_sets_without_selected_overlap",
      gene_set_source,
      paste(sum(set_audit$selected_overlap_count == 0 & set_audit$passes_size_filter), "retained gene sets have no selected-gene overlap.")
    )
  }

  collection_manifest <- data.frame(
    gene_set_source = gene_set_source,
    source_version = source_version,
    species = species,
    gene_id_type = gene_id_type,
    min_gene_set_size = min_gene_set_size,
    max_gene_set_size = max_gene_set_size,
    selected_gene_count = length(selected_genes),
    background_gene_count = length(background_genes),
    loaded_gene_sets = nrow(set_audit),
    retained_gene_sets = length(retained_set_ids),
    loaded_members = nrow(members),
    background_overlapping_members = nrow(testable_members),
    test_ready_members = nrow(test_ready_members),
    stringsAsFactors = FALSE
  )

  write_tsv(members, file.path(processed_dir, "gene_set_collection_members_all.tsv"))
  write_tsv(testable_members, file.path(processed_dir, "gene_set_collection_members_background_overlap.tsv"))
  write_tsv(test_ready_members, file.path(processed_dir, "gene_set_collection_members_test_ready.tsv"))
  write_tsv(set_audit[order(set_audit$passes_size_filter, set_audit$selected_overlap_count, decreasing = TRUE), ], file.path(processed_dir, "gene_set_collection_audit.tsv"))
  write_tsv(collection_manifest, file.path(processed_dir, "gene_set_collection_manifest.tsv"))

  cache_copy <- file.path(cached_dir, "gene_set_collection_members_test_ready.tsv")
  write_tsv(test_ready_members, cache_copy)
}

issues_df <- issue_table()
write.csv(issues_df, file.path(processed_dir, "gene_set_collection_issues.csv"), row.names = FALSE)

error_count <- sum(issues_df$severity == "ERROR")
warning_count <- sum(issues_df$severity == "WARNING")
status <- if (error_count > 0) "FAIL" else if (warning_count > 0) "WARNING" else "PASS"

summary <- data.frame(
  metric = c(
    "status",
    "node_version",
    "gene_set_source",
    "source_version",
    "species",
    "selected_genes",
    "background_genes",
    "loaded_gene_sets",
    "retained_gene_sets",
    "loaded_members",
    "background_overlapping_members",
    "test_ready_members",
    "warnings",
    "errors"
  ),
  value = c(
    status,
    node_version,
    gene_set_source,
    source_version,
    species,
    length(selected_genes),
    length(background_genes),
    if (exists("set_audit")) nrow(set_audit) else 0,
    if (exists("retained_set_ids")) length(retained_set_ids) else 0,
    if (exists("members")) nrow(members) else 0,
    if (exists("testable_members")) nrow(testable_members) else 0,
    if (exists("test_ready_members")) nrow(test_ready_members) else 0,
    warning_count,
    error_count
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "gene_set_collection_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  path = file.path(processed_dir, "gene_set_collection_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

html <- paste0(
  "<!doctype html>\n<html><head><meta charset=\"utf-8\"><title>Gene-set collection retrieval</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}",
  "table{border-collapse:collapse;width:100%;margin-top:12px}",
  "th,td{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}",
  "th{background:#f3f4f6}",
  "code{background:#f3f4f6;padding:1px 4px}",
  "</style>",
  "</head><body>",
  "<h1>Gene-set collection retrieval</h1>",
  "<p>Status: <strong>", status, "</strong></p>",
  "<h2>Summary</h2>", df_to_html(summary),
  "<h2>Gene-set audit</h2>", if (exists("set_audit")) df_to_html(set_audit[order(set_audit$passes_size_filter, set_audit$selected_overlap_count, decreasing = TRUE), ]) else "<p>No gene sets loaded.</p>",
  "<h2>Issues</h2>", df_to_html(issues_df),
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "gene_set_collection_report.html"))

message("Gene-set collection retrieval complete.")
message("Status: ", status)
message("Gene-set source: ", gene_set_source)
message("Loaded gene sets: ", if (exists("set_audit")) nrow(set_audit) else 0)
message("Retained gene sets: ", if (exists("retained_set_ids")) length(retained_set_ids) else 0)
message("Test-ready memberships: ", if (exists("test_ready_members")) nrow(test_ready_members) else 0)
message("Warnings: ", warning_count)
message("Errors: ", error_count)
message("Outputs written to data/processed/, data/cached/gene_sets/, and outputs/.")

if (status == "FAIL") {
  stop("Gene-set collection retrieval failed. See data/processed/gene_set_collection_issues.csv", call. = FALSE)
}