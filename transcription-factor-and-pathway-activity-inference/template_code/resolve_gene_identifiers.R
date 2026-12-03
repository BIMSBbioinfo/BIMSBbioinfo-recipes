#!/usr/bin/env Rscript
# language: R

node_version <- "resolve_activity_inference_gene_identifiers_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  gene_symbol = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "", gene_symbol = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      gene_symbol = as.character(gene_symbol),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

html_escape <- function(x) {
  x <- clean(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

read_tsv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) {
      add_issue("ERROR", "Required input file is missing.", path)
    } else {
      add_issue("WARNING", "Optional input file is missing.", path)
    }
    return(data.frame(stringsAsFactors = FALSE))
  }

  tryCatch(
    read.delim(
      path,
      sep = "\t",
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) {
      add_issue(
        if (required) "ERROR" else "WARNING",
        "Could not read TSV input.",
        paste(path, conditionMessage(e))
      )
      data.frame(stringsAsFactors = FALSE)
    }
  )
}

write_tsv <- function(df, path) {
  write.table(
    df,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

symbol_alias_map <- c(
  "SEPT9" = "SEPTIN9",
  "SEPT1" = "SEPTIN1",
  "SEPT2" = "SEPTIN2",
  "SEPT3" = "SEPTIN3",
  "SEPT4" = "SEPTIN4",
  "SEPT5" = "SEPTIN5",
  "SEPT6" = "SEPTIN6",
  "SEPT7" = "SEPTIN7",
  "SEPT8" = "SEPTIN8",
  "SEPT10" = "SEPTIN10",
  "SEPT11" = "SEPTIN11",
  "SEPT12" = "SEPTIN12",
  "SEPT14" = "SEPTIN14",
  "C19ORF12" = "C19orf12",
  "C9ORF72" = "C9orf72"
)

normalize_symbol <- function(x) {
  x <- toupper(clean(x))
  x <- gsub("\\.\\d+$", "", x)
  x <- gsub("\\s+", "", x)

  ifelse(x %in% names(symbol_alias_map), unname(symbol_alias_map[x]), x)
}

classify_symbol <- function(original, resolved, biotype = "") {
  original <- clean(original)
  resolved <- clean(resolved)
  biotype <- clean(biotype)

  if (resolved == "") {
    return("unresolved_blank")
  }

  if (grepl("^LOC[0-9]+$", resolved)) {
    return("unresolved_loc_symbol")
  }

  if (grepl("^MT-", resolved)) {
    return("mitochondrial_symbol")
  }

  if (grepl("^MIR[0-9A-Z-]*$", resolved) || grepl("^SNORD", resolved) || grepl("^LINC", resolved)) {
    return("noncoding_symbol_pattern")
  }

  if (biotype != "" && biotype != "protein_coding") {
    return("non_protein_coding_biotype")
  }

  if (original != "" && normalize_symbol(original) != toupper(original)) {
    return("alias_resolved")
  }

  "resolved_symbol"
}

prepared_stats <- read_tsv(file.path(processed_dir, "prepared_signed_gene_statistics.tsv"), required = TRUE)
prepared_expression <- read_tsv(file.path(processed_dir, "prepared_expression_matrix.tsv"), required = FALSE)

if (!"gene_symbol" %in% colnames(prepared_stats)) {
  add_issue("ERROR", "prepared_signed_gene_statistics.tsv is missing gene_symbol.", "")
}

stats_genes <- if ("gene_symbol" %in% colnames(prepared_stats)) clean(prepared_stats$gene_symbol) else character()
expr_genes <- if (nrow(prepared_expression) > 0 && "gene_symbol" %in% colnames(prepared_expression)) clean(prepared_expression$gene_symbol) else character()

all_genes <- unique(c(stats_genes, expr_genes))
all_genes <- all_genes[all_genes != ""]

resolved_rows <- list()

for (gene in all_genes) {
  stats_rows <- if (length(stats_genes) > 0) which(stats_genes == gene) else integer()
  expr_rows <- if (length(expr_genes) > 0) which(expr_genes == gene) else integer()

  original_symbol <- gene
  resolved_symbol <- normalize_symbol(gene)

  biotype <- ""
  if (length(stats_rows) > 0 && "gene_biotype" %in% colnames(prepared_stats)) {
    biotypes <- unique(clean(prepared_stats$gene_biotype[stats_rows]))
    biotypes <- biotypes[biotypes != ""]
    if (length(biotypes) > 0) {
      biotype <- biotypes[1]
    }
  }

  status <- classify_symbol(original_symbol, resolved_symbol, biotype)
  changed <- !identical(toupper(original_symbol), toupper(resolved_symbol))

  if (status %in% c("unresolved_loc_symbol", "mitochondrial_symbol", "noncoding_symbol_pattern", "non_protein_coding_biotype")) {
    add_issue(
      "WARNING",
      "Gene may have poor coverage in TF/pathway prior networks.",
      status,
      original_symbol
    )
  }

  if (changed) {
    add_issue(
      "WARNING",
      "Gene alias was normalized.",
      paste(original_symbol, "->", resolved_symbol),
      original_symbol
    )
  }

  resolved_rows[[length(resolved_rows) + 1]] <- data.frame(
    input_gene_symbol = original_symbol,
    resolved_gene_symbol = resolved_symbol,
    gene_identifier_status = status,
    alias_changed = changed,
    gene_biotype = biotype,
    present_in_signed_statistics = length(stats_rows) > 0,
    present_in_expression_matrix = length(expr_rows) > 0,
    signed_statistic_rows = length(stats_rows),
    expression_rows = length(expr_rows),
    stringsAsFactors = FALSE
  )
}

resolved_genes <- if (length(resolved_rows) > 0) {
  do.call(rbind, resolved_rows)
} else {
  data.frame(
    input_gene_symbol = character(),
    resolved_gene_symbol = character(),
    gene_identifier_status = character(),
    alias_changed = logical(),
    gene_biotype = character(),
    present_in_signed_statistics = logical(),
    present_in_expression_matrix = logical(),
    signed_statistic_rows = integer(),
    expression_rows = integer(),
    stringsAsFactors = FALSE
  )
}

if (nrow(resolved_genes) > 0) {
  duplicate_resolved <- unique(resolved_genes$resolved_gene_symbol[duplicated(resolved_genes$resolved_gene_symbol)])
  duplicate_resolved <- duplicate_resolved[duplicate_resolved != ""]

  if (length(duplicate_resolved) > 0) {
    add_issue(
      "WARNING",
      "Multiple input symbols resolve to the same symbol.",
      paste(duplicate_resolved, collapse = ";")
    )
  }

  stats_not_expr <- resolved_genes$input_gene_symbol[
    resolved_genes$present_in_signed_statistics & !resolved_genes$present_in_expression_matrix
  ]

  expr_not_stats <- resolved_genes$input_gene_symbol[
    resolved_genes$present_in_expression_matrix & !resolved_genes$present_in_signed_statistics
  ]

  if (length(stats_not_expr) > 0 && length(expr_genes) > 0) {
    add_issue(
      "WARNING",
      "Signed-statistic genes absent from expression matrix.",
      paste(stats_not_expr, collapse = ";")
    )
  }

  if (length(expr_not_stats) > 0 && length(stats_genes) > 0) {
    add_issue(
      "WARNING",
      "Expression genes absent from signed-statistic table.",
      paste(expr_not_stats, collapse = ";")
    )
  }
}

if (nrow(prepared_stats) > 0 && "gene_symbol" %in% colnames(prepared_stats)) {
  prepared_stats$input_gene_symbol <- prepared_stats$gene_symbol
  prepared_stats$resolved_gene_symbol <- normalize_symbol(prepared_stats$gene_symbol)

  matched_status <- resolved_genes$gene_identifier_status[
    match(prepared_stats$input_gene_symbol, resolved_genes$input_gene_symbol)
  ]
  matched_status[is.na(matched_status)] <- "unresolved_missing_from_gene_table"
  prepared_stats$gene_identifier_status <- matched_status
}

if (nrow(prepared_expression) > 0 && "gene_symbol" %in% colnames(prepared_expression)) {
  prepared_expression$input_gene_symbol <- prepared_expression$gene_symbol
  prepared_expression$resolved_gene_symbol <- normalize_symbol(prepared_expression$gene_symbol)

  matched_status <- resolved_genes$gene_identifier_status[
    match(prepared_expression$input_gene_symbol, resolved_genes$input_gene_symbol)
  ]
  matched_status[is.na(matched_status)] <- "unresolved_missing_from_gene_table"
  prepared_expression$gene_identifier_status <- matched_status

  metadata_cols <- c("input_gene_symbol", "resolved_gene_symbol", "gene_identifier_status")
  expression_cols <- setdiff(colnames(prepared_expression), metadata_cols)
  prepared_expression <- prepared_expression[, c(metadata_cols, expression_cols), drop = FALSE]
}

write_tsv(resolved_genes, file.path(processed_dir, "resolved_activity_genes.tsv"))
write_tsv(prepared_stats, file.path(processed_dir, "prepared_signed_gene_statistics_resolved.tsv"))

if (nrow(prepared_expression) > 0) {
  write_tsv(prepared_expression, file.path(processed_dir, "prepared_expression_matrix_resolved.tsv"))
}

write.csv(
  issues,
  file = file.path(processed_dir, "gene_identifier_resolution_issues.csv"),
  row.names = FALSE,
  na = ""
)

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING")) {
  "WARNING"
} else {
  "PASS"
}

status_counts <- as.data.frame(table(resolved_genes$gene_identifier_status), stringsAsFactors = FALSE)
colnames(status_counts) <- c("gene_identifier_status", "gene_count")
if (nrow(status_counts) == 0) {
  status_counts <- data.frame(gene_identifier_status = character(), gene_count = integer(), stringsAsFactors = FALSE)
}

write_tsv(status_counts, file.path(processed_dir, "gene_identifier_status_counts.tsv"))

summary <- data.frame(
  metric = c(
    "node_version",
    "status",
    "input_gene_symbols",
    "resolved_gene_symbols",
    "alias_changed_genes",
    "signed_statistic_genes",
    "expression_matrix_genes",
    "genes_present_in_both",
    "network_coverage_risk_genes",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    nrow(resolved_genes),
    length(unique(resolved_genes$resolved_gene_symbol)),
    sum(resolved_genes$alias_changed),
    sum(resolved_genes$present_in_signed_statistics),
    sum(resolved_genes$present_in_expression_matrix),
    sum(resolved_genes$present_in_signed_statistics & resolved_genes$present_in_expression_matrix),
    sum(resolved_genes$gene_identifier_status %in% c(
      "unresolved_loc_symbol",
      "mitochondrial_symbol",
      "noncoding_symbol_pattern",
      "non_protein_coding_biotype"
    )),
    sum(issues$severity == "WARNING"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "gene_identifier_resolution_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      input_gene_symbols = nrow(resolved_genes),
      resolved_gene_symbols = length(unique(resolved_genes$resolved_gene_symbol)),
      alias_changed_genes = sum(resolved_genes$alias_changed),
      signed_statistic_genes = sum(resolved_genes$present_in_signed_statistics),
      expression_matrix_genes = sum(resolved_genes$present_in_expression_matrix),
      genes_present_in_both = sum(resolved_genes$present_in_signed_statistics & resolved_genes$present_in_expression_matrix),
      network_coverage_risk_genes = sum(resolved_genes$gene_identifier_status %in% c(
        "unresolved_loc_symbol",
        "mitochondrial_symbol",
        "noncoding_symbol_pattern",
        "non_protein_coding_biotype"
      )),
      warnings = sum(issues$severity == "WARNING"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "gene_identifier_resolution_summary.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
}

summary_rows <- paste(
  apply(summary, 1, function(row) {
    paste0("<tr><td>", html_escape(row[["metric"]]), "</td><td>", html_escape(row[["value"]]), "</td></tr>")
  }),
  collapse = "\n"
)

status_rows <- if (nrow(status_counts) > 0) {
  paste(
    apply(status_counts, 1, function(row) {
      paste0(
        "<tr><td>", html_escape(row[["gene_identifier_status"]]), "</td><td>", html_escape(row[["gene_count"]]), "</td></tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"2\">No gene status counts.</td></tr>"
}

issue_rows <- if (nrow(issues) > 0) {
  paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "<td>", html_escape(row[["gene_symbol"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"4\">No identifier-resolution issues.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>Gene identifier resolution</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}",
  "</style></head><body>\n",
  "<h1>Gene identifier resolution</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Identifier status counts</h2>",
  "<table><tr><th>Status</th><th>Genes</th></tr>",
  status_rows,
  "</table>\n",
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th><th>Gene</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "gene_identifier_resolution_report.html"))

message("Gene identifier resolution complete.")
message("Status: ", status)
message("Input gene symbols: ", nrow(resolved_genes))
message("Resolved gene symbols: ", length(unique(resolved_genes$resolved_gene_symbol)))
message("Alias changed genes: ", sum(resolved_genes$alias_changed))
message("Network coverage risk genes: ", sum(resolved_genes$gene_identifier_status %in% c(
  "unresolved_loc_symbol",
  "mitochondrial_symbol",
  "noncoding_symbol_pattern",
  "non_protein_coding_biotype"
)))
message("Warnings: ", sum(issues$severity == "WARNING"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/ and outputs/.")

if (status == "FAIL") {
  stop("Gene identifier resolution failed. See data/processed/gene_identifier_resolution_issues.csv", call. = FALSE)
}