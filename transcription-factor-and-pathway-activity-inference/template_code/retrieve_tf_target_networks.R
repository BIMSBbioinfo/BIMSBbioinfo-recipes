#!/usr/bin/env Rscript
# language: R

node_version <- "retrieve_tf_target_networks_v1.0"

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cache_dir <- file.path("data/cached/activity_networks")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

issues <- data.frame(
  severity = character(),
  issue = character(),
  detail = character(),
  stringsAsFactors = FALSE
)

attempts <- data.frame(
  method = character(),
  status = character(),
  message = character(),
  rows = integer(),
  stringsAsFactors = FALSE
)

add_issue <- function(severity, issue, detail = "") {
  issues <<- rbind(
    issues,
    data.frame(
      severity = severity,
      issue = issue,
      detail = detail,
      stringsAsFactors = FALSE
    )
  )
}

add_attempt <- function(method, status, message = "", rows = 0) {
  attempts <<- rbind(
    attempts,
    data.frame(
      method = method,
      status = status,
      message = as.character(message),
      rows = as.integer(rows),
      stringsAsFactors = FALSE
    )
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)
  trimws(x)
}

num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

boolish <- function(x) {
  x <- toupper(clean(x))
  x %in% c("TRUE", "T", "YES", "Y", "1")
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

flatten_col <- function(x) {
  if (is.list(x)) {
    return(vapply(
      x,
      function(v) {
        paste(clean(unlist(v, recursive = TRUE, use.names = FALSE)), collapse = ";")
      },
      character(1)
    ))
  }

  clean(x)
}

pick_col <- function(df, candidates, default = "") {
  for (col in candidates) {
    if (col %in% colnames(df)) {
      return(flatten_col(df[[col]]))
    }
  }

  rep(default, nrow(df))
}

pick_num_col <- function(df, candidates, default = NA_real_) {
  for (col in candidates) {
    if (col %in% colnames(df)) {
      return(num(flatten_col(df[[col]])))
    }
  }

  rep(default, nrow(df))
}

organism_to_tax_id <- function(species) {
  species <- tolower(clean(species))

  if (species %in% c("homo sapiens", "human", "hsapiens", "9606")) {
    return(9606)
  }

  if (species %in% c("mus musculus", "mouse", "mmusculus", "10090")) {
    return(10090)
  }

  if (species %in% c("rattus norvegicus", "rat", "rnorvegicus", "10116")) {
    return(10116)
  }

  9606
}

organism_to_decoupler <- function(species) {
  species <- tolower(clean(species))

  if (species %in% c("homo sapiens", "human", "hsapiens", "9606")) {
    return("human")
  }

  if (species %in% c("mus musculus", "mouse", "mmusculus", "10090")) {
    return("mouse")
  }

  if (species %in% c("rattus norvegicus", "rat", "rnorvegicus", "10116")) {
    return("rat")
  }

  "human"
}

call_known_args <- function(fn, args) {
  fml <- names(formals(fn))
  if (is.null(fml)) {
    return(do.call(fn, args))
  }

  if ("..." %in% fml) {
    return(do.call(fn, args))
  }

  do.call(fn, args[names(args) %in% fml])
}

fetch_decoupleR_collectri <- function(organism_arg) {
  if (!requireNamespace("decoupleR", quietly = TRUE)) {
    stop("R package decoupleR is not installed.")
  }

  ns <- asNamespace("decoupleR")
  if (!exists("get_collectri", envir = ns, inherits = FALSE)) {
    stop("decoupleR::get_collectri is not available in this installation.")
  }

  fn <- get("get_collectri", envir = ns)
  suppressWarnings(call_known_args(
    fn,
    list(
      organism = organism_arg,
      split_complexes = FALSE,
      load_meta = TRUE
    )
  ))
}

fetch_omnipathR_collectri <- function(tax_id) {
  if (!requireNamespace("OmnipathR", quietly = TRUE)) {
    stop("R package OmnipathR is not installed.")
  }

  ns <- asNamespace("OmnipathR")
  if (!exists("collectri", envir = ns, inherits = FALSE)) {
    stop("OmnipathR::collectri is not available in this installation.")
  }

  fn <- get("collectri", envir = ns)
  suppressWarnings(call_known_args(
    fn,
    list(
      organism = tax_id,
      genesymbols = TRUE,
      strict_evidences = TRUE
    )
  ))
}

fetch_direct_omnipath_collectri <- function(tax_id) {
  url <- paste0(
    "https://omnipathdb.org/interactions?",
    "genesymbols=yes",
    "&datasets=collectri",
    "&organisms=", tax_id,
    "&fields=sources,references,curation_effort,n_references,n_resources",
    "&license=academic"
  )

  read.delim(
    url,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
}

normalize_collectri_network <- function(raw_net, retrieval_method, source_network) {
  raw_net <- as.data.frame(raw_net, stringsAsFactors = FALSE)

  if (nrow(raw_net) == 0) {
    return(data.frame(
      source_regulator = character(),
      target_gene = character(),
      weight = numeric(),
      regulation_sign = character(),
      source_network = character(),
      confidence = character(),
      resources = character(),
      references = character(),
      curation_effort = numeric(),
      n_references = numeric(),
      n_resources = numeric(),
      retrieval_method = character(),
      retrieval_date = character(),
      stringsAsFactors = FALSE
    ))
  }

  source_regulator <- pick_col(raw_net, c("source_genesymbol", "source", "tf", "regulator"))
  target_gene <- pick_col(raw_net, c("target_genesymbol", "target", "gene", "target_gene"))

  weight <- pick_num_col(raw_net, c("weight", "mor", "consensus_direction"), default = NA_real_)

  if (all(!is.finite(weight))) {
    stimulation <- if ("is_stimulation" %in% colnames(raw_net)) boolish(raw_net$is_stimulation) else rep(FALSE, nrow(raw_net))
    inhibition <- if ("is_inhibition" %in% colnames(raw_net)) boolish(raw_net$is_inhibition) else rep(FALSE, nrow(raw_net))

    weight <- rep(1, nrow(raw_net))
    weight[stimulation & !inhibition] <- 1
    weight[inhibition & !stimulation] <- -1

    consensus_stimulation <- if ("consensus_stimulation" %in% colnames(raw_net)) boolish(raw_net$consensus_stimulation) else rep(FALSE, nrow(raw_net))
    consensus_inhibition <- if ("consensus_inhibition" %in% colnames(raw_net)) boolish(raw_net$consensus_inhibition) else rep(FALSE, nrow(raw_net))

    weight[consensus_stimulation & !consensus_inhibition] <- 1
    weight[consensus_inhibition & !consensus_stimulation] <- -1
  }

  weight[!is.finite(weight)] <- 1

  network <- data.frame(
    source_regulator = toupper(clean(source_regulator)),
    target_gene = toupper(clean(target_gene)),
    weight = weight,
    regulation_sign = ifelse(weight > 0, "activation", ifelse(weight < 0, "repression", "unsigned")),
    source_network = source_network,
    confidence = pick_col(raw_net, c("confidence", "dorothea_level", "confidence_level")),
    resources = pick_col(raw_net, c("resources", "sources")),
    references = pick_col(raw_net, c("references", "reference", "pmids")),
    curation_effort = pick_num_col(raw_net, c("curation_effort"), default = NA_real_),
    n_references = pick_num_col(raw_net, c("n_references"), default = NA_real_),
    n_resources = pick_num_col(raw_net, c("n_resources"), default = NA_real_),
    retrieval_method = retrieval_method,
    retrieval_date = as.character(Sys.Date()),
    stringsAsFactors = FALSE
  )

  network <- network[network$source_regulator != "" & network$target_gene != "", , drop = FALSE]
  network <- network[!duplicated(paste(network$source_regulator, network$target_gene, network$weight, sep = "\r")), , drop = FALSE]

  network
}

network_sources <- read_tsv(file.path(processed_dir, "network_sources_validated.tsv"), required = TRUE)
resolved_genes <- read_tsv(file.path(processed_dir, "resolved_activity_genes.tsv"), required = TRUE)
parameters <- read_tsv(file.path(processed_dir, "activity_inference_parameters_validated.tsv"), required = TRUE)

get_param <- function(key, default = "") {
  if (!all(c("parameter", "value") %in% colnames(parameters))) {
    return(default)
  }

  idx <- which(clean(parameters$parameter) == key)
  if (length(idx) == 0) {
    return(default)
  }

  value <- clean(parameters$value[idx[1]])
  if (value == "") {
    return(default)
  }

  value
}

species <- get_param("species", "Homo sapiens")
tax_id <- organism_to_tax_id(species)
organism_arg <- organism_to_decoupler(species)

if (!all(c("network_type", "enabled", "collection") %in% colnames(network_sources))) {
  add_issue("ERROR", "network_sources_validated.tsv is missing required network configuration columns.")
}

tf_sources <- data.frame(stringsAsFactors = FALSE)
if (!any(issues$severity == "ERROR")) {
  enabled <- toupper(clean(network_sources$enabled)) %in% c("TRUE", "YES", "1")
  tf_sources <- network_sources[enabled & clean(network_sources$network_type) == "tf_targets", , drop = FALSE]

  if (nrow(tf_sources) == 0) {
    add_issue("ERROR", "No enabled TF-target network source is configured.")
  }
}

measured_genes <- character()
if ("resolved_gene_symbol" %in% colnames(resolved_genes)) {
  measured_genes <- unique(toupper(clean(resolved_genes$resolved_gene_symbol)))
} else if ("input_gene_symbol" %in% colnames(resolved_genes)) {
  measured_genes <- unique(toupper(clean(resolved_genes$input_gene_symbol)))
} else {
  add_issue("ERROR", "resolved_activity_genes.tsv has no usable gene-symbol column.")
}
measured_genes <- measured_genes[measured_genes != ""]

raw_network <- NULL
retrieval_method <- ""
source_network <- "CollecTRI"

if (!any(issues$severity == "ERROR")) {
  source_network <- clean(tf_sources$collection[1])
  if (source_network == "") {
    source_network <- "CollecTRI"
  }

  raw_network <- tryCatch(
    fetch_decoupleR_collectri(organism_arg),
    error = function(e) {
      add_attempt("decoupleR::get_collectri", "FAILED", conditionMessage(e), 0)
      NULL
    }
  )

  if (!is.null(raw_network) && nrow(as.data.frame(raw_network)) > 0) {
    retrieval_method <- "decoupleR::get_collectri"
    add_attempt(retrieval_method, "PASS", "Retrieved TF-target network.", nrow(as.data.frame(raw_network)))
  }

  if (is.null(raw_network) || nrow(as.data.frame(raw_network)) == 0) {
    raw_network <- tryCatch(
      fetch_omnipathR_collectri(tax_id),
      error = function(e) {
        add_attempt("OmnipathR::collectri", "FAILED", conditionMessage(e), 0)
        NULL
      }
    )

    if (!is.null(raw_network) && nrow(as.data.frame(raw_network)) > 0) {
      retrieval_method <- "OmnipathR::collectri"
      add_attempt(retrieval_method, "PASS", "Retrieved TF-target network.", nrow(as.data.frame(raw_network)))
    }
  }

  if (is.null(raw_network) || nrow(as.data.frame(raw_network)) == 0) {
    raw_network <- tryCatch(
      fetch_direct_omnipath_collectri(tax_id),
      error = function(e) {
        add_attempt("OmniPath direct interactions endpoint", "FAILED", conditionMessage(e), 0)
        NULL
      }
    )

    if (!is.null(raw_network) && nrow(as.data.frame(raw_network)) > 0) {
      retrieval_method <- "OmniPath direct interactions endpoint"
      add_attempt(retrieval_method, "PASS", "Retrieved TF-target network.", nrow(as.data.frame(raw_network)))
    }
  }
}

tf_network <- data.frame(
  source_regulator = character(),
  target_gene = character(),
  weight = numeric(),
  regulation_sign = character(),
  source_network = character(),
  confidence = character(),
  resources = character(),
  references = character(),
  curation_effort = numeric(),
  n_references = numeric(),
  n_resources = numeric(),
  retrieval_method = character(),
  retrieval_date = character(),
  stringsAsFactors = FALSE
)

if (!is.null(raw_network) && nrow(as.data.frame(raw_network)) > 0) {
  tf_network <- normalize_collectri_network(raw_network, retrieval_method, source_network)
} else if (!any(issues$severity == "ERROR")) {
  add_issue("ERROR", "Could not retrieve a TF-target network.", "All retrieval methods failed.")
}

if (nrow(tf_network) == 0 && !any(issues$severity == "ERROR")) {
  add_issue("ERROR", "TF-target network retrieval returned zero usable rows.", retrieval_method)
}

measured_subset <- tf_network[toupper(tf_network$target_gene) %in% measured_genes, , drop = FALSE]

if (nrow(tf_network) > 0 && nrow(measured_subset) == 0) {
  add_issue(
    "WARNING",
    "No measured genes matched TF-target network targets.",
    "Downstream activity inference will have no TF coverage."
  )
}

coverage <- data.frame(
  source_regulator = character(),
  source_network = character(),
  total_network_targets = integer(),
  measured_targets = integer(),
  activating_measured_targets = integer(),
  repressing_measured_targets = integer(),
  measured_target_fraction_of_regulator = numeric(),
  measured_target_fraction_of_gene_set = numeric(),
  measured_target_genes = character(),
  measured_target_list_truncated = logical(),
  stringsAsFactors = FALSE
)

if (nrow(tf_network) > 0) {
  regulators <- sort(unique(tf_network$source_regulator))

  coverage_rows <- list()

  for (regulator in regulators) {
    all_rows <- tf_network[tf_network$source_regulator == regulator, , drop = FALSE]
    measured_rows <- measured_subset[measured_subset$source_regulator == regulator, , drop = FALSE]

    all_targets <- sort(unique(all_rows$target_gene))
    measured_targets <- sort(unique(measured_rows$target_gene))

    shown_targets <- head(measured_targets, 100)

    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      source_regulator = regulator,
      source_network = source_network,
      total_network_targets = length(all_targets),
      measured_targets = length(measured_targets),
      activating_measured_targets = length(unique(measured_rows$target_gene[measured_rows$weight > 0])),
      repressing_measured_targets = length(unique(measured_rows$target_gene[measured_rows$weight < 0])),
      measured_target_fraction_of_regulator = ifelse(length(all_targets) > 0, length(measured_targets) / length(all_targets), 0),
      measured_target_fraction_of_gene_set = ifelse(length(measured_genes) > 0, length(measured_targets) / length(measured_genes), 0),
      measured_target_genes = paste(shown_targets, collapse = ";"),
      measured_target_list_truncated = length(measured_targets) > length(shown_targets),
      stringsAsFactors = FALSE
    )
  }

  coverage <- do.call(rbind, coverage_rows)
  coverage <- coverage[
    order(-coverage$measured_targets, -coverage$measured_target_fraction_of_regulator, coverage$source_regulator),
    ,
    drop = FALSE
  ]
}

write_tsv(tf_network, file.path(processed_dir, "tf_target_network.tsv"))
write_tsv(tf_network, file.path(cache_dir, "tf_target_network_collectri.tsv"))
write_tsv(measured_subset, file.path(processed_dir, "tf_target_network_measured_gene_subset.tsv"))
write_tsv(measured_subset, file.path(cache_dir, "tf_target_network_measured_gene_subset.tsv"))
write_tsv(coverage, file.path(processed_dir, "tf_regulator_coverage_candidates.tsv"))
write_tsv(attempts, file.path(processed_dir, "tf_target_network_retrieval_audit.tsv"))
write.csv(issues, file.path(processed_dir, "tf_target_network_retrieval_issues.csv"), row.names = FALSE, na = "")

status <- if (any(issues$severity == "ERROR")) {
  "FAIL"
} else if (any(issues$severity == "WARNING") || any(attempts$status == "FAILED")) {
  "WARNING"
} else {
  "PASS"
}

summary <- data.frame(
  metric = c(
    "node_version",
    "status",
    "species",
    "organism_tax_id",
    "source_network",
    "retrieval_method",
    "network_rows",
    "unique_regulators",
    "unique_network_targets",
    "measured_genes",
    "measured_network_rows",
    "regulators_with_measured_targets",
    "maximum_measured_targets_per_regulator",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    species,
    tax_id,
    source_network,
    retrieval_method,
    nrow(tf_network),
    if (nrow(tf_network) > 0) length(unique(tf_network$source_regulator)) else 0,
    if (nrow(tf_network) > 0) length(unique(tf_network$target_gene)) else 0,
    length(measured_genes),
    nrow(measured_subset),
    if (nrow(coverage) > 0) sum(coverage$measured_targets > 0) else 0,
    if (nrow(coverage) > 0) max(coverage$measured_targets, na.rm = TRUE) else 0,
    sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "tf_target_network_retrieval_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      species = species,
      organism_tax_id = tax_id,
      source_network = source_network,
      retrieval_method = retrieval_method,
      network_rows = nrow(tf_network),
      unique_regulators = if (nrow(tf_network) > 0) length(unique(tf_network$source_regulator)) else 0,
      unique_network_targets = if (nrow(tf_network) > 0) length(unique(tf_network$target_gene)) else 0,
      measured_genes = length(measured_genes),
      measured_network_rows = nrow(measured_subset),
      regulators_with_measured_targets = if (nrow(coverage) > 0) sum(coverage$measured_targets > 0) else 0,
      maximum_measured_targets_per_regulator = if (nrow(coverage) > 0) max(coverage$measured_targets, na.rm = TRUE) else 0,
      warnings = sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "tf_target_network_retrieval_summary.json"),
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

attempt_rows <- if (nrow(attempts) > 0) {
  paste(
    apply(attempts, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["method"]]), "</td>",
        "<td>", html_escape(row[["status"]]), "</td>",
        "<td>", html_escape(row[["rows"]]), "</td>",
        "<td>", html_escape(row[["message"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"4\">No retrieval attempts recorded.</td></tr>"
}

top_coverage <- coverage[coverage$measured_targets > 0, , drop = FALSE]
top_coverage <- top_coverage[seq_len(min(30, nrow(top_coverage))), , drop = FALSE]

coverage_rows <- if (nrow(top_coverage) > 0) {
  paste(
    apply(top_coverage, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["source_regulator"]]), "</td>",
        "<td>", html_escape(row[["total_network_targets"]]), "</td>",
        "<td>", html_escape(row[["measured_targets"]]), "</td>",
        "<td>", html_escape(round(as.numeric(row[["measured_target_fraction_of_regulator"]]), 3)), "</td>",
        "<td>", html_escape(row[["measured_target_genes"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"5\">No regulators have measured targets.</td></tr>"
}

issue_rows <- if (nrow(issues) > 0) {
  paste(
    apply(issues, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["severity"]]), "</td>",
        "<td>", html_escape(row[["issue"]]), "</td>",
        "<td>", html_escape(row[["detail"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"3\">No retrieval issues.</td></tr>"
}

html <- paste0(
  "<!doctype html>\n",
  "<html><head><meta charset=\"utf-8\"><title>TF-target network retrieval</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}code{font-size:12px;}",
  "</style></head><body>\n",
  "<h1>TF-target network retrieval</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Retrieval attempts</h2>",
  "<table><tr><th>Method</th><th>Status</th><th>Rows</th><th>Message</th></tr>",
  attempt_rows,
  "</table>\n",
  "<h2>Top regulator coverage candidates</h2>",
  "<table><tr><th>Regulator</th><th>Total network targets</th><th>Measured targets</th><th>Measured fraction</th><th>Measured target genes</th></tr>",
  coverage_rows,
  "</table>\n",
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "tf_target_network_retrieval_report.html"))

message("TF-target network retrieval complete.")
message("Status: ", status)
message("Source network: ", source_network)
message("Retrieval method: ", retrieval_method)
message("Network rows: ", nrow(tf_network))
message("Measured network rows: ", nrow(measured_subset))
message("Regulators with measured targets: ", if (nrow(coverage) > 0) sum(coverage$measured_targets > 0) else 0)
message("Warnings: ", sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/, data/cached/activity_networks/, and outputs/.")

if (status == "FAIL") {
  stop("TF-target network retrieval failed. See data/processed/tf_target_network_retrieval_issues.csv", call. = FALSE)
}