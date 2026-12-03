#!/usr/bin/env Rscript
# language: R

node_version <- "retrieve_pathway_response_signatures_v1.0"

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
      function(v) paste(clean(unlist(v, recursive = TRUE, use.names = FALSE)), collapse = ";"),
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

call_known_args <- function(fn, args) {
  fml <- names(formals(fn))
  if (is.null(fml) || "..." %in% fml) {
    return(do.call(fn, args))
  }

  do.call(fn, args[names(args) %in% fml])
}

get_param <- function(parameters, key, default = "") {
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

species_to_common <- function(species) {
  species <- tolower(clean(species))

  if (species %in% c("homo sapiens", "human", "hsapiens", "9606")) {
    return("Human")
  }

  if (species %in% c("mus musculus", "mouse", "mmusculus", "10090")) {
    return("Mouse")
  }

  "Human"
}

species_to_decoupler <- function(species) {
  species <- tolower(clean(species))

  if (species %in% c("homo sapiens", "human", "hsapiens", "9606")) {
    return("human")
  }

  if (species %in% c("mus musculus", "mouse", "mmusculus", "10090")) {
    return("mouse")
  }

  "human"
}

load_progeny_package_model <- function(common_species) {
  if (!requireNamespace("progeny", quietly = TRUE)) {
    stop("R package progeny is not installed.")
  }

  object_name <- ifelse(common_species == "Mouse", "model_mouse_full", "model_human_full")
  env <- new.env(parent = emptyenv())

  suppressWarnings(utils::data(list = object_name, package = "progeny", envir = env))

  if (exists(object_name, envir = env, inherits = FALSE)) {
    return(get(object_name, envir = env, inherits = FALSE))
  }

  ns <- asNamespace("progeny")
  if (exists(object_name, envir = ns, inherits = FALSE)) {
    return(get(object_name, envir = ns, inherits = FALSE))
  }

  stop(paste("Could not load", object_name, "from package progeny."))
}

load_progeny_rda_from_github <- function(common_species) {
  object_name <- ifelse(common_species == "Mouse", "model_mouse_full", "model_human_full")
  file_name <- paste0(object_name, ".rda")
  url <- paste0("https://raw.githubusercontent.com/saezlab/progeny/master/data/", file_name)
  cache_file <- file.path(cache_dir, file_name)

  if (!file.exists(cache_file) || file.info(cache_file)$size == 0) {
    ok <- tryCatch(
      {
        utils::download.file(url, cache_file, mode = "wb", quiet = TRUE)
        TRUE
      },
      error = function(e) {
        stop(conditionMessage(e))
      },
      warning = function(w) {
        invokeRestart("muffleWarning")
      }
    )

    if (!ok || !file.exists(cache_file) || file.info(cache_file)$size == 0) {
      stop("Downloaded PROGENy model file is missing or empty.")
    }
  }

  env <- new.env(parent = emptyenv())
  load(cache_file, envir = env)

  if (!exists(object_name, envir = env, inherits = FALSE)) {
    stop(paste("Cached RDA did not contain", object_name))
  }

  get(object_name, envir = env, inherits = FALSE)
}

fetch_decoupleR_progeny <- function(organism_arg, top_targets) {
  if (!requireNamespace("decoupleR", quietly = TRUE)) {
    stop("R package decoupleR is not installed.")
  }

  ns <- asNamespace("decoupleR")
  if (!exists("get_progeny", envir = ns, inherits = FALSE)) {
    stop("decoupleR::get_progeny is not available in this installation.")
  }

  fn <- get("get_progeny", envir = ns)
  suppressWarnings(call_known_args(
    fn,
    list(
      organism = organism_arg,
      top = top_targets,
      license = "academic"
    )
  ))
}

normalize_pathway_signatures <- function(raw_model, retrieval_method, source_network, top_targets_per_pathway) {
  raw_model <- as.data.frame(raw_model, stringsAsFactors = FALSE)

  if (nrow(raw_model) == 0) {
    return(data.frame(
      pathway = character(),
      target_gene = character(),
      weight = numeric(),
      p_value = numeric(),
      source_network = character(),
      retrieval_method = character(),
      retrieval_date = character(),
      stringsAsFactors = FALSE
    ))
  }

  pathway <- pick_col(raw_model, c("source", "pathway", "pathway_name", "geneset"))
  target_gene <- pick_col(raw_model, c("target", "gene", "genesymbol", "target_gene"))

  weight <- pick_num_col(raw_model, c("weight", "mor", "value", "likelihood"), default = NA_real_)
  p_value <- pick_num_col(raw_model, c("p_value", "p.value", "pvalue", "p"), default = NA_real_)

  if (all(!is.finite(weight))) {
    stop("No usable pathway-signature weight column was found.")
  }

  pathway_model <- data.frame(
    pathway = clean(pathway),
    target_gene = toupper(clean(target_gene)),
    weight = weight,
    p_value = p_value,
    source_network = source_network,
    retrieval_method = retrieval_method,
    retrieval_date = as.character(Sys.Date()),
    stringsAsFactors = FALSE
  )

  pathway_model <- pathway_model[
    pathway_model$pathway != "" &
      pathway_model$target_gene != "" &
      is.finite(pathway_model$weight) &
      pathway_model$weight != 0,
    ,
    drop = FALSE
  ]

  pathway_model <- pathway_model[
    !duplicated(paste(pathway_model$pathway, pathway_model$target_gene, pathway_model$weight, sep = "\r")),
    ,
    drop = FALSE
  ]

  if (is.finite(top_targets_per_pathway) && top_targets_per_pathway > 0) {
    kept <- list()

    for (pathway_name in sort(unique(pathway_model$pathway))) {
      rows <- pathway_model[pathway_model$pathway == pathway_name, , drop = FALSE]

      rows <- rows[
        order(
          ifelse(is.finite(rows$p_value), rows$p_value, Inf),
          -abs(rows$weight),
          rows$target_gene
        ),
        ,
        drop = FALSE
      ]

      kept[[length(kept) + 1]] <- rows[seq_len(min(top_targets_per_pathway, nrow(rows))), , drop = FALSE]
    }

    pathway_model <- do.call(rbind, kept)
  }

  pathway_model$weight_direction <- ifelse(
    pathway_model$weight > 0,
    "positive_response",
    "negative_response"
  )

  pathway_model[
    order(pathway_model$pathway, ifelse(is.finite(pathway_model$p_value), pathway_model$p_value, Inf), pathway_model$target_gene),
    ,
    drop = FALSE
  ]
}

network_sources <- read_tsv(file.path(processed_dir, "network_sources_validated.tsv"), required = TRUE)
resolved_genes <- read_tsv(file.path(processed_dir, "resolved_activity_genes.tsv"), required = TRUE)
parameters <- read_tsv(file.path(processed_dir, "activity_inference_parameters_validated.tsv"), required = TRUE)

species <- get_param(parameters, "species", "Homo sapiens")
common_species <- species_to_common(species)
organism_arg <- species_to_decoupler(species)

if (!all(c("network_type", "enabled", "collection") %in% colnames(network_sources))) {
  add_issue("ERROR", "network_sources_validated.tsv is missing required network configuration columns.")
}

pathway_sources <- data.frame(stringsAsFactors = FALSE)

if (!any(issues$severity == "ERROR")) {
  enabled <- toupper(clean(network_sources$enabled)) %in% c("TRUE", "YES", "1")
  pathway_sources <- network_sources[enabled & clean(network_sources$network_type) == "pathway_signatures", , drop = FALSE]

  if (nrow(pathway_sources) == 0) {
    add_issue("ERROR", "No enabled pathway-signature source is configured.")
  }
}

source_network <- "PROGENy"
top_targets <- 500
min_targets_required <- as.numeric(get_param(parameters, "min_pathway_targets", "10"))

if (nrow(pathway_sources) > 0) {
  source_network <- clean(pathway_sources$collection[1])
  if (source_network == "") {
    source_network <- "PROGENy"
  }

  if ("top_targets_per_pathway" %in% colnames(pathway_sources)) {
    configured_top <- clean(pathway_sources$top_targets_per_pathway[1])
    if (configured_top != "") {
      top_targets <- suppressWarnings(as.numeric(configured_top))
    }
  }

  if (!is.finite(top_targets) || top_targets < 1) {
    top_targets <- 500
  }

  if ("min_targets_required" %in% colnames(pathway_sources)) {
    configured_min <- suppressWarnings(as.numeric(clean(pathway_sources$min_targets_required[1])))
    if (is.finite(configured_min) && configured_min > 0) {
      min_targets_required <- configured_min
    }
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

raw_model <- NULL
retrieval_method <- ""

if (!any(issues$severity == "ERROR")) {
  raw_model <- tryCatch(
    fetch_decoupleR_progeny(organism_arg, top_targets),
    error = function(e) {
      add_attempt("decoupleR::get_progeny", "FAILED", conditionMessage(e), 0)
      NULL
    }
  )

  if (!is.null(raw_model) && nrow(as.data.frame(raw_model)) > 0) {
    retrieval_method <- "decoupleR::get_progeny"
    add_attempt(retrieval_method, "PASS", "Retrieved pathway-response signatures.", nrow(as.data.frame(raw_model)))
  }

  if (is.null(raw_model) || nrow(as.data.frame(raw_model)) == 0) {
    raw_model <- tryCatch(
      load_progeny_package_model(common_species),
      error = function(e) {
        add_attempt("progeny package model", "FAILED", conditionMessage(e), 0)
        NULL
      }
    )

    if (!is.null(raw_model) && nrow(as.data.frame(raw_model)) > 0) {
      retrieval_method <- "progeny package model"
      add_attempt(retrieval_method, "PASS", "Loaded packaged PROGENy model.", nrow(as.data.frame(raw_model)))
    }
  }

  if (is.null(raw_model) || nrow(as.data.frame(raw_model)) == 0) {
    raw_model <- tryCatch(
      load_progeny_rda_from_github(common_species),
      error = function(e) {
        add_attempt("PROGENy GitHub RDA fallback", "FAILED", conditionMessage(e), 0)
        NULL
      }
    )

    if (!is.null(raw_model) && nrow(as.data.frame(raw_model)) > 0) {
      retrieval_method <- "PROGENy GitHub RDA fallback"
      add_attempt(retrieval_method, "PASS", "Loaded official PROGENy model RDA.", nrow(as.data.frame(raw_model)))
    }
  }
}

pathway_signatures <- data.frame(
  pathway = character(),
  target_gene = character(),
  weight = numeric(),
  p_value = numeric(),
  source_network = character(),
  retrieval_method = character(),
  retrieval_date = character(),
  weight_direction = character(),
  stringsAsFactors = FALSE
)

if (!is.null(raw_model) && nrow(as.data.frame(raw_model)) > 0) {
  pathway_signatures <- tryCatch(
    normalize_pathway_signatures(raw_model, retrieval_method, source_network, top_targets),
    error = function(e) {
      add_issue("ERROR", "Could not normalize pathway-response signatures.", conditionMessage(e))
      pathway_signatures
    }
  )
} else if (!any(issues$severity == "ERROR")) {
  add_issue("ERROR", "Could not retrieve pathway-response signatures.", "All retrieval methods failed.")
}

if (nrow(pathway_signatures) == 0 && !any(issues$severity == "ERROR")) {
  add_issue("ERROR", "Pathway-signature retrieval returned zero usable rows.", retrieval_method)
}

measured_subset <- pathway_signatures[toupper(pathway_signatures$target_gene) %in% measured_genes, , drop = FALSE]

if (nrow(pathway_signatures) > 0 && nrow(measured_subset) == 0) {
  add_issue(
    "WARNING",
    "No measured genes matched pathway-response signatures.",
    "Downstream pathway activity inference will have no coverage."
  )
}

coverage <- data.frame(
  pathway = character(),
  source_network = character(),
  total_signature_targets = integer(),
  measured_targets = integer(),
  positive_response_measured_targets = integer(),
  negative_response_measured_targets = integer(),
  measured_target_fraction_of_pathway = numeric(),
  measured_target_fraction_of_gene_set = numeric(),
  min_targets_required = numeric(),
  coverage_status = character(),
  measured_target_genes = character(),
  measured_target_list_truncated = logical(),
  stringsAsFactors = FALSE
)

if (nrow(pathway_signatures) > 0) {
  coverage_rows <- list()

  for (pathway_name in sort(unique(pathway_signatures$pathway))) {
    all_rows <- pathway_signatures[pathway_signatures$pathway == pathway_name, , drop = FALSE]
    measured_rows <- measured_subset[measured_subset$pathway == pathway_name, , drop = FALSE]

    all_targets <- sort(unique(all_rows$target_gene))
    measured_targets <- sort(unique(measured_rows$target_gene))
    shown_targets <- head(measured_targets, 100)

    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      pathway = pathway_name,
      source_network = source_network,
      total_signature_targets = length(all_targets),
      measured_targets = length(measured_targets),
      positive_response_measured_targets = length(unique(measured_rows$target_gene[measured_rows$weight > 0])),
      negative_response_measured_targets = length(unique(measured_rows$target_gene[measured_rows$weight < 0])),
      measured_target_fraction_of_pathway = ifelse(length(all_targets) > 0, length(measured_targets) / length(all_targets), 0),
      measured_target_fraction_of_gene_set = ifelse(length(measured_genes) > 0, length(measured_targets) / length(measured_genes), 0),
      min_targets_required = min_targets_required,
      coverage_status = ifelse(length(measured_targets) >= min_targets_required, "sufficient", "insufficient"),
      measured_target_genes = paste(shown_targets, collapse = ";"),
      measured_target_list_truncated = length(measured_targets) > length(shown_targets),
      stringsAsFactors = FALSE
    )
  }

  coverage <- do.call(rbind, coverage_rows)
  coverage <- coverage[
    order(coverage$coverage_status, -coverage$measured_targets, coverage$pathway),
    ,
    drop = FALSE
  ]

  insufficient <- coverage$pathway[coverage$coverage_status == "insufficient"]
  if (length(insufficient) > 0) {
    add_issue(
      "WARNING",
      "Some pathways have insufficient measured target coverage.",
      paste(insufficient, collapse = ";")
    )
  }
}

write_tsv(pathway_signatures, file.path(processed_dir, "pathway_response_signatures.tsv"))
write_tsv(pathway_signatures, file.path(cache_dir, "pathway_response_signatures_progeny.tsv"))
write_tsv(measured_subset, file.path(processed_dir, "pathway_response_signatures_measured_gene_subset.tsv"))
write_tsv(measured_subset, file.path(cache_dir, "pathway_response_signatures_measured_gene_subset.tsv"))
write_tsv(coverage, file.path(processed_dir, "pathway_coverage_candidates.tsv"))
write_tsv(attempts, file.path(processed_dir, "pathway_signature_retrieval_audit.tsv"))
write.csv(issues, file.path(processed_dir, "pathway_signature_retrieval_issues.csv"), row.names = FALSE, na = "")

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
    "source_network",
    "retrieval_method",
    "top_targets_per_pathway",
    "signature_rows",
    "pathways",
    "unique_signature_targets",
    "measured_genes",
    "measured_signature_rows",
    "pathways_with_sufficient_coverage",
    "pathways_with_insufficient_coverage",
    "maximum_measured_targets_per_pathway",
    "warnings",
    "errors"
  ),
  value = c(
    node_version,
    status,
    species,
    source_network,
    retrieval_method,
    top_targets,
    nrow(pathway_signatures),
    if (nrow(pathway_signatures) > 0) length(unique(pathway_signatures$pathway)) else 0,
    if (nrow(pathway_signatures) > 0) length(unique(pathway_signatures$target_gene)) else 0,
    length(measured_genes),
    nrow(measured_subset),
    if (nrow(coverage) > 0) sum(coverage$coverage_status == "sufficient") else 0,
    if (nrow(coverage) > 0) sum(coverage$coverage_status == "insufficient") else 0,
    if (nrow(coverage) > 0) max(coverage$measured_targets, na.rm = TRUE) else 0,
    sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"),
    sum(issues$severity == "ERROR")
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, file.path(processed_dir, "pathway_signature_retrieval_summary.tsv"))

if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(
    list(
      node_version = node_version,
      status = status,
      species = species,
      source_network = source_network,
      retrieval_method = retrieval_method,
      top_targets_per_pathway = top_targets,
      signature_rows = nrow(pathway_signatures),
      pathways = if (nrow(pathway_signatures) > 0) length(unique(pathway_signatures$pathway)) else 0,
      unique_signature_targets = if (nrow(pathway_signatures) > 0) length(unique(pathway_signatures$target_gene)) else 0,
      measured_genes = length(measured_genes),
      measured_signature_rows = nrow(measured_subset),
      pathways_with_sufficient_coverage = if (nrow(coverage) > 0) sum(coverage$coverage_status == "sufficient") else 0,
      pathways_with_insufficient_coverage = if (nrow(coverage) > 0) sum(coverage$coverage_status == "insufficient") else 0,
      warnings = sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"),
      errors = sum(issues$severity == "ERROR")
    ),
    path = file.path(processed_dir, "pathway_signature_retrieval_summary.json"),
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

coverage_rows <- if (nrow(coverage) > 0) {
  paste(
    apply(coverage, 1, function(row) {
      paste0(
        "<tr>",
        "<td>", html_escape(row[["pathway"]]), "</td>",
        "<td>", html_escape(row[["total_signature_targets"]]), "</td>",
        "<td>", html_escape(row[["measured_targets"]]), "</td>",
        "<td>", html_escape(row[["coverage_status"]]), "</td>",
        "<td>", html_escape(row[["measured_target_genes"]]), "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  )
} else {
  "<tr><td colspan=\"5\">No pathway coverage rows available.</td></tr>"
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
  "<html><head><meta charset=\"utf-8\"><title>Pathway-response signature retrieval</title>",
  "<style>",
  "body{font-family:Arial,sans-serif;margin:32px;color:#222;line-height:1.45;}",
  "h1{margin-bottom:8px;}h2{margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:6px;}",
  "table{border-collapse:collapse;width:100%;font-size:13px;margin-top:12px;}",
  "th,td{border:1px solid #ddd;padding:6px 8px;text-align:left;vertical-align:top;}",
  "th{background:#f2f2f2;}code{font-size:12px;}",
  "</style></head><body>\n",
  "<h1>Pathway-response signature retrieval</h1>\n",
  "<p>Status: <strong>", html_escape(status), "</strong></p>\n",
  "<h2>Summary</h2><table><tr><th>Metric</th><th>Value</th></tr>",
  summary_rows,
  "</table>\n",
  "<h2>Retrieval attempts</h2>",
  "<table><tr><th>Method</th><th>Status</th><th>Rows</th><th>Message</th></tr>",
  attempt_rows,
  "</table>\n",
  "<h2>Pathway coverage candidates</h2>",
  "<table><tr><th>Pathway</th><th>Total signature targets</th><th>Measured targets</th><th>Coverage status</th><th>Measured target genes</th></tr>",
  coverage_rows,
  "</table>\n",
  "<h2>Issues</h2>",
  "<table><tr><th>Severity</th><th>Issue</th><th>Detail</th></tr>",
  issue_rows,
  "</table>\n",
  "</body></html>\n"
)

writeLines(html, file.path(outputs_dir, "pathway_signature_retrieval_report.html"))

message("Pathway-response signature retrieval complete.")
message("Status: ", status)
message("Source network: ", source_network)
message("Retrieval method: ", retrieval_method)
message("Signature rows: ", nrow(pathway_signatures))
message("Measured signature rows: ", nrow(measured_subset))
message("Pathways with sufficient coverage: ", if (nrow(coverage) > 0) sum(coverage$coverage_status == "sufficient") else 0)
message("Warnings: ", sum(issues$severity == "WARNING") + sum(attempts$status == "FAILED"))
message("Errors: ", sum(issues$severity == "ERROR"))
message("Outputs written to data/processed/, data/cached/activity_networks/, and outputs/.")

if (status == "FAIL") {
  stop("Pathway-response signature retrieval failed. See data/processed/pathway_signature_retrieval_issues.csv", call. = FALSE)
}