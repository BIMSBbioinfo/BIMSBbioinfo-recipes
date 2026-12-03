#!/usr/bin/env Rscript
# language: R

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("The R package jsonlite is required.", call. = FALSE)
}

processed_dir <- "data/processed"
outputs_dir <- "outputs"
cards_dir <- file.path(outputs_dir, "target_cards")
src_dir <- "src/reporting"

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cards_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

node_version <- "generate_target_cards_v3.5"
rule_version <- "target_card_reporting_rules_v3.5"

P <- function(...) file.path(processed_dir, ...)
O <- function(...) file.path(outputs_dir, ...)

read_tsv <- function(path) {
  if (!file.exists(path)) return(data.frame())
  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

copy_out <- function(path) {
  if (file.exists(path)) file.copy(path, O(basename(path)), overwrite = TRUE)
}

clean <- function(x) {
  if (length(x) == 0 || is.null(x)) return("")
  x <- as.character(x[1])
  if (is.na(x)) "" else gsub("[\r\n\t]+", " ", x)
}

nonempty <- function(x, default = "not_stated") {
  x <- clean(x)
  if (x == "") default else x
}

esc <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\r\n\t]+", " ", x)

  if (requireNamespace("htmltools", quietly = TRUE)) {
    return(htmltools::htmlEscape(x))
  }

  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]+", "_", clean(x))
  x <- gsub("^_+|_+$", "", x)
  ifelse(x == "", "target", x)
}

first_col <- function(df, cols) {
  hit <- intersect(cols, names(df))
  if (length(hit)) hit[1] else NA_character_
}

pick <- function(row, cols, default = "not_stated") {
  if (is.null(row) || !nrow(row)) return(default)
  col <- first_col(row, cols)
  if (is.na(col)) return(default)
  nonempty(row[[col]][1], default)
}

truthy <- function(x) {
  tolower(clean(x)) %in% c("true", "yes", "y", "1")
}

row_for <- function(df, gene, cols = c("approved_symbol", "gene", "Gene")) {
  if (!nrow(df)) return(NULL)
  col <- first_col(df, cols)
  if (is.na(col)) return(NULL)
  vals <- toupper(vapply(df[[col]], clean, character(1)))
  hit <- which(vals == toupper(gene))
  if (length(hit)) df[hit[1], , drop = FALSE] else NULL
}

rows_for <- function(df, gene, cols = c("approved_symbol", "gene", "Gene")) {
  if (!nrow(df)) return(df)
  col <- first_col(df, cols)
  if (is.na(col)) return(df[0, , drop = FALSE])
  vals <- toupper(vapply(df[[col]], clean, character(1)))
  df[vals == toupper(gene), , drop = FALSE]
}

collapse_vals <- function(x, default = "not_stated") {
  x <- unique(vapply(x, nonempty, character(1), default = ""))
  x <- x[x != "" & x != "not_stated"]
  if (!length(x)) default else paste(x, collapse = ";")
}

pmid_tokens <- function(x) {
  out <- unlist(regmatches(clean(x), gregexpr("[0-9]{6,}", clean(x))))
  unique(out[out != ""])
}

publication_label <- function(pmid, records) {
  pmid <- pmid_tokens(pmid)[1]

  if (is.na(pmid) || pmid == "") {
    return("not_stated")
  }

  if (!nrow(records) || !"pmid" %in% names(records)) {
    return(paste0("PMID ", pmid))
  }

  record_pmids <- vapply(records$pmid, clean, character(1))
  hit <- records[record_pmids == pmid, , drop = FALSE]

  if (!nrow(hit)) {
    return(paste0("PMID ", pmid))
  }

  paste0(
    "PMID ", pmid,
    " | ", pick(hit, "title", ""),
    " | ", pick(hit, c("publication_year", "publication_date"), ""),
    " | ", pick(hit, "journal", "")
  )
}

html_table <- function(df, max_rows = 20) {
  if (is.null(df) || !nrow(df) || !ncol(df)) {
    return("<p>not_stated</p>")
  }

  df <- df[seq_len(min(nrow(df), max_rows)), , drop = FALSE]

  head <- paste0(
    "<tr>",
    paste0("<th>", esc(names(df)), "</th>", collapse = ""),
    "</tr>"
  )

  body <- apply(df, 1, function(r) {
    paste0(
      "<tr>",
      paste0("<td>", esc(r), "</td>", collapse = ""),
      "</tr>"
    )
  })

  paste0(
    "<table><thead>",
    head,
    "</thead><tbody>",
    paste(body, collapse = "\n"),
    "</tbody></table>"
  )
}

feature_view <- function(df, domain, cols, max_rows = 8) {
  if (!nrow(df) || !"evidence_domain" %in% names(df)) {
    return(data.frame())
  }

  x <- df[tolower(df$evidence_domain) == tolower(domain), , drop = FALSE]
  keep <- intersect(cols, names(x))

  if (!nrow(x) || !length(keep)) {
    return(data.frame())
  }

  x[seq_len(min(nrow(x), max_rows)), keep, drop = FALSE]
}

scores <- read_tsv(P("final_ranked_target_scores.tsv"))
flags <- read_tsv(P("target_flags.tsv"))
features <- read_tsv(P("target_features.tsv"))
components <- read_tsv(P("target_score_components.tsv"))
confidence <- read_tsv(P("confidence_components.tsv"))
benchmark <- read_tsv(P("benchmark_target_scores.tsv"))
lit <- read_tsv(P("literature_interpretation_for_target_cards.tsv"))
lit_records <- read_tsv(P("literature_evidence_records.tsv"))
compounds <- read_tsv(P("known_compounds_and_clinical_candidates.tsv"))

issues <- data.frame(
  level = character(),
  item = character(),
  message = character(),
  stringsAsFactors = FALSE
)

add_issue <- function(level, item, message) {
  issues <<- rbind(
    issues,
    data.frame(
      level = level,
      item = item,
      message = message,
      stringsAsFactors = FALSE
    )
  )
}

if (!nrow(scores)) {
  add_issue("ERROR", "final_ranked_target_scores.tsv", "Required ranked score table is missing or empty.")
}

if (!nrow(flags)) {
  add_issue("ERROR", "target_flags.tsv", "Required eligibility and safety flag table is missing or empty.")
}

gene_sources <- list()

for (df in list(flags, scores, lit)) {
  col <- first_col(df, c("approved_symbol", "gene", "Gene"))
  if (!is.na(col)) {
    gene_sources[[length(gene_sources) + 1]] <- df[[col]]
  }
}

genes <- unique(vapply(unlist(gene_sources, use.names = FALSE), clean, character(1)))
genes <- genes[genes != ""]

if (!length(genes)) {
  write_tsv(issues, P("generate_target_cards_issues.csv"))
  stop("No target genes available for card generation.", call. = FALSE)
}

make_explanation <- function(gene, lit_row, flag_row) {
  llm_text <- pick(lit_row, "short_referenced_explanation", "")

  if (llm_text != "") {
    return(llm_text)
  }

  reason <- collapse_vals(
    c(
      pick(flag_row, "review_required_reasons", ""),
      pick(flag_row, "hard_exclude_reasons", "")
    ),
    ""
  )

  if (reason != "") {
    return(paste0(gene, " requires review because: ", reason, "."))
  }

  paste0(
    gene,
    " was ranked from deterministic dependency, patient, safety, tractability, and literature features."
  )
}

validation_text <- function(modality, eligibility, risks) {
  m <- tolower(modality)

  base <- c(
    "orthogonal perturbation assay",
    "rescue experiment",
    "target-engagement assay"
  )

  if (grepl("antibody|adc|car|bispecific", m)) {
    base <- c(
      base,
      "protein-level surface accessibility assay",
      "normal-cell safety-window test"
    )
  } else if (grepl("small|degrader|glue", m)) {
    base <- c(
      base,
      "selectivity panel",
      "dose-response viability assay"
    )
  } else {
    base <- c(base, "modality feasibility assessment")
  }

  if (grepl("biomarker", tolower(risks))) {
    base <- c(base, "biomarker-positive and biomarker-negative validation")
  }

  if (tolower(eligibility) != "eligible") {
    base <- c(base, "manual review of eligibility flags")
  }

  paste(unique(base), collapse = "; ")
}

card_rows <- list()
version_rows <- list()
manifest_rows <- list()
explanation_rows <- list()
validation_rows <- list()

for (gene in genes) {
  sr <- row_for(scores, gene)
  fr <- row_for(flags, gene)
  lr <- row_for(lit, gene)
  br <- row_for(benchmark, gene)
  gf <- rows_for(features, gene)
  gc <- rows_for(components, gene)
  gconf <- rows_for(confidence, gene)
  grecords <- rows_for(lit_records, gene)
  gcompounds <- rows_for(compounds, gene)

  symbol <- gene
  ensembl <- pick(sr, "ensembl_gene_id", pick(fr, "ensembl_gene_id", ""))
  gene_name <- pick(sr, "gene_name", pick(fr, "gene_name", ""))
  cancer <- pick(sr, "cancer_type", pick(fr, "cancer_type", pick(lr, "cancer", "")))
  eligibility <- pick(sr, "eligibility_decision", pick(fr, "eligibility_decision", "not_stated"))
  rank <- pick(sr, c("final_rank", "rank"), "not_ranked")
  score <- pick(sr, "total_score_0_100", "not_ranked")
  confidence_level <- pick(sr, c("confidence_level", "confidence_category"), "not_ranked")
  confidence_score <- pick(sr, c("final_confidence_score_0_1", "confidence_score_0_1"), "")
  modality <- pick(sr, "assigned_best_modality", pick(fr, "assigned_best_modality", "not_stated"))
  coverage <- pick(sr, "patient_coverage_score_0_1", "not_stated")
  common_flag <- pick(fr, "common_essential_flag", pick(sr, "common_essential_flag", "not_stated"))
  critical_flag <- pick(fr, c("broad_or_critical_normal_expression_flag", "critical_tissue_flag"), "not_stated")
  hard <- pick(sr, "hard_exclude_reasons", pick(fr, "hard_exclude_reasons", ""))
  review <- pick(sr, "review_required_reasons", pick(fr, "review_required_reasons", ""))
  concern <- collapse_vals(c(hard, review), "not_stated")

  supp_pmid <- pick(lr, c("strongest_supportive_pmid", "strongest_supportive_publication"), "not_stated")
  caut_pmid <- pick(lr, c("strongest_cautionary_pmid", "strongest_contradictory_publication", "strongest_contradictory_or_cautionary_pmid"), "not_stated")
  selected_pmids <- pick(lr, "selected_pmids", collapse_vals(grecords$pmid))

  support_publication <- publication_label(supp_pmid, grecords)
  caution_publication <- publication_label(caut_pmid, grecords)
  explanation <- make_explanation(symbol, lr, fr)
  risks <- pick(lr, "key_risks", concern)
  experiments <- pick(lr, "recommended_validation_experiments", validation_text(modality, eligibility, risks))

  has_lit <- !is.null(lr) && nrow(lr) > 0
  lit_conf <- if (has_lit) pick(lr, "interpretation_confidence", "low") else "not_available"
  lit_review <- if (has_lit) truthy(pick(lr, "needs_manual_review", "true")) else TRUE

  card_path <- file.path(cards_dir, paste0(safe_name(symbol), ".html"))

  score_tbl <- data.frame(
    Component = c(
      "Dependency /30",
      "Selectivity and safety /25",
      "Patient evidence /20",
      "Tractability /15",
      "Literature /10"
    ),
    Points = c(
      pick(sr, "dependency_score_points"),
      pick(sr, "tumor_selectivity_and_normal_safety_points"),
      pick(sr, "patient_prevalence_and_genomics_points"),
      pick(sr, "tractability_and_clinical_precedent_points"),
      pick(sr, "experimental_literature_points")
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  version_keep <- intersect(
    c(
      "evidence_domain",
      "data_source",
      "source_version",
      "retrieval_date",
      "sample_count",
      "scoring_rule_version"
    ),
    names(gf)
  )

  gv <- if (length(version_keep)) {
    unique(gf[, version_keep, drop = FALSE])
  } else {
    data.frame()
  }

  if (nrow(gv)) {
    version_rows[[length(version_rows) + 1]] <- data.frame(
      approved_symbol = symbol,
      gv,
      stringsAsFactors = FALSE
    )
  }

  css <- paste0(
    "body{font-family:Arial,sans-serif;margin:2rem;line-height:1.45;color:#202124}",
    "h1,h2{color:#111827}",
    "table{border-collapse:collapse;width:100%;margin:.6rem 0 1.2rem}",
    "th,td{border:1px solid #d1d5db;padding:.35rem;text-align:left;vertical-align:top}",
    "th{background:#f3f4f6}",
    ".muted{color:#6b7280}"
  )

  html <- paste0(
    "<!doctype html><html><head><meta charset=\"utf-8\"><title>",
    esc(symbol),
    " target card</title><style>",
    css,
    "</style></head><body>",
    "<h1>",
    esc(symbol),
    " target card</h1>",
    "<p class=\"muted\">",
    esc(gene_name),
    " | ",
    esc(ensembl),
    " | ",
    esc(cancer),
    "</p>",
    "<h2>Rank and Score</h2>",
    html_table(data.frame(
      Rank = rank,
      `Total score` = score,
      Eligibility = eligibility,
      Confidence = confidence_level,
      `Confidence score` = confidence_score,
      `Likely modality` = modality,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )),
    "<h2>Score Components</h2>",
    html_table(score_tbl),
    "<h2>Eligibility and Safety Flags</h2>",
    html_table(data.frame(
      `Common-essential flag` = common_flag,
      `Critical-tissue flag` = critical_flag,
      `Main concern` = concern,
      `Hard exclusions` = nonempty(hard),
      `Review reasons` = nonempty(review),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )),
    "<h2>DepMap Evidence</h2>",
    html_table(feature_view(
      gf,
      "depmap_dependency",
      c("feature_name", "raw_value", "normalized_subscore", "sample_count", "quality_flag")
    )),
    "<h2>Patient Prevalence</h2>",
    html_table(feature_view(
      gf,
      "patient_genomics",
      c("feature_name", "raw_value", "normalized_subscore", "sample_count", "quality_flag")
    )),
    "<h2>Tumour-versus-normal Evidence</h2>",
    html_table(feature_view(
      gf,
      "tumour_normal_rna",
      c("feature_name", "raw_value", "normalized_subscore", "sample_count", "quality_flag")
    )),
    "<h2>Normal-tissue Protein Evidence</h2>",
    html_table(feature_view(
      gf,
      "normal_tissue_safety",
      c("feature_name", "raw_value", "normalized_subscore", "data_source", "quality_flag")
    )),
    "<h2>Open Targets and ChEMBL Findings</h2>",
    html_table(rbind(
      feature_view(
        gf,
        "open_targets",
        c("feature_name", "raw_value", "normalized_subscore", "data_source", "quality_flag")
      ),
      feature_view(
        gf,
        "tractability_and_drug",
        c("feature_name", "raw_value", "normalized_subscore", "data_source", "quality_flag")
      )
    )),
    "<h2>Known Compounds and Clinical Candidates</h2>",
    html_table(
      gcompounds[
        ,
        intersect(
          c(
            "compound_name",
            "standard_type",
            "standard_value_nm",
            "mechanism_of_action",
            "max_clinical_phase",
            "modality",
            "evidence_role"
          ),
          names(gcompounds)
        ),
        drop = FALSE
      ],
      12
    ),
    "<h2>Literature Interpretation</h2>",
    html_table(data.frame(
      `Strongest supportive publication` = support_publication,
      `Strongest cautionary publication` = caution_publication,
      `Selected PMIDs` = selected_pmids,
      Explanation = explanation,
      `Interpretation confidence` = lit_conf,
      `Needs manual review` = as.character(lit_review),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )),
    "<h2>Key Risks</h2><p>",
    esc(risks),
    "</p>",
    "<h2>Recommended Validation Experiments</h2><p>",
    esc(experiments),
    "</p>",
    "<h2>Benchmark Context</h2>",
    html_table(br[
      ,
      intersect(
        c(
          "benchmark_category",
          "benchmark_alignment",
          "benchmark_alignment_severity",
          "benchmark_alignment_note"
        ),
        names(br)
      ),
      drop = FALSE
    ]),
    "<h2>Data Versions and Retrieval Dates</h2>",
    html_table(gv, 30),
    "<h2>Raw Score Components</h2>",
    html_table(
      gc[
        ,
        intersect(
          c(
            "score_bucket",
            "component_name",
            "raw_value",
            "normalized_subscore",
            "points_awarded",
            "data_sources",
            "scoring_rule"
          ),
          names(gc)
        ),
        drop = FALSE
      ],
      40
    ),
    "<h2>Confidence Components</h2>",
    html_table(
      gconf[
        ,
        intersect(
          c(
            "confidence_component",
            "raw_value",
            "component_score",
            "quality_flag",
            "confidence_rule"
          ),
          names(gconf)
        ),
        drop = FALSE
      ],
      20
    ),
    "</body></html>"
  )

  writeLines(html, card_path)

  card_rows[[length(card_rows) + 1]] <- data.frame(
    approved_symbol = symbol,
    ensembl_gene_id = ensembl,
    gene_name = gene_name,
    cancer_type = cancer,
    eligibility = eligibility,
    rank = rank,
    total_score_0_100 = score,
    dependency_30 = pick(sr, "dependency_score_points"),
    selectivity_and_safety_25 = pick(sr, "tumor_selectivity_and_normal_safety_points"),
    patient_evidence_20 = pick(sr, "patient_prevalence_and_genomics_points"),
    tractability_15 = pick(sr, "tractability_and_clinical_precedent_points"),
    literature_10 = pick(sr, "experimental_literature_points"),
    confidence = confidence_level,
    confidence_score_0_1 = confidence_score,
    suggested_modality = modality,
    patient_coverage = coverage,
    common_essential_flag = common_flag,
    critical_tissue_flag = critical_flag,
    main_supporting_evidence = support_publication,
    main_concern = concern,
    strongest_supportive_publication = support_publication,
    strongest_contradictory_publication = caution_publication,
    supporting_pmids = supp_pmid,
    caution_or_contradictory_pmids = caut_pmid,
    selected_pmids = selected_pmids,
    short_referenced_explanation = explanation,
    key_risks = risks,
    recommended_validation_experiments = experiments,
    literature_interpretation_confidence = lit_conf,
    literature_interpretation_needs_manual_review = lit_review,
    card_path = card_path,
    card_rule_version = rule_version,
    node_version = node_version,
    stringsAsFactors = FALSE
  )

  manifest_rows[[length(manifest_rows) + 1]] <- data.frame(
    approved_symbol = symbol,
    card_path = card_path,
    exists = file.exists(card_path),
    size_bytes = if (file.exists(card_path)) file.info(card_path)$size else 0,
    stringsAsFactors = FALSE
  )

  explanation_rows[[length(explanation_rows) + 1]] <- data.frame(
    approved_symbol = symbol,
    short_referenced_explanation = explanation,
    supporting_pmids = supp_pmid,
    caution_or_contradictory_pmids = caut_pmid,
    strongest_supportive_publication = support_publication,
    strongest_contradictory_publication = caution_publication,
    literature_interpretation_confidence = lit_conf,
    literature_interpretation_needs_manual_review = lit_review,
    card_rule_version = rule_version,
    stringsAsFactors = FALSE
  )

  validation_rows[[length(validation_rows) + 1]] <- data.frame(
    approved_symbol = symbol,
    recommended_validation_experiments = experiments,
    stringsAsFactors = FALSE
  )
}

card_table <- do.call(rbind, card_rows)
manifest <- do.call(rbind, manifest_rows)
explanations <- do.call(rbind, explanation_rows)
validations <- do.call(rbind, validation_rows)

versions <- if (length(version_rows)) {
  do.call(rbind, version_rows)
} else {
  data.frame(
    approved_symbol = character(),
    evidence_domain = character(),
    data_source = character(),
    source_version = character(),
    retrieval_date = character(),
    sample_count = character(),
    scoring_rule_version = character(),
    stringsAsFactors = FALSE
  )
}

ord_rank <- suppressWarnings(as.numeric(card_table$rank))
ord_score <- suppressWarnings(as.numeric(card_table$total_score_0_100))

elig_order <- match(
  card_table$eligibility,
  c("eligible", "review_required", "hard_exclude", "excluded", "ineligible")
)
elig_order[is.na(elig_order)] <- 99

card_table <- card_table[
  order(elig_order, ord_rank, -ord_score, card_table$approved_symbol, na.last = TRUE),
  ,
  drop = FALSE
]

write_tsv(card_table, P("target_card_table.tsv"))
write_tsv(manifest, P("target_cards_manifest.tsv"))
write_tsv(explanations, P("target_card_explanations.tsv"))
write_tsv(validations, P("target_card_validation_recommendations.tsv"))
write_tsv(versions, P("target_card_data_versions.tsv"))
write_tsv(issues, P("generate_target_cards_issues.csv"))

copy_out(P("target_cards_manifest.tsv"))
copy_out(P("target_card_explanations.tsv"))
copy_out(P("target_card_validation_recommendations.tsv"))
copy_out(P("target_card_data_versions.tsv"))

index_links <- paste0(
  "<li><a href=\"target_cards/",
  basename(card_table$card_path),
  "\">",
  esc(card_table$approved_symbol),
  "</a> - ",
  esc(card_table$eligibility),
  ", score ",
  esc(card_table$total_score_0_100),
  "</li>",
  collapse = "\n"
)

writeLines(
  paste0(
    "<!doctype html><html><head><meta charset=\"utf-8\"><title>Target cards</title></head><body>",
    "<h1>Target cards</h1>",
    "<p>Cards generated: ",
    nrow(card_table),
    "</p><ul>",
    index_links,
    "</ul></body></html>"
  ),
  O("target_cards_index.html")
)

status <- if (any(issues$level == "ERROR")) {
  "FAIL"
} else if (nrow(issues)) {
  "WARNING"
} else {
  "PASS"
}

manual_review_count <- sum(vapply(
  card_table$literature_interpretation_needs_manual_review,
  truthy,
  logical(1)
))

writeLines(
  paste0(
    "<!doctype html><html><head><meta charset=\"utf-8\"><title>Generate target cards</title></head><body>",
    "<h1>Generate target cards</h1>",
    "<p>Status: <strong>",
    status,
    "</strong></p>",
    "<ul>",
    "<li>Target cards: ",
    nrow(card_table),
    "</li>",
    "<li>Literature interpretation rows: ",
    nrow(lit),
    "</li>",
    "<li>Literature manual-review rows: ",
    manual_review_count,
    "</li>",
    "</ul>",
    "<p><a href=\"target_cards_index.html\">Target card index</a></p>",
    "</body></html>"
  ),
  O("generate_target_cards_report.html")
)

summary <- data.frame(
  metric = c(
    "status",
    "target_cards",
    "literature_interpretation_rows",
    "literature_manual_review_rows",
    "issues"
  ),
  value = c(
    status,
    nrow(card_table),
    nrow(lit),
    manual_review_count,
    nrow(issues)
  ),
  stringsAsFactors = FALSE
)

write_tsv(summary, P("generate_target_cards_summary.tsv"))

jsonlite::write_json(
  as.list(setNames(summary$value, summary$metric)),
  P("generate_target_cards_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

writeLines(
  paste0(
    "# Generate target cards adapter\n\n",
    "Node version: ",
    node_version,
    "\n\n",
    "This node writes report artifacts under `outputs/`, machine-readable tables under `data/processed/`, and does not create a node-specific root output folder.\n"
  ),
  file.path(src_dir, "generate_target_cards_adapter_notes.md")
)

message("Generated target cards.")
message("Status: ", status)
message("Target cards: ", nrow(card_table))
message("Literature interpretation rows: ", nrow(lit))
message("Literature manual-review rows: ", manual_review_count)
message("Outputs written to data/processed/, src/, and outputs/.")

if (status == "FAIL") {
  stop("Target-card generation failed. See data/processed/generate_target_cards_issues.csv", call. = FALSE)
}