#!/usr/bin/env python3
# language: python

import json
from pathlib import Path
from html import escape


OUTDIR = Path("final_longread_rnaseq_count_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)


def add(items, section, label, path, required=False):
    items.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": required,
    })


def add_file(items, section, label, directory, filename, required=False):
    add(items, section, label, Path(directory) / filename, required=required)


def add_glob(items, section, label_prefix, pattern):
    for path in sorted(Path(".").glob(pattern)):
        if path.is_file():
            add(items, section, f"{label_prefix}: {path.name}", path)


def file_info(item):
    path = Path(item["path"])
    exists = path.exists()

    return {
        **item,
        "exists": exists,
        "size_bytes": path.stat().st_size if exists and path.is_file() else None,
    }


def section_sort_key(section):
    order = [
        "Input validation",
        "Sample metadata",
        "Reference annotation",
        "Validated count data",
        "Standardized counts",
        "Normalized counts",
        "Isoform count QC",
        "Expressed isoforms",
        "Differential isoform expression",
        "Differential transcript usage",
        "Functional gene set enrichment",
        "Workflow summaries",
    ]

    base = section.split(":")[0]

    if base in order:
        return (order.index(base), section)

    return (len(order), section)


expected_outputs = []

# Count-table input validation.
add_file(expected_outputs, "Input validation", "Validation issues", "validate_isoform_count_inputs", "validation_issues.csv")
add_file(expected_outputs, "Input validation", "Validated paths", "validate_isoform_count_inputs", "validated_paths.tsv")
add_file(expected_outputs, "Input validation", "Count matrix summary", "validate_isoform_count_inputs", "count_matrix_summary.tsv")
add_file(expected_outputs, "Input validation", "Sample summary", "validate_isoform_count_inputs", "sample_summary.tsv")
add_file(expected_outputs, "Input validation", "Contrast summary", "validate_isoform_count_inputs", "contrast_summary.tsv")
add_file(expected_outputs, "Input validation", "Input summary", "validate_isoform_count_inputs", "input_summary.json")
add_file(expected_outputs, "Input validation", "Validation report", "validate_isoform_count_inputs", "report.html")

# Sample metadata.
add_file(expected_outputs, "Sample metadata", "Prepared sample metadata", "prepare_sample_metadata", "sample_metadata.tsv")
add_file(expected_outputs, "Sample metadata", "DESeq2 colData", "prepare_sample_metadata", "coldata.tsv")
add_file(expected_outputs, "Sample metadata", "Contrasts", "prepare_sample_metadata", "contrasts.tsv")
add_file(expected_outputs, "Sample metadata", "Contrast sample summary", "prepare_sample_metadata", "contrast_sample_summary.tsv")
add_file(expected_outputs, "Sample metadata", "Metadata group summary", "prepare_sample_metadata", "metadata_group_summary.tsv")
add_file(expected_outputs, "Sample metadata", "Metadata issues", "prepare_sample_metadata", "metadata_issues.csv")
add_file(expected_outputs, "Sample metadata", "Prepared paths", "prepare_sample_metadata", "prepared_paths.tsv")
add_file(expected_outputs, "Sample metadata", "Metadata summary", "prepare_sample_metadata", "metadata_summary.json")
add_file(expected_outputs, "Sample metadata", "Metadata report", "prepare_sample_metadata", "report.html")

# Transcript/gene annotation.
add_file(expected_outputs, "Reference annotation", "Genome summary", "check_transcript_gene_annotation", "genome_summary.tsv")
add_file(expected_outputs, "Reference annotation", "Transcript summary", "check_transcript_gene_annotation", "transcript_summary.tsv")
add_file(expected_outputs, "Reference annotation", "GTF feature summary", "check_transcript_gene_annotation", "gtf_feature_summary.tsv")
add_file(expected_outputs, "Reference annotation", "Isoform annotation summary", "check_transcript_gene_annotation", "isoform_annotation_summary.tsv")
add_file(expected_outputs, "Reference annotation", "Isoform annotation checked table", "check_transcript_gene_annotation", "isoform_annotation_checked.tsv")
add_file(expected_outputs, "Reference annotation", "Annotation consistency", "check_transcript_gene_annotation", "annotation_consistency.tsv")
add_file(expected_outputs, "Reference annotation", "Annotation issues", "check_transcript_gene_annotation", "annotation_issues.csv")
add_file(expected_outputs, "Reference annotation", "Annotation paths", "check_transcript_gene_annotation", "annotation_paths.tsv")
add_file(expected_outputs, "Reference annotation", "Annotation summary", "check_transcript_gene_annotation", "annotation_summary.json")
add_file(expected_outputs, "Reference annotation", "Annotation report", "check_transcript_gene_annotation", "report.html")

# Shared validated count data.
add_file(expected_outputs, "Validated count data", "Validated isoform counts", "validate_isoform_count_data", "isoform_counts.tsv")
add_file(expected_outputs, "Validated count data", "Validated colData", "validate_isoform_count_data", "coldata.tsv")
add_file(expected_outputs, "Validated count data", "Validated contrasts", "validate_isoform_count_data", "contrasts.tsv")
add_file(expected_outputs, "Validated count data", "Validated isoform metadata", "validate_isoform_count_data", "isoform_metadata.tsv")
add_file(expected_outputs, "Validated count data", "Sample summary", "validate_isoform_count_data", "sample_summary.tsv")
add_file(expected_outputs, "Validated count data", "Isoform summary", "validate_isoform_count_data", "isoform_summary.tsv")
add_file(expected_outputs, "Validated count data", "Contrast summary", "validate_isoform_count_data", "contrast_summary.tsv")
add_file(expected_outputs, "Validated count data", "Validation report", "validate_isoform_count_data", "validation_report.csv")
add_file(expected_outputs, "Validated count data", "Input summary", "validate_isoform_count_data", "input_summary.json")
add_file(expected_outputs, "Validated count data", "Output paths", "validate_isoform_count_data", "output_paths.tsv")
add_file(expected_outputs, "Validated count data", "Validated count-data report", "validate_isoform_count_data", "report.html")

# Standardized counts.
add_file(expected_outputs, "Standardized counts", "Standardized isoform counts", "standardize_isoform_count_matrix", "standardized_isoform_counts.tsv")
add_file(expected_outputs, "Standardized counts", "DESeq2 isoform count matrix", "standardize_isoform_count_matrix", "deseq2_isoform_count_matrix.tsv")
add_file(expected_outputs, "Standardized counts", "Isoform metadata", "standardize_isoform_count_matrix", "isoform_metadata.tsv")
add_file(expected_outputs, "Standardized counts", "colData", "standardize_isoform_count_matrix", "coldata.tsv")
add_file(expected_outputs, "Standardized counts", "Contrasts", "standardize_isoform_count_matrix", "contrasts.tsv")
add_file(expected_outputs, "Standardized counts", "Dropped isoforms", "standardize_isoform_count_matrix", "dropped_isoforms.tsv")
add_file(expected_outputs, "Standardized counts", "Sample count summary", "standardize_isoform_count_matrix", "sample_count_summary.tsv")
add_file(expected_outputs, "Standardized counts", "Standardization report", "standardize_isoform_count_matrix", "standardization_report.csv")
add_file(expected_outputs, "Standardized counts", "Count matrix summary", "standardize_isoform_count_matrix", "count_matrix_summary.tsv")
add_file(expected_outputs, "Standardized counts", "Count matrix summary JSON", "standardize_isoform_count_matrix", "count_matrix_summary.json")
add_file(expected_outputs, "Standardized counts", "Output paths", "standardize_isoform_count_matrix", "output_paths.tsv")
add_file(expected_outputs, "Standardized counts", "Standardization HTML report", "standardize_isoform_count_matrix", "report.html")

# Normalized counts.
add_file(expected_outputs, "Normalized counts", "DESeq2 normalized isoform counts", "normalize_isoform_counts", "deseq2_normalized_isoform_counts.tsv")
add_file(expected_outputs, "Normalized counts", "DESeq2 normalized counts with metadata", "normalize_isoform_counts", "deseq2_normalized_isoform_counts_with_metadata.tsv")
add_file(expected_outputs, "Normalized counts", "Log2 normalized isoform counts", "normalize_isoform_counts", "log2_normalized_isoform_counts.tsv")
add_file(expected_outputs, "Normalized counts", "VST isoform counts", "normalize_isoform_counts", "vst_isoform_counts.tsv")
add_file(expected_outputs, "Normalized counts", "DESeq2 size factors", "normalize_isoform_counts", "deseq2_size_factors.tsv")
add_file(expected_outputs, "Normalized counts", "Normalization sample summary", "normalize_isoform_counts", "normalization_sample_summary.tsv")
add_file(expected_outputs, "Normalized counts", "Normalization summary", "normalize_isoform_counts", "normalization_summary.tsv")
add_file(expected_outputs, "Normalized counts", "Normalization summary JSON", "normalize_isoform_counts", "normalization_summary.json")
add_file(expected_outputs, "Normalized counts", "Isoform metadata", "normalize_isoform_counts", "isoform_metadata.tsv")
add_file(expected_outputs, "Normalized counts", "colData", "normalize_isoform_counts", "coldata.tsv")
add_file(expected_outputs, "Normalized counts", "Output paths", "normalize_isoform_counts", "output_paths.tsv")
add_file(expected_outputs, "Normalized counts", "Normalization report", "normalize_isoform_counts", "report.html")

# Isoform count QC.
add_file(expected_outputs, "Isoform count QC", "Sample QC summary", "isoform_count_qc", "sample_qc_summary.tsv")
add_file(expected_outputs, "Isoform count QC", "Isoform QC summary", "isoform_count_qc", "isoform_qc_summary.tsv")
add_file(expected_outputs, "Isoform count QC", "Condition QC summary", "isoform_count_qc", "condition_qc_summary.tsv")
add_file(expected_outputs, "Isoform count QC", "Expression threshold summary", "isoform_count_qc", "expression_threshold_summary.tsv")
add_file(expected_outputs, "Isoform count QC", "Sample correlation matrix", "isoform_count_qc", "sample_correlation_matrix.tsv")
add_file(expected_outputs, "Isoform count QC", "Top isoforms by total count", "isoform_count_qc", "top_isoforms_by_total_count.tsv")
add_file(expected_outputs, "Isoform count QC", "QC issues", "isoform_count_qc", "qc_issues.csv")
add_file(expected_outputs, "Isoform count QC", "QC summary", "isoform_count_qc", "qc_summary.json")
add_file(expected_outputs, "Isoform count QC", "QC report", "isoform_count_qc", "report.html")
add_glob(expected_outputs, "Isoform count QC", "QC plot", "isoform_count_qc/plots/*.svg")

# Expressed isoforms.
add_file(expected_outputs, "Expressed isoforms", "Expressed isoforms", "summarize_expressed_isoforms", "expressed_isoforms.tsv")
add_file(expected_outputs, "Expressed isoforms", "High-confidence expressed isoforms", "summarize_expressed_isoforms", "high_confidence_expressed_isoforms.tsv")
add_file(expected_outputs, "Expressed isoforms", "Gene expression summary", "summarize_expressed_isoforms", "gene_expression_summary.tsv")
add_file(expected_outputs, "Expressed isoforms", "Dominant isoforms by gene", "summarize_expressed_isoforms", "dominant_isoforms_by_gene.tsv")
add_file(expected_outputs, "Expressed isoforms", "Condition expression summary", "summarize_expressed_isoforms", "condition_expression_summary.tsv")
add_file(expected_outputs, "Expressed isoforms", "Expression thresholds", "summarize_expressed_isoforms", "expression_thresholds.tsv")
add_file(expected_outputs, "Expressed isoforms", "Expressed isoform summary", "summarize_expressed_isoforms", "expressed_isoform_summary.json")
add_file(expected_outputs, "Expressed isoforms", "Expressed isoform report", "summarize_expressed_isoforms", "report.html")
add_glob(expected_outputs, "Expressed isoforms", "Expression plot", "summarize_expressed_isoforms/plots/*.svg")

# Differential isoform expression.
add_file(expected_outputs, "Differential isoform expression", "Contrast summary", "differential_isoform_expression", "contrast_summary.tsv")
add_file(expected_outputs, "Differential isoform expression", "Output paths", "differential_isoform_expression", "output_paths.tsv")
add_file(expected_outputs, "Differential isoform expression", "Summary JSON", "differential_isoform_expression", "differential_isoform_expression_summary.json")
add_file(expected_outputs, "Differential isoform expression", "Report index", "differential_isoform_expression", "report_index.html")

die_dir = Path("differential_isoform_expression")
if die_dir.exists():
    for contrast_dir in sorted(p for p in die_dir.iterdir() if p.is_dir()):
        contrast_name = contrast_dir.name
        for filename, label in [
            ("report.html", "HTML report"),
            ("deseq2_isoform_results.tsv", "DESeq2 isoform results"),
            ("significant_isoform_results.tsv", "Significant isoform results"),
            ("contrast_normalized_isoform_counts.tsv", "Contrast normalized counts"),
            ("top_isoforms.tsv", "Top isoforms"),
            ("ma_plot.png", "MA plot"),
            ("volcano_plot.png", "Volcano plot"),
            ("pvalue_histogram.png", "P-value histogram"),
        ]:
            add(
                expected_outputs,
                f"Differential isoform expression: {contrast_name}",
                label,
                contrast_dir / filename,
            )

# Differential transcript usage.
add_file(expected_outputs, "Differential transcript usage", "Contrast summary", "differential_transcript_usage", "contrast_summary.tsv")
add_file(expected_outputs, "Differential transcript usage", "Output paths", "differential_transcript_usage", "output_paths.tsv")
add_file(expected_outputs, "Differential transcript usage", "Summary JSON", "differential_transcript_usage", "differential_transcript_usage_summary.json")
add_file(expected_outputs, "Differential transcript usage", "Report index", "differential_transcript_usage", "report_index.html")

dtu_dir = Path("differential_transcript_usage")
if dtu_dir.exists():
    for contrast_dir in sorted(p for p in dtu_dir.iterdir() if p.is_dir()):
        contrast_name = contrast_dir.name
        for filename, label in [
            ("report.html", "HTML report"),
            ("gene_dtu_results.tsv", "Gene-level DTU results"),
            ("isoform_usage_results.tsv", "Isoform usage results"),
            ("significant_dtu_genes.tsv", "Significant DTU genes"),
            ("significant_isoform_usage_changes.tsv", "Significant isoform usage changes"),
            ("sample_group_summary.tsv", "Sample group summary"),
            ("skipped_genes.tsv", "Skipped genes"),
            ("top_dtu_genes.png", "Top DTU genes plot"),
            ("top_isoform_usage_changes.png", "Top isoform usage changes plot"),
            ("pvalue_histogram.png", "P-value histogram"),
        ]:
            add(
                expected_outputs,
                f"Differential transcript usage: {contrast_name}",
                label,
                contrast_dir / filename,
            )

# Functional gene set enrichment.
add_file(expected_outputs, "Functional gene set enrichment", "Query gene lists", "functional_gene_set_enrichment", "query_gene_lists.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "Gene universe", "functional_gene_set_enrichment", "gene_universe.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "Gene set summary", "functional_gene_set_enrichment", "gene_set_summary.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "Enrichment summary", "functional_gene_set_enrichment", "enrichment_summary.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "All enrichment results", "functional_gene_set_enrichment", "all_enrichment_results.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "Output paths", "functional_gene_set_enrichment", "output_paths.tsv")
add_file(expected_outputs, "Functional gene set enrichment", "Summary JSON", "functional_gene_set_enrichment", "functional_gene_set_enrichment_summary.json")
add_file(expected_outputs, "Functional gene set enrichment", "Report index", "functional_gene_set_enrichment", "report_index.html")

enrich_dir = Path("functional_gene_set_enrichment")
if enrich_dir.exists():
    for query_dir in sorted(p for p in enrich_dir.iterdir() if p.is_dir()):
        query_name = query_dir.name
        for filename, label in [
            ("report.html", "HTML report"),
            ("query_genes.tsv", "Query genes"),
            ("enrichment_results.tsv", "Enrichment results"),
            ("significant_enrichment.tsv", "Significant enrichment results"),
            ("top_enrichment.svg", "Top enrichment plot"),
        ]:
            add(
                expected_outputs,
                f"Functional gene set enrichment: {query_name}",
                label,
                query_dir / filename,
            )

# Deduplicate paths while preserving order.
deduplicated = []
seen_paths = set()

for item in expected_outputs:
    if item["path"] in seen_paths:
        continue
    seen_paths.add(item["path"])
    deduplicated.append(item)

manifest = [file_info(item) for item in deduplicated]

present = sum(1 for item in manifest if item["exists"])
missing = sum(1 for item in manifest if not item["exists"])
missing_required = sum(1 for item in manifest if item.get("required") and not item["exists"])

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary = {
    "workflow_type": "long_read_rnaseq_from_isoform_counts",
    "status": "PASS" if present > 0 and missing_required == 0 else "WARNING",
    "tracked_outputs": len(manifest),
    "present_outputs": present,
    "missing_outputs": missing,
    "missing_required_outputs": missing_required,
    "outputs": {
        "index": str(OUTDIR / "index.html"),
        "manifest": str(OUTDIR / "output_manifest.json"),
        "summary": str(OUTDIR / "final_report_summary.json"),
    },
}

with (OUTDIR / "final_report_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sections = []

for section in sorted({item["section"] for item in manifest}, key=section_sort_key):
    rows = [item for item in manifest if item["section"] == section]

    existing_rows = [item for item in rows if item["exists"]]
    missing_rows = [item for item in rows if not item["exists"]]

    lis = []

    for item in existing_rows:
        label = escape(item["label"])
        path = escape(item["path"])
        size = item["size_bytes"]
        size_text = f" <span style=\"color:#666;\">({size} bytes)</span>" if size is not None else ""
        lis.append(
            f'<li><a href="../{path}">{label}</a> '
            f'<code>{path}</code>{size_text}</li>'
        )

    for item in missing_rows:
        label = escape(item["label"])
        path = escape(item["path"])
        lis.append(
            f'<li><span style="color:#a00;">Missing:</span> '
            f'{label} <code>{path}</code></li>'
        )

    sections.append(
        f"<h2>{escape(section)}</h2>\n"
        "<ul>\n"
        + "\n".join(lis)
        + "\n</ul>\n"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read RNA-seq count workflow outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      line-height: 1.45;
      margin: 32px;
      max-width: 1200px;
    }}
    code {{
      background: #f2f2f2;
      padding: 1px 4px;
      border-radius: 3px;
    }}
    h1, h2 {{
      color: #222;
    }}
    .summary {{
      border: 1px solid #ccc;
      padding: 12px 16px;
      background: #fafafa;
      margin-bottom: 24px;
    }}
    li {{
      margin: 4px 0;
    }}
  </style>
</head>
<body>
  <h1>Long-read RNA-seq count workflow outputs</h1>
  <div class="summary">
    <p>This page links the main outputs produced by the long-read RNA-seq workflow starting from an isoform count matrix.</p>
    <ul>
      <li>Status: <code>{escape(summary["status"])}</code></li>
      <li>Tracked outputs: <code>{summary["tracked_outputs"]}</code></li>
      <li>Present outputs: <code>{summary["present_outputs"]}</code></li>
      <li>Missing outputs: <code>{summary["missing_outputs"]}</code></li>
    </ul>
    <p>
      <a href="output_manifest.json">JSON output manifest</a> |
      <a href="final_report_summary.json">Final report summary</a>
    </p>
  </div>
  {''.join(sections)}
</body>
</html>
"""

(OUTDIR / "index.html").write_text(html, encoding="utf-8")

print(f"Final long-read RNA-seq count report index written to: {OUTDIR / 'index.html'}")
print(f"Tracked outputs: {len(manifest)}")
print(f"Present: {present}")
print(f"Missing: {missing}")