#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("final_bsseq_fastq_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = OUTDIR / "output_manifest.json"
SUMMARY_PATH = OUTDIR / "workflow_output_summary.tsv"
INDEX_PATH = OUTDIR / "index.html"


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        return [dict(row) for row in reader if any((value or "").strip() for value in row.values())]


def add_expected(items, section, label, path, kind="file", required=True):
    items.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "kind": kind,
        "required": required,
    })


def file_info(item):
    path = Path(item["path"])
    exists = path.exists()

    return {
        **item,
        "exists": exists,
        "size_bytes": path.stat().st_size if exists and path.is_file() else None,
    }


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def safe_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def summarize_manifest(manifest):
    tracked = len(manifest)
    present = sum(1 for item in manifest if item["exists"])
    missing_required = sum(1 for item in manifest if item["required"] and not item["exists"])
    missing_optional = sum(1 for item in manifest if (not item["required"]) and not item["exists"])

    return {
        "tracked_outputs": tracked,
        "present_outputs": present,
        "missing_required_outputs": missing_required,
        "missing_optional_outputs": missing_optional,
    }


expected = []

add_expected(expected, "Input validation", "Validation report", "validate_bsseq_fastq_inputs/report.html")
add_expected(expected, "Input validation", "Validated sample table", "validate_bsseq_fastq_inputs/validated_samples.tsv")
add_expected(expected, "Input validation", "FASTQ file summary", "validate_bsseq_fastq_inputs/fastq_file_summary.tsv")
add_expected(expected, "Input validation", "Sample summary", "validate_bsseq_fastq_inputs/sample_summary.tsv")
add_expected(expected, "Input validation", "Contrast summary", "validate_bsseq_fastq_inputs/contrast_summary.tsv")
add_expected(expected, "Input validation", "Reference summary", "validate_bsseq_fastq_inputs/reference_summary.tsv")
add_expected(expected, "Input validation", "Validation issues", "validate_bsseq_fastq_inputs/validation_issues.csv")

add_expected(expected, "Raw FASTQ QC", "FASTQ QC report", "inspect_fastq_files/report.html")
add_expected(expected, "Raw FASTQ QC", "FASTQ QC summary", "inspect_fastq_files/fastq_qc_summary.tsv")
add_expected(expected, "Raw FASTQ QC", "Sample pair summary", "inspect_fastq_files/sample_pair_summary.tsv")
add_expected(expected, "Raw FASTQ QC", "FASTQ QC issues", "inspect_fastq_files/fastq_qc_issues.csv")
add_expected(expected, "Raw FASTQ QC", "Read length distribution table", "inspect_fastq_files/read_length_distribution.tsv")
add_expected(expected, "Raw FASTQ QC", "Quality by position table", "inspect_fastq_files/quality_by_position.tsv")
add_expected(expected, "Raw FASTQ QC", "Base composition table", "inspect_fastq_files/base_composition_by_position.tsv")
add_expected(expected, "Raw FASTQ QC", "Read length distribution plot", "inspect_fastq_files/read_length_distribution.svg", required=False)
add_expected(expected, "Raw FASTQ QC", "Mean quality plot", "inspect_fastq_files/mean_quality_by_position.svg", required=False)
add_expected(expected, "Raw FASTQ QC", "Base composition plot", "inspect_fastq_files/base_composition_by_position.svg", required=False)

add_expected(expected, "Sample metadata", "Prepared metadata report", "prepare_sample_metadata/report.html")
add_expected(expected, "Sample metadata", "Sample metadata", "prepare_sample_metadata/sample_metadata.tsv")
add_expected(expected, "Sample metadata", "DESeq-style coldata", "prepare_sample_metadata/coldata.tsv")
add_expected(expected, "Sample metadata", "Prepared contrasts", "prepare_sample_metadata/contrasts.tsv")
add_expected(expected, "Sample metadata", "Condition summary", "prepare_sample_metadata/condition_summary.tsv")
add_expected(expected, "Sample metadata", "Design issues", "prepare_sample_metadata/design_issues.csv")

add_expected(expected, "Reference genome", "Reference report", "check_reference_genome/report.html")
add_expected(expected, "Reference genome", "Reference summary", "check_reference_genome/reference_summary.tsv")
add_expected(expected, "Reference genome", "Contig summary", "check_reference_genome/contig_summary.tsv")
add_expected(expected, "Reference genome", "Cytosine context summary", "check_reference_genome/cytosine_context_summary.tsv")
add_expected(expected, "Reference genome", "Gene annotation", "check_reference_genome/gene_annotation.tsv")
add_expected(expected, "Reference genome", "Annotation feature summary", "check_reference_genome/annotation_feature_summary.tsv")
add_expected(expected, "Reference genome", "Gene set membership", "check_reference_genome/gene_set_membership.tsv", required=False)
add_expected(expected, "Reference genome", "Gene set summary", "check_reference_genome/gene_sets_summary.tsv", required=False)
add_expected(expected, "Reference genome", "Reference issues", "check_reference_genome/reference_issues.csv")

add_expected(expected, "Trimming", "Trimming report", "trim_and_qc_bsseq_reads/report.html")
add_expected(expected, "Trimming", "Trimmed FASTQ manifest", "trim_and_qc_bsseq_reads/trimmed_fastq_manifest.tsv")
add_expected(expected, "Trimming", "Trimmed FASTQ QC", "trim_and_qc_bsseq_reads/trimmed_fastq_qc.tsv")
add_expected(expected, "Trimming", "Trimming issues", "trim_and_qc_bsseq_reads/trimming_issues.csv")

add_expected(expected, "Bisulfite genome index", "Index summary", "build_bisulfite_genome_index/bisulfite_index_summary.tsv")
add_expected(expected, "Bisulfite genome index", "Index files", "build_bisulfite_genome_index/index_files.tsv")

add_expected(expected, "Bisulfite alignment", "Alignment report", "align_bisulfite_reads/report.html")
add_expected(expected, "Bisulfite alignment", "BAM manifest", "align_bisulfite_reads/bismark_bam_manifest.tsv")
add_expected(expected, "Bisulfite alignment", "Alignment summary", "align_bisulfite_reads/alignment_summary.tsv")
add_expected(expected, "Bisulfite alignment", "Alignment issues", "align_bisulfite_reads/alignment_issues.csv")

add_expected(expected, "Deduplication", "Deduplication report", "deduplicate_alignments/report.html")
add_expected(expected, "Deduplication", "Deduplicated BAM manifest", "deduplicate_alignments/deduplicated_bam_manifest.tsv")
add_expected(expected, "Deduplication", "Deduplication summary", "deduplicate_alignments/deduplication_summary.tsv")
add_expected(expected, "Deduplication", "Deduplication issues", "deduplicate_alignments/deduplication_issues.csv")

add_expected(expected, "Alignment QC", "Alignment QC report", "alignment_qc/report.html")
add_expected(expected, "Alignment QC", "Alignment QC summary", "alignment_qc/alignment_qc_summary.tsv")
add_expected(expected, "Alignment QC", "Flagstat metrics", "alignment_qc/flagstat_metrics.tsv")
add_expected(expected, "Alignment QC", "Idxstats metrics", "alignment_qc/idxstats_metrics.tsv")
add_expected(expected, "Alignment QC", "Alignment QC issues", "alignment_qc/alignment_qc_issues.csv")

for plot in sorted(Path("alignment_qc").glob("plots/*.svg")):
    add_expected(expected, "Alignment QC plots", plot.name, plot, required=False)

add_expected(expected, "Methylation extraction", "Extraction report", "extract_methylation_calls/report.html")
add_expected(expected, "Methylation extraction", "Methylation calls manifest", "extract_methylation_calls/methylation_calls_manifest.tsv")
add_expected(expected, "Methylation extraction", "Extraction summary", "extract_methylation_calls/methylation_extraction_summary.tsv")
add_expected(expected, "Methylation extraction", "Extraction issues", "extract_methylation_calls/methylation_extraction_issues.csv")

add_expected(expected, "Methylation tables", "Methylation table report", "build_methylation_count_and_percentage_tables/report.html")
add_expected(expected, "Methylation tables", "Methylation long table", "build_methylation_count_and_percentage_tables/methylation_long_table.tsv")
add_expected(expected, "Methylation tables", "Cytosine annotation", "build_methylation_count_and_percentage_tables/cytosine_annotation.tsv")
add_expected(expected, "Methylation tables", "Methylated count matrix", "build_methylation_count_and_percentage_tables/methylated_counts_matrix.tsv")
add_expected(expected, "Methylation tables", "Unmethylated count matrix", "build_methylation_count_and_percentage_tables/unmethylated_counts_matrix.tsv")
add_expected(expected, "Methylation tables", "Total coverage matrix", "build_methylation_count_and_percentage_tables/total_coverage_matrix.tsv")
add_expected(expected, "Methylation tables", "Percent methylation matrix", "build_methylation_count_and_percentage_tables/percent_methylation_matrix.tsv")
add_expected(expected, "Methylation tables", "Sample methylation summary", "build_methylation_count_and_percentage_tables/sample_methylation_summary.tsv")
add_expected(expected, "Methylation tables", "Context methylation summary", "build_methylation_count_and_percentage_tables/context_methylation_summary.tsv")
add_expected(expected, "Methylation tables", "Table build issues", "build_methylation_count_and_percentage_tables/table_build_issues.csv")

add_expected(expected, "Validated methylation data", "Validated methylation report", "validate_methylation_count_data/report.html")
add_expected(expected, "Validated methylation data", "Validated methylated count matrix", "validate_methylation_count_data/validated_methylated_counts_matrix.tsv")
add_expected(expected, "Validated methylation data", "Validated unmethylated count matrix", "validate_methylation_count_data/validated_unmethylated_counts_matrix.tsv")
add_expected(expected, "Validated methylation data", "Validated total coverage matrix", "validate_methylation_count_data/validated_total_coverage_matrix.tsv")
add_expected(expected, "Validated methylation data", "Validated percent methylation matrix", "validate_methylation_count_data/validated_percent_methylation_matrix.tsv")
add_expected(expected, "Validated methylation data", "Validated cytosine annotation", "validate_methylation_count_data/validated_cytosine_annotation.tsv")
add_expected(expected, "Validated methylation data", "Validated methylation long table", "validate_methylation_count_data/validated_methylation_long_table.tsv")
add_expected(expected, "Validated methylation data", "Cytosine validation summary", "validate_methylation_count_data/cytosine_validation_summary.tsv")
add_expected(expected, "Validated methylation data", "Sample validation summary", "validate_methylation_count_data/sample_validation_summary.tsv")
add_expected(expected, "Validated methylation data", "Validation issues", "validate_methylation_count_data/validation_issues.csv")

add_expected(expected, "Coverage QC", "Coverage QC report", "methylation_coverage_qc/report.html")
add_expected(expected, "Coverage QC", "Sample coverage QC", "methylation_coverage_qc/sample_coverage_qc.tsv")
add_expected(expected, "Coverage QC", "Cytosine coverage QC", "methylation_coverage_qc/cytosine_coverage_qc.tsv")
add_expected(expected, "Coverage QC", "Coverage QC issues", "methylation_coverage_qc/coverage_qc_issues.csv")

for plot in sorted(Path("methylation_coverage_qc").glob("plots/*.svg")):
    add_expected(expected, "Coverage QC plots", plot.name, plot, required=False)

add_expected(expected, "Exploratory methylation analysis", "Exploratory methylation report", "exploratory_methylation_analysis/report.html")
add_expected(expected, "Exploratory methylation analysis", "Variable cytosines", "exploratory_methylation_analysis/variable_cytosines.tsv")
add_expected(expected, "Exploratory methylation analysis", "PCA scores", "exploratory_methylation_analysis/pca_scores.tsv")
add_expected(expected, "Exploratory methylation analysis", "PCA variance", "exploratory_methylation_analysis/pca_variance.tsv")
add_expected(expected, "Exploratory methylation analysis", "Sample correlation matrix", "exploratory_methylation_analysis/sample_correlation_matrix_long.tsv")
add_expected(expected, "Exploratory methylation analysis", "Sample distance matrix", "exploratory_methylation_analysis/sample_distance_matrix_long.tsv")
add_expected(expected, "Exploratory methylation analysis", "Hierarchical clustering", "exploratory_methylation_analysis/hierarchical_clustering.tsv")
add_expected(expected, "Exploratory methylation analysis", "Sample cluster order", "exploratory_methylation_analysis/sample_cluster_order.tsv")
add_expected(expected, "Exploratory methylation analysis", "Exploratory issues", "exploratory_methylation_analysis/exploratory_issues.csv")

for plot in sorted(Path("exploratory_methylation_analysis").glob("plots/*.svg")):
    add_expected(expected, "Exploratory methylation plots", plot.name, plot, required=False)

add_expected(expected, "Differential methylation", "Differential methylation report index", "differential_methylation_analysis/report_index.html")
add_expected(expected, "Differential methylation", "Contrast summary", "differential_methylation_analysis/contrast_summary.tsv")
add_expected(expected, "Differential methylation", "Differential methylation manifest", "differential_methylation_analysis/differential_methylation_manifest.json", required=False)

contrast_rows = read_tsv("differential_methylation_analysis/contrast_summary.tsv")
for row in contrast_rows:
    contrast_name = row.get("contrast_name", "")
    contrast_dir = Path("differential_methylation_analysis") / "".join(
        ch if ch.isalnum() or ch in "._-" else "_" for ch in contrast_name
    ).strip("_")

    add_expected(expected, f"Differential methylation: {contrast_name}", "Contrast report", contrast_dir / "report.html")
    add_expected(expected, f"Differential methylation: {contrast_name}", "All differential methylation results", contrast_dir / "differential_methylation_results.tsv")
    add_expected(expected, f"Differential methylation: {contrast_name}", "Significant differentially methylated cytosines", contrast_dir / "significant_differential_methylation.tsv")
    add_expected(expected, f"Differential methylation: {contrast_name}", "Top differential methylation results", contrast_dir / "top_differential_methylation.tsv")
    add_expected(expected, f"Differential methylation: {contrast_name}", "Candidate differentially methylated regions", contrast_dir / "candidate_differentially_methylated_regions.tsv")

    for plot in sorted((contrast_dir / "plots").glob("*.svg")):
        add_expected(expected, f"Differential methylation plots: {contrast_name}", plot.name, plot, required=False)

add_expected(expected, "Differential methylation annotation", "Annotation report index", "annotate_differentially_methylated_regions/report_index.html")
add_expected(expected, "Differential methylation annotation", "Annotation summary", "annotate_differentially_methylated_regions/annotation_summary.tsv")
add_expected(expected, "Differential methylation annotation", "Combined gene-level methylation summary", "annotate_differentially_methylated_regions/combined_gene_level_differential_methylation_summary.tsv")
add_expected(expected, "Differential methylation annotation", "Annotation manifest", "annotate_differentially_methylated_regions/differential_methylation_annotation_manifest.json", required=False)

annotation_rows = read_tsv("annotate_differentially_methylated_regions/annotation_summary.tsv")
for row in annotation_rows:
    contrast_name = row.get("contrast_name", "")
    contrast_dir = Path("annotate_differentially_methylated_regions") / "".join(
        ch if ch.isalnum() or ch in "._-" else "_" for ch in contrast_name
    ).strip("_")

    add_expected(expected, f"Annotation: {contrast_name}", "Contrast annotation report", contrast_dir / "report.html")
    add_expected(expected, f"Annotation: {contrast_name}", "Annotated differential methylation results", contrast_dir / "annotated_differential_methylation_results.tsv")
    add_expected(expected, f"Annotation: {contrast_name}", "Annotated significant methylation results", contrast_dir / "annotated_significant_differential_methylation.tsv")
    add_expected(expected, f"Annotation: {contrast_name}", "Annotated candidate methylated regions", contrast_dir / "annotated_candidate_differentially_methylated_regions.tsv")
    add_expected(expected, f"Annotation: {contrast_name}", "Gene-level methylation summary", contrast_dir / "gene_level_differential_methylation_summary.tsv")
    add_expected(expected, f"Annotation: {contrast_name}", "Annotation class summary", contrast_dir / "annotation_class_summary.tsv")

    for plot in sorted((contrast_dir / "plots").glob("*.svg")):
        add_expected(expected, f"Annotation plots: {contrast_name}", plot.name, plot, required=False)

add_expected(expected, "Functional enrichment", "Functional enrichment report index", "functional_enrichment/report_index.html")
add_expected(expected, "Functional enrichment", "Enrichment summary", "functional_enrichment/enrichment_summary.tsv")
add_expected(expected, "Functional enrichment", "Combined gene-set enrichment", "functional_enrichment/combined_gene_set_enrichment.tsv")
add_expected(expected, "Functional enrichment", "Combined significant gene-set enrichment", "functional_enrichment/combined_significant_gene_set_enrichment.tsv")
add_expected(expected, "Functional enrichment", "Functional enrichment manifest", "functional_enrichment/functional_enrichment_manifest.json", required=False)

for contrast_dir in sorted(path for path in Path("functional_enrichment").iterdir() if path.is_dir()):
    contrast_name = contrast_dir.name

    add_expected(expected, f"Functional enrichment: {contrast_name}", "Contrast enrichment report", contrast_dir / "report.html")
    add_expected(expected, f"Functional enrichment: {contrast_name}", "Foreground enrichment summary", contrast_dir / "foreground_enrichment_summary.tsv")
    add_expected(expected, f"Functional enrichment: {contrast_name}", "Significant gene-set enrichment", contrast_dir / "significant_gene_set_enrichment.tsv")

    for table in sorted(contrast_dir.glob("enrichment_*.tsv")):
        add_expected(expected, f"Functional enrichment: {contrast_name}", table.name, table, required=False)

    for table in sorted(contrast_dir.glob("significant_enrichment_*.tsv")):
        add_expected(expected, f"Functional enrichment: {contrast_name}", table.name, table, required=False)

    for plot in sorted((contrast_dir / "plots").glob("*.svg")):
        add_expected(expected, f"Functional enrichment plots: {contrast_name}", plot.name, plot, required=False)

manifest = [file_info(item) for item in expected]
summary = summarize_manifest(manifest)

with MANIFEST_PATH.open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS" if summary["missing_required_outputs"] == 0 else "WARNING",
        "summary": summary,
        "outputs": manifest,
    }, fh, indent=2)

summary_rows = []
sections = []
seen_sections = []

for item in manifest:
    if item["section"] not in seen_sections:
        seen_sections.append(item["section"])

for section in seen_sections:
    section_items = [item for item in manifest if item["section"] == section]
    present = sum(1 for item in section_items if item["exists"])
    missing_required = sum(1 for item in section_items if item["required"] and not item["exists"])
    missing_optional = sum(1 for item in section_items if (not item["required"]) and not item["exists"])

    summary_rows.append({
        "section": section,
        "tracked_outputs": len(section_items),
        "present_outputs": present,
        "missing_required_outputs": missing_required,
        "missing_optional_outputs": missing_optional,
    })

write_tsv(
    SUMMARY_PATH,
    summary_rows,
    [
        "section",
        "tracked_outputs",
        "present_outputs",
        "missing_required_outputs",
        "missing_optional_outputs",
    ],
)

workflow_highlights = []

sample_rows = read_tsv("validate_bsseq_fastq_inputs/sample_summary.tsv")
if sample_rows:
    workflow_highlights.append(f"Input samples: {len(sample_rows)}")

cytosine_summary = read_tsv("validate_methylation_count_data/cytosine_validation_summary.tsv")
if cytosine_summary:
    metrics = {row.get("metric", ""): row.get("value", "") for row in cytosine_summary}
    if metrics.get("cytosines"):
        workflow_highlights.append(f"Validated cytosines: {html.escape(metrics['cytosines'])}")

dm_rows = read_tsv("differential_methylation_analysis/contrast_summary.tsv")
if dm_rows:
    total_significant = sum(safe_int(row.get("significant_cytosines")) for row in dm_rows)
    total_regions = sum(safe_int(row.get("candidate_regions")) for row in dm_rows)
    workflow_highlights.append(f"Significant differentially methylated cytosines: {total_significant}")
    workflow_highlights.append(f"Candidate methylated regions: {total_regions}")

annotation_rows = read_tsv("annotate_differentially_methylated_regions/annotation_summary.tsv")
if annotation_rows:
    total_genes = sum(safe_int(row.get("significant_genes")) for row in annotation_rows)
    workflow_highlights.append(f"Genes linked to significant methylation changes: {total_genes}")

enrichment_rows = read_tsv("functional_enrichment/combined_significant_gene_set_enrichment.tsv")
workflow_highlights.append(f"Significant enrichment rows: {len(enrichment_rows)}")

highlight_html = "\n".join(
    f"<li>{html.escape(text)}</li>"
    for text in workflow_highlights
)

section_blocks = []

for section in seen_sections:
    section_items = [item for item in manifest if item["section"] == section]
    list_items = []

    for item in section_items:
        label = html.escape(item["label"])
        path = html.escape(item["path"])

        if item["exists"]:
            size_text = ""
            if item["size_bytes"] is not None:
                size_text = f" <span class=\"muted\">({item['size_bytes']} bytes)</span>"
            list_items.append(
                f'<li><a href="../{path}">{label}</a> <code>{path}</code>{size_text}</li>'
            )
        else:
            missing_class = "missing-required" if item["required"] else "missing-optional"
            missing_label = "Missing required" if item["required"] else "Missing optional"
            list_items.append(
                f'<li><span class="{missing_class}">{missing_label}:</span> '
                f'{label} <code>{path}</code></li>'
            )

    section_blocks.append(
        f"<section>\n"
        f"  <h2>{html.escape(section)}</h2>\n"
        f"  <ul>\n    " + "\n    ".join(list_items) + "\n  </ul>\n"
        f"</section>"
    )

status_text = "PASS" if summary["missing_required_outputs"] == 0 else "WARNING"
status_class = "pass" if status_text == "PASS" else "warning"

html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq FASTQ workflow outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 32px;
      line-height: 1.45;
      color: #202124;
      background: #ffffff;
    }}
    h1 {{
      margin-bottom: 0.25rem;
    }}
    h2 {{
      margin-top: 2rem;
      border-bottom: 1px solid #ddd;
      padding-bottom: 0.25rem;
    }}
    code {{
      background: #f5f5f5;
      padding: 0.1rem 0.25rem;
      border-radius: 3px;
      font-size: 0.92em;
    }}
    .status {{
      display: inline-block;
      padding: 0.2rem 0.55rem;
      border-radius: 4px;
      font-weight: bold;
      color: #fff;
      margin-left: 0.5rem;
    }}
    .pass {{
      background: #2e7d32;
    }}
    .warning {{
      background: #f57c00;
    }}
    .missing-required {{
      color: #b00020;
      font-weight: bold;
    }}
    .missing-optional {{
      color: #8a5a00;
      font-weight: bold;
    }}
    .muted {{
      color: #666;
    }}
    .summary-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
      gap: 12px;
      margin: 18px 0;
    }}
    .metric {{
      border: 1px solid #ddd;
      border-radius: 6px;
      padding: 12px;
      background: #fafafa;
    }}
    .metric .value {{
      font-size: 1.5rem;
      font-weight: bold;
    }}
  </style>
</head>
<body>
  <h1>BS-seq FASTQ workflow outputs <span class="status {status_class}">{status_text}</span></h1>
  <p>This page links the main outputs produced by the bisulfite sequencing workflow from FASTQ reads.</p>

  <div class="summary-grid">
    <div class="metric"><div class="value">{summary["tracked_outputs"]}</div><div>tracked outputs</div></div>
    <div class="metric"><div class="value">{summary["present_outputs"]}</div><div>present outputs</div></div>
    <div class="metric"><div class="value">{summary["missing_required_outputs"]}</div><div>missing required</div></div>
    <div class="metric"><div class="value">{summary["missing_optional_outputs"]}</div><div>missing optional</div></div>
  </div>

  <h2>Workflow Highlights</h2>
  <ul>
    {highlight_html}
  </ul>

  <h2>Manifest Files</h2>
  <ul>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
    <li><a href="workflow_output_summary.tsv">workflow_output_summary.tsv</a></li>
  </ul>

  {''.join(section_blocks)}
</body>
</html>
"""

INDEX_PATH.write_text(html_text, encoding="utf-8")

print(f"Final BS-seq FASTQ report index written to: {INDEX_PATH}")
print(f"Tracked outputs: {summary['tracked_outputs']}")
print(f"Present: {summary['present_outputs']}")
print(f"Missing required: {summary['missing_required_outputs']}")
print(f"Missing optional: {summary['missing_optional_outputs']}")