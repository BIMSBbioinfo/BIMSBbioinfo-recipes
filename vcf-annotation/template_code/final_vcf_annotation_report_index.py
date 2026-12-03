#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("final_vcf_annotation_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def write_json(path, data):
    with Path(path).open("w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)


def file_item(section, label, path, required=True):
    path_obj = Path(path)
    return {
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": required,
        "exists": path_obj.exists(),
        "size_bytes": path_obj.stat().st_size if path_obj.exists() else None
    }


def esc(value):
    return html.escape(str(value))


def table_from_rows(rows, columns):
    if not rows:
        return "<p>No rows available.</p>"

    head = "".join(f"<th>{esc(col)}</th>" for col in columns)
    body_rows = []

    for row in rows:
        cells = "".join(f"<td>{esc(row.get(col, ''))}</td>" for col in columns)
        body_rows.append(f"<tr>{cells}</tr>")

    return (
        "<table>\n"
        f"<thead><tr>{head}</tr></thead>\n"
        "<tbody>\n"
        + "\n".join(body_rows)
        + "\n</tbody>\n</table>"
    )


def summary_value(rows, metric):
    for row in rows:
        if row.get("metric") == metric:
            return row.get("value", "")
    return ""


validation_summary = read_tsv("validate_vcf_inputs/validation_summary.tsv")
normalization_summary = read_tsv("normalize_and_split_variants/normalization_summary.tsv")
annotation_summary = read_tsv("annotate_variant_consequences/annotation_summary.tsv")
known_summary = read_tsv("add_known_variant_annotations/known_annotation_summary.tsv")
table_summary = read_tsv("build_annotated_variant_table/annotated_variant_table_summary.tsv")
qc_summary = read_tsv("variant_qc_summary/variant_qc_summary.tsv")
prioritization_summary = read_tsv("prioritize_high_impact_variants/prioritization_summary.tsv")
plot_summary = read_tsv("plot_vcf_annotation_results/plot_summary.tsv")

ranked_variants = read_tsv("prioritize_high_impact_variants/ranked_variants.tsv")
top_ranked = ranked_variants[:10]

plot_manifest = read_tsv("plot_vcf_annotation_results/plot_manifest.tsv")

expected_outputs = [
    file_item("Input validation", "Validation report", "validate_vcf_inputs/validation_report.csv"),
    file_item("Input validation", "Validation summary", "validate_vcf_inputs/validation_summary.tsv"),
    file_item("Input validation", "Input manifest", "validate_vcf_inputs/input_manifest.json"),
    file_item("Input validation", "VCF record summary", "validate_vcf_inputs/vcf_record_summary.tsv"),

    file_item("Annotation resources", "Resource manifest", "check_annotation_resources/annotation_resource_manifest.json"),
    file_item("Annotation resources", "Reference contigs", "check_annotation_resources/reference_contigs.tsv"),
    file_item("Annotation resources", "Annotation features", "check_annotation_resources/annotation_features.tsv"),
    file_item("Annotation resources", "Gene table", "check_annotation_resources/gene_table.tsv"),
    file_item("Annotation resources", "Known variants clean table", "check_annotation_resources/known_variants_clean.tsv", required=False),
    file_item("Annotation resources", "Priority genes clean table", "check_annotation_resources/priority_genes_clean.tsv", required=False),
    file_item("Annotation resources", "Regulatory regions", "check_annotation_resources/regulatory_regions.tsv", required=False),
    file_item("Annotation resources", "Resource summary", "check_annotation_resources/resource_summary.tsv"),
    file_item("Annotation resources", "Resource issues", "check_annotation_resources/resource_issues.csv"),

    file_item("Normalized variants", "Normalized split VCF", "normalize_and_split_variants/normalized_split_variants.vcf"),
    file_item("Normalized variants", "Normalized split variant table", "normalize_and_split_variants/normalized_split_variants.tsv"),
    file_item("Normalized variants", "Variant normalization mapping", "normalize_and_split_variants/variant_normalization_mapping.tsv"),
    file_item("Normalized variants", "Normalization summary", "normalize_and_split_variants/normalization_summary.tsv"),
    file_item("Normalized variants", "Variant type summary", "normalize_and_split_variants/variant_type_summary.tsv"),
    file_item("Normalized variants", "Filter summary", "normalize_and_split_variants/filter_summary.tsv"),
    file_item("Normalized variants", "Normalization issues", "normalize_and_split_variants/normalization_issues.csv"),

    file_item("Consequence annotation", "Consequence annotation manifest", "annotate_variant_consequences/consequence_annotation_manifest.json"),
    file_item("Consequence annotation", "Long consequence table", "annotate_variant_consequences/variant_consequences.tsv"),
    file_item("Consequence annotation", "Primary consequence table", "annotate_variant_consequences/primary_variant_consequences.tsv"),
    file_item("Consequence annotation", "Consequence summary", "annotate_variant_consequences/consequence_summary.tsv"),
    file_item("Consequence annotation", "Feature overlap summary", "annotate_variant_consequences/feature_overlap_summary.tsv"),
    file_item("Consequence annotation", "Gene variant summary", "annotate_variant_consequences/gene_variant_summary.tsv"),

    file_item("Known annotations", "Known annotation manifest", "add_known_variant_annotations/known_annotation_manifest.json"),
    file_item("Known annotations", "Known annotated variants", "add_known_variant_annotations/known_annotated_variants.tsv"),
    file_item("Known annotations", "Clinical significance summary", "add_known_variant_annotations/clinical_significance_summary.tsv"),
    file_item("Known annotations", "Known variant match summary", "add_known_variant_annotations/known_variant_match_summary.tsv"),
    file_item("Known annotations", "Priority gene variant summary", "add_known_variant_annotations/priority_gene_variant_summary.tsv"),
    file_item("Known annotations", "Population frequency summary", "add_known_variant_annotations/population_frequency_summary.tsv"),

    file_item("Annotated variant tables", "Annotated variants", "build_annotated_variant_table/annotated_variants.tsv"),
    file_item("Annotated variant tables", "High/moderate impact variants", "build_annotated_variant_table/high_or_moderate_impact_variants.tsv"),
    file_item("Annotated variant tables", "Clinically relevant variants", "build_annotated_variant_table/clinically_relevant_variants.tsv"),
    file_item("Annotated variant tables", "Rare variants", "build_annotated_variant_table/rare_variants.tsv"),
    file_item("Annotated variant tables", "Priority gene variants", "build_annotated_variant_table/priority_gene_variants.tsv"),
    file_item("Annotated variant tables", "Coding or regulatory variants", "build_annotated_variant_table/coding_or_regulatory_variants.tsv"),
    file_item("Annotated variant tables", "Top priority variants", "build_annotated_variant_table/top_priority_variants.tsv"),
    file_item("Annotated variant tables", "Table summary", "build_annotated_variant_table/annotated_variant_table_summary.tsv"),

    file_item("QC summaries", "Variant QC manifest", "variant_qc_summary/variant_qc_manifest.json"),
    file_item("QC summaries", "Variant QC summary", "variant_qc_summary/variant_qc_summary.tsv"),
    file_item("QC summaries", "Chromosome counts", "variant_qc_summary/chromosome_counts.tsv"),
    file_item("QC summaries", "Variant class counts", "variant_qc_summary/variant_class_counts.tsv"),
    file_item("QC summaries", "Impact counts", "variant_qc_summary/impact_counts.tsv"),
    file_item("QC summaries", "Consequence counts", "variant_qc_summary/consequence_counts.tsv"),
    file_item("QC summaries", "Clinical significance counts", "variant_qc_summary/clinical_significance_counts.tsv"),
    file_item("QC summaries", "Ti/Tv summary", "variant_qc_summary/titv_summary.tsv"),
    file_item("QC summaries", "Numeric QC summary", "variant_qc_summary/numeric_qc_summary.tsv"),
    file_item("QC summaries", "Genotype pattern summary", "variant_qc_summary/genotype_pattern_summary.tsv"),

    file_item("Prioritized variants", "Prioritization manifest", "prioritize_high_impact_variants/prioritization_manifest.json"),
    file_item("Prioritized variants", "Ranked variants", "prioritize_high_impact_variants/ranked_variants.tsv"),
    file_item("Prioritized variants", "High-confidence variants", "prioritize_high_impact_variants/high_confidence_variants.tsv"),
    file_item("Prioritized variants", "Tier 1 high-priority variants", "prioritize_high_impact_variants/tier_1_high_priority_variants.tsv"),
    file_item("Prioritized variants", "Tier 2 candidate variants", "prioritize_high_impact_variants/tier_2_candidate_variants.tsv"),
    file_item("Prioritized variants", "Review tier summary", "prioritize_high_impact_variants/review_tier_summary.tsv"),
    file_item("Prioritized variants", "Review reason summary", "prioritize_high_impact_variants/review_reason_summary.tsv"),
    file_item("Prioritized variants", "Prioritization summary", "prioritize_high_impact_variants/prioritization_summary.tsv"),

    file_item("Plots", "Plot manifest", "plot_vcf_annotation_results/plot_manifest.tsv"),
    file_item("Plots", "Plot summary", "plot_vcf_annotation_results/plot_summary.tsv"),
]

for plot in plot_manifest:
    plot_path = plot.get("path", "")
    if plot_path:
        expected_outputs.append(
            file_item("Plots", plot.get("description") or plot.get("plot"), plot_path, required=False)
        )

write_json(OUTDIR / "output_manifest.json", expected_outputs)

missing_required = [
    item for item in expected_outputs
    if item["required"] and not item["exists"]
]

missing_optional = [
    item for item in expected_outputs
    if not item["required"] and not item["exists"]
]

workflow_summary = [
    {"metric": "validation_status", "value": summary_value(validation_summary, "status")},
    {"metric": "input_vcf_records", "value": summary_value(validation_summary, "vcf_records")},
    {"metric": "normalized_split_records", "value": summary_value(normalization_summary, "normalized_split_records")},
    {"metric": "annotated_variants", "value": summary_value(table_summary, "annotated_variants")},
    {"metric": "known_variant_matches", "value": summary_value(qc_summary, "known_variant_matches")},
    {"metric": "clinically_relevant_variants", "value": summary_value(qc_summary, "clinically_relevant_variants")},
    {"metric": "priority_gene_variants", "value": summary_value(qc_summary, "priority_gene_variants")},
    {"metric": "high_confidence_variants", "value": summary_value(prioritization_summary, "high_confidence_variants")},
    {"metric": "tier_1_high_priority_variants", "value": summary_value(prioritization_summary, "tier_1_high_priority_variants")},
    {"metric": "plots_created", "value": summary_value(plot_summary, "ok_plots")},
    {"metric": "tracked_outputs", "value": len(expected_outputs)},
    {"metric": "missing_required_outputs", "value": len(missing_required)},
    {"metric": "missing_optional_outputs", "value": len(missing_optional)}
]

with (OUTDIR / "workflow_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["metric", "value"], delimiter="\t")
    writer.writeheader()
    writer.writerows(workflow_summary)

sections = []
for section in sorted({item["section"] for item in expected_outputs}):
    rows = [item for item in expected_outputs if item["section"] == section]
    lis = []

    for item in rows:
        label = esc(item["label"])
        path = esc(item["path"])

        if item["exists"]:
            lis.append(
                f'<li><a href="../{path}">{label}</a> '
                f'<code>{path}</code></li>'
            )
        else:
            missing_type = "Missing optional" if not item["required"] else "Missing required"
            lis.append(
                f'<li><span class="missing">{esc(missing_type)}:</span> '
                f'{label} <code>{path}</code></li>'
            )

    sections.append(
        f"<section>\n<h2>{esc(section)}</h2>\n<ul>\n"
        + "\n".join(lis)
        + "\n</ul>\n</section>"
    )

plot_cards = []
for plot in plot_manifest:
    if plot.get("status") != "ok":
        continue

    path = plot.get("path", "")
    description = plot.get("description", plot.get("plot", ""))

    plot_cards.append(
        "<figure>"
        f'<a href="../{esc(path)}"><img src="../{esc(path)}" alt="{esc(description)}"></a>'
        f"<figcaption>{esc(description)}</figcaption>"
        "</figure>"
    )

top_variant_columns = [
    "review_tier",
    "review_score",
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene_name",
    "primary_consequence",
    "primary_impact",
    "clinvar_significance",
    "population_af",
    "review_reasons"
]

summary_table_html = table_from_rows(workflow_summary, ["metric", "value"])
top_variants_html = table_from_rows(top_ranked, top_variant_columns)

status_class = "ok" if not missing_required else "warn"
status_text = "PASS" if not missing_required else "WARNING"

html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>VCF Annotation Workflow Report</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 28px;
      color: #222;
      line-height: 1.35;
    }}
    h1, h2 {{
      color: #1f2933;
    }}
    code {{
      background: #f3f4f6;
      padding: 2px 4px;
      border-radius: 4px;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin: 12px 0 24px 0;
      font-size: 14px;
    }}
    th, td {{
      border: 1px solid #d0d7de;
      padding: 6px 8px;
      text-align: left;
      vertical-align: top;
    }}
    th {{
      background: #f6f8fa;
    }}
    .status {{
      display: inline-block;
      padding: 6px 10px;
      border-radius: 4px;
      font-weight: bold;
    }}
    .ok {{
      background: #e6f4ea;
      color: #137333;
    }}
    .warn {{
      background: #fff4e5;
      color: #9a6700;
    }}
    .missing {{
      color: #b42318;
      font-weight: bold;
    }}
    .plots {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(320px, 1fr));
      gap: 18px;
    }}
    figure {{
      margin: 0;
      border: 1px solid #d0d7de;
      padding: 10px;
      background: #fff;
    }}
    img {{
      max-width: 100%;
      height: auto;
      display: block;
    }}
    figcaption {{
      margin-top: 8px;
      font-size: 13px;
      color: #57606a;
    }}
  </style>
</head>
<body>
  <h1>VCF Annotation Workflow Report</h1>
  <p><span class="status {status_class}">{status_text}</span></p>

  <h2>Workflow Summary</h2>
  {summary_table_html}

  <h2>Top Ranked Variants</h2>
  {top_variants_html}

  <h2>Plots</h2>
  <div class="plots">
    {''.join(plot_cards)}
  </div>

  <h2>Output Files</h2>
  {''.join(sections)}
</body>
</html>
"""

(OUTDIR / "index.html").write_text(html_text, encoding="utf-8")

final_manifest = {
    "status": status_text,
    "counts": {
        "tracked_outputs": len(expected_outputs),
        "missing_required_outputs": len(missing_required),
        "missing_optional_outputs": len(missing_optional),
        "plots_in_report": len(plot_cards)
    },
    "outputs": {
        "index_html": str(OUTDIR / "index.html"),
        "workflow_summary": str(OUTDIR / "workflow_summary.tsv"),
        "output_manifest": str(OUTDIR / "output_manifest.json")
    },
    "missing_required": missing_required,
    "missing_optional": missing_optional
}

write_json(OUTDIR / "final_report_manifest.json", final_manifest)

print("Final VCF annotation report index written.")
print(f"Status: {status_text}")
print(f"Index: {OUTDIR / 'index.html'}")
print(f"Tracked outputs: {len(expected_outputs)}")
print(f"Missing required outputs: {len(missing_required)}")
print(f"Missing optional outputs: {len(missing_optional)}")