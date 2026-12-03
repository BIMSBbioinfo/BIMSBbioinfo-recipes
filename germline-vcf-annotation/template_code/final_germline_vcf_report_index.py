#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import defaultdict
from pathlib import Path


OUTDIR = Path("final_germline_vcf_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")


def get_input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def workflow_root():
    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        value = get_input_value(data, "WORKFLOW_ROOT", ".")
        return Path(value)
    return Path(".")


ROOT = workflow_root()


def root_path(relative_path):
    path = Path(relative_path)
    if path.is_absolute():
        return path
    return ROOT / path


def read_table(relative_path, required_columns=None, required=False):
    path = root_path(relative_path)
    if not path.exists():
        if required:
            raise SystemExit(f"Required file does not exist: {relative_path}")
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        missing = sorted(set(required_columns or []) - set(reader.fieldnames))
        if missing and required:
            raise SystemExit(f"{relative_path} missing columns: {', '.join(missing)}")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def rel_link(path):
    return "../" + str(path).replace("\\", "/")


def file_size(relative_path):
    path = root_path(relative_path)
    return path.stat().st_size if path.exists() else None


def file_exists(relative_path):
    return root_path(relative_path).exists()


expected_outputs = [
    {
        "section": "Input validation",
        "label": "Validation report",
        "path": "validate_germline_vcf_inputs/report.html",
        "required": True,
    },
    {
        "section": "Input validation",
        "label": "Validation issues",
        "path": "validate_germline_vcf_inputs/validation_issues.csv",
        "required": True,
    },
    {
        "section": "Input validation",
        "label": "VCF summary",
        "path": "validate_germline_vcf_inputs/vcf_summary.tsv",
        "required": True,
    },
    {
        "section": "Family and phenotype metadata",
        "label": "Prepared sample metadata",
        "path": "prepare_family_and_phenotype_metadata/prepared_sample_metadata.tsv",
        "required": True,
    },
    {
        "section": "Family and phenotype metadata",
        "label": "Family summary",
        "path": "prepare_family_and_phenotype_metadata/family_summary.tsv",
        "required": True,
    },
    {
        "section": "Family and phenotype metadata",
        "label": "Proband phenotypes",
        "path": "prepare_family_and_phenotype_metadata/proband_phenotypes.tsv",
        "required": True,
    },
    {
        "section": "Annotation resources",
        "label": "Resource report",
        "path": "check_germline_annotation_resources/report.html",
        "required": True,
    },
    {
        "section": "Annotation resources",
        "label": "Resource summary",
        "path": "check_germline_annotation_resources/resource_summary.tsv",
        "required": True,
    },
    {
        "section": "Variant normalization",
        "label": "Normalized split VCF",
        "path": "normalize_and_split_variants/normalized_split_variants.vcf",
        "required": True,
    },
    {
        "section": "Variant normalization",
        "label": "Normalized variant table",
        "path": "normalize_and_split_variants/normalized_variants.tsv",
        "required": True,
    },
    {
        "section": "Variant normalization",
        "label": "Genotype calls",
        "path": "normalize_and_split_variants/genotype_calls.tsv",
        "required": True,
    },
    {
        "section": "Consequence annotation",
        "label": "Annotated consequences",
        "path": "annotate_variant_consequences/annotated_variant_consequences.tsv",
        "required": True,
    },
    {
        "section": "Consequence annotation",
        "label": "Consequence report",
        "path": "annotate_variant_consequences/report.html",
        "required": True,
    },
    {
        "section": "Population and clinical annotation",
        "label": "Population and clinical annotated variants",
        "path": "add_population_and_clinical_annotations/population_clinical_annotated_variants.tsv",
        "required": True,
    },
    {
        "section": "Population and clinical annotation",
        "label": "Clinical summary",
        "path": "add_population_and_clinical_annotations/clinical_summary.tsv",
        "required": True,
    },
    {
        "section": "Inheritance and zygosity",
        "label": "Family-variant inheritance table",
        "path": "infer_inheritance_and_zygosity/family_variant_inheritance.tsv",
        "required": True,
    },
    {
        "section": "Inheritance and zygosity",
        "label": "Sample zygosity annotations",
        "path": "infer_inheritance_and_zygosity/sample_zygosity_annotations.tsv",
        "required": True,
    },
    {
        "section": "Prioritization",
        "label": "Prioritized germline variants",
        "path": "prioritize_germline_variants/prioritized_germline_variants.tsv",
        "required": True,
    },
    {
        "section": "Prioritization",
        "label": "Top candidate variants",
        "path": "prioritize_germline_variants/top_candidate_variants.tsv",
        "required": True,
    },
    {
        "section": "Prioritization",
        "label": "Prioritization report",
        "path": "prioritize_germline_variants/report.html",
        "required": True,
    },
    {
        "section": "Gene and phenotype summary",
        "label": "Gene summary",
        "path": "gene_phenotype_summary/gene_summary.tsv",
        "required": True,
    },
    {
        "section": "Gene and phenotype summary",
        "label": "Family-gene summary",
        "path": "gene_phenotype_summary/family_gene_summary.tsv",
        "required": True,
    },
    {
        "section": "Gene and phenotype summary",
        "label": "Top gene-phenotype candidates",
        "path": "gene_phenotype_summary/top_gene_phenotype_candidates.tsv",
        "required": True,
    },
    {
        "section": "Gene and phenotype summary",
        "label": "Gene phenotype report",
        "path": "gene_phenotype_summary/report.html",
        "required": True,
    },
    {
        "section": "Variant QC",
        "label": "Variant QC metrics",
        "path": "variant_qc_summary/variant_qc_metrics.tsv",
        "required": True,
    },
    {
        "section": "Variant QC",
        "label": "Sample genotype QC",
        "path": "variant_qc_summary/sample_genotype_qc.tsv",
        "required": True,
    },
    {
        "section": "Variant QC",
        "label": "Variant QC report",
        "path": "variant_qc_summary/report.html",
        "required": True,
    },
    {
        "section": "Plots",
        "label": "Plot report",
        "path": "plot_germline_vcf_results/report.html",
        "required": True,
    },
    {
        "section": "Plots",
        "label": "Priority tier plot",
        "path": "plot_germline_vcf_results/priority_tier_barplot.svg",
        "required": True,
    },
    {
        "section": "Plots",
        "label": "Top gene priority plot",
        "path": "plot_germline_vcf_results/top_gene_priority_barplot.svg",
        "required": True,
    },
    {
        "section": "Plots",
        "label": "Depth vs genotype quality plot",
        "path": "plot_germline_vcf_results/depth_vs_genotype_quality_scatter.svg",
        "required": False,
    },
]


plot_dir = root_path("plot_germline_vcf_results")
if plot_dir.exists():
    for plot in sorted(plot_dir.glob("*.svg")):
        relative = Path("plot_germline_vcf_results") / plot.name
        if not any(item["path"] == str(relative).replace("\\", "/") for item in expected_outputs):
            expected_outputs.append({
                "section": "Plots",
                "label": plot.stem.replace("_", " ").title(),
                "path": str(relative).replace("\\", "/"),
                "required": False,
            })


manifest = []
for item in expected_outputs:
    exists = file_exists(item["path"])
    manifest.append({
        **item,
        "exists": exists,
        "size_bytes": file_size(item["path"]) if exists else None,
    })

missing_required = [row for row in manifest if row["required"] and not row["exists"]]
missing_optional = [row for row in manifest if not row["required"] and not row["exists"]]
status = "PASS" if not missing_required else "WARNING"

write_table(
    OUTDIR / "output_manifest.tsv",
    manifest,
    ["section", "label", "path", "required", "exists", "size_bytes"],
)

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)


summary_sources = [
    ("Validation", "validate_germline_vcf_inputs/vcf_summary.tsv"),
    ("Family metadata", "prepare_family_and_phenotype_metadata/metadata_manifest.json"),
    ("Resource check", "check_germline_annotation_resources/resource_summary.tsv"),
    ("Normalization", "normalize_and_split_variants/normalization_summary.tsv"),
    ("Consequence annotation", "annotate_variant_consequences/consequence_annotation_summary.tsv"),
    ("Population and clinical annotation", "add_population_and_clinical_annotations/population_clinical_annotation_summary.tsv"),
    ("Inheritance", "infer_inheritance_and_zygosity/inheritance_summary.tsv"),
    ("Prioritization", "prioritize_germline_variants/prioritization_summary.tsv"),
    ("Gene phenotype summary", "gene_phenotype_summary/gene_phenotype_summary_metrics.tsv"),
    ("Variant QC", "variant_qc_summary/variant_qc_metrics.tsv"),
    ("Plots", "plot_germline_vcf_results/plot_summary.tsv"),
]


def read_summary_source(label, relative_path):
    path = root_path(relative_path)
    if not path.exists():
        return []

    if path.suffix == ".json":
        with path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        summary = data.get("summary", data)
        rows = []
        if isinstance(summary, dict):
            for key, value in summary.items():
                rows.append({
                    "source": label,
                    "metric": key,
                    "value": value,
                })
        return rows

    rows = read_table(relative_path, required=False)
    output = []
    for row in rows:
        if "metric" in row and "value" in row:
            output.append({
                "source": label,
                "metric": row["metric"],
                "value": row["value"],
            })
    return output


summary_rows = []
for label, source in summary_sources:
    summary_rows.extend(read_summary_source(label, source))

summary_rows.extend([
    {"source": "Final index", "metric": "status", "value": status},
    {"source": "Final index", "metric": "tracked_outputs", "value": len(manifest)},
    {"source": "Final index", "metric": "present_outputs", "value": sum(1 for row in manifest if row["exists"])},
    {"source": "Final index", "metric": "missing_required_outputs", "value": len(missing_required)},
    {"source": "Final index", "metric": "missing_optional_outputs", "value": len(missing_optional)},
])

write_table(OUTDIR / "workflow_summary.tsv", summary_rows, ["source", "metric", "value"])


top_candidates = read_table(
    "prioritize_germline_variants/top_candidate_variants.tsv",
    required_columns=["overall_rank", "family_id", "gene_name", "variant_id", "priority_tier", "total_priority_score"],
    required=False,
)

gene_candidates = read_table(
    "gene_phenotype_summary/top_gene_phenotype_candidates.tsv",
    required_columns=["family_id", "gene_name", "best_priority_tier", "best_priority_score", "best_variant_id"],
    required=False,
)


def output_sections_html():
    grouped = defaultdict(list)
    for item in manifest:
        grouped[item["section"]].append(item)

    sections = []
    for section in sorted(grouped):
        rows = grouped[section]
        lis = []
        for item in rows:
            label = html.escape(str(item["label"]))
            path = html.escape(str(item["path"]))
            if item["exists"]:
                lis.append(f'<li><a href="{rel_link(item["path"])}">{label}</a> <code>{path}</code></li>')
            else:
                required = "required" if item["required"] else "optional"
                lis.append(f'<li><span style="color:#a00;">Missing {required}:</span> {label} <code>{path}</code></li>')
        sections.append(f"<h2>{html.escape(section)}</h2>\n<ul>\n" + "\n".join(lis) + "\n</ul>")
    return "\n".join(sections)


def summary_html():
    rows = []
    for row in summary_rows:
        if row["source"] == "Final index" or row["metric"] in {
            "status",
            "samples",
            "families",
            "input_records",
            "normalized_split_records",
            "variants_annotated",
            "family_variant_rows",
            "top_candidate_rows",
            "tier_1_variants",
            "tier_2_variants",
            "summarized_genes",
            "plot_files",
        }:
            rows.append(
                "<tr>"
                f"<td>{html.escape(str(row['source']))}</td>"
                f"<td>{html.escape(str(row['metric']))}</td>"
                f"<td>{html.escape(str(row['value']))}</td>"
                "</tr>"
            )
    return "\n".join(rows)


def top_candidates_html():
    if not top_candidates:
        return "<p>No top candidate table was found.</p>"

    rows = []
    for row in top_candidates[:15]:
        rows.append(
            "<tr>"
            f"<td>{html.escape(str(row.get('overall_rank', '')))}</td>"
            f"<td>{html.escape(str(row.get('family_id', '')))}</td>"
            f"<td>{html.escape(str(row.get('gene_name', '')))}</td>"
            f"<td>{html.escape(str(row.get('variant_id', '')))}</td>"
            f"<td>{html.escape(str(row.get('priority_tier', '')))}</td>"
            f"<td>{html.escape(str(row.get('total_priority_score', '')))}</td>"
            f"<td>{html.escape(str(row.get('predicted_inheritance_models', '')))}</td>"
            "</tr>"
        )
    return "\n".join(rows)


def gene_candidates_html():
    if not gene_candidates:
        return "<p>No gene-phenotype candidate table was found.</p>"

    rows = []
    for row in gene_candidates[:15]:
        rows.append(
            "<tr>"
            f"<td>{html.escape(str(row.get('family_id', '')))}</td>"
            f"<td>{html.escape(str(row.get('gene_name', '')))}</td>"
            f"<td>{html.escape(str(row.get('best_priority_tier', '')))}</td>"
            f"<td>{html.escape(str(row.get('best_priority_score', '')))}</td>"
            f"<td>{html.escape(str(row.get('best_variant_id', '')))}</td>"
            f"<td>{html.escape(str(row.get('matched_hpo_labels', '') or row.get('matched_hpo_terms', '')))}</td>"
            "</tr>"
        )
    return "\n".join(rows)


plot_cards = []
for plot_name in [
    "priority_tier_barplot.svg",
    "top_gene_priority_barplot.svg",
    "priority_score_histogram.svg",
    "depth_vs_genotype_quality_scatter.svg",
]:
    plot_path = f"plot_germline_vcf_results/{plot_name}"
    if file_exists(plot_path):
        plot_cards.append(
            f'<section><h3>{html.escape(plot_name.replace("_", " ").replace(".svg", "").title())}</h3>'
            f'<p><a href="{rel_link(plot_path)}">{html.escape(plot_name)}</a></p>'
            f'<img src="{rel_link(plot_path)}" style="max-width:100%; height:auto;"></section>'
        )


missing_required_html = ""
if missing_required:
    missing_required_html = "<h2>Missing Required Outputs</h2><ul>"
    missing_required_html += "".join(
        f"<li>{html.escape(row['label'])} <code>{html.escape(row['path'])}</code></li>"
        for row in missing_required
    )
    missing_required_html += "</ul>"


html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Germline VCF annotation workflow report</title>
</head>
<body>
  <h1>Germline VCF annotation workflow report</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <p>This index links the main outputs produced by the germline VCF annotation, inheritance, prioritization, QC, and plotting workflow.</p>

  {missing_required_html}

  <h2>Workflow Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Source</th><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html()}</tbody>
  </table>

  <h2>Top Candidate Variants</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Rank</th><th>Family</th><th>Gene</th><th>Variant</th><th>Tier</th><th>Score</th><th>Inheritance</th></tr>
    </thead>
    <tbody>{top_candidates_html()}</tbody>
  </table>

  <h2>Top Gene-Phenotype Candidates</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Family</th><th>Gene</th><th>Best tier</th><th>Best score</th><th>Best variant</th><th>Matched phenotypes</th></tr>
    </thead>
    <tbody>{gene_candidates_html()}</tbody>
  </table>

  <h2>Key Plots</h2>
  {''.join(plot_cards) if plot_cards else '<p>No plot files were found.</p>'}

  <h2>All Outputs</h2>
  {output_sections_html()}
</body>
</html>
"""

(OUTDIR / "index.html").write_text(html_text, encoding="utf-8")

with (OUTDIR / "final_report_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "workflow_root": str(ROOT),
        "tracked_outputs": len(manifest),
        "present_outputs": sum(1 for row in manifest if row["exists"]),
        "missing_required_outputs": len(missing_required),
        "missing_optional_outputs": len(missing_optional),
        "outputs": {
            "index": str(OUTDIR / "index.html"),
            "output_manifest_tsv": str(OUTDIR / "output_manifest.tsv"),
            "output_manifest_json": str(OUTDIR / "output_manifest.json"),
            "workflow_summary": str(OUTDIR / "workflow_summary.tsv"),
        },
    }, fh, indent=2)

print("Final germline VCF report index written to:", OUTDIR / "index.html")
print("Status:", status)
print("Tracked outputs:", len(manifest))
print("Present:", sum(1 for row in manifest if row["exists"]))
print("Missing required:", len(missing_required))
print("Missing optional:", len(missing_optional))