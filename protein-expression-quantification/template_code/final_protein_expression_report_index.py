#!/usr/bin/env python3
# language: python

import json
from pathlib import Path


OUTDIR = Path("final_protein_expression_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)


expected_outputs = [
    {
        "section": "Input validation",
        "label": "Validation issues",
        "path": "validate_protein_quant_inputs/validation_issues.csv",
        "required": True,
    },
    {
        "section": "Input validation",
        "label": "Input summary",
        "path": "validate_protein_quant_inputs/input_summary.json",
        "required": True,
    },
    {
        "section": "Prepared metadata",
        "label": "Prepared colData",
        "path": "prepare_sample_metadata/coldata.tsv",
        "required": True,
    },
    {
        "section": "Prepared metadata",
        "label": "Prepared contrasts",
        "path": "prepare_sample_metadata/contrasts.tsv",
        "required": True,
    },
    {
        "section": "Cleaned abundance matrix",
        "label": "Clean protein abundance matrix",
        "path": "clean_protein_abundance_matrix/clean_protein_abundance.tsv",
        "required": True,
    },
    {
        "section": "Normalized abundances",
        "label": "Normalized protein abundance",
        "path": "normalize_protein_abundances/normalized_protein_abundance.tsv",
        "required": True,
    },
    {
        "section": "QC",
        "label": "QC report",
        "path": "protein_abundance_qc/report.html",
        "required": True,
    },
    {
        "section": "QC",
        "label": "Normalized abundance boxplot",
        "path": "protein_abundance_qc/plots/normalized_abundance_boxplot.svg",
        "required": True,
    },
    {
        "section": "QC",
        "label": "Missingness by sample plot",
        "path": "protein_abundance_qc/plots/missingness_by_sample.svg",
        "required": True,
    },
    {
        "section": "QC",
        "label": "Sample correlation heatmap",
        "path": "protein_abundance_qc/plots/sample_correlation_heatmap.svg",
        "required": True,
    },
    {
        "section": "Differential protein abundance",
        "label": "Contrast summary",
        "path": "differential_protein_abundance/contrast_summary.tsv",
        "required": True,
    },
    {
        "section": "Differential protein abundance",
        "label": "Differential abundance summary",
        "path": "differential_protein_abundance/differential_protein_abundance_summary.json",
        "required": True,
    },
    {
        "section": "Significant proteins",
        "label": "Significant protein summary",
        "path": "summarize_significant_proteins/significant_protein_summary.tsv",
        "required": True,
    },
    {
        "section": "Significant proteins",
        "label": "All significant proteins",
        "path": "summarize_significant_proteins/all_significant_proteins.tsv",
        "required": True,
    },
    {
        "section": "Significant proteins",
        "label": "Significant protein report",
        "path": "summarize_significant_proteins/report.html",
        "required": True,
    },
    {
        "section": "Protein set enrichment",
        "label": "Enrichment results",
        "path": "protein_set_enrichment/enrichment_results.tsv",
        "required": True,
    },
    {
        "section": "Protein set enrichment",
        "label": "Significant enrichment results",
        "path": "protein_set_enrichment/significant_enrichment.tsv",
        "required": True,
    },
    {
        "section": "Protein set enrichment",
        "label": "Enrichment summary",
        "path": "protein_set_enrichment/enrichment_summary.tsv",
        "required": True,
    },
    {
        "section": "Protein set enrichment",
        "label": "Enrichment report",
        "path": "protein_set_enrichment/report.html",
        "required": True,
    },
    {
        "section": "Protein set enrichment",
        "label": "Enrichment summary JSON",
        "path": "protein_set_enrichment/protein_set_enrichment_summary.json",
        "required": True,
    },
]

de_dir = Path("differential_protein_abundance")
if de_dir.exists():
    for contrast_dir in sorted(path for path in de_dir.iterdir() if path.is_dir()):
        contrast_name = contrast_dir.name
        for filename, label in [
            ("differential_protein_abundance.tsv", "Differential abundance table"),
            ("significant_proteins.tsv", "Significant proteins table"),
        ]:
            expected_outputs.append({
                "section": f"Differential protein abundance: {contrast_name}",
                "label": label,
                "path": str(contrast_dir / filename).replace("\\", "/"),
                "required": True,
            })

manifest = []

for item in expected_outputs:
    path = Path(item["path"])
    manifest.append({
        **item,
        "exists": path.exists(),
        "size_bytes": path.stat().st_size if path.exists() else None,
    })

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

required_missing = [
    item for item in manifest
    if item["required"] and not item["exists"]
]

optional_missing = [
    item for item in manifest
    if not item["required"] and not item["exists"]
]

section_order = []
for item in manifest:
    if item["section"] not in section_order:
        section_order.append(item["section"])

sections_html = []

for section in section_order:
    rows = [item for item in manifest if item["section"] == section]
    lis = []

    for item in rows:
        label = item["label"]
        path = item["path"]

        if item["exists"]:
            lis.append(f'<li><a href="../{path}">{label}</a> <code>{path}</code></li>')
        elif item["required"]:
            lis.append(f'<li><span style="color:#a00;">Missing required:</span> {label} <code>{path}</code></li>')
        else:
            lis.append(f'<li><span style="color:#a67c00;">Missing optional:</span> {label} <code>{path}</code></li>')

    sections_html.append(
        f"<h2>{section}</h2>\n<ul>\n"
        + "\n".join(lis)
        + "\n</ul>"
    )

status = "PASS" if not required_missing else "WARNING"

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Protein Expression Quantification Workflow Outputs</title>
</head>
<body>
  <h1>Protein Expression Quantification Workflow Outputs</h1>

  <p>
    This report collects the main outputs produced by the protein expression
    quantification workflow, from input validation through normalization,
    QC, differential abundance analysis, significant protein summaries,
    and protein-set enrichment.
  </p>

  <h2>Run Status</h2>
  <ul>
    <li>Status: <code>{status}</code></li>
    <li>Tracked outputs: <code>{len(manifest)}</code></li>
    <li>Present outputs: <code>{sum(1 for item in manifest if item["exists"])}</code></li>
    <li>Missing required outputs: <code>{len(required_missing)}</code></li>
    <li>Missing optional outputs: <code>{len(optional_missing)}</code></li>
  </ul>

  {''.join(sections_html)}
</body>
</html>
"""

(OUTDIR / "index.html").write_text(html, encoding="utf-8")

summary = {
    "status": status,
    "tracked_outputs": len(manifest),
    "present_outputs": sum(1 for item in manifest if item["exists"]),
    "missing_required_outputs": len(required_missing),
    "missing_optional_outputs": len(optional_missing),
    "index": str(OUTDIR / "index.html"),
    "manifest": str(OUTDIR / "output_manifest.json"),
}

with (OUTDIR / "final_report_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Final protein expression report index written to: {OUTDIR / 'index.html'}")
print(f"Tracked outputs: {summary['tracked_outputs']}")
print(f"Present: {summary['present_outputs']}")
print(f"Missing required: {summary['missing_required_outputs']}")
print(f"Missing optional: {summary['missing_optional_outputs']}")