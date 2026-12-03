#!/usr/bin/env python3
# language: python

import json
import html
from pathlib import Path


OUTDIR = Path("final_ripseq_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

MANIFEST_JSON = OUTDIR / "output_manifest.json"
MANIFEST_TSV = OUTDIR / "output_manifest.tsv"
MISSING_TSV = OUTDIR / "missing_outputs.tsv"
INDEX_HTML = OUTDIR / "index.html"


def as_posix(path):
    return str(path).replace("\\", "/")


def add_item(items, section, label, path, required=True):
    items.append({
        "section": section,
        "label": label,
        "path": as_posix(path),
        "required": required
    })


expected_outputs = []

add_item(expected_outputs, "Validation", "Validation issues", "validate_ripseq_count_inputs/validation_issues.csv")
add_item(expected_outputs, "Validation", "Sample count summary", "validate_ripseq_count_inputs/sample_count_summary.csv")
add_item(expected_outputs, "Validation", "Input summary", "validate_ripseq_count_inputs/input_summary.json")

add_item(expected_outputs, "Prepared metadata", "DESeq-style colData", "prepare_sample_metadata/coldata.tsv")
add_item(expected_outputs, "Prepared metadata", "Sample metadata", "prepare_sample_metadata/sample_metadata.tsv")
add_item(expected_outputs, "Prepared metadata", "Contrasts", "prepare_sample_metadata/contrasts.tsv")
add_item(expected_outputs, "Prepared metadata", "Contrast sample summary", "prepare_sample_metadata/contrast_sample_summary.tsv")
add_item(expected_outputs, "Prepared metadata", "Metadata summary", "prepare_sample_metadata/metadata_summary.json")

add_item(expected_outputs, "Standardized counts", "Standardized RIP count matrix", "standardize_rip_count_matrix/standardized_counts.tsv")
add_item(expected_outputs, "Standardized counts", "Gene metadata", "standardize_rip_count_matrix/gene_metadata.tsv")
add_item(expected_outputs, "Standardized counts", "Count matrix summary", "standardize_rip_count_matrix/count_matrix_summary.json")
add_item(expected_outputs, "Standardized counts", "Standardization issues", "standardize_rip_count_matrix/standardization_issues.csv")

add_item(expected_outputs, "Normalized counts", "Normalized counts", "normalize_rip_counts/normalized_counts.tsv")
add_item(expected_outputs, "Normalized counts", "Log2 normalized counts", "normalize_rip_counts/log2_normalized_counts.tsv")
add_item(expected_outputs, "Normalized counts", "Size factors", "normalize_rip_counts/size_factors.tsv")
add_item(expected_outputs, "Normalized counts", "Normalization summary", "normalize_rip_counts/normalization_summary.json")
add_item(expected_outputs, "Normalized counts", "Normalization issues", "normalize_rip_counts/normalization_issues.csv")

add_item(expected_outputs, "RIP-seq QC", "QC report", "ripseq_qc/report.html")
add_item(expected_outputs, "RIP-seq QC", "Sample QC metrics", "ripseq_qc/sample_qc_metrics.tsv")
add_item(expected_outputs, "RIP-seq QC", "Group QC summary", "ripseq_qc/group_qc_summary.tsv")
add_item(expected_outputs, "RIP-seq QC", "Sample correlation matrix", "ripseq_qc/sample_correlation_matrix.tsv")
add_item(expected_outputs, "RIP-seq QC", "Sample correlation pairs", "ripseq_qc/sample_correlation_pairs.tsv")
add_item(expected_outputs, "RIP-seq QC", "RIP/input signal summary", "ripseq_qc/rip_input_signal_summary.tsv")
add_item(expected_outputs, "RIP-seq QC", "QC summary", "ripseq_qc/ripseq_qc_summary.json")
add_item(expected_outputs, "RIP-seq QC", "QC issues", "ripseq_qc/qc_issues.csv")
add_item(expected_outputs, "RIP-seq QC", "Library size plot", "ripseq_qc/library_size_plot.svg")
add_item(expected_outputs, "RIP-seq QC", "Detected genes plot", "ripseq_qc/detected_genes_plot.svg")
add_item(expected_outputs, "RIP-seq QC", "Size factor plot", "ripseq_qc/size_factor_plot.svg")
add_item(expected_outputs, "RIP-seq QC", "Sample correlation heatmap", "ripseq_qc/sample_correlation_heatmap.svg")
add_item(expected_outputs, "RIP-seq QC", "RIP/input signal plot", "ripseq_qc/rip_input_signal_plot.svg")

add_item(expected_outputs, "RIP enrichment", "RIP enrichment report index", "rip_enrichment_analysis/report_index.html")
add_item(expected_outputs, "RIP enrichment", "Contrast summary", "rip_enrichment_analysis/contrast_summary.tsv")
add_item(expected_outputs, "RIP enrichment", "RIP enrichment summary", "rip_enrichment_analysis/rip_enrichment_summary.json")
add_item(expected_outputs, "RIP enrichment", "RIP enrichment issues", "rip_enrichment_analysis/rip_enrichment_issues.csv")

add_item(expected_outputs, "Enriched RNA summary", "Summary report", "summarize_enriched_rnas/report_index.html")
add_item(expected_outputs, "Enriched RNA summary", "All significant enriched RNAs", "summarize_enriched_rnas/all_significant_enriched_rnas.tsv")
add_item(expected_outputs, "Enriched RNA summary", "Enriched RNA summary", "summarize_enriched_rnas/enriched_rna_summary.tsv")
add_item(expected_outputs, "Enriched RNA summary", "Contrast direction summary", "summarize_enriched_rnas/contrast_direction_summary.tsv")
add_item(expected_outputs, "Enriched RNA summary", "Top enriched RNAs", "summarize_enriched_rnas/top_enriched_rnas.tsv")
add_item(expected_outputs, "Enriched RNA summary", "Expected RNA recovery", "summarize_enriched_rnas/expected_enriched_rna_recovery.tsv", required=False)
add_item(expected_outputs, "Enriched RNA summary", "JSON summary", "summarize_enriched_rnas/enriched_rna_summary.json")
add_item(expected_outputs, "Enriched RNA summary", "Summary issues", "summarize_enriched_rnas/summary_issues.csv")
add_item(expected_outputs, "Enriched RNA summary", "Significant RNAs by contrast plot", "summarize_enriched_rnas/significant_rnas_by_contrast.svg")
add_item(expected_outputs, "Enriched RNA summary", "Enrichment direction plot", "summarize_enriched_rnas/enrichment_direction_by_contrast.svg")

add_item(expected_outputs, "Gene set enrichment", "Gene set enrichment report", "gene_set_enrichment/report_index.html")
add_item(expected_outputs, "Gene set enrichment", "All gene-set enrichment results", "gene_set_enrichment/all_gene_set_enrichment.tsv")
add_item(expected_outputs, "Gene set enrichment", "Significant gene-set enrichment results", "gene_set_enrichment/significant_gene_set_enrichment.tsv")
add_item(expected_outputs, "Gene set enrichment", "Contrast gene-set summary", "gene_set_enrichment/contrast_gene_set_summary.tsv")
add_item(expected_outputs, "Gene set enrichment", "Top gene sets", "gene_set_enrichment/top_gene_sets.tsv")
add_item(expected_outputs, "Gene set enrichment", "Gene set enrichment summary", "gene_set_enrichment/gene_set_enrichment_summary.json")
add_item(expected_outputs, "Gene set enrichment", "Gene set enrichment issues", "gene_set_enrichment/gene_set_enrichment_issues.csv")
add_item(expected_outputs, "Gene set enrichment", "Top gene sets overall plot", "gene_set_enrichment/top_gene_sets_overall.svg")


rip_dir = Path("rip_enrichment_analysis")
if rip_dir.exists():
    for contrast_dir in sorted(path for path in rip_dir.iterdir() if path.is_dir()):
        contrast_name = contrast_dir.name
        section = f"RIP enrichment: {contrast_name}"

        add_item(expected_outputs, section, "Contrast report", contrast_dir / "report.html")
        add_item(expected_outputs, section, "Full RIP enrichment results", contrast_dir / "rip_enrichment_results.tsv")
        add_item(expected_outputs, section, "Significant RIP enrichment results", contrast_dir / "significant_rip_enrichment_results.tsv")
        add_item(expected_outputs, section, "Top enriched RNAs", contrast_dir / "top_enriched_rnas.tsv")
        add_item(expected_outputs, section, "Significant direction plot", contrast_dir / "significant_direction_counts.svg")


gene_set_dir = Path("gene_set_enrichment")
if gene_set_dir.exists():
    for plot_path in sorted(gene_set_dir.glob("*_top_gene_sets.svg")):
        if plot_path.name == "top_gene_sets_overall.svg":
            continue
        add_item(
            expected_outputs,
            "Gene set enrichment plots",
            plot_path.stem.replace("_", " "),
            plot_path,
            required=False
        )


manifest = []

for item in expected_outputs:
    path = Path(item["path"])
    exists = path.exists()

    manifest.append({
        "section": item["section"],
        "label": item["label"],
        "path": item["path"],
        "required": item["required"],
        "exists": exists,
        "size_bytes": path.stat().st_size if exists else None
    })


with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)


with MANIFEST_TSV.open("w", encoding="utf-8", newline="") as fh:
    fh.write("section\tlabel\tpath\trequired\texists\tsize_bytes\n")
    for item in manifest:
        fh.write(
            f"{item['section']}\t"
            f"{item['label']}\t"
            f"{item['path']}\t"
            f"{str(item['required']).lower()}\t"
            f"{str(item['exists']).lower()}\t"
            f"{'' if item['size_bytes'] is None else item['size_bytes']}\n"
        )


missing = [item for item in manifest if not item["exists"]]

with MISSING_TSV.open("w", encoding="utf-8", newline="") as fh:
    fh.write("section\tlabel\tpath\trequired\n")
    for item in missing:
        fh.write(
            f"{item['section']}\t"
            f"{item['label']}\t"
            f"{item['path']}\t"
            f"{str(item['required']).lower()}\n"
        )


section_order = []
for item in manifest:
    if item["section"] not in section_order:
        section_order.append(item["section"])


section_html = []

for section in section_order:
    rows = [item for item in manifest if item["section"] == section]
    list_items = []

    for item in rows:
        label = html.escape(item["label"])
        path = html.escape(item["path"])
        required = item["required"]

        if item["exists"]:
            size = item["size_bytes"]
            size_text = f" ({size} bytes)" if size is not None else ""
            list_items.append(
                f'<li><a href="../{path}">{label}</a> '
                f'<code>{path}</code>{size_text}</li>'
            )
        else:
            required_text = "required" if required else "optional"
            list_items.append(
                f'<li><span style="color:#a00;">Missing {required_text}:</span> '
                f'{label} <code>{path}</code></li>'
            )

    section_html.append(
        f"<h2>{html.escape(section)}</h2>\n<ul>\n"
        + "\n".join(list_items)
        + "\n</ul>"
    )


present_count = sum(1 for item in manifest if item["exists"])
missing_required_count = sum(1 for item in manifest if not item["exists"] and item["required"])
missing_optional_count = sum(1 for item in manifest if not item["exists"] and not item["required"])

status = "PASS" if missing_required_count == 0 else "WARNING"

html_doc = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq count workflow outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 32px;
      line-height: 1.45;
      color: #222;
    }}
    code {{
      background: #f3f3f3;
      padding: 2px 4px;
      border-radius: 3px;
    }}
    h1, h2 {{
      margin-top: 24px;
    }}
    .status {{
      padding: 12px;
      border: 1px solid #bbb;
      background: #f8f8f8;
      max-width: 780px;
    }}
  </style>
</head>
<body>
  <h1>RIP-seq count workflow outputs</h1>

  <div class="status">
    <p><strong>Status:</strong> <code>{status}</code></p>
    <ul>
      <li>Tracked outputs: <code>{len(manifest)}</code></li>
      <li>Present outputs: <code>{present_count}</code></li>
      <li>Missing required outputs: <code>{missing_required_count}</code></li>
      <li>Missing optional outputs: <code>{missing_optional_count}</code></li>
    </ul>
  </div>

  <h2>Final manifests</h2>
  <ul>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
    <li><a href="output_manifest.tsv">output_manifest.tsv</a></li>
    <li><a href="missing_outputs.tsv">missing_outputs.tsv</a></li>
  </ul>

  {''.join(section_html)}
</body>
</html>
"""

INDEX_HTML.write_text(html_doc, encoding="utf-8")

print(f"Final RIP-seq report index written to: {INDEX_HTML}")
print(f"Tracked outputs: {len(manifest)}")
print(f"Present: {present_count}")
print(f"Missing required: {missing_required_count}")
print(f"Missing optional: {missing_optional_count}")