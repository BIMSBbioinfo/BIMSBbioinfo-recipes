#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("final_crispr_screen_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)


def html_escape(text):
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def read_tsv(path, required=False):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            if required:
                raise SystemExit(f"Table has no header: {path}")
            return [], []

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def read_json(path):
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def add_output(section, label, path, required=True, note=""):
    expected_outputs.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": "yes" if required else "no",
        "note": note
    })


expected_outputs = []

add_output("Input", "Input configuration", "input.json")
add_output("Input", "FASTQ manifest", "input/fastq_manifest.tsv")
add_output("Input", "sgRNA library table", "input/library/sgRNA_library.tsv")
add_output("Input", "Sample metadata", "input/sample_metadata.tsv")
add_output("Input", "Contrasts", "input/contrasts.tsv")
add_output("Input", "Negative-control sgRNAs", "input/library/negative_control_sgrnas.txt", required=False)
add_output("Input", "Positive-control genes", "input/library/positive_control_essential_genes.txt", required=False)
add_output("Input", "Gene sets", "input/reference/gene_sets.gmt", required=False)
add_output("Input", "Expected hits", "input/reference/expected_hits.tsv", required=False)

add_output("FASTQ Input Validation", "Validation report", "validate_crispr_fastq_inputs/validation_report.csv")
add_output("FASTQ Input Validation", "Input summary", "validate_crispr_fastq_inputs/input_summary.json")
add_output("FASTQ Input Validation", "Validated FASTQ manifest", "validate_crispr_fastq_inputs/fastq_manifest.tsv")
add_output("FASTQ Input Validation", "FASTQ inspection summary", "validate_crispr_fastq_inputs/fastq_inspection_summary.tsv")
add_output("FASTQ Input Validation", "Sample manifest", "validate_crispr_fastq_inputs/sample_manifest.tsv")
add_output("FASTQ Input Validation", "Guide library manifest", "validate_crispr_fastq_inputs/guide_library_manifest.tsv")
add_output("FASTQ Input Validation", "Contrast manifest", "validate_crispr_fastq_inputs/contrast_manifest.tsv")
add_output("FASTQ Input Validation", "Parameter summary", "validate_crispr_fastq_inputs/parameter_summary.tsv")

add_output("FASTQ QC", "FASTQ QC report", "inspect_crispr_fastq_reads/fastq_qc_report.html")
add_output("FASTQ QC", "Sample FASTQ QC", "inspect_crispr_fastq_reads/sample_fastq_qc.tsv")
add_output("FASTQ QC", "Guide match preview", "inspect_crispr_fastq_reads/guide_match_preview.tsv")
add_output("FASTQ QC", "Top unmatched guide sequences", "inspect_crispr_fastq_reads/top_unmatched_guide_sequences.tsv")
add_output("FASTQ QC", "Guide-position base composition", "inspect_crispr_fastq_reads/guide_position_base_composition.tsv")
add_output("FASTQ QC", "FASTQ QC summary", "inspect_crispr_fastq_reads/fastq_qc_summary.json")
add_output("FASTQ QC", "Inspection errors", "inspect_crispr_fastq_reads/inspection_errors.tsv", required=False)

add_output("Sample Design", "colData table", "prepare_sample_design/coldata.tsv")
add_output("Sample Design", "Sample metadata", "prepare_sample_design/sample_metadata.tsv")
add_output("Sample Design", "Contrast design", "prepare_sample_design/contrast_design.tsv")
add_output("Sample Design", "Sample groups", "prepare_sample_design/sample_groups.tsv")
add_output("Sample Design", "MAGeCK sample labels", "prepare_sample_design/mageck_sample_labels.tsv")
add_output("Sample Design", "Sample design summary", "prepare_sample_design/sample_design_summary.json")

add_output("MAGeCK Count Library", "MAGeCK count library", "prepare_mageck_count_library/mageck_count_library.tsv")
add_output("MAGeCK Count Library", "Headered MAGeCK count library", "prepare_mageck_count_library/mageck_count_library_with_header.tsv")
add_output("MAGeCK Count Library", "Library sequence manifest", "prepare_mageck_count_library/library_sequence_manifest.tsv")
add_output("MAGeCK Count Library", "Gene coverage manifest", "prepare_mageck_count_library/gene_coverage_manifest.tsv")
add_output("MAGeCK Count Library", "Library summary", "prepare_mageck_count_library/mageck_count_library_summary.json")
add_output("MAGeCK Count Library", "Copied negative-control sgRNAs", "prepare_mageck_count_library/negative_control_sgrnas.txt", required=False)
add_output("MAGeCK Count Library", "Copied positive-control genes", "prepare_mageck_count_library/positive_control_essential_genes.txt", required=False)

add_output("MAGeCK Count", "Standard count table from FASTQ", "run_mageck_count/sgRNA_counts.tsv")
add_output("MAGeCK Count", "MAGeCK raw count table", "run_mageck_count/mageck_count.count.txt")
add_output("MAGeCK Count", "MAGeCK count summary", "run_mageck_count/mageck_count.countsummary.txt", required=False)
add_output("MAGeCK Count", "Sample count depth", "run_mageck_count/sample_count_depth.tsv")
add_output("MAGeCK Count", "Count table manifest", "run_mageck_count/count_table_manifest.tsv")
add_output("MAGeCK Count", "MAGeCK count command", "run_mageck_count/mageck_count_command.json")
add_output("MAGeCK Count", "MAGeCK count summary JSON", "run_mageck_count/mageck_count_summary.json")
add_output("MAGeCK Count", "MAGeCK count log", "run_mageck_count/logs/mageck_count.log")

add_output("Standardized sgRNA Counts", "Standardized sgRNA count table", "standardize_sgrna_count_matrix/sgRNA_counts.tsv")
add_output("Standardized sgRNA Counts", "Legacy standardized count table", "standardize_sgrna_count_matrix/standardized_sgrna_counts.tsv")
add_output("Standardized sgRNA Counts", "Sample metadata copy", "standardize_sgrna_count_matrix/sample_metadata.tsv")
add_output("Standardized sgRNA Counts", "Contrast copy", "standardize_sgrna_count_matrix/contrasts.tsv")
add_output("Standardized sgRNA Counts", "Sample depth summary", "standardize_sgrna_count_matrix/sample_depth_summary.tsv")
add_output("Standardized sgRNA Counts", "Gene coverage summary", "standardize_sgrna_count_matrix/gene_coverage_summary.tsv")
add_output("Standardized sgRNA Counts", "Output paths", "standardize_sgrna_count_matrix/output_paths.tsv")
add_output("Standardized sgRNA Counts", "Standardization summary", "standardize_sgrna_count_matrix/standardize_sgrna_count_matrix_summary.json")

add_output("Count Input Validation", "Validation report", "validate_crispr_screen_inputs/validation_report.csv")
add_output("Count Input Validation", "Input summary", "validate_crispr_screen_inputs/input_summary.json")
add_output("Count Input Validation", "Sample manifest", "validate_crispr_screen_inputs/sample_manifest.tsv")
add_output("Count Input Validation", "Contrast manifest", "validate_crispr_screen_inputs/contrast_manifest.tsv")
add_output("Count Input Validation", "Guide library summary", "validate_crispr_screen_inputs/guide_library_summary.tsv")
add_output("Count Input Validation", "Sample depth summary", "validate_crispr_screen_inputs/sample_depth_summary.tsv")

add_output("sgRNA Count QC", "Sample depth QC", "qc_sgrna_count_matrix/sample_depth_qc.tsv")
add_output("sgRNA Count QC", "Guide count QC", "qc_sgrna_count_matrix/guide_count_qc.tsv")
add_output("sgRNA Count QC", "Gene coverage QC", "qc_sgrna_count_matrix/gene_coverage_qc.tsv")
add_output("sgRNA Count QC", "Library category QC", "qc_sgrna_count_matrix/library_category_qc.tsv")
add_output("sgRNA Count QC", "Replicate correlation", "qc_sgrna_count_matrix/replicate_correlation.tsv")
add_output("sgRNA Count QC", "Negative-control QC", "qc_sgrna_count_matrix/negative_control_qc.tsv", required=False)
add_output("sgRNA Count QC", "Positive-control gene QC", "qc_sgrna_count_matrix/positive_control_gene_qc.tsv", required=False)
add_output("sgRNA Count QC", "QC summary", "qc_sgrna_count_matrix/qc_sgrna_count_matrix_summary.json")
add_output("sgRNA Count QC", "QC HTML report", "qc_sgrna_count_matrix/qc_report.html")

add_output("MAGeCK Test Input", "MAGeCK count table", "prepare_mageck_input/mageck_count_table.tsv")
add_output("MAGeCK Test Input", "MAGeCK command manifest", "prepare_mageck_input/mageck_command_manifest.tsv")
add_output("MAGeCK Test Input", "Contrast input manifest", "prepare_mageck_input/contrast_input_manifest.tsv")
add_output("MAGeCK Test Input", "MAGeCK input summary", "prepare_mageck_input/mageck_input_summary.json")
add_output("MAGeCK Test Input", "Copied negative-control sgRNAs", "prepare_mageck_input/negative_control_sgrnas.txt", required=False)

add_output("MAGeCK Test Run", "MAGeCK run manifest", "run_mageck_test/mageck_run_manifest.tsv")
add_output("MAGeCK Test Run", "MAGeCK run summary", "run_mageck_test/mageck_run_summary.json")

run_fields, run_rows = read_tsv(Path("run_mageck_test/mageck_run_manifest.tsv"))
for row in run_rows:
    contrast = row.get("contrast_name", "contrast")
    section = f"MAGeCK Test Run: {contrast}"

    if row.get("gene_summary"):
        add_output(section, "Gene summary", row["gene_summary"])
    if row.get("sgrna_summary"):
        add_output(section, "sgRNA summary", row["sgrna_summary"])
    if row.get("log"):
        add_output(section, "Run log", row["log"], required=False)

add_output("CRISPR Hit Summary", "All contrasts gene summary", "summarize_crispr_hits/all_contrasts_gene_summary.tsv")
add_output("CRISPR Hit Summary", "Significant negative-selection hits", "summarize_crispr_hits/significant_negative_selection_hits.tsv")
add_output("CRISPR Hit Summary", "Significant positive-selection hits", "summarize_crispr_hits/significant_positive_selection_hits.tsv")
add_output("CRISPR Hit Summary", "Top hits by contrast", "summarize_crispr_hits/top_hits_by_contrast.tsv")
add_output("CRISPR Hit Summary", "Summary by contrast", "summarize_crispr_hits/summary_by_contrast.tsv")
add_output("CRISPR Hit Summary", "Expected-hit recovery", "summarize_crispr_hits/expected_hit_recovery.tsv", required=False)
add_output("CRISPR Hit Summary", "Positive-control recovery", "summarize_crispr_hits/positive_control_recovery.tsv", required=False)
add_output("CRISPR Hit Summary", "Hit summary JSON", "summarize_crispr_hits/crispr_hit_summary.json")
add_output("CRISPR Hit Summary", "Hit summary HTML report", "summarize_crispr_hits/crispr_hit_summary.html")

add_output("Pathway Enrichment", "Pathway enrichment results", "gene_set_pathway_enrichment/pathway_enrichment_results.tsv")
add_output("Pathway Enrichment", "Significant pathway enrichments", "gene_set_pathway_enrichment/significant_pathway_enrichments.tsv")
add_output("Pathway Enrichment", "Enrichment summary by contrast", "gene_set_pathway_enrichment/enrichment_summary_by_contrast.tsv")
add_output("Pathway Enrichment", "Leading-edge genes", "gene_set_pathway_enrichment/leading_edge_genes.tsv")
add_output("Pathway Enrichment", "Pathway enrichment summary", "gene_set_pathway_enrichment/pathway_enrichment_summary.json")
add_output("Pathway Enrichment", "Pathway enrichment HTML report", "gene_set_pathway_enrichment/pathway_enrichment_report.html")

add_output("Plots", "Plot report", "plot_crispr_screen_results/plot_report.html")
add_output("Plots", "Plot manifest", "plot_crispr_screen_results/plot_manifest.tsv")
add_output("Plots", "Volcano plot data", "plot_crispr_screen_results/volcano_plot_data.tsv")
add_output("Plots", "Plot summary", "plot_crispr_screen_results/plot_summary.json")
add_output("Plots", "Significant hits bar plot", "plot_crispr_screen_results/plots/significant_hits_by_contrast.svg")

plot_fields, plot_rows = read_tsv(Path("plot_crispr_screen_results/plot_manifest.tsv"))
for row in plot_rows:
    path = row.get("path", "")
    if not path:
        continue

    plot_type = row.get("plot_type", "plot")
    contrast = row.get("contrast_name", "all")
    label = f"{contrast} {plot_type}".replace("_", " ")

    add_output("Plots: Detail", label, path, required=False)

manifest = []

for item in expected_outputs:
    path = Path(item["path"])
    exists = path.exists()
    size = path.stat().st_size if exists else None

    manifest.append({
        "section": item["section"],
        "label": item["label"],
        "path": item["path"],
        "required": item["required"],
        "exists": "yes" if exists else "no",
        "size_bytes": size if size is not None else "",
        "note": item["note"]
    })

manifest_fields = [
    "section",
    "label",
    "path",
    "required",
    "exists",
    "size_bytes",
    "note"
]

with (OUTDIR / "output_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=manifest_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest)

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

required_missing = [
    item for item in manifest
    if item["required"] == "yes" and item["exists"] == "no"
]

optional_missing = [
    item for item in manifest
    if item["required"] == "no" and item["exists"] == "no"
]

present = [
    item for item in manifest
    if item["exists"] == "yes"
]

fastq_input_summary = read_json(Path("validate_crispr_fastq_inputs/input_summary.json"))
fastq_qc_summary = read_json(Path("inspect_crispr_fastq_reads/fastq_qc_summary.json"))
count_summary = read_json(Path("run_mageck_count/mageck_count_summary.json"))
screen_input_summary = read_json(Path("validate_crispr_screen_inputs/input_summary.json"))
qc_summary = read_json(Path("qc_sgrna_count_matrix/qc_sgrna_count_matrix_summary.json"))
mageck_run_summary = read_json(Path("run_mageck_test/mageck_run_summary.json"))
hit_summary = read_json(Path("summarize_crispr_hits/crispr_hit_summary.json"))
pathway_summary = read_json(Path("gene_set_pathway_enrichment/pathway_enrichment_summary.json"))
plot_summary = read_json(Path("plot_crispr_screen_results/plot_summary.json"))

summary_cards = [
    ("Samples", fastq_input_summary.get("sample_count", screen_input_summary.get("sample_count", ""))),
    ("FASTQ files", fastq_input_summary.get("fastq_file_count", "")),
    ("Inspected reads", fastq_qc_summary.get("total_inspected_reads", "")),
    ("Library matched %", fastq_qc_summary.get("overall_library_matched_percent", "")),
    ("sgRNAs", screen_input_summary.get("sgrna_count", count_summary.get("sgrna_count", ""))),
    ("Genes", screen_input_summary.get("gene_count", "")),
    ("Contrasts", screen_input_summary.get("contrast_count", mageck_run_summary.get("contrast_count", ""))),
    ("MAGeCK version", str(mageck_run_summary.get("mageck_version_stdout", "")).strip()),
    ("Negative hits", hit_summary.get("significant_negative_selection_hits", "")),
    ("Positive hits", hit_summary.get("significant_positive_selection_hits", "")),
    ("Significant pathways", pathway_summary.get("significant_enrichment_rows", "")),
    ("Plots", plot_summary.get("plot_count", ""))
]

sections = []
section_names = []
for item in manifest:
    if item["section"] not in section_names:
        section_names.append(item["section"])

for section in section_names:
    rows = [item for item in manifest if item["section"] == section]
    row_html = []

    for item in rows:
        label = html_escape(item["label"])
        path = html_escape(item["path"])
        required = item["required"]
        exists = item["exists"]
        note = html_escape(item["note"])

        if exists == "yes":
            status = '<span class="ok">present</span>'
            link = f'<a href="../{path}">{label}</a>'
        else:
            if required == "yes":
                status = '<span class="missing">missing required</span>'
            else:
                status = '<span class="optional">missing optional</span>'
            link = label

        note_html = f"<br><small>{note}</small>" if note else ""

        row_html.append(
            "<tr>"
            f"<td>{link}{note_html}</td>"
            f"<td><code>{path}</code></td>"
            f"<td>{required}</td>"
            f"<td>{status}</td>"
            f"<td>{html_escape(item['size_bytes'])}</td>"
            "</tr>"
        )

    sections.append(
        f"""
        <section>
          <h2>{html_escape(section)}</h2>
          <table>
            <thead>
              <tr>
                <th>Output</th>
                <th>Path</th>
                <th>Required</th>
                <th>Status</th>
                <th>Size bytes</th>
              </tr>
            </thead>
            <tbody>
              {''.join(row_html)}
            </tbody>
          </table>
        </section>
        """
    )

card_html = []
for label, value in summary_cards:
    card_html.append(
        f"""
        <div class="card">
          <div class="card-label">{html_escape(label)}</div>
          <div class="card-value">{html_escape(value)}</div>
        </div>
        """
    )

required_missing_html = ""
if required_missing:
    rows = []
    for item in required_missing:
        rows.append(
            "<li>"
            f"{html_escape(item['section'])}: {html_escape(item['label'])} "
            f"<code>{html_escape(item['path'])}</code>"
            "</li>"
        )
    required_missing_html = (
        '<div class="alert"><h2>Missing Required Outputs</h2><ul>'
        + "".join(rows)
        + "</ul></div>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR FASTQ Screen Workflow Outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.4;
      color: #222;
    }}
    h1 {{
      margin-bottom: 0.25rem;
    }}
    .summary {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
      gap: 0.75rem;
      margin: 1.25rem 0 1.75rem 0;
    }}
    .card {{
      border: 1px solid #d0d0d0;
      padding: 0.75rem;
      border-radius: 6px;
      background: #fafafa;
    }}
    .card-label {{
      font-size: 0.85rem;
      color: #555;
    }}
    .card-value {{
      font-size: 1.45rem;
      font-weight: 700;
      margin-top: 0.25rem;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin-top: 0.75rem;
      margin-bottom: 1.75rem;
    }}
    th, td {{
      border: 1px solid #ccc;
      padding: 0.4rem 0.55rem;
      text-align: left;
      vertical-align: top;
    }}
    th {{
      background: #f2f2f2;
    }}
    code {{
      background: #f6f6f6;
      padding: 0.1rem 0.25rem;
      word-break: break-all;
    }}
    .ok {{
      color: #126b2f;
      font-weight: 700;
    }}
    .missing {{
      color: #a40000;
      font-weight: 700;
    }}
    .optional {{
      color: #8a5a00;
      font-weight: 700;
    }}
    .alert {{
      border: 1px solid #d88;
      background: #fff4f4;
      padding: 0.75rem 1rem;
      margin: 1rem 0;
      border-radius: 6px;
    }}
    .quick-links li {{
      margin-bottom: 0.3rem;
    }}
  </style>
</head>
<body>
  <h1>CRISPR FASTQ Screen Workflow Outputs</h1>
  <p>This page links the main outputs produced by the MAGeCK-based CRISPR screen workflow starting from FASTQ reads.</p>

  <div class="summary">
    {''.join(card_html)}
  </div>

  <p>
    Tracked outputs: {len(manifest)}<br>
    Present: {len(present)}<br>
    Missing required: {len(required_missing)}<br>
    Missing optional: {len(optional_missing)}
  </p>

  {required_missing_html}

  <h2>Quick Links</h2>
  <ul class="quick-links">
    <li><a href="../inspect_crispr_fastq_reads/fastq_qc_report.html">FASTQ QC report</a></li>
    <li><a href="../qc_sgrna_count_matrix/qc_report.html">sgRNA count QC report</a></li>
    <li><a href="../summarize_crispr_hits/crispr_hit_summary.html">CRISPR hit summary report</a></li>
    <li><a href="../gene_set_pathway_enrichment/pathway_enrichment_report.html">Pathway enrichment report</a></li>
    <li><a href="../plot_crispr_screen_results/plot_report.html">CRISPR screen plots</a></li>
    <li><a href="output_manifest.tsv">Output manifest TSV</a></li>
    <li><a href="output_manifest.json">Output manifest JSON</a></li>
  </ul>

  {''.join(sections)}
</body>
</html>
"""

(OUTDIR / "index.html").write_text(html, encoding="utf-8")

summary = {
    "tracked_outputs": len(manifest),
    "present_outputs": len(present),
    "missing_required_outputs": len(required_missing),
    "missing_optional_outputs": len(optional_missing),
    "index_html": str(OUTDIR / "index.html"),
    "output_manifest_tsv": str(OUTDIR / "output_manifest.tsv"),
    "output_manifest_json": str(OUTDIR / "output_manifest.json")
}

with (OUTDIR / "final_report_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Final CRISPR FASTQ screen report index written to: {OUTDIR / 'index.html'}")
print(f"Tracked outputs: {len(manifest)}")
print(f"Present: {len(present)}")
print(f"Missing required: {len(required_missing)}")
print(f"Missing optional: {len(optional_missing)}")

if required_missing:
    raise SystemExit(
        "Final report index found missing required outputs. "
        "See final_crispr_screen_report_index/output_manifest.tsv"
    )