#!/usr/bin/env python3
# language: python

import csv
import json
from datetime import datetime
from html import escape
from pathlib import Path


OUTDIR = Path("final_sarscov2_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

MANIFEST_JSON = OUTDIR / "output_manifest.json"
MANIFEST_TSV = OUTDIR / "output_manifest.tsv"
MISSING_TSV = OUTDIR / "missing_outputs.tsv"
SUMMARY_JSON = OUTDIR / "workflow_summary.json"
INDEX_HTML = OUTDIR / "index.html"

outputs = []


def add(section, label, path, required=True):
    outputs.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": required
    })


def add_dynamic(section, base_dir, pattern, label_prefix, required=False):
    base = Path(base_dir)
    if not base.exists():
        return

    for path in sorted(base.glob(pattern)):
        if path.is_file():
            add(section, f"{label_prefix}: {path.name}", path, required=required)


def file_size(path):
    path = Path(path)
    if path.exists() and path.is_file():
        return path.stat().st_size
    return None


def read_json(path):
    path = Path(path)
    if not path.exists():
        return None

    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def read_table(path):
    path = Path(path)
    if not path.exists():
        return []

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                return []
            return [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]
    except Exception:
        return []


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def html_link(path, label):
    path = str(path).replace("\\", "/")
    if Path(path).exists():
        return f'<a href="../{escape(path)}">{escape(label)}</a>'
    return f'<span style="color:#a00000;">Missing: {escape(label)}</span>'


def html_table(rows, fields, max_rows=25):
    if not rows:
        return "<p>No records available.</p>"

    shown = rows[:max_rows]
    head = "".join(f"<th>{escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(f"<td>{escape(str(row.get(field, '')))}</td>" for field in fields)
        body.append(f"<tr>{cells}</tr>")

    note = ""
    if len(rows) > max_rows:
        note = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table>{note}"


add("Input validation", "Validation report", "validate_sarscov2_inputs/validation_report.csv")
add("Input validation", "Resolved inputs", "validate_sarscov2_inputs/resolved_inputs.json")
add("Input validation", "Input summary", "validate_sarscov2_inputs/input_summary.json")
add("Input validation", "Sample summary", "validate_sarscov2_inputs/sample_summary.tsv")
add("Input validation", "FASTQ pair summary", "validate_sarscov2_inputs/fastq_pair_summary.tsv")
add("Input validation", "Reference summary", "validate_sarscov2_inputs/reference_summary.tsv")
add("Input validation", "Mutation resource summary", "validate_sarscov2_inputs/mutation_resource_summary.tsv")

add("Sample metadata", "Prepared sample metadata", "prepare_sample_metadata/sample_metadata.tsv")
add("Sample metadata", "Prepared metadata copy", "prepare_sample_metadata/prepared_sample_metadata.tsv", required=False)
add("Sample metadata", "Location summary", "prepare_sample_metadata/location_summary.tsv", required=False)
add("Sample metadata", "Collection date summary", "prepare_sample_metadata/collection_date_summary.tsv", required=False)
add("Sample metadata", "Sample timeline", "prepare_sample_metadata/sample_timeline.tsv", required=False)
add("Sample metadata", "Metadata issues", "prepare_sample_metadata/metadata_issues.csv", required=False)
add("Sample metadata", "Metadata summary", "prepare_sample_metadata/metadata_summary.json")

add("FASTQ QC", "FASTQ QC report", "inspect_fastq_files/report.html")
add("FASTQ QC", "Per FASTQ QC", "inspect_fastq_files/per_fastq_qc.tsv")
add("FASTQ QC", "Per sample FASTQ QC", "inspect_fastq_files/per_sample_fastq_qc.tsv")
add("FASTQ QC", "Read length distribution", "inspect_fastq_files/read_length_distribution.tsv")
add("FASTQ QC", "Base quality summary", "inspect_fastq_files/base_quality_summary.tsv")
add("FASTQ QC", "Adapter summary", "inspect_fastq_files/adapter_summary.tsv", required=False)
add("FASTQ QC", "FASTQ QC issues", "inspect_fastq_files/fastq_qc_issues.csv", required=False)
add("FASTQ QC", "FASTQ QC summary", "inspect_fastq_files/fastq_qc_summary.json")

add("Read trimming", "Trim reads report", "trim_reads/report.html")
add("Read trimming", "Trimmed read manifest", "trim_reads/trimmed_read_manifest.tsv")
add("Read trimming", "Trimming summary", "trim_reads/trimming_summary.tsv")
add("Read trimming", "Trimming issues", "trim_reads/trimming_issues.csv", required=False)
add("Read trimming", "Trim reads summary", "trim_reads/trim_reads_summary.json")
add_dynamic("Read trimming", "trim_reads/fastp_html", "*.html", "fastp HTML report", required=False)

add("Reference resources", "Reference resource report", "check_sarscov2_reference_resources/report.html")
add("Reference resources", "Reference FASTA summary", "check_sarscov2_reference_resources/reference_fasta_summary.tsv")
add("Reference resources", "Annotation features", "check_sarscov2_reference_resources/annotation_features.tsv")
add("Reference resources", "Gene model summary", "check_sarscov2_reference_resources/gene_model_summary.tsv")
add("Reference resources", "Primer manifest", "check_sarscov2_reference_resources/primer_manifest.tsv")
add("Reference resources", "Primer pool summary", "check_sarscov2_reference_resources/primer_pool_summary.tsv", required=False)
add("Reference resources", "Tracked mutation sites", "check_sarscov2_reference_resources/tracked_mutation_sites.tsv")
add("Reference resources", "Signature mutations", "check_sarscov2_reference_resources/signature_mutations.tsv")
add("Reference resources", "Lineage signature summary", "check_sarscov2_reference_resources/lineage_signature_summary.tsv")
add("Reference resources", "Taxonomy marker summary", "check_sarscov2_reference_resources/taxonomy_marker_summary.tsv")
add("Reference resources", "Resource manifest", "check_sarscov2_reference_resources/resource_manifest.json")
add("Reference resources", "Resource issues", "check_sarscov2_reference_resources/resource_issues.csv", required=False)

add("Reference indexing", "BWA index files", "build_bwa_reference_index/index_files.tsv")
add("Reference indexing", "BWA reference index manifest", "build_bwa_reference_index/bwa_reference_index_manifest.json")

add("Alignment", "Alignment report", "align_reads_to_sarscov2_reference/report.html")
add("Alignment", "Alignment manifest", "align_reads_to_sarscov2_reference/alignment_manifest.tsv")
add("Alignment", "BAM manifest", "align_reads_to_sarscov2_reference/bam_manifest.tsv")
add("Alignment", "Alignment summary", "align_reads_to_sarscov2_reference/alignment_summary.tsv")
add("Alignment", "Alignment issues", "align_reads_to_sarscov2_reference/alignment_issues.csv", required=False)

add("Read filtering", "Read filtering report", "filter_aligned_and_unaligned_reads/report.html")
add("Read filtering", "Filtered alignment manifest", "filter_aligned_and_unaligned_reads/filtered_alignment_manifest.tsv")
add("Read filtering", "Aligned BAM manifest", "filter_aligned_and_unaligned_reads/aligned_bam_manifest.tsv")
add("Read filtering", "Unaligned read manifest", "filter_aligned_and_unaligned_reads/unaligned_read_manifest.tsv")
add("Read filtering", "Filtering summary", "filter_aligned_and_unaligned_reads/filtering_summary.tsv")
add("Read filtering", "Filtering issues", "filter_aligned_and_unaligned_reads/filtering_issues.csv", required=False)

add("Primer trimming", "ARTIC primer trimming report", "trim_artic_primers/report.html")
add("Primer trimming", "Primer-trimmed BAM manifest", "trim_artic_primers/primer_trimmed_bam_manifest.tsv")
add("Primer trimming", "Primer trimming summary", "trim_artic_primers/primer_trimming_summary.tsv")
add("Primer trimming", "Primer trimming issues", "trim_artic_primers/primer_trimming_issues.csv", required=False)
add("Primer trimming", "Primer trimming summary JSON", "trim_artic_primers/trim_artic_primers_summary.json")

add("Unaligned read classification", "Classification report", "classify_unaligned_reads/report.html")
add("Unaligned read classification", "Classification summary", "classify_unaligned_reads/classification_summary.tsv")
add("Unaligned read classification", "Per-sample taxonomy counts", "classify_unaligned_reads/per_sample_taxonomy_counts.tsv")
add("Unaligned read classification", "Marker match details", "classify_unaligned_reads/marker_match_details.tsv", required=False)
add("Unaligned read classification", "Marker index summary", "classify_unaligned_reads/marker_index_summary.tsv")
add("Unaligned read classification", "Classification issues", "classify_unaligned_reads/classification_issues.csv", required=False)
add("Unaligned read classification", "Classification summary JSON", "classify_unaligned_reads/classify_unaligned_reads_summary.json")

add("Taxonomy report", "Taxonomy HTML report", "taxonomy_report/report.html")
add("Taxonomy report", "Sample taxonomy report", "taxonomy_report/sample_taxonomy_report.tsv")
add("Taxonomy report", "Taxonomy summary by taxon", "taxonomy_report/taxonomy_summary_by_taxon.tsv")
add("Taxonomy report", "Sample taxon count matrix", "taxonomy_report/sample_taxon_count_matrix.tsv")
add("Taxonomy report", "Classification overview", "taxonomy_report/classification_overview.tsv")
add("Taxonomy report", "Classification composition plot", "taxonomy_report/classification_composition.svg", required=False)
add("Taxonomy report", "Top taxa barplot", "taxonomy_report/top_taxa_barplot.svg", required=False)
add("Taxonomy report", "Taxonomy report issues", "taxonomy_report/taxonomy_report_issues.csv", required=False)
add("Taxonomy report", "Taxonomy report summary", "taxonomy_report/taxonomy_report_summary.json")
add_dynamic("Taxonomy report", "taxonomy_report/plots", "*.svg", "Taxonomy plot", required=False)

add("Alignment and coverage QC", "Coverage QC report", "alignment_and_coverage_qc/report.html")
add("Alignment and coverage QC", "Sample alignment QC", "alignment_and_coverage_qc/sample_alignment_qc.tsv")
add("Alignment and coverage QC", "Genome coverage summary", "alignment_and_coverage_qc/genome_coverage_summary.tsv")
add("Alignment and coverage QC", "Tracked site coverage", "alignment_and_coverage_qc/tracked_site_coverage.tsv")
add("Alignment and coverage QC", "Gene coverage summary", "alignment_and_coverage_qc/gene_coverage_summary.tsv")
add("Alignment and coverage QC", "Low coverage regions", "alignment_and_coverage_qc/low_coverage_regions.tsv", required=False)
add("Alignment and coverage QC", "Coverage QC manifest", "alignment_and_coverage_qc/coverage_qc_manifest.tsv")
add("Alignment and coverage QC", "Coverage QC issues", "alignment_and_coverage_qc/alignment_and_coverage_qc_issues.csv", required=False)
add("Alignment and coverage QC", "Coverage QC summary", "alignment_and_coverage_qc/alignment_and_coverage_qc_summary.json")
add_dynamic("Alignment and coverage QC", "alignment_and_coverage_qc/plots", "*.svg", "Coverage QC plot", required=False)

add("Sample QC report", "Sample QC HTML report", "sample_qc_report/report.html")
add("Sample QC report", "Sample QC metrics", "sample_qc_report/sample_qc_metrics.tsv")
add("Sample QC report", "Sample QC status", "sample_qc_report/sample_qc_status.tsv")
add("Sample QC report", "Sample QC issues", "sample_qc_report/sample_qc_issues.csv", required=False)
add("Sample QC report", "Sample QC summary", "sample_qc_report/sample_qc_report_summary.json")
add_dynamic("Sample QC report", "sample_qc_report/plots", "*.svg", "Sample QC plot", required=False)

add("Variant calling", "Variant calling report", "call_sarscov2_variants/report.html")
add("Variant calling", "Per-sample variant calls", "call_sarscov2_variants/per_sample_variant_calls.tsv")
add("Variant calling", "All allele observations", "call_sarscov2_variants/all_allele_observations.tsv")
add("Variant calling", "Tracked mutation calls", "call_sarscov2_variants/tracked_mutation_calls.tsv")
add("Variant calling", "Variant call summary", "call_sarscov2_variants/variant_call_summary.tsv")
add("Variant calling", "Variant call manifest", "call_sarscov2_variants/variant_call_manifest.tsv")
add("Variant calling", "Variant calling issues", "call_sarscov2_variants/variant_calling_issues.csv", required=False)
add("Variant calling", "Variant calling summary JSON", "call_sarscov2_variants/call_sarscov2_variants_summary.json")

add("Mutation annotation", "Mutation annotation report", "annotate_and_parse_mutations/report.html")
add("Mutation annotation", "Annotated mutations", "annotate_and_parse_mutations/annotated_mutations.tsv")
add("Mutation annotation", "Annotated allele observations", "annotate_and_parse_mutations/annotated_allele_observations.tsv")
add("Mutation annotation", "Annotated tracked mutations", "annotate_and_parse_mutations/annotated_tracked_mutations.tsv")
add("Mutation annotation", "Signature mutation observations", "annotate_and_parse_mutations/signature_mutation_observations.tsv")
add("Mutation annotation", "Mutation alt-fraction matrix", "annotate_and_parse_mutations/mutation_alt_fraction_matrix.tsv")
add("Mutation annotation", "Mutation summary by sample", "annotate_and_parse_mutations/mutation_summary_by_sample.tsv")
add("Mutation annotation", "Mutation summary by gene", "annotate_and_parse_mutations/mutation_summary_by_gene.tsv")
add("Mutation annotation", "Mutation annotation issues", "annotate_and_parse_mutations/mutation_annotation_issues.csv", required=False)
add("Mutation annotation", "Mutation annotation summary", "annotate_and_parse_mutations/annotate_and_parse_mutations_summary.json")

add("Lineage support", "Lineage support report", "signature_mutation_and_lineage_summary/report.html")
add("Lineage support", "Lineage evidence by sample", "signature_mutation_and_lineage_summary/lineage_evidence_by_sample.tsv")
add("Lineage support", "Top lineage by sample", "signature_mutation_and_lineage_summary/top_lineage_by_sample.tsv")
add("Lineage support", "Signature mutation alt-fraction matrix", "signature_mutation_and_lineage_summary/signature_mutation_alt_fraction_matrix.tsv")
add("Lineage support", "Signature mutation observation summary", "signature_mutation_and_lineage_summary/signature_mutation_observation_summary.tsv")
add("Lineage support", "Lineage summary by location/date", "signature_mutation_and_lineage_summary/lineage_summary_by_location_date.tsv")
add("Lineage support", "Lineage summary manifest", "signature_mutation_and_lineage_summary/lineage_summary_manifest.tsv")
add("Lineage support", "Lineage summary issues", "signature_mutation_and_lineage_summary/lineage_summary_issues.csv", required=False)
add("Lineage support", "Lineage summary JSON", "signature_mutation_and_lineage_summary/signature_mutation_and_lineage_summary.json")
add_dynamic("Lineage support", "signature_mutation_and_lineage_summary/plots", "*.svg", "Lineage plot", required=False)

add("Variant and mutation report", "Variant and mutation HTML report", "variant_and_mutation_report/report.html")
add("Variant and mutation report", "Variant report by sample", "variant_and_mutation_report/variant_report_by_sample.tsv")
add("Variant and mutation report", "Mutation report by gene", "variant_and_mutation_report/mutation_report_by_gene.tsv")
add("Variant and mutation report", "Passing mutations ranked", "variant_and_mutation_report/passing_mutations_ranked.tsv")
add("Variant and mutation report", "Tracked mutation report", "variant_and_mutation_report/tracked_mutation_report.tsv")
add("Variant and mutation report", "Signature mutation report", "variant_and_mutation_report/signature_mutation_report.tsv")
add("Variant and mutation report", "Mutation type summary", "variant_and_mutation_report/mutation_type_summary.tsv")
add("Variant and mutation report", "Variant report issues", "variant_and_mutation_report/variant_and_mutation_report_issues.csv", required=False)
add("Variant and mutation report", "Variant report summary", "variant_and_mutation_report/variant_and_mutation_report_summary.json")
add_dynamic("Variant and mutation report", "variant_and_mutation_report/plots", "*.svg", "Variant report plot", required=False)

add("Surveillance overview", "Surveillance overview HTML report", "sarscov2_surveillance_overview/report.html")
add("Surveillance overview", "Surveillance overview by sample", "sarscov2_surveillance_overview/surveillance_overview_by_sample.tsv")
add("Surveillance overview", "Location/date surveillance summary", "sarscov2_surveillance_overview/location_date_surveillance_summary.tsv")
add("Surveillance overview", "Lineage support overview", "sarscov2_surveillance_overview/lineage_support_overview.tsv")
add("Surveillance overview", "Mutation watchlist overview", "sarscov2_surveillance_overview/mutation_watchlist_overview.tsv")
add("Surveillance overview", "Integrated QC overview", "sarscov2_surveillance_overview/qc_integrated_overview.tsv")
add("Surveillance overview", "Surveillance overview issues", "sarscov2_surveillance_overview/surveillance_overview_issues.csv", required=False)
add("Surveillance overview", "Surveillance overview summary", "sarscov2_surveillance_overview/sarscov2_surveillance_overview_summary.json")
add_dynamic("Surveillance overview", "sarscov2_surveillance_overview/plots", "*.svg", "Surveillance overview plot", required=False)

deduped = []
seen = set()
for item in outputs:
    key = item["path"]
    if key in seen:
        continue
    seen.add(key)
    deduped.append(item)

manifest = []
for item in deduped:
    path = Path(item["path"])
    exists = path.exists()
    manifest.append({
        "section": item["section"],
        "label": item["label"],
        "path": item["path"],
        "required": "yes" if item["required"] else "no",
        "exists": exists,
        "size_bytes": file_size(path)
    })

missing = [item for item in manifest if not item["exists"]]
missing_required = [item for item in missing if item["required"] == "yes"]
present = [item for item in manifest if item["exists"]]

with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

write_tsv(
    MANIFEST_TSV,
    [
        {
            **item,
            "exists": "yes" if item["exists"] else "no",
            "size_bytes": "" if item["size_bytes"] is None else item["size_bytes"]
        }
        for item in manifest
    ],
    ["section", "label", "path", "required", "exists", "size_bytes"]
)

write_tsv(
    MISSING_TSV,
    [
        {
            **item,
            "exists": "no",
            "size_bytes": ""
        }
        for item in missing
    ],
    ["section", "label", "path", "required", "exists", "size_bytes"]
)

summary_files = [
    ("Input validation", "validate_sarscov2_inputs/input_summary.json"),
    ("FASTQ QC", "inspect_fastq_files/fastq_qc_summary.json"),
    ("Trim reads", "trim_reads/trim_reads_summary.json"),
    ("Reference resources", "check_sarscov2_reference_resources/resource_manifest.json"),
    ("Reference indexing", "build_bwa_reference_index/bwa_reference_index_manifest.json"),
    ("Primer trimming", "trim_artic_primers/trim_artic_primers_summary.json"),
    ("Sample QC", "sample_qc_report/sample_qc_report_summary.json"),
    ("Variant calling", "call_sarscov2_variants/call_sarscov2_variants_summary.json"),
    ("Mutation annotation", "annotate_and_parse_mutations/annotate_and_parse_mutations_summary.json"),
    ("Lineage support", "signature_mutation_and_lineage_summary/signature_mutation_and_lineage_summary.json"),
    ("Variant report", "variant_and_mutation_report/variant_and_mutation_report_summary.json"),
    ("Taxonomy report", "taxonomy_report/taxonomy_report_summary.json"),
    ("Surveillance overview", "sarscov2_surveillance_overview/sarscov2_surveillance_overview_summary.json"),
]

summary_records = []
for label, path in summary_files:
    data = read_json(path)
    status = ""
    if isinstance(data, dict):
        status = str(data.get("status", ""))

    summary_records.append({
        "section": label,
        "summary_file": path,
        "exists": Path(path).exists(),
        "status": status
    })

workflow_status = "PASS"
if missing_required:
    workflow_status = "FAIL"
elif missing:
    workflow_status = "WARNING"

workflow_summary = {
    "status": workflow_status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "tracked_outputs": len(manifest),
    "present_outputs": len(present),
    "missing_outputs": len(missing),
    "missing_required_outputs": len(missing_required),
    "summary_files": summary_records,
    "outputs": {
        "index_html": str(INDEX_HTML),
        "output_manifest_json": str(MANIFEST_JSON),
        "output_manifest_tsv": str(MANIFEST_TSV),
        "missing_outputs_tsv": str(MISSING_TSV)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(workflow_summary, fh, indent=2)

sections = []
for section in sorted(set(item["section"] for item in manifest)):
    rows = [item for item in manifest if item["section"] == section]
    lis = []

    for item in rows:
        label = item["label"]
        path = item["path"]
        required = "required" if item["required"] == "yes" else "optional"

        if item["exists"]:
            size = item["size_bytes"]
            size_text = "" if size is None else f" <span class=\"muted\">{size} bytes</span>"
            lis.append(
                f'<li><a href="../{escape(path)}">{escape(label)}</a> '
                f'<code>{escape(path)}</code> <span class="tag">{required}</span>{size_text}</li>'
            )
        else:
            lis.append(
                f'<li><span class="missing">Missing:</span> {escape(label)} '
                f'<code>{escape(path)}</code> <span class="tag">{required}</span></li>'
            )

    sections.append(f"<h2>{escape(section)}</h2>\n<ul>\n" + "\n".join(lis) + "\n</ul>")

summary_rows_html = []
for row in summary_records:
    if row["exists"]:
        summary_rows_html.append(
            "<tr>"
            f"<td>{escape(row['section'])}</td>"
            f"<td><a href=\"../{escape(row['summary_file'])}\">{escape(row['summary_file'])}</a></td>"
            f"<td>{escape(row['status'])}</td>"
            "</tr>"
        )
    else:
        summary_rows_html.append(
            "<tr>"
            f"<td>{escape(row['section'])}</td>"
            f"<td><span class=\"missing\">Missing</span>: <code>{escape(row['summary_file'])}</code></td>"
            "<td></td>"
            "</tr>"
        )

missing_rows = [
    {
        "section": item["section"],
        "label": item["label"],
        "path": item["path"],
        "required": item["required"]
    }
    for item in missing
]

overview_preview = read_table("sarscov2_surveillance_overview/surveillance_overview_by_sample.tsv")
overview_fields = [
    "sample",
    "date",
    "location_name",
    "qc_status",
    "mean_depth",
    "genome_breadth_10x_percent",
    "passing_mutations",
    "tracked_mutations",
    "signature_mutations",
    "top_lineage",
    "top_lineage_support",
    "top_lineage_signature_fraction",
    "top_unaligned_taxon",
    "notes"
]
overview_fields = [field for field in overview_fields if any(field in row for row in overview_preview)]

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 Wastewater Surveillance Workflow Outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 32px;
      color: #222;
      line-height: 1.45;
    }}
    h1, h2, h3 {{
      color: #111;
    }}
    table {{
      border-collapse: collapse;
      margin: 14px 0 28px 0;
      font-size: 13px;
      max-width: 100%;
    }}
    th, td {{
      border: 1px solid #cfcfcf;
      padding: 6px 8px;
      vertical-align: top;
    }}
    th {{
      background: #f2f2f2;
    }}
    code {{
      background: #f6f6f6;
      padding: 1px 4px;
    }}
    .status {{
      font-weight: bold;
    }}
    .missing {{
      color: #a00000;
      font-weight: bold;
    }}
    .muted {{
      color: #666;
      font-size: 12px;
    }}
    .tag {{
      color: #555;
      border: 1px solid #ccc;
      border-radius: 4px;
      padding: 1px 4px;
      font-size: 11px;
      margin-left: 4px;
    }}
    .quicklinks li {{
      margin-bottom: 5px;
    }}
  </style>
</head>
<body>
  <h1>SARS-CoV-2 Wastewater Surveillance Workflow Outputs</h1>

  <p>
    This final index links the main outputs produced by the SARS-CoV-2 wastewater
    surveillance workflow, including input validation, FASTQ QC, read trimming,
    alignment, coverage QC, unaligned-read taxonomy, mutation annotation, lineage
    support, and the integrated surveillance overview.
  </p>

  <h2>Workflow Status</h2>
  <ul>
    <li>Status: <span class="status">{escape(workflow_status)}</span></li>
    <li>Tracked outputs: <code>{len(manifest)}</code></li>
    <li>Present outputs: <code>{len(present)}</code></li>
    <li>Missing outputs: <code>{len(missing)}</code></li>
    <li>Missing required outputs: <code>{len(missing_required)}</code></li>
  </ul>

  <h2>Primary Reports</h2>
  <ul class="quicklinks">
    <li>{html_link("sarscov2_surveillance_overview/report.html", "SARS-CoV-2 surveillance overview")}</li>
    <li>{html_link("sample_qc_report/report.html", "Sample QC report")}</li>
    <li>{html_link("alignment_and_coverage_qc/report.html", "Alignment and coverage QC")}</li>
    <li>{html_link("variant_and_mutation_report/report.html", "Variant and mutation report")}</li>
    <li>{html_link("signature_mutation_and_lineage_summary/report.html", "Signature mutation and lineage summary")}</li>
    <li>{html_link("taxonomy_report/report.html", "Taxonomy report")}</li>
    <li>{html_link("inspect_fastq_files/report.html", "FASTQ QC report")}</li>
  </ul>

  <h2>Final Manifests</h2>
  <ul>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
    <li><a href="output_manifest.tsv">output_manifest.tsv</a></li>
    <li><a href="missing_outputs.tsv">missing_outputs.tsv</a></li>
    <li><a href="workflow_summary.json">workflow_summary.json</a></li>
  </ul>

  <h2>Node Summaries</h2>
  <table>
    <thead>
      <tr><th>Node</th><th>Summary File</th><th>Status</th></tr>
    </thead>
    <tbody>
      {''.join(summary_rows_html)}
    </tbody>
  </table>

  <h2>Surveillance Overview Preview</h2>
  {html_table(overview_preview, overview_fields, max_rows=20)}

  <h2>Missing Outputs</h2>
  {html_table(missing_rows, ["section", "label", "path", "required"], max_rows=50)}

  {''.join(sections)}

  <p>
    Lineage evidence in this workflow is based on signature-mutation support in
    wastewater data and should be interpreted as surveillance evidence, not as an
    isolate-level lineage assignment.
  </p>
</body>
</html>
"""

INDEX_HTML.write_text(html, encoding="utf-8")

print(f"Final SARS-CoV-2 report index written to: {INDEX_HTML}")
print(f"Tracked outputs: {len(manifest)}")
print(f"Present: {len(present)}")
print(f"Missing: {len(missing)}")
print(f"Missing required: {len(missing_required)}")
print(f"Status: {workflow_status}")