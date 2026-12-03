#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("final_structural_vcf_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

INDEX_OUT = OUTDIR / "index.html"
MANIFEST_JSON_OUT = OUTDIR / "output_manifest.json"
MANIFEST_TSV_OUT = OUTDIR / "output_manifest.tsv"
SUMMARY_OUT = OUTDIR / "final_report_summary.tsv"


def add_output(outputs, section, label, path, required=True):
    outputs.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": required
    })


def file_size(path):
    p = Path(path)
    return p.stat().st_size if p.exists() and p.is_file() else None


def read_json(path):
    p = Path(path)
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def esc(value):
    return html.escape(str(value))


expected_outputs = []

add_output(expected_outputs, "Input Validation", "Validation report", "validate_structural_vcf_inputs/validation_report.csv")
add_output(expected_outputs, "Input Validation", "Resolved inputs", "validate_structural_vcf_inputs/resolved_inputs.json")
add_output(expected_outputs, "Input Validation", "Input summary", "validate_structural_vcf_inputs/input_summary.json")
add_output(expected_outputs, "Input Validation", "Resource summary", "validate_structural_vcf_inputs/resource_summary.tsv")
add_output(expected_outputs, "Input Validation", "SV record summary", "validate_structural_vcf_inputs/sv_record_summary.tsv")
add_output(expected_outputs, "Input Validation", "SV sample summary", "validate_structural_vcf_inputs/sv_sample_summary.tsv")
add_output(expected_outputs, "Input Validation", "Breakend pairing summary", "validate_structural_vcf_inputs/breakend_pairing_summary.tsv")
add_output(expected_outputs, "Input Validation", "Genotype support summary", "validate_structural_vcf_inputs/genotype_support_summary.tsv")

add_output(expected_outputs, "Sample Metadata", "Prepared sample metadata", "prepare_sample_metadata/prepared_sample_metadata.tsv")
add_output(expected_outputs, "Sample Metadata", "Sample metadata", "prepare_sample_metadata/sample_metadata.tsv")
add_output(expected_outputs, "Sample Metadata", "Affected samples", "prepare_sample_metadata/affected_sample_metadata.tsv")
add_output(expected_outputs, "Sample Metadata", "Unaffected samples", "prepare_sample_metadata/unaffected_sample_metadata.tsv")
add_output(expected_outputs, "Sample Metadata", "Sample group summary", "prepare_sample_metadata/sample_group_summary.tsv")
add_output(expected_outputs, "Sample Metadata", "Patient summary", "prepare_sample_metadata/patient_summary.tsv")
add_output(expected_outputs, "Sample Metadata", "Metadata issues", "prepare_sample_metadata/metadata_issues.csv")
add_output(expected_outputs, "Sample Metadata", "Metadata summary", "prepare_sample_metadata/metadata_summary.json")

add_output(expected_outputs, "Normalized SVs", "Normalized structural variants VCF", "normalize_and_classify_svs/normalized_structural_variants.vcf")
add_output(expected_outputs, "Normalized SVs", "Normalized structural variants table", "normalize_and_classify_svs/normalized_structural_variants.tsv")
add_output(expected_outputs, "Normalized SVs", "Sample-level SV evidence", "normalize_and_classify_svs/structural_variant_sample_evidence.tsv")
add_output(expected_outputs, "Normalized SVs", "Breakend events", "normalize_and_classify_svs/breakend_events.tsv")
add_output(expected_outputs, "Normalized SVs", "SV class summary", "normalize_and_classify_svs/sv_class_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "SV size summary", "normalize_and_classify_svs/sv_size_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "SV filter summary", "normalize_and_classify_svs/sv_filter_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "SV caller summary", "normalize_and_classify_svs/sv_caller_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "Sample carrier summary", "normalize_and_classify_svs/sample_carrier_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "Normalization summary", "normalize_and_classify_svs/normalization_summary.tsv")
add_output(expected_outputs, "Normalized SVs", "Normalization issues", "normalize_and_classify_svs/normalization_issues.csv")
add_output(expected_outputs, "Normalized SVs", "Normalization report", "normalize_and_classify_svs/report.html")

add_output(expected_outputs, "Annotation Resources", "Resource index", "check_structural_annotation_resources/resource_index.tsv")
add_output(expected_outputs, "Annotation Resources", "Genome FASTA summary", "check_structural_annotation_resources/genome_fasta_summary.tsv")
add_output(expected_outputs, "Annotation Resources", "Gene annotation genes", "check_structural_annotation_resources/gene_annotation_genes.tsv")
add_output(expected_outputs, "Annotation Resources", "Cytobands", "check_structural_annotation_resources/cytobands.tsv")
add_output(expected_outputs, "Annotation Resources", "Repeat regions", "check_structural_annotation_resources/repeat_regions.tsv")
add_output(expected_outputs, "Annotation Resources", "Segmental duplications", "check_structural_annotation_resources/segmental_duplications.tsv")
add_output(expected_outputs, "Annotation Resources", "Known structural variants", "check_structural_annotation_resources/known_structural_variants.tsv")
add_output(expected_outputs, "Annotation Resources", "Disease genes", "check_structural_annotation_resources/disease_genes.tsv")
add_output(expected_outputs, "Annotation Resources", "Gene set memberships", "check_structural_annotation_resources/gene_set_memberships.tsv")
add_output(expected_outputs, "Annotation Resources", "Resource issues", "check_structural_annotation_resources/resource_issues.csv")
add_output(expected_outputs, "Annotation Resources", "Resource report", "check_structural_annotation_resources/report.html")

add_output(expected_outputs, "SV Genomic Context", "Context-annotated SV table", "annotate_sv_genomic_context/annotated_structural_variants.tsv")
add_output(expected_outputs, "SV Genomic Context", "SV gene overlaps", "annotate_sv_genomic_context/sv_gene_overlaps.tsv")
add_output(expected_outputs, "SV Genomic Context", "SV breakpoint context", "annotate_sv_genomic_context/sv_breakpoint_context.tsv")
add_output(expected_outputs, "SV Genomic Context", "SV cytoband overlaps", "annotate_sv_genomic_context/sv_cytoband_overlaps.tsv")
add_output(expected_outputs, "SV Genomic Context", "SV repeat-region overlaps", "annotate_sv_genomic_context/sv_repeat_region_overlaps.tsv")
add_output(expected_outputs, "SV Genomic Context", "SV segmental-duplication overlaps", "annotate_sv_genomic_context/sv_segmental_duplication_overlaps.tsv")
add_output(expected_outputs, "SV Genomic Context", "Gene disruption summary", "annotate_sv_genomic_context/gene_disruption_summary.tsv")
add_output(expected_outputs, "SV Genomic Context", "Context annotation summary", "annotate_sv_genomic_context/sv_genomic_context_summary.tsv")
add_output(expected_outputs, "SV Genomic Context", "Context annotation report", "annotate_sv_genomic_context/report.html")

add_output(expected_outputs, "Known SV and Disease Genes", "Known/disease annotated SV table", "add_known_sv_and_disease_gene_annotations/known_disease_annotated_structural_variants.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Known SV matches", "add_known_sv_and_disease_gene_annotations/known_sv_matches.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Disease gene matches", "add_known_sv_and_disease_gene_annotations/disease_gene_matches.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Clinical class summary", "add_known_sv_and_disease_gene_annotations/clinical_class_summary.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Disease gene category summary", "add_known_sv_and_disease_gene_annotations/disease_gene_category_summary.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Known/disease annotation summary", "add_known_sv_and_disease_gene_annotations/known_disease_annotation_summary.tsv")
add_output(expected_outputs, "Known SV and Disease Genes", "Known/disease report", "add_known_sv_and_disease_gene_annotations/report.html")

add_output(expected_outputs, "Effect Inference", "SV effect inference table", "infer_dosage_and_fusion_effects/sv_effect_inference.tsv")
add_output(expected_outputs, "Effect Inference", "Fusion candidate events", "infer_dosage_and_fusion_effects/fusion_candidate_events.tsv")
add_output(expected_outputs, "Effect Inference", "Dosage candidate events", "infer_dosage_and_fusion_effects/dosage_candidate_events.tsv")
add_output(expected_outputs, "Effect Inference", "Gene effect summary", "infer_dosage_and_fusion_effects/gene_effect_summary.tsv")
add_output(expected_outputs, "Effect Inference", "Effect summary", "infer_dosage_and_fusion_effects/effect_summary.tsv")
add_output(expected_outputs, "Effect Inference", "Effect inference report", "infer_dosage_and_fusion_effects/report.html")

add_output(expected_outputs, "Burden Summary", "Per-sample SV burden", "sv_burden_and_class_summary/per_sample_sv_burden.tsv")
add_output(expected_outputs, "Burden Summary", "Per-sample SV type counts", "sv_burden_and_class_summary/per_sample_svtype_counts.tsv")
add_output(expected_outputs, "Burden Summary", "Per-sample SV class counts", "sv_burden_and_class_summary/per_sample_sv_class_counts.tsv")
add_output(expected_outputs, "Burden Summary", "Per-sample size-class counts", "sv_burden_and_class_summary/per_sample_size_class_counts.tsv")
add_output(expected_outputs, "Burden Summary", "Per-sample effect counts", "sv_burden_and_class_summary/per_sample_effect_counts.tsv")
add_output(expected_outputs, "Burden Summary", "Cohort SV class summary", "sv_burden_and_class_summary/cohort_sv_class_summary.tsv")
add_output(expected_outputs, "Burden Summary", "Cohort effect summary", "sv_burden_and_class_summary/cohort_effect_summary.tsv")
add_output(expected_outputs, "Burden Summary", "Carrier variant summary", "sv_burden_and_class_summary/carrier_variant_summary.tsv")
add_output(expected_outputs, "Burden Summary", "Recurrent structural variants", "sv_burden_and_class_summary/recurrent_structural_variants.tsv")
add_output(expected_outputs, "Burden Summary", "Burden summary", "sv_burden_and_class_summary/burden_summary.tsv")
add_output(expected_outputs, "Burden Summary", "Burden report", "sv_burden_and_class_summary/report.html")

add_output(expected_outputs, "Prioritized Variants", "Prioritized structural variants", "prioritize_structural_variants/prioritized_structural_variants.tsv")
add_output(expected_outputs, "Prioritized Variants", "High-priority structural variants", "prioritize_structural_variants/high_priority_structural_variants.tsv")
add_output(expected_outputs, "Prioritized Variants", "Top candidate structural variants", "prioritize_structural_variants/top_candidate_structural_variants.tsv")
add_output(expected_outputs, "Prioritized Variants", "Candidate gene summary", "prioritize_structural_variants/candidate_gene_summary.tsv")
add_output(expected_outputs, "Prioritized Variants", "Sample priority summary", "prioritize_structural_variants/sample_priority_summary.tsv")
add_output(expected_outputs, "Prioritized Variants", "Priority class summary", "prioritize_structural_variants/priority_class_summary.tsv")
add_output(expected_outputs, "Prioritized Variants", "Prioritization summary", "prioritize_structural_variants/prioritization_summary.tsv")
add_output(expected_outputs, "Prioritized Variants", "Prioritization report", "prioritize_structural_variants/report.html")

add_output(expected_outputs, "SV QC", "Variant quality flags", "structural_variant_qc_summary/variant_quality_flags.tsv")
add_output(expected_outputs, "SV QC", "Sample QC summary", "structural_variant_qc_summary/sample_qc_summary.tsv")
add_output(expected_outputs, "SV QC", "SV type QC summary", "structural_variant_qc_summary/svtype_qc_summary.tsv")
add_output(expected_outputs, "SV QC", "Filter status summary", "structural_variant_qc_summary/filter_status_summary.tsv")
add_output(expected_outputs, "SV QC", "Support distribution summary", "structural_variant_qc_summary/support_distribution_summary.tsv")
add_output(expected_outputs, "SV QC", "Effect-confidence QC summary", "structural_variant_qc_summary/effect_confidence_qc_summary.tsv")
add_output(expected_outputs, "SV QC", "Structural variant QC summary", "structural_variant_qc_summary/structural_variant_qc_summary.tsv")
add_output(expected_outputs, "SV QC", "Structural variant QC issues", "structural_variant_qc_summary/structural_variant_qc_issues.csv")
add_output(expected_outputs, "SV QC", "Structural variant QC report", "structural_variant_qc_summary/report.html")

add_output(expected_outputs, "Gene and Pathway Summary", "Gene variant summary", "gene_and_pathway_summary/gene_variant_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "High-priority gene summary", "gene_and_pathway_summary/high_priority_gene_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Candidate gene pathway summary", "gene_and_pathway_summary/candidate_gene_pathway_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Pathway variant memberships", "gene_and_pathway_summary/pathway_variant_memberships.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Pathway enrichment summary", "gene_and_pathway_summary/pathway_enrichment_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Disease gene pathway summary", "gene_and_pathway_summary/disease_gene_pathway_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Gene and pathway summary", "gene_and_pathway_summary/gene_and_pathway_summary.tsv")
add_output(expected_outputs, "Gene and Pathway Summary", "Gene and pathway report", "gene_and_pathway_summary/report.html")

add_output(expected_outputs, "Plots", "Plot report", "plot_structural_vcf_results/report.html")
add_output(expected_outputs, "Plots", "Plot summary", "plot_structural_vcf_results/plot_summary.tsv")
add_output(expected_outputs, "Plots", "Plot manifest", "plot_structural_vcf_results/plot_manifest.json")

plot_manifest = read_json("plot_structural_vcf_results/plot_manifest.json")
if isinstance(plot_manifest, dict):
    for plot in plot_manifest.get("plots", []):
        plot_path = plot.get("plot", "")
        label = plot.get("label", plot_path)
        if plot_path:
            add_output(
                expected_outputs,
                "Plots",
                label,
                f"plot_structural_vcf_results/{plot_path}",
                required=False
            )
else:
    for plot_path in sorted(Path("plot_structural_vcf_results").glob("*.svg")):
        add_output(
            expected_outputs,
            "Plots",
            plot_path.stem.replace("_", " ").title(),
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
        "size_bytes": file_size(path) if exists else None
    })

with MANIFEST_JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

write_tsv(
    MANIFEST_TSV_OUT,
    manifest,
    ["section", "label", "path", "required", "exists", "size_bytes"]
)

tracked = len(manifest)
present = sum(1 for row in manifest if row["exists"])
missing = tracked - present
missing_required = sum(1 for row in manifest if row["required"] and not row["exists"])
status = "PASS" if missing_required == 0 else "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "tracked_outputs", "value": tracked},
    {"metric": "present_outputs", "value": present},
    {"metric": "missing_outputs", "value": missing},
    {"metric": "missing_required_outputs", "value": missing_required},
]

write_tsv(SUMMARY_OUT, summary_rows, ["metric", "value"])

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
            lis.append(
                f'<li><a href="../{esc(path)}">{esc(label)}</a> '
                f'<code>{esc(path)}</code></li>'
            )
        else:
            required_label = "required" if item["required"] else "optional"
            lis.append(
                f'<li><span style="color:#a00;">Missing {esc(required_label)}:</span> '
                f'{esc(label)} <code>{esc(path)}</code></li>'
            )

    sections_html.append(
        f"<h2>{esc(section)}</h2>\n<ul>\n" + "\n".join(lis) + "\n</ul>"
    )

summary_html = "".join(
    f"<tr><td>{esc(row['metric'])}</td><td>{esc(row['value'])}</td></tr>"
    for row in summary_rows
)

missing_required_html = ""
if missing_required:
    missing_items = [
        item for item in manifest
        if item["required"] and not item["exists"]
    ]
    missing_lis = "".join(
        f"<li>{esc(item['section'])}: {esc(item['label'])} "
        f"<code>{esc(item['path'])}</code></li>"
        for item in missing_items
    )
    missing_required_html = (
        "<h2>Missing Required Outputs</h2>\n"
        "<ul>\n"
        f"{missing_lis}\n"
        "</ul>\n"
    )

html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Structural VCF Annotation Workflow Outputs</title>
</head>
<body>
  <h1>Structural VCF Annotation Workflow Outputs</h1>
  <p>This page links the main outputs produced by the structural VCF annotation workflow.</p>

  <h2>Run Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {summary_html}
    </tbody>
  </table>

  {missing_required_html}

  {''.join(sections_html)}

  <h2>Manifest Files</h2>
  <ul>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
    <li><a href="output_manifest.tsv">output_manifest.tsv</a></li>
    <li><a href="final_report_summary.tsv">final_report_summary.tsv</a></li>
  </ul>
</body>
</html>
"""

INDEX_OUT.write_text(html_text, encoding="utf-8")

print(f"Final structural VCF report index written to: {INDEX_OUT}")
print(f"Tracked outputs: {tracked}")
print(f"Present: {present}")
print(f"Missing: {missing}")
print(f"Missing required: {missing_required}")