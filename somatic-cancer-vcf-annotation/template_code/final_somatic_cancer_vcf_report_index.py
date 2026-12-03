#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path

OUTDIR = Path("final_somatic_cancer_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

MANIFEST_JSON = OUTDIR / "output_manifest.json"
MANIFEST_TSV = OUTDIR / "output_manifest.tsv"
SUMMARY_TSV = OUTDIR / "final_report_summary.tsv"
INDEX_HTML = OUTDIR / "index.html"

expected_outputs = []


def add(section, label, path, required=True):
    expected_outputs.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": required,
    })


# Input and validation
add("Input validation", "Validation report", "validate_somatic_vcf_inputs/validation_report.csv")
add("Input validation", "Input summary", "validate_somatic_vcf_inputs/input_summary.json")
add("Input validation", "Resolved inputs", "validate_somatic_vcf_inputs/resolved_inputs.json", required=False)
add("Input validation", "VCF record summary", "validate_somatic_vcf_inputs/vcf_record_summary.tsv")
add("Input validation", "VCF sample summary", "validate_somatic_vcf_inputs/vcf_sample_summary.tsv")
add("Input validation", "Sample pairing summary", "validate_somatic_vcf_inputs/sample_pairing.tsv")
add("Input validation", "Resource summary", "validate_somatic_vcf_inputs/resource_summary.tsv")

# Metadata
add("Tumor metadata", "Prepared sample metadata", "prepare_tumor_sample_metadata/prepared_sample_metadata.tsv")
add("Tumor metadata", "Tumor sample metadata", "prepare_tumor_sample_metadata/tumor_sample_metadata.tsv")
add("Tumor metadata", "Normal sample metadata", "prepare_tumor_sample_metadata/normal_sample_metadata.tsv")
add("Tumor metadata", "Tumor-normal pairs", "prepare_tumor_sample_metadata/tumor_normal_pairs.tsv")
add("Tumor metadata", "Case summary", "prepare_tumor_sample_metadata/case_summary.tsv")
add("Tumor metadata", "Design summary", "prepare_tumor_sample_metadata/design_summary.tsv")
add("Tumor metadata", "Metadata issues", "prepare_tumor_sample_metadata/metadata_issues.csv", required=False)
add("Tumor metadata", "Metadata summary", "prepare_tumor_sample_metadata/metadata_summary.json")

# Normalized variants
add("Normalized variants", "Normalized split VCF", "normalize_and_split_variants/normalized_split_variants.vcf")
add("Normalized variants", "Normalized variant table", "normalize_and_split_variants/normalized_variants.tsv")
add("Normalized variants", "Genotype calls", "normalize_and_split_variants/genotype_calls.tsv")
add("Normalized variants", "Sample variant evidence", "normalize_and_split_variants/sample_variant_evidence.tsv")
add("Normalized variants", "Split mapping", "normalize_and_split_variants/split_mapping.tsv")
add("Normalized variants", "Normalization summary", "normalize_and_split_variants/normalization_summary.tsv")
add("Normalized variants", "Normalization issues", "normalize_and_split_variants/normalization_issues.csv", required=False)
add("Normalized variants", "Normalization report", "normalize_and_split_variants/report.html")

# Resources
add("Annotation resources", "Resource index", "check_somatic_annotation_resources/resource_index.tsv")
add("Annotation resources", "Annotated genes", "check_somatic_annotation_resources/gene_annotation_genes.tsv")
add("Annotation resources", "Population frequencies", "check_somatic_annotation_resources/population_frequencies.tsv")
add("Annotation resources", "Cancer genes", "check_somatic_annotation_resources/cancer_genes.tsv")
add("Annotation resources", "Cancer variant annotations", "check_somatic_annotation_resources/cancer_variant_annotations.tsv")
add("Annotation resources", "Target regions", "check_somatic_annotation_resources/target_regions.tsv", required=False)
add("Annotation resources", "Gene set memberships", "check_somatic_annotation_resources/gene_set_memberships.tsv", required=False)
add("Annotation resources", "Resource issues", "check_somatic_annotation_resources/resource_issues.csv", required=False)
add("Annotation resources", "Resource report", "check_somatic_annotation_resources/report.html")

# Consequences
add("Variant consequences", "Annotated variant consequences", "annotate_variant_consequences/annotated_variant_consequences.tsv")
add("Variant consequences", "Variant feature overlaps", "annotate_variant_consequences/variant_feature_overlaps.tsv")
add("Variant consequences", "Target region overlaps", "annotate_variant_consequences/variant_target_region_overlaps.tsv", required=False)
add("Variant consequences", "Consequence summary", "annotate_variant_consequences/consequence_summary.tsv")
add("Variant consequences", "Impact summary", "annotate_variant_consequences/impact_summary.tsv")
add("Variant consequences", "Gene consequence summary", "annotate_variant_consequences/gene_consequence_summary.tsv")
add("Variant consequences", "Consequence report", "annotate_variant_consequences/report.html")

# Population and cancer annotations
add("Population and cancer annotation", "Population/cancer annotated variants", "add_population_and_cancer_annotations/population_cancer_annotated_variants.tsv")
add("Population and cancer annotation", "Population frequency matches", "add_population_and_cancer_annotations/population_frequency_matches.tsv")
add("Population and cancer annotation", "Cancer gene matches", "add_population_and_cancer_annotations/cancer_gene_matches.tsv")
add("Population and cancer annotation", "Cancer variant matches", "add_population_and_cancer_annotations/cancer_variant_matches.tsv")
add("Population and cancer annotation", "Rarity summary", "add_population_and_cancer_annotations/rarity_summary.tsv")
add("Population and cancer annotation", "Known driver candidate summary", "add_population_and_cancer_annotations/known_driver_candidate_summary.tsv")
add("Population and cancer annotation", "Population/cancer annotation summary", "add_population_and_cancer_annotations/population_cancer_annotation_summary.tsv")
add("Population and cancer annotation", "Population/cancer report", "add_population_and_cancer_annotations/report.html")

# Tumor evidence
add("Tumor evidence", "Tumor variant evidence", "annotate_tumor_evidence/tumor_variant_evidence.tsv")
add("Tumor evidence", "High-confidence somatic variants", "annotate_tumor_evidence/high_confidence_somatic_variants.tsv")
add("Tumor evidence", "Normal sample evidence", "annotate_tumor_evidence/normal_sample_evidence.tsv")
add("Tumor evidence", "Evidence summary by sample", "annotate_tumor_evidence/tumor_evidence_summary_by_sample.tsv")
add("Tumor evidence", "Evidence summary by variant", "annotate_tumor_evidence/tumor_evidence_summary_by_variant.tsv")
add("Tumor evidence", "Somatic evidence level summary", "annotate_tumor_evidence/somatic_evidence_level_summary.tsv")
add("Tumor evidence", "High-confidence by tumor type", "annotate_tumor_evidence/high_confidence_by_tumor_type.tsv")
add("Tumor evidence", "Tumor evidence summary", "annotate_tumor_evidence/tumor_evidence_summary.tsv")
add("Tumor evidence", "Tumor evidence issues", "annotate_tumor_evidence/tumor_evidence_issues.csv", required=False)
add("Tumor evidence", "Tumor evidence report", "annotate_tumor_evidence/report.html")

# Mutation burden and spectrum
add("Mutation burden and spectrum", "Tumor mutation burden", "mutation_burden_and_spectrum_summary/tumor_mutation_burden.tsv")
add("Mutation burden and spectrum", "Mutation spectrum by sample", "mutation_burden_and_spectrum_summary/mutation_spectrum_by_sample.tsv")
add("Mutation burden and spectrum", "Substitution class summary", "mutation_burden_and_spectrum_summary/substitution_class_summary.tsv")
add("Mutation burden and spectrum", "Trinucleotide context summary", "mutation_burden_and_spectrum_summary/trinucleotide_context_summary.tsv", required=False)
add("Mutation burden and spectrum", "Variant type by sample", "mutation_burden_and_spectrum_summary/variant_type_by_sample.tsv")
add("Mutation burden and spectrum", "Ti/Tv summary", "mutation_burden_and_spectrum_summary/titv_summary.tsv")
add("Mutation burden and spectrum", "Target territory summary", "mutation_burden_and_spectrum_summary/target_territory_summary.tsv", required=False)
add("Mutation burden and spectrum", "Burden/spectrum summary", "mutation_burden_and_spectrum_summary/mutation_burden_spectrum_summary.tsv")
add("Mutation burden and spectrum", "Burden/spectrum report", "mutation_burden_and_spectrum_summary/report.html")

# Prioritization
add("Variant prioritization", "Prioritized somatic variants", "prioritize_somatic_cancer_variants/prioritized_somatic_variants.tsv")
add("Variant prioritization", "Top candidate variants", "prioritize_somatic_cancer_variants/top_somatic_candidate_variants.tsv")
add("Variant prioritization", "Actionable somatic variants", "prioritize_somatic_cancer_variants/actionable_somatic_variants.tsv")
add("Variant prioritization", "Priority tier summary", "prioritize_somatic_cancer_variants/priority_tier_summary.tsv")
add("Variant prioritization", "Priority summary by sample", "prioritize_somatic_cancer_variants/priority_summary_by_sample.tsv")
add("Variant prioritization", "Priority summary by gene", "prioritize_somatic_cancer_variants/priority_summary_by_gene.tsv")
add("Variant prioritization", "Prioritization summary", "prioritize_somatic_cancer_variants/somatic_variant_prioritization_summary.tsv")
add("Variant prioritization", "Prioritization report", "prioritize_somatic_cancer_variants/report.html")

# Gene and pathway summary
add("Cancer gene and pathway summary", "Cancer gene variant summary", "cancer_gene_and_pathway_summary/cancer_gene_variant_summary.tsv")
add("Cancer gene and pathway summary", "Candidate cancer genes", "cancer_gene_and_pathway_summary/candidate_cancer_genes.tsv")
add("Cancer gene and pathway summary", "Recurrently affected genes", "cancer_gene_and_pathway_summary/recurrently_affected_genes.tsv")
add("Cancer gene and pathway summary", "Actionable cancer genes", "cancer_gene_and_pathway_summary/actionable_cancer_genes.tsv")
add("Cancer gene and pathway summary", "Pathway enrichment", "cancer_gene_and_pathway_summary/pathway_enrichment.tsv")
add("Cancer gene and pathway summary", "Pathway candidate gene links", "cancer_gene_and_pathway_summary/pathway_candidate_gene_links.tsv")
add("Cancer gene and pathway summary", "Cancer gene/pathway summary", "cancer_gene_and_pathway_summary/cancer_gene_pathway_summary.tsv")
add("Cancer gene and pathway summary", "Cancer gene/pathway report", "cancer_gene_and_pathway_summary/report.html")

# QC
add("Somatic variant QC", "QC overview", "somatic_variant_qc_summary/somatic_variant_qc_overview.tsv")
add("Somatic variant QC", "Variant filter summary", "somatic_variant_qc_summary/variant_filter_summary.tsv")
add("Somatic variant QC", "Variant type summary", "somatic_variant_qc_summary/variant_type_summary.tsv")
add("Somatic variant QC", "Consequence/impact summary", "somatic_variant_qc_summary/consequence_impact_summary.tsv")
add("Somatic variant QC", "Sample variant QC summary", "somatic_variant_qc_summary/sample_variant_qc_summary.tsv")
add("Somatic variant QC", "Tumor AF/depth summary", "somatic_variant_qc_summary/tumor_af_depth_summary.tsv")
add("Somatic variant QC", "Population/artifact summary", "somatic_variant_qc_summary/population_artifact_summary.tsv")
add("Somatic variant QC", "High-confidence summary", "somatic_variant_qc_summary/high_confidence_summary.tsv")
add("Somatic variant QC", "QC report", "somatic_variant_qc_summary/report.html")

# Plots
add("Plots", "Plot report", "plot_somatic_vcf_results/report.html")
add("Plots", "Plot manifest", "plot_somatic_vcf_results/plot_manifest.json")
add("Plots", "Plot summary", "plot_somatic_vcf_results/plot_summary.tsv")
add("Plots", "Mutation burden plot", "plot_somatic_vcf_results/mutation_burden_by_sample.svg")
add("Plots", "Priority tier plot", "plot_somatic_vcf_results/priority_tier_distribution.svg")
add("Plots", "Top candidate cancer genes plot", "plot_somatic_vcf_results/top_candidate_cancer_genes.svg")
add("Plots", "Pathway enrichment plot", "plot_somatic_vcf_results/pathway_enrichment.svg", required=False)
add("Plots", "Substitution spectrum plot", "plot_somatic_vcf_results/substitution_spectrum.svg")
add("Plots", "Variant type distribution plot", "plot_somatic_vcf_results/variant_type_distribution.svg")
add("Plots", "VCF filter distribution plot", "plot_somatic_vcf_results/vcf_filter_distribution.svg")
add("Plots", "Tumor AF versus depth plot", "plot_somatic_vcf_results/tumor_af_vs_depth.svg")


def file_info(item):
    path = Path(item["path"])
    exists = path.exists()
    return {
        **item,
        "exists": exists,
        "size_bytes": path.stat().st_size if exists else "",
    }


def read_metric_tsv(path, source):
    rows = []
    path = Path(path)

    if not path.exists():
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return rows

        for row in reader:
            metric = (row.get("metric") or row.get("name") or "").strip()
            value = (row.get("value") or row.get("count") or "").strip()

            if metric:
                rows.append({
                    "source": source,
                    "metric": metric,
                    "value": value,
                })

    return rows


manifest = [file_info(item) for item in expected_outputs]

required_missing = [
    item for item in manifest
    if item["required"] and not item["exists"]
]

optional_missing = [
    item for item in manifest
    if not item["required"] and not item["exists"]
]

status = "PASS"
if required_missing:
    status = "FAIL"
elif optional_missing:
    status = "WARNING"

with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

with MANIFEST_TSV.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = ["section", "label", "path", "required", "exists", "size_bytes"]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "tracked_outputs", "value": len(manifest)},
    {"metric": "present_outputs", "value": sum(1 for item in manifest if item["exists"])},
    {"metric": "missing_required_outputs", "value": len(required_missing)},
    {"metric": "missing_optional_outputs", "value": len(optional_missing)},
]

metric_sources = [
    ("normalize_and_split_variants/normalization_summary.tsv", "Normalize and Split Variants"),
    ("annotate_tumor_evidence/tumor_evidence_summary.tsv", "Annotate Tumor Evidence"),
    ("mutation_burden_and_spectrum_summary/mutation_burden_spectrum_summary.tsv", "Mutation Burden and Spectrum Summary"),
    ("prioritize_somatic_cancer_variants/somatic_variant_prioritization_summary.tsv", "Prioritize Somatic Cancer Variants"),
    ("cancer_gene_and_pathway_summary/cancer_gene_pathway_summary.tsv", "Cancer Gene and Pathway Summary"),
    ("somatic_variant_qc_summary/somatic_variant_qc_overview.tsv", "Somatic Variant QC Summary"),
    ("plot_somatic_vcf_results/plot_summary.tsv", "Plot Somatic VCF Results"),
]

extra_summary = []
for path, source in metric_sources:
    extra_summary.extend(read_metric_tsv(path, source))

with SUMMARY_TSV.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["source", "metric", "value"], delimiter="\t")
    writer.writeheader()

    for row in summary_rows:
        writer.writerow({
            "source": "Final Somatic Cancer Report Index",
            "metric": row["metric"],
            "value": row["value"],
        })

    for row in extra_summary:
        writer.writerow(row)

quick_links = [
    ("Top somatic candidate variants", "prioritize_somatic_cancer_variants/top_somatic_candidate_variants.tsv"),
    ("Actionable somatic variants", "prioritize_somatic_cancer_variants/actionable_somatic_variants.tsv"),
    ("Candidate cancer genes", "cancer_gene_and_pathway_summary/candidate_cancer_genes.tsv"),
    ("Pathway enrichment", "cancer_gene_and_pathway_summary/pathway_enrichment.tsv"),
    ("Tumor mutation burden", "mutation_burden_and_spectrum_summary/tumor_mutation_burden.tsv"),
    ("Somatic variant QC report", "somatic_variant_qc_summary/report.html"),
    ("Plot report", "plot_somatic_vcf_results/report.html"),
]

quick_link_html = []
for label, path in quick_links:
    if Path(path).exists():
        quick_link_html.append(f'<li><a href="../{html.escape(path)}">{html.escape(label)}</a> <code>{html.escape(path)}</code></li>')
    else:
        quick_link_html.append(f'<li><span style="color:#a00;">Missing:</span> {html.escape(label)} <code>{html.escape(path)}</code></li>')

section_html = []
sections = sorted({item["section"] for item in manifest})

for section in sections:
    items = [item for item in manifest if item["section"] == section]
    rows = []

    for item in items:
        label = html.escape(item["label"])
        path = html.escape(item["path"])
        required = "required" if item["required"] else "optional"

        if item["exists"]:
            rows.append(
                "<tr>"
                f"<td>{label}</td>"
                f'<td><a href="../{path}"><code>{path}</code></a></td>'
                f"<td>{required}</td>"
                f"<td>present</td>"
                f"<td>{html.escape(str(item['size_bytes']))}</td>"
                "</tr>"
            )
        else:
            rows.append(
                "<tr>"
                f"<td>{label}</td>"
                f"<td><code>{path}</code></td>"
                f"<td>{required}</td>"
                '<td style="color:#a00;">missing</td>'
                "<td></td>"
                "</tr>"
            )

    section_html.append(
        f"<h2>{html.escape(section)}</h2>\n"
        '<table border="1" cellspacing="0" cellpadding="4">\n'
        "<thead><tr><th>Output</th><th>Path</th><th>Requirement</th><th>Status</th><th>Bytes</th></tr></thead>\n"
        "<tbody>\n"
        + "\n".join(rows)
        + "\n</tbody></table>\n"
    )

missing_html = []
for item in required_missing:
    missing_html.append(
        f'<li><strong>{html.escape(item["section"])}</strong>: {html.escape(item["label"])} '
        f'<code>{html.escape(item["path"])}</code></li>'
    )

if not missing_html:
    missing_html.append("<li>No required outputs are missing.</li>")

summary_html = []
for row in summary_rows:
    summary_html.append(
        f"<li>{html.escape(row['metric'])}: <code>{html.escape(str(row['value']))}</code></li>"
    )

html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Somatic cancer VCF annotation report</title>
</head>
<body>
  <h1>Somatic cancer VCF annotation report</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Workflow Summary</h2>
  <ul>
    {''.join(summary_html)}
  </ul>

  <h2>Primary Outputs</h2>
  <ul>
    {''.join(quick_link_html)}
  </ul>

  <h2>Missing Required Outputs</h2>
  <ul>
    {''.join(missing_html)}
  </ul>

  <h2>Final Manifests</h2>
  <ul>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
    <li><a href="output_manifest.tsv">output_manifest.tsv</a></li>
    <li><a href="final_report_summary.tsv">final_report_summary.tsv</a></li>
  </ul>

  {''.join(section_html)}
</body>
</html>
"""

INDEX_HTML.write_text(html_text, encoding="utf-8")

print(f"Final somatic cancer report index written to: {INDEX_HTML}")
print(f"Status: {status}")
print(f"Tracked outputs: {len(manifest)}")
print(f"Present: {sum(1 for item in manifest if item['exists'])}")
print(f"Missing required: {len(required_missing)}")
print(f"Missing optional: {len(optional_missing)}")