#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path
from html import escape


OUTDIR = Path("final_riboseq_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

FINAL_HTML = OUTDIR / "index.html"
FINAL_REPORT = OUTDIR / "report_index.html"
MANIFEST_JSON = OUTDIR / "output_manifest.json"
MANIFEST_TSV = OUTDIR / "output_manifest.tsv"

items = []


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def add(section, label, path, required=True):
    items.append({
        "section": section,
        "label": label,
        "path": str(path).replace("\\", "/"),
        "required": bool(required),
    })


def add_if_exists(section, label, path, required=False):
    path = Path(path)
    if path.exists():
        add(section, label, path, required=required)


def add_dynamic(section, base_dir, patterns, required=False):
    base = Path(base_dir)
    if not base.exists():
        return

    seen = {item["path"] for item in items}

    for pattern in patterns:
        for path in sorted(base.glob(pattern)):
            if not path.is_file():
                continue

            rel = str(path).replace("\\", "/")
            if rel in seen:
                continue

            add(section, path.name, rel, required=required)
            seen.add(rel)


def write_tsv(rows, path, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def link_target(path):
    path = str(path).replace("\\", "/")
    if path.startswith("final_riboseq_report_index/"):
        return path.replace("final_riboseq_report_index/", "", 1)
    return "../" + path


optional_branch = read_json("validate_riboseq_inputs/optional_branch_status.json")
rnaseq_enabled = bool(optional_branch.get("rnaseq_branch_enabled", False))
te_possible = bool(optional_branch.get("translation_efficiency_possible", False))

# Input validation
add("Input validation", "Validation report", "validate_riboseq_inputs/validation_report.csv")
add("Input validation", "Input summary", "validate_riboseq_inputs/input_summary.json")
add("Input validation", "Ribo-seq FASTQ manifest", "validate_riboseq_inputs/riboseq_fastq_manifest.tsv")
add("Input validation", "Optional branch status", "validate_riboseq_inputs/optional_branch_status.json", required=False)
add("Input validation", "RNA-seq FASTQ manifest", "validate_riboseq_inputs/rnaseq_fastq_manifest.tsv", required=rnaseq_enabled)

add_dynamic(
    "Input validation: additional files",
    "validate_riboseq_inputs",
    ["*.tsv", "*.csv", "*.json"],
    required=False,
)

# FASTQ QC and trimming
add_if_exists("FASTQ QC", "Read length distribution", "inspect_fastq_files/read_length_distribution.tsv")
add_if_exists("FASTQ QC", "Adapter content summary", "inspect_fastq_files/adapter_content.tsv")
add_dynamic(
    "FASTQ QC: additional files",
    "inspect_fastq_files",
    ["*.tsv", "*.csv", "*.json", "*.html", "plots/*"],
    required=False,
)

add("Trimming", "Ribo-seq trimmed manifest", "trim_adapter_and_size_select_reads/riboseq_trimmed_manifest.tsv")
add("Trimming", "RNA-seq trimmed manifest", "trim_adapter_and_size_select_reads/rnaseq_trimmed_manifest.tsv", required=rnaseq_enabled)
add_dynamic(
    "Trimming: additional files",
    "trim_adapter_and_size_select_reads",
    ["*.tsv", "*.csv", "*.json", "*.html", "logs/*"],
    required=False,
)

# Contaminant depletion
add_if_exists("Contaminant reference", "Prepared contaminant reference", "prepare_contaminant_references/combined_contaminants.fa")
add_dynamic(
    "Contaminant reference: additional files",
    "prepare_contaminant_references",
    ["*.fa", "*.fasta", "*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

add_if_exists("Contaminant index", "Contaminant index manifest", "build_contaminant_index/contaminant_index_manifest.json")
add_dynamic(
    "Contaminant index: additional files",
    "build_contaminant_index",
    ["*.tsv", "*.csv", "*.json", "*.html", "contaminant_index/*"],
    required=False,
)

add("Contaminant depletion", "Ribo-seq depleted manifest", "deplete_rrna_trna_reads/riboseq_depleted_manifest.tsv")
add("Contaminant depletion", "RNA-seq depleted manifest", "deplete_rrna_trna_reads/rnaseq_depleted_manifest.tsv", required=rnaseq_enabled)
add_if_exists("Contaminant depletion", "Depletion summary", "deplete_rrna_trna_reads/depletion_summary.tsv")
add_dynamic(
    "Contaminant depletion: additional files",
    "deplete_rrna_trna_reads",
    ["*.tsv", "*.csv", "*.json", "*.html", "logs/*"],
    required=False,
)

# Genome reference and index
add("Genome reference", "Reference paths", "check_genome_annotation/reference_paths.tsv")
add_dynamic(
    "Genome reference: additional files",
    "check_genome_annotation",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

add("Genome index", "Genome index manifest", "build_genome_index/genome_index_manifest.json")
add_if_exists("Genome index", "Genome index files", "build_genome_index/index_files.tsv")
add_dynamic(
    "Genome index: additional files",
    "build_genome_index",
    ["*.tsv", "*.csv", "*.json", "*.html", "hisat2_index/*", "star_index/*", "logs/*"],
    required=False,
)

# Sample design
add("Sample design", "Ribo-seq colData", "prepare_sample_metadata/riboseq_coldata.tsv")
add("Sample design", "Contrasts", "prepare_sample_metadata/contrasts.tsv")
add("Sample design", "RNA-seq colData", "prepare_sample_metadata/rnaseq_coldata.tsv", required=rnaseq_enabled)
add("Sample design", "Matched Ribo/RNA samples", "prepare_sample_metadata/matched_riboseq_rnaseq_samples.tsv", required=rnaseq_enabled)
add_dynamic(
    "Sample design: additional files",
    "prepare_sample_metadata",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

# Alignment and filtering
add("Genome alignment", "Ribo-seq BAM manifest", "align_riboseq_reads/riboseq_bam_manifest.tsv")
add("Genome alignment", "RNA-seq BAM manifest", "align_riboseq_reads/rnaseq_bam_manifest.tsv", required=rnaseq_enabled)
add_if_exists("Genome alignment", "Alignment summary", "align_riboseq_reads/alignment_summary.tsv")
add_dynamic(
    "Genome alignment: additional files",
    "align_riboseq_reads",
    ["*.tsv", "*.csv", "*.json", "*.html", "logs/*", "bam/*"],
    required=False,
)

add("Filtered alignments", "Ribo-seq filtered BAM manifest", "filter_aligned_reads/riboseq_filtered_bam_manifest.tsv")
add("Filtered alignments", "RNA-seq filtered BAM manifest", "filter_aligned_reads/rnaseq_filtered_bam_manifest.tsv", required=rnaseq_enabled)
add_if_exists("Filtered alignments", "Filter summary", "filter_aligned_reads/filter_summary.tsv")
add_dynamic(
    "Filtered alignments: additional files",
    "filter_aligned_reads",
    ["*.tsv", "*.csv", "*.json", "*.html", "logs/*", "bam/*"],
    required=False,
)

# P-site and feature assignment
add("P-site offsets", "P-site offsets", "infer_p_site_offsets/p_site_offsets.tsv")
add_if_exists("P-site offsets", "Sample P-site offsets", "infer_p_site_offsets/sample_p_site_offsets.tsv")
add_if_exists("P-site offsets", "Start-codon metagene profile", "infer_p_site_offsets/start_codon_metagene_profile.tsv")
add_dynamic(
    "P-site offsets: additional files",
    "infer_p_site_offsets",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

add("Feature assignment", "Ribo-seq gene assignment counts", "assign_reads_to_genomic_features/riboseq_gene_assignment_counts.tsv")
add("Feature assignment", "RNA-seq gene assignment counts", "assign_reads_to_genomic_features/rnaseq_gene_assignment_counts.tsv", required=rnaseq_enabled)
add_if_exists("Feature assignment", "Feature category counts", "assign_reads_to_genomic_features/feature_category_counts.tsv")
add_if_exists("Feature assignment", "Ribo-seq CDS frame counts", "assign_reads_to_genomic_features/riboseq_cds_frame_counts.tsv")
add_dynamic(
    "Feature assignment: additional files",
    "assign_reads_to_genomic_features",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

# Count matrices
add("RPF count matrix", "Ribo-seq RPF count matrix", "build_rpf_count_matrix/riboseq_rpf_counts.tsv")
add("RPF count matrix", "RNA-seq gene count matrix", "build_rpf_count_matrix/rnaseq_gene_counts.tsv", required=rnaseq_enabled)
add_if_exists("RPF count matrix", "Gene metadata", "build_rpf_count_matrix/gene_metadata.tsv")
add_if_exists("RPF count matrix", "Count matrix summary", "build_rpf_count_matrix/count_matrix_summary.tsv")
add_dynamic(
    "RPF count matrix: additional files",
    "build_rpf_count_matrix",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

add("Count validation", "RPF validation report", "validate_rpf_count_data/validation_report.csv")
add("Count validation", "RPF input summary", "validate_rpf_count_data/input_summary.json")
add("Count validation", "Validated RPF count matrix", "validate_rpf_count_data/riboseq_rpf_counts.tsv")
add("Count validation", "Validated RNA-seq count matrix", "validate_rpf_count_data/rnaseq_gene_counts.tsv", required=rnaseq_enabled)
add_dynamic(
    "Count validation: additional files",
    "validate_rpf_count_data",
    ["*.tsv", "*.csv", "*.json", "*.html"],
    required=False,
)

# Ribo-seq QC and normalization
add("Ribo-seq QC", "QC summary", "riboseq_qc_and_periodicity/qc_summary.tsv")
add_if_exists("Ribo-seq QC", "Read length QC", "riboseq_qc_and_periodicity/read_length_qc.tsv")
add_if_exists("Ribo-seq QC", "Periodicity by sample", "riboseq_qc_and_periodicity/periodicity_by_sample.tsv")
add_if_exists("Ribo-seq QC", "Periodicity by read length", "riboseq_qc_and_periodicity/periodicity_by_read_length.tsv")
add_dynamic(
    "Ribo-seq QC: additional files",
    "riboseq_qc_and_periodicity",
    ["*.tsv", "*.csv", "*.json", "*.html", "plots/*"],
    required=False,
)

add("Normalization", "Ribo-seq normalized counts", "normalize_rpf_counts/riboseq/riboseq_normalized_counts.tsv")
add("Normalization", "Ribo-seq size factors", "normalize_rpf_counts/riboseq/riboseq_size_factors.tsv")
add("Normalization", "RNA-seq normalized counts", "normalize_rpf_counts/rnaseq/rnaseq_normalized_counts.tsv", required=rnaseq_enabled)
add("Normalization", "RNA-seq size factors", "normalize_rpf_counts/rnaseq/rnaseq_size_factors.tsv", required=rnaseq_enabled)
add_if_exists("Normalization", "Normalization summary", "normalize_rpf_counts/normalization_summary.tsv")
add_dynamic(
    "Normalization: additional files",
    "normalize_rpf_counts",
    ["*.tsv", "*.csv", "*.json", "*.html", "riboseq/*.tsv", "rnaseq/*.tsv"],
    required=False,
)

# Differential ribosome occupancy: current upstream layout
add("Differential ribosome occupancy", "Differential occupancy report index", "differential_ribosome_occupancy/report_index.html")
add("Differential ribosome occupancy", "Contrast summary", "differential_ribosome_occupancy/contrast_summary.tsv")
add_if_exists(
    "Differential ribosome occupancy",
    "Differential occupancy summary JSON",
    "differential_ribosome_occupancy/differential_ribosome_occupancy_summary.json",
)
add_dynamic(
    "Differential ribosome occupancy: per-contrast outputs",
    "differential_ribosome_occupancy",
    ["*/*.tsv", "*/*.png", "*/*.html"],
    required=False,
)

# Optional translation efficiency
add("Translation efficiency", "Translation efficiency report index", "translation_efficiency_analysis/report_index.html", required=te_possible)
add("Translation efficiency", "Translation efficiency summary", "translation_efficiency_analysis/translation_efficiency_summary.tsv", required=te_possible)
add("Translation efficiency", "Per-sample log2 TE matrix", "translation_efficiency_analysis/per_sample_log2_translation_efficiency.tsv", required=te_possible)
add("Translation efficiency", "Matched TE samples", "translation_efficiency_analysis/matched_te_samples.tsv", required=te_possible)
add_dynamic(
    "Translation efficiency: per-contrast outputs",
    "translation_efficiency_analysis",
    ["contrasts/*/*.tsv", "contrasts/*/*.png", "contrasts/*/*.html", "*.tsv", "*.json", "*.html"],
    required=False,
)

# Plot aggregation
add("Ribosome profiling plots", "Plot report index", "ribosome_profiling_plots/report_index.html")
add("Ribosome profiling plots", "Plot status table", "ribosome_profiling_plots/plot_status.tsv")
add("Ribosome profiling plots", "Plot manifest", "ribosome_profiling_plots/plot_manifest.json")
add_dynamic(
    "Ribosome profiling plot files",
    "ribosome_profiling_plots",
    ["plots/*.svg", "tables/*.tsv"],
    required=False,
)

# Biological summaries
add("Translated genes", "Translated gene report index", "summarize_translated_genes/report_index.html")
add("Translated genes", "Translated gene summary", "summarize_translated_genes/translated_gene_summary.tsv")
add("Translated genes", "Translated genes", "summarize_translated_genes/translated_genes.tsv")
add("Translated genes", "High-confidence translated genes", "summarize_translated_genes/high_confidence_translated_genes.tsv")
add("Translated genes", "Differentially translated genes", "summarize_translated_genes/differentially_translated_genes.tsv")
add("Translated genes", "Genes for pathway enrichment", "summarize_translated_genes/genes_for_pathway_enrichment.tsv")
add("Translated genes", "Translated gene metrics", "summarize_translated_genes/translated_gene_metrics.tsv")
add_dynamic(
    "Translated gene lists and plots",
    "summarize_translated_genes",
    ["gene_lists/*.txt", "plots/*.svg", "tables/*.tsv", "*.json"],
    required=False,
)

# Pathway enrichment
add("Pathway enrichment", "Pathway enrichment report index", "pathway_enrichment/report_index.html")
add("Pathway enrichment", "Pathway enrichment summary", "pathway_enrichment/pathway_enrichment_summary.tsv")
add("Pathway enrichment", "All pathway enrichment results", "pathway_enrichment/all_pathway_enrichment_results.tsv")
add_dynamic(
    "Pathway enrichment detailed outputs",
    "pathway_enrichment",
    ["results/*.tsv", "plots/*.svg", "*.json"],
    required=False,
)

# Deduplicate by path while keeping the first section/label.
deduped = []
seen_paths = set()
for item in items:
    if item["path"] in seen_paths:
        continue
    deduped.append(item)
    seen_paths.add(item["path"])

manifest = []
for item in deduped:
    path = Path(item["path"])
    exists = path.exists()

    manifest.append({
        "section": item["section"],
        "label": item["label"],
        "path": item["path"],
        "required": item["required"],
        "exists": exists,
        "size_bytes": path.stat().st_size if exists and path.is_file() else None,
    })

present_count = sum(1 for item in manifest if item["exists"])
missing_required = [item for item in manifest if item["required"] and not item["exists"]]
missing_optional = [item for item in manifest if not item["required"] and not item["exists"]]

summary = {
    "status": "complete_with_missing_required_outputs" if missing_required else "complete",
    "tracked_outputs": len(manifest),
    "present_outputs": present_count,
    "missing_required_outputs": len(missing_required),
    "missing_optional_outputs": len(missing_optional),
    "rnaseq_branch_enabled": rnaseq_enabled,
    "translation_efficiency_possible": te_possible,
    "final_index": str(FINAL_HTML),
}

with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
    json.dump(
        {
            "summary": summary,
            "outputs": manifest,
        },
        fh,
        indent=2,
    )

write_tsv(
    manifest,
    MANIFEST_TSV,
    ["section", "label", "path", "required", "exists", "size_bytes"],
)

sections = []
for section in sorted(set(item["section"] for item in manifest)):
    rows = [item for item in manifest if item["section"] == section]

    lis = []
    for item in rows:
        label = escape(str(item["label"]))
        path = escape(str(item["path"]))
        required = "required" if item["required"] else "optional"

        if item["exists"]:
            href = escape(link_target(item["path"]))
            size = item["size_bytes"] if item["size_bytes"] is not None else ""
            lis.append(
                f'<li><span class="ok">present</span> '
                f'<a href="{href}">{label}</a> '
                f'<code>{path}</code> '
                f'<span class="muted">{required}; {size} bytes</span></li>'
            )
        else:
            css = "missing-required" if item["required"] else "missing-optional"
            lis.append(
                f'<li><span class="{css}">missing</span> '
                f'{label} <code>{path}</code> '
                f'<span class="muted">{required}</span></li>'
            )

    sections.append(
        f"<section><h2>{escape(section)}</h2><ul>\n"
        + "\n".join(lis)
        + "\n</ul></section>"
    )

missing_required_html = ""
if missing_required:
    missing_required_html = "<h2>Missing Required Outputs</h2><ul>"
    for item in missing_required:
        missing_required_html += (
            f"<li>{escape(item['section'])}: "
            f"{escape(item['label'])} "
            f"<code>{escape(item['path'])}</code></li>"
        )
    missing_required_html += "</ul>"

workflow_text = """
The recipe starts from Ribo-seq FASTQ files and optional matched RNA-seq FASTQ files.
It validates inputs, inspects read quality and footprint length structure, trims adapters,
depletes rRNA/tRNA contaminants, aligns reads to the genome, filters alignments, infers P-site offsets,
assigns reads to genomic features, builds RPF count matrices, normalizes counts, performs differential
ribosome-occupancy analysis, optionally estimates translation efficiency using matched RNA-seq,
summarizes translated genes, tests pathway enrichment, and collects plots and reports.
"""

main_links = [
    ("Ribosome profiling plots", "../ribosome_profiling_plots/report_index.html"),
    ("Translated gene summary", "../summarize_translated_genes/report_index.html"),
    ("Pathway enrichment", "../pathway_enrichment/report_index.html"),
    ("Differential ribosome occupancy", "../differential_ribosome_occupancy/report_index.html"),
]

if te_possible:
    main_links.append(("Translation efficiency analysis", "../translation_efficiency_analysis/report_index.html"))

main_link_html = "\n".join(
    f'<li><a href="{escape(href)}">{escape(label)}</a></li>'
    for label, href in main_links
)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Final Ribo-seq Workflow Report</title>
  <style>
    body {{
      font-family: Arial, Helvetica, sans-serif;
      margin: 32px;
      color: #222;
      line-height: 1.45;
    }}
    h1 {{ margin-bottom: 0.25rem; }}
    h2 {{ margin-top: 2rem; }}
    section {{ margin: 22px 0; }}
    code {{
      background: #f5f5f5;
      padding: 2px 4px;
      border-radius: 3px;
    }}
    ul {{ padding-left: 1.3rem; }}
    li {{ margin: 0.25rem 0; }}
    .ok {{ color: #1b7f3a; font-weight: 700; }}
    .missing-required {{ color: #b00020; font-weight: 700; }}
    .missing-optional {{ color: #9a6a00; font-weight: 700; }}
    .muted {{ color: #666; font-size: 0.9em; }}
    .summary {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
      gap: 12px;
      margin: 20px 0;
    }}
    .metric {{
      border: 1px solid #ddd;
      padding: 12px;
      border-radius: 6px;
      background: #fafafa;
    }}
    .metric strong {{
      display: block;
      font-size: 1.4rem;
      margin-bottom: 4px;
    }}
  </style>
</head>
<body>
  <h1>Final Ribo-seq Workflow Report</h1>
  <p>{escape(workflow_text.strip())}</p>

  <div class="summary">
    <div class="metric"><strong>{summary['tracked_outputs']}</strong>Tracked outputs</div>
    <div class="metric"><strong>{summary['present_outputs']}</strong>Present outputs</div>
    <div class="metric"><strong>{summary['missing_required_outputs']}</strong>Missing required</div>
    <div class="metric"><strong>{summary['missing_optional_outputs']}</strong>Missing optional</div>
    <div class="metric"><strong>{str(rnaseq_enabled)}</strong>RNA-seq branch enabled</div>
    <div class="metric"><strong>{str(te_possible)}</strong>Translation efficiency possible</div>
  </div>

  <h2>Main Files</h2>
  <ul>
    <li><a href="output_manifest.json">JSON output manifest</a></li>
    <li><a href="output_manifest.tsv">TSV output manifest</a></li>
    {main_link_html}
  </ul>

  {missing_required_html}

  {''.join(sections)}
</body>
</html>
"""

FINAL_HTML.write_text(html, encoding="utf-8")
FINAL_REPORT.write_text(html, encoding="utf-8")

print(f"Final Ribo-seq report index written to: {FINAL_HTML}")
print(f"Tracked outputs: {summary['tracked_outputs']}")
print(f"Present: {summary['present_outputs']}")
print(f"Missing required: {summary['missing_required_outputs']}")
print(f"Missing optional: {summary['missing_optional_outputs']}")
print(f"RNA-seq branch enabled: {rnaseq_enabled}")
print(f"Translation efficiency possible: {te_possible}")