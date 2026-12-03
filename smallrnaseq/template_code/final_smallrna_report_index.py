#!/usr/bin/env python3

import json
import html
from pathlib import Path


OUTDIR = Path("final_smallrna_report_index")
OUTDIR.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = OUTDIR / "output_manifest.json"
INDEX_PATH = OUTDIR / "index.html"


TRACKED_OUTPUTS = [
    {
        "section": "Input validation",
        "label": "Validation report",
        "paths": ["validate_smallrna_inputs/validation_report.csv"],
    },
    {
        "section": "Input validation",
        "label": "Input summary",
        "paths": ["validate_smallrna_inputs/input_summary.json"],
    },
    {
        "section": "Input validation",
        "label": "Sample FASTQ manifest",
        "paths": ["validate_smallrna_inputs/sample_fastq_manifest.tsv"],
    },

    {
        "section": "Raw FASTQ QC",
        "label": "FASTQ summary",
        "paths": ["inspect_fastq_files/fastq_summary.tsv"],
    },
    {
        "section": "Raw FASTQ QC",
        "label": "FASTQ issues",
        "paths": ["inspect_fastq_files/fastq_issues.csv"],
    },
    {
        "section": "Raw FASTQ QC",
        "label": "Read length distribution",
        "paths": ["inspect_fastq_files/read_length_distribution.tsv"],
    },
    {
        "section": "Raw FASTQ QC",
        "label": "Base composition by position",
        "paths": ["inspect_fastq_files/base_composition_by_position.tsv"],
    },
    {
        "section": "Raw FASTQ QC",
        "label": "Inspect FASTQ summary",
        "paths": ["inspect_fastq_files/inspect_fastq_summary.json"],
    },

    {
        "section": "Sample design",
        "label": "DESeq2 colData",
        "paths": ["prepare_sample_metadata_and_design/coldata.tsv"],
    },
    {
        "section": "Sample design",
        "label": "Sample metadata",
        "paths": ["prepare_sample_metadata_and_design/sample_metadata.tsv"],
    },
    {
        "section": "Sample design",
        "label": "Contrasts",
        "paths": ["prepare_sample_metadata_and_design/contrasts.tsv"],
    },
    {
        "section": "Sample design",
        "label": "Design summary",
        "paths": ["prepare_sample_metadata_and_design/sample_design_summary.json"],
    },

    {
        "section": "miRNA reference",
        "label": "Filtered mature miRNA FASTA",
        "paths": ["prepare_mirna_reference/mature_mirna_filtered.fa"],
    },
    {
        "section": "miRNA reference",
        "label": "miRNA SAF annotation",
        "paths": ["prepare_mirna_reference/mature_mirna_features.saf"],
    },
    {
        "section": "miRNA reference",
        "label": "Reference summary",
        "paths": ["prepare_mirna_reference/mirna_reference_summary.tsv"],
    },
    {
        "section": "miRNA reference",
        "label": "Reference manifest",
        "paths": ["prepare_mirna_reference/mirna_reference_manifest.json"],
    },

    {
        "section": "Contaminant reference",
        "label": "Contaminant index file list",
        "paths": [
            "build_contaminant_index/contaminant_index_files.tsv",
            "build_contaminant_index/index_files.tsv",
        ],
    },
    {
        "section": "Contaminant reference",
        "label": "Contaminant reference summary",
        "paths": ["build_contaminant_index/contaminant_reference_summary.tsv"],
    },
    {
        "section": "Contaminant reference",
        "label": "Contaminant index manifest",
        "paths": ["build_contaminant_index/contaminant_index_manifest.json"],
    },
    {
        "section": "Contaminant reference",
        "label": "Bowtie contaminant index build log",
        "paths": ["build_contaminant_index/logs/bowtie_build_contaminants.log"],
    },

    {
        "section": "Trimming",
        "label": "Trimmed FASTQ manifest",
        "paths": ["trim_smallrna_reads/trimmed_fastq_manifest.tsv"],
    },
    {
        "section": "Trimming",
        "label": "Trimming summary",
        "paths": ["trim_smallrna_reads/trimming_summary.tsv"],
    },
    {
        "section": "Trimming",
        "label": "Trimming node summary",
        "paths": ["trim_smallrna_reads/trim_smallrna_reads_summary.json"],
    },

    {
        "section": "Trimmed FASTQ QC",
        "label": "HTML report",
        "paths": ["qc_trimmed_reads/report.html"],
    },
    {
        "section": "Trimmed FASTQ QC",
        "label": "QC summary",
        "paths": ["qc_trimmed_reads/trimmed_fastq_qc_summary.tsv"],
    },
    {
        "section": "Trimmed FASTQ QC",
        "label": "Length distribution",
        "paths": ["qc_trimmed_reads/trimmed_read_length_distribution.tsv"],
    },
    {
        "section": "Trimmed FASTQ QC",
        "label": "Quality by position",
        "paths": ["qc_trimmed_reads/trimmed_quality_by_position.tsv"],
    },
    {
        "section": "Trimmed FASTQ QC",
        "label": "Base composition by position",
        "paths": ["qc_trimmed_reads/trimmed_base_composition_by_position.tsv"],
    },
    {
        "section": "Trimmed FASTQ QC",
        "label": "QC issues",
        "paths": ["qc_trimmed_reads/trimmed_fastq_qc_issues.csv"],
    },

    {
        "section": "Contaminant depletion",
        "label": "Depleted FASTQ manifest",
        "paths": ["deplete_contaminant_reads/depleted_fastq_manifest.tsv"],
    },
    {
        "section": "Contaminant depletion",
        "label": "Depletion summary",
        "paths": ["deplete_contaminant_reads/contaminant_depletion_summary.tsv"],
    },
    {
        "section": "Contaminant depletion",
        "label": "Depletion node summary",
        "paths": ["deplete_contaminant_reads/deplete_contaminant_reads_summary.json"],
    },

    {
        "section": "miRNA Bowtie index",
        "label": "miRNA index file list",
        "paths": [
            "build_mirna_bowtie_index/mirna_index_files.tsv",
            "build_mirna_bowtie_index/index_files.tsv",
        ],
    },
    {
        "section": "miRNA Bowtie index",
        "label": "miRNA index manifest",
        "paths": ["build_mirna_bowtie_index/mirna_bowtie_index_manifest.json"],
    },

    {
        "section": "miRNA alignment",
        "label": "miRNA alignment manifest",
        "paths": ["align_reads_to_mirna_reference/mirna_alignment_manifest.tsv"],
    },
    {
        "section": "miRNA alignment",
        "label": "miRNA alignment summary",
        "paths": ["align_reads_to_mirna_reference/mirna_alignment_summary.tsv"],
    },
    {
        "section": "miRNA alignment",
        "label": "Alignment node summary",
        "paths": [
            "align_reads_to_mirna_reference/align_reads_to_mirna_reference_summary.json"
        ],
    },

    {
        "section": "Length and isomiR QC",
        "label": "HTML report",
        "paths": ["smallrna_length_and_isomir_qc/report.html"],
    },
    {
        "section": "Length and isomiR QC",
        "label": "Sample QC summary",
        "paths": ["smallrna_length_and_isomir_qc/sample_qc_summary.tsv"],
    },
    {
        "section": "Length and isomiR QC",
        "label": "Aligned read length distribution",
        "paths": [
            "smallrna_length_and_isomir_qc/aligned_read_length_distribution.tsv"
        ],
    },
    {
        "section": "Length and isomiR QC",
        "label": "IsomiR class summary",
        "paths": ["smallrna_length_and_isomir_qc/isomir_class_summary.tsv"],
    },
    {
        "section": "Length and isomiR QC",
        "label": "miRNA isomiR detail",
        "paths": ["smallrna_length_and_isomir_qc/mirna_isomir_detail.tsv"],
    },
    {
        "section": "Length and isomiR QC",
        "label": "Top isomiRs",
        "paths": ["smallrna_length_and_isomir_qc/top_isomirs.tsv"],
    },

    {
        "section": "Known miRNA quantification",
        "label": "Known miRNA count matrix",
        "paths": ["quantify_known_mirnas/known_mirna_counts.tsv"],
    },
    {
        "section": "Known miRNA quantification",
        "label": "Per-sample count manifest",
        "paths": ["quantify_known_mirnas/count_files_manifest.tsv"],
    },
    {
        "section": "Known miRNA quantification",
        "label": "Quantification summary",
        "paths": ["quantify_known_mirnas/known_mirna_quantification_summary.tsv"],
    },

    {
        "section": "Count matrix",
        "label": "Raw miRNA counts",
        "paths": ["collate_mirna_count_matrix/raw_mirna_counts.tsv"],
    },
    {
        "section": "Count matrix",
        "label": "Raw counts alias",
        "paths": ["collate_mirna_count_matrix/raw_counts.tsv"],
    },
    {
        "section": "Count matrix",
        "label": "Collation summary",
        "paths": ["collate_mirna_count_matrix/collate_mirna_count_matrix_summary.json"],
    },

    {
        "section": "Count validation",
        "label": "Validation report",
        "paths": ["validate_mirna_count_data/validation_report.csv"],
    },
    {
        "section": "Count validation",
        "label": "Input summary",
        "paths": ["validate_mirna_count_data/input_summary.json"],
    },

    {
        "section": "Standardized counts",
        "label": "Standardized miRNA counts",
        "paths": ["standardize_mirna_count_matrix/standardized_mirna_counts.tsv"],
    },
    {
        "section": "Standardized counts",
        "label": "Standardized counts alias",
        "paths": ["standardize_mirna_count_matrix/standardized_counts.tsv"],
    },
    {
        "section": "Standardized counts",
        "label": "Standardization summary",
        "paths": ["standardize_mirna_count_matrix/count_matrix_summary.json"],
    },

    {
        "section": "Normalized counts",
        "label": "DESeq2 normalized miRNA counts",
        "paths": ["normalize_mirna_counts/deseq2_normalized_mirna_counts.tsv"],
    },
    {
        "section": "Normalized counts",
        "label": "DESeq2 normalized counts alias",
        "paths": ["normalize_mirna_counts/deseq2_normalized_counts.tsv"],
    },
    {
        "section": "Normalized counts",
        "label": "Size factors",
        "paths": ["normalize_mirna_counts/deseq2_size_factors.tsv"],
    },
    {
        "section": "Normalized counts",
        "label": "Normalization summary",
        "paths": ["normalize_mirna_counts/normalization_summary.tsv"],
    },

    {
        "section": "Differential miRNA expression",
        "label": "Report index",
        "paths": ["differential_mirna_expression_report/report_index.html"],
    },
    {
        "section": "Differential miRNA expression",
        "label": "Differential expression summary",
        "paths": [
            "differential_mirna_expression_report/differential_mirna_summary.tsv"
        ],
    },
    {
        "section": "Differential miRNA expression",
        "label": "DESeq2 fit summary",
        "paths": ["differential_mirna_expression_report/deseq2_fit_summary.tsv"],
    },

    {
        "section": "Motif and seed analysis",
        "label": "HTML report",
        "paths": ["motif_seed_analysis/report.html"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "Reference seed catalog",
        "paths": ["motif_seed_analysis/reference_seed_catalog.tsv"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "Annotated differential miRNAs",
        "paths": ["motif_seed_analysis/annotated_differential_mirnas.tsv"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "Seed group summary",
        "paths": ["motif_seed_analysis/seed_group_summary.tsv"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "Seed enrichment",
        "paths": ["motif_seed_analysis/seed_enrichment.tsv"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "First-base summary",
        "paths": ["motif_seed_analysis/first_base_summary.tsv"],
    },
    {
        "section": "Motif and seed analysis",
        "label": "Position base composition",
        "paths": ["motif_seed_analysis/position_base_composition.tsv"],
    },

    {
        "section": "Target enrichment",
        "label": "HTML report",
        "paths": ["target_enrichment/report.html"],
    },
    {
        "section": "Target enrichment",
        "label": "Differential miRNA targets",
        "paths": ["target_enrichment/differential_mirna_targets.tsv"],
    },
    {
        "section": "Target enrichment",
        "label": "Target gene summary",
        "paths": ["target_enrichment/target_gene_summary.tsv"],
    },
    {
        "section": "Target enrichment",
        "label": "Target feature-set enrichment",
        "paths": ["target_enrichment/target_featureset_enrichment.tsv"],
    },
    {
        "section": "Target enrichment",
        "label": "miRNA-mRNA inverse pairs",
        "paths": ["target_enrichment/mirna_mrna_inverse_pairs.tsv"],
    },
    {
        "section": "Target enrichment",
        "label": "Target enrichment summary",
        "paths": ["target_enrichment/target_enrichment_summary.tsv"],
    },
]


DISCOVERY_SPECS = [
    {
        "section": "Contaminant Bowtie index files",
        "pattern": "build_contaminant_index/contaminant_index/*.ebwt",
        "label_prefix": "Contaminant Bowtie index",
    },
    {
        "section": "miRNA Bowtie index files",
        "pattern": "build_mirna_bowtie_index/**/*.ebwt",
        "label_prefix": "miRNA Bowtie index",
    },
    {
        "section": "Trimming logs",
        "pattern": "trim_smallrna_reads/logs/*",
        "label_prefix": "Trimming log",
    },
    {
        "section": "Contaminant depletion logs",
        "pattern": "deplete_contaminant_reads/logs/*",
        "label_prefix": "Contaminant depletion log",
    },
    {
        "section": "Contaminant SAM files",
        "pattern": "deplete_contaminant_reads/contaminant_alignments/*.sam",
        "label_prefix": "Contaminant alignment",
    },
    {
        "section": "miRNA alignment logs",
        "pattern": "align_reads_to_mirna_reference/logs/*",
        "label_prefix": "miRNA alignment log",
    },
    {
        "section": "miRNA SAM files",
        "pattern": "align_reads_to_mirna_reference/sam/*.sam",
        "label_prefix": "miRNA SAM",
    },
    {
        "section": "Differential miRNA expression reports",
        "pattern": "differential_mirna_expression_report/*/report.html",
        "label_prefix": "Contrast HTML report",
    },
    {
        "section": "Differential miRNA expression results",
        "pattern": "differential_mirna_expression_report/*/deseq2_results.tsv",
        "label_prefix": "Contrast DESeq2 results",
    },
    {
        "section": "Differential miRNA expression plots",
        "pattern": "differential_mirna_expression_report/*/*.png",
        "label_prefix": "Contrast plot",
    },
]


def normalize_path(path):
    return str(path).replace("\\", "/")


def resolve_item(item):
    candidate_paths = [Path(path) for path in item["paths"]]
    chosen = candidate_paths[0]

    for path in candidate_paths:
        if path.exists():
            chosen = path
            break

    exists = chosen.exists()

    return {
        "section": item["section"],
        "label": item["label"],
        "path": normalize_path(chosen),
        "exists": exists,
        "size_bytes": chosen.stat().st_size if exists else None,
        "source": "tracked",
        "candidate_paths": [normalize_path(path) for path in candidate_paths],
    }


def build_tracked_manifest():
    return [resolve_item(item) for item in TRACKED_OUTPUTS]


def add_discovered_outputs(manifest):
    known_paths = {item["path"] for item in manifest}

    for spec in DISCOVERY_SPECS:
        for path in sorted(Path(".").glob(spec["pattern"])):
            if not path.is_file():
                continue

            path_string = normalize_path(path)

            if path_string in known_paths:
                continue

            manifest.append({
                "section": spec["section"],
                "label": f"{spec['label_prefix']}: {path.name}",
                "path": path_string,
                "exists": True,
                "size_bytes": path.stat().st_size,
                "source": "discovered",
                "candidate_paths": [path_string],
            })

            known_paths.add(path_string)

    return manifest


def summarize_manifest(manifest):
    rows = []

    for section in sorted(set(item["section"] for item in manifest)):
        items = [item for item in manifest if item["section"] == section]
        present = sum(1 for item in items if item["exists"])
        missing = len(items) - present

        rows.append({
            "section": section,
            "present": present,
            "missing": missing,
            "total": len(items),
        })

    return rows


def html_link(item):
    label = html.escape(item["label"])
    path = html.escape(item["path"])

    if item["exists"]:
        size = item["size_bytes"]
        size_text = ""

        if size is not None:
            size_text = f" <span class=\"size\">{size} bytes</span>"

        return (
            f'<li><a href="../{path}">{label}</a> '
            f'<code>{path}</code>{size_text}</li>'
        )

    candidates = ", ".join(item.get("candidate_paths", []))
    candidates = html.escape(candidates)

    return (
        f'<li><span class="missing">Missing:</span> '
        f'{label} <code>{path}</code>'
        f'<br><span class="candidates">Tried: {candidates}</span></li>'
    )


def build_index(manifest):
    summary_rows = []

    for row in summarize_manifest(manifest):
        summary_rows.append(
            "<tr>"
            f"<td>{html.escape(row['section'])}</td>"
            f"<td>{row['present']}</td>"
            f"<td>{row['missing']}</td>"
            f"<td>{row['total']}</td>"
            "</tr>"
        )

    sections_html = []

    for section in sorted(set(item["section"] for item in manifest)):
        items = [item for item in manifest if item["section"] == section]
        items.sort(key=lambda x: (not x["exists"], x["label"], x["path"]))

        section_links = "\n".join(html_link(item) for item in items)

        sections_html.append(
            f"<h2>{html.escape(section)}</h2>\n"
            f"<ul>\n{section_links}\n</ul>"
        )

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Small RNA-seq workflow outputs</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.4;
      color: #222222;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin-bottom: 1.5rem;
    }}
    th, td {{
      border: 1px solid #cccccc;
      padding: 0.4rem;
      text-align: left;
    }}
    th {{
      background: #f2f2f2;
    }}
    code {{
      background: #f6f6f6;
      padding: 0.1rem 0.25rem;
    }}
    li {{
      margin-bottom: 0.35rem;
    }}
    .missing {{
      color: #a00000;
      font-weight: bold;
    }}
    .size, .candidates {{
      color: #666666;
      font-size: 0.9em;
    }}
  </style>
</head>
<body>
  <h1>Small RNA-seq workflow outputs</h1>

  <p>This page links the main outputs produced by the small RNA-seq
  workflow, including QC, trimming, contaminant depletion, miRNA alignment,
  quantification, differential expression, motif/seed analysis, and target
  enrichment.</p>

  <h2>Output Coverage</h2>
  <table>
    <thead>
      <tr>
        <th>Section</th>
        <th>Present</th>
        <th>Missing</th>
        <th>Total tracked</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_rows)}
    </tbody>
  </table>

  {''.join(sections_html)}
</body>
</html>
"""

    INDEX_PATH.write_text(html_text, encoding="utf-8")


def main():
    manifest = build_tracked_manifest()
    manifest = add_discovered_outputs(manifest)

    manifest.sort(
        key=lambda item: (
            item["section"],
            not item["exists"],
            item["label"],
            item["path"],
        )
    )

    with MANIFEST_PATH.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    build_index(manifest)

    present = sum(1 for item in manifest if item["exists"])
    missing = len(manifest) - present

    print(f"Final small RNA report index written to: {INDEX_PATH}")
    print(f"Tracked outputs: {len(manifest)}")
    print(f"Present: {present}")
    print(f"Missing: {missing}")

    if missing > 0:
        print("Missing outputs:")
        for item in manifest:
            if not item["exists"]:
                print(f"- {item['section']} | {item['label']} | {item['path']}")


if __name__ == "__main__":
    main()