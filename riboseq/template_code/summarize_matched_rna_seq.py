#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path
from html import escape


OUTDIR = Path("summarize_matched_rnaseq_branch")
TABLEDIR = OUTDIR / "tables"
PLOTDIR = OUTDIR / "plots"

for directory in [OUTDIR, TABLEDIR, PLOTDIR]:
    directory.mkdir(parents=True, exist_ok=True)

STATUS_JSON = OUTDIR / "matched_rnaseq_branch_status.json"
SUMMARY_TSV = OUTDIR / "matched_rnaseq_branch_summary.tsv"
REPORT_HTML = OUTDIR / "report_index.html"


def first_existing(paths):
    for path in paths:
        p = Path(path)
        if p.exists():
            return p
    return None


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        return [dict(row) for row in reader]


def write_tsv(rows, path, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)

    if not fieldnames:
        fieldnames = ["message"]

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def as_float(value, default=None):
    try:
        if value is None:
            return default
        value = str(value).strip()
        if value == "" or value.lower() in {"na", "nan", "none", "null"}:
            return default
        return float(value)
    except Exception:
        return default


def choose_col(rows, candidates):
    if not rows:
        return None

    columns = list(rows[0].keys())
    lowered = {col.lower(): col for col in columns}

    for candidate in candidates:
        if candidate in columns:
            return candidate
        if candidate.lower() in lowered:
            return lowered[candidate.lower()]

    return None


def numericish_column(rows, col):
    checked = 0
    for row in rows[:100]:
        raw = str(row.get(col, "")).strip()
        if raw == "":
            continue
        checked += 1
        if as_float(raw) is None:
            return False
    return checked > 0


def read_count_matrix(path):
    rows = read_tsv(path)
    if not rows:
        return None

    feature_col = choose_col(rows, ["feature_id", "gene_id", "transcript_id", "id"])
    if feature_col is None:
        feature_col = list(rows[0].keys())[0]

    non_sample_cols = {
        feature_col,
        "gene_name",
        "gene_symbol",
        "symbol",
        "description",
        "chromosome",
        "seqnames",
        "start",
        "end",
        "strand",
        "biotype",
        "type",
    }

    sample_cols = [
        col for col in rows[0].keys()
        if col not in non_sample_cols and numericish_column(rows, col)
    ]

    if not sample_cols:
        return None

    matrix = {}
    annotations = {}

    for row in rows:
        feature_id = str(row.get(feature_col, "")).strip()
        if not feature_id:
            continue

        annotations[feature_id] = {
            key: row.get(key, "")
            for key in row
            if key not in sample_cols
        }

        matrix[feature_id] = {}
        for sample in sample_cols:
            value = as_float(row.get(sample), 0.0)
            matrix[feature_id][sample] = 0.0 if value is None else value

    return {
        "path": str(path),
        "features": list(matrix.keys()),
        "samples": sample_cols,
        "matrix": matrix,
        "annotations": annotations,
    }


def matrix_sample_summary(matrix):
    if matrix is None:
        return []

    rows = []
    for sample in matrix["samples"]:
        values = [matrix["matrix"][feature][sample] for feature in matrix["features"]]
        total = sum(values)
        detected = sum(1 for value in values if value > 0)
        rows.append({
            "sample": sample,
            "total_count_or_signal": f"{total:.6g}",
            "detected_features": detected,
            "feature_count": len(values),
            "detected_fraction": f"{detected / len(values):.6g}" if values else "0",
        })

    return rows


def matrix_gene_summary(matrix):
    if matrix is None:
        return []

    rows = []
    for feature in matrix["features"]:
        values = [matrix["matrix"][feature][sample] for sample in matrix["samples"]]
        total = sum(values)
        mean = total / len(values) if values else 0.0
        detected = sum(1 for value in values if value > 0)
        gene_name = matrix["annotations"].get(feature, {}).get("gene_name", "")

        rows.append({
            "feature_id": feature,
            "gene_name": gene_name,
            "total_count_or_signal": f"{total:.6g}",
            "mean_count_or_signal": f"{mean:.6g}",
            "detected_samples": detected,
            "sample_count": len(values),
            "detected_fraction": f"{detected / len(values):.6g}" if values else "0",
        })

    rows.sort(key=lambda row: as_float(row["mean_count_or_signal"], 0.0), reverse=True)
    return rows


def svg_empty(path, title, message):
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="900" height="260" viewBox="0 0 900 260">
<rect width="100%" height="100%" fill="white"/>
<text x="35" y="50" font-family="Arial" font-size="22" font-weight="700">{escape(title)}</text>
<text x="35" y="105" font-family="Arial" font-size="15">{escape(message)}</text>
</svg>
"""
    Path(path).write_text(svg, encoding="utf-8")


def svg_bar(path, title, data, xlabel):
    data = [(str(label), as_float(value, 0.0)) for label, value in data]
    data = [(label, value) for label, value in data if value is not None]

    if not data:
        svg_empty(path, title, "No data available.")
        return

    width = 1100
    left = 260
    right = 80
    top = 80
    bar_h = 22
    gap = 8
    height = max(320, top + len(data) * (bar_h + gap) + 70)
    plot_w = width - left - right
    max_value = max(value for _, value in data) or 1.0

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#222}.title{font-size:22px;font-weight:700}.small{font-size:11px;fill:#555}.label{font-size:12px}</style>',
        f'<text class="title" x="35" y="45">{escape(title)}</text>',
        f'<text class="small" x="{left}" y="{height - 24}">{escape(xlabel)}</text>',
        f'<line x1="{left}" y1="{height - 58}" x2="{width - right}" y2="{height - 58}" stroke="#333"/>',
    ]

    for i, (label, value) in enumerate(data):
        y = top + i * (bar_h + gap)
        width_value = (value / max_value) * plot_w
        lines.append(f'<text class="label" x="35" y="{y + 16}">{escape(label[:38])}</text>')
        lines.append(f'<rect x="{left}" y="{y}" width="{width_value:.2f}" height="{bar_h}" fill="#3B75AF"/>')
        lines.append(f'<text class="small" x="{left + width_value + 7:.2f}" y="{y + 15}">{value:.3g}</text>')

    lines.append("</svg>")
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def html_table(rows, columns):
    if not rows:
        return "<p>No rows.</p>"

    header = "".join(f"<th>{escape(col)}</th>" for col in columns)
    body = []

    for row in rows:
        body.append(
            "<tr>"
            + "".join(f"<td>{escape(str(row.get(col, '')))}</td>" for col in columns)
            + "</tr>"
        )

    return (
        "<table><thead><tr>"
        + header
        + "</tr></thead><tbody>"
        + "\n".join(body)
        + "</tbody></table>"
    )


check_status = read_json("check_matched_rnaseq_branch/rnaseq_branch_status.json")

checked_matches_path = first_existing([
    "check_matched_rnaseq_branch/checked_matched_riboseq_rnaseq_samples.tsv",
    "prepare_sample_metadata/matched_riboseq_rnaseq_samples.tsv",
])

rnaseq_raw_path = first_existing([
    "validate_rpf_count_data/rnaseq_gene_counts.tsv",
    "build_rpf_count_matrix/rnaseq_gene_counts.tsv",
])

riboseq_raw_path = first_existing([
    "validate_rpf_count_data/riboseq_rpf_counts.tsv",
    "build_rpf_count_matrix/riboseq_rpf_counts.tsv",
])

rnaseq_norm_path = first_existing([
    "normalize_rpf_counts/rnaseq/rnaseq_normalized_counts.tsv",
])

riboseq_norm_path = first_existing([
    "normalize_rpf_counts/riboseq/riboseq_normalized_counts.tsv",
])

rnaseq_size_factors_path = first_existing([
    "normalize_rpf_counts/rnaseq/rnaseq_size_factors.tsv",
])

normalization_summary_path = first_existing([
    "normalize_rpf_counts/normalization_summary.tsv",
])

matches = read_tsv(checked_matches_path) if checked_matches_path else []
rnaseq_raw = read_count_matrix(rnaseq_raw_path) if rnaseq_raw_path else None
riboseq_raw = read_count_matrix(riboseq_raw_path) if riboseq_raw_path else None
rnaseq_norm = read_count_matrix(rnaseq_norm_path) if rnaseq_norm_path else None
riboseq_norm = read_count_matrix(riboseq_norm_path) if riboseq_norm_path else None

rnaseq_detected = (
    check_status.get("rnaseq_input_detected") is True
    or rnaseq_raw is not None
    or rnaseq_norm is not None
    or len(matches) > 0
)

if not rnaseq_detected:
    status = "SKIPPED"
    message = "No matched RNA-seq branch was detected. The Ribo-seq workflow can continue without translation-efficiency analysis."
    ready_for_te = False
else:
    issues = []

    if not matches:
        issues.append("No matched Ribo-seq/RNA-seq sample pairs were found.")

    if rnaseq_raw is None:
        issues.append("RNA-seq raw count matrix was not found.")

    if rnaseq_norm is None:
        issues.append("RNA-seq normalized count matrix was not found.")

    if riboseq_norm is None:
        issues.append("Ribo-seq normalized count matrix was not found.")

    ready_for_te = (
        len(matches) > 0
        and rnaseq_raw is not None
        and rnaseq_norm is not None
        and riboseq_norm is not None
    )

    if ready_for_te:
        status = "READY"
        message = "Matched RNA-seq branch has counts, normalization, and matched sample pairs for translation-efficiency analysis."
    else:
        status = "WARNING"
        message = "Matched RNA-seq branch was detected, but some expected outputs are missing: " + "; ".join(issues)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "message", "value": message},
    {"metric": "ready_for_translation_efficiency", "value": str(ready_for_te).lower()},
    {"metric": "check_node_status", "value": check_status.get("status", "")},
    {"metric": "matched_pair_count", "value": len(matches)},
    {"metric": "rnaseq_raw_counts", "value": str(rnaseq_raw_path) if rnaseq_raw_path else ""},
    {"metric": "rnaseq_normalized_counts", "value": str(rnaseq_norm_path) if rnaseq_norm_path else ""},
    {"metric": "rnaseq_size_factors", "value": str(rnaseq_size_factors_path) if rnaseq_size_factors_path else ""},
    {"metric": "riboseq_raw_counts", "value": str(riboseq_raw_path) if riboseq_raw_path else ""},
    {"metric": "riboseq_normalized_counts", "value": str(riboseq_norm_path) if riboseq_norm_path else ""},
    {"metric": "rnaseq_raw_sample_count", "value": len(rnaseq_raw["samples"]) if rnaseq_raw else 0},
    {"metric": "rnaseq_raw_feature_count", "value": len(rnaseq_raw["features"]) if rnaseq_raw else 0},
    {"metric": "rnaseq_normalized_sample_count", "value": len(rnaseq_norm["samples"]) if rnaseq_norm else 0},
    {"metric": "rnaseq_normalized_feature_count", "value": len(rnaseq_norm["features"]) if rnaseq_norm else 0},
]

raw_overlap_rows = []
norm_overlap_rows = []

if rnaseq_raw is not None and riboseq_raw is not None:
    ribo_genes = set(riboseq_raw["features"])
    rna_genes = set(rnaseq_raw["features"])
    shared = ribo_genes & rna_genes

    raw_overlap_rows.append({
        "comparison": "raw_counts",
        "riboseq_features": len(ribo_genes),
        "rnaseq_features": len(rna_genes),
        "shared_features": len(shared),
        "riboseq_only_features": len(ribo_genes - rna_genes),
        "rnaseq_only_features": len(rna_genes - ribo_genes),
        "shared_fraction_of_riboseq": f"{len(shared) / len(ribo_genes):.6g}" if ribo_genes else "0",
        "shared_fraction_of_rnaseq": f"{len(shared) / len(rna_genes):.6g}" if rna_genes else "0",
    })

if rnaseq_norm is not None and riboseq_norm is not None:
    ribo_genes = set(riboseq_norm["features"])
    rna_genes = set(rnaseq_norm["features"])
    shared = ribo_genes & rna_genes

    norm_overlap_rows.append({
        "comparison": "normalized_counts",
        "riboseq_features": len(ribo_genes),
        "rnaseq_features": len(rna_genes),
        "shared_features": len(shared),
        "riboseq_only_features": len(ribo_genes - rna_genes),
        "rnaseq_only_features": len(rna_genes - ribo_genes),
        "shared_fraction_of_riboseq": f"{len(shared) / len(ribo_genes):.6g}" if ribo_genes else "0",
        "shared_fraction_of_rnaseq": f"{len(shared) / len(rna_genes):.6g}" if rna_genes else "0",
    })

overlap_rows = raw_overlap_rows + norm_overlap_rows

for row in overlap_rows:
    for key, value in row.items():
        summary_rows.append({
            "metric": f"{row['comparison']}_{key}",
            "value": value,
        })

rnaseq_raw_sample_summary = matrix_sample_summary(rnaseq_raw)
rnaseq_norm_sample_summary = matrix_sample_summary(rnaseq_norm)
rnaseq_top_genes = matrix_gene_summary(rnaseq_norm if rnaseq_norm is not None else rnaseq_raw)[:50]

write_tsv(summary_rows, SUMMARY_TSV, ["metric", "value"])
write_tsv(matches, OUTDIR / "matched_riboseq_rnaseq_samples.tsv")
write_tsv(overlap_rows, TABLEDIR / "riboseq_rnaseq_gene_overlap.tsv")
write_tsv(rnaseq_raw_sample_summary, TABLEDIR / "rnaseq_raw_sample_summary.tsv")
write_tsv(rnaseq_norm_sample_summary, TABLEDIR / "rnaseq_normalized_sample_summary.tsv")
write_tsv(rnaseq_top_genes, TABLEDIR / "top_rnaseq_genes.tsv")

if rnaseq_size_factors_path:
    size_factors = read_tsv(rnaseq_size_factors_path)
    write_tsv(size_factors, TABLEDIR / "rnaseq_size_factors.tsv")
else:
    size_factors = []

if normalization_summary_path:
    normalization_summary = read_tsv(normalization_summary_path)
    write_tsv(normalization_summary, TABLEDIR / "normalization_summary.tsv")
else:
    normalization_summary = []

svg_bar(
    PLOTDIR / "rnaseq_raw_library_sizes.svg",
    "RNA-seq Raw Library Sizes",
    [(row["sample"], row["total_count_or_signal"]) for row in rnaseq_raw_sample_summary],
    "Total raw count",
)

svg_bar(
    PLOTDIR / "rnaseq_detected_genes.svg",
    "RNA-seq Detected Genes",
    [(row["sample"], row["detected_features"]) for row in rnaseq_raw_sample_summary],
    "Detected genes",
)

svg_bar(
    PLOTDIR / "rnaseq_top_genes.svg",
    "Top RNA-seq Genes",
    [
        (row.get("gene_name") or row.get("feature_id"), row.get("mean_count_or_signal"))
        for row in rnaseq_top_genes[:25]
    ],
    "Mean normalized RNA-seq signal",
)

if overlap_rows:
    svg_bar(
        PLOTDIR / "riboseq_rnaseq_gene_overlap.svg",
        "Ribo-seq/RNA-seq Gene Overlap",
        [(row["comparison"], row["shared_features"]) for row in overlap_rows],
        "Shared genes",
    )
else:
    svg_empty(
        PLOTDIR / "riboseq_rnaseq_gene_overlap.svg",
        "Ribo-seq/RNA-seq Gene Overlap",
        "No comparable Ribo-seq and RNA-seq count matrices were found."
    )

payload = {
    "status": status,
    "message": message,
    "ready_for_translation_efficiency": ready_for_te,
    "matched_pair_count": len(matches),
    "rnaseq_raw_counts": str(rnaseq_raw_path) if rnaseq_raw_path else "",
    "rnaseq_normalized_counts": str(rnaseq_norm_path) if rnaseq_norm_path else "",
    "rnaseq_size_factors": str(rnaseq_size_factors_path) if rnaseq_size_factors_path else "",
    "outputs": {
        "summary": str(SUMMARY_TSV),
        "matched_samples": str(OUTDIR / "matched_riboseq_rnaseq_samples.tsv"),
        "gene_overlap": str(TABLEDIR / "riboseq_rnaseq_gene_overlap.tsv"),
        "raw_sample_summary": str(TABLEDIR / "rnaseq_raw_sample_summary.tsv"),
        "normalized_sample_summary": str(TABLEDIR / "rnaseq_normalized_sample_summary.tsv"),
        "top_rnaseq_genes": str(TABLEDIR / "top_rnaseq_genes.tsv"),
        "report": str(REPORT_HTML),
    },
}

with STATUS_JSON.open("w", encoding="utf-8") as fh:
    json.dump(payload, fh, indent=2)

manifest = []
for path in sorted(OUTDIR.rglob("*")):
    if path.is_file():
        manifest.append({
            "path": str(path),
            "exists": True,
            "size_bytes": path.stat().st_size,
        })

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Summarize Matched RNA-seq Branch</title>
  <style>
    body {{ font-family: Arial, Helvetica, sans-serif; margin: 32px; color: #222; }}
    table {{ border-collapse: collapse; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 6px 8px; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 2px 4px; }}
    img {{ max-width: 100%; border: 1px solid #ddd; background: white; }}
    .READY {{ color: #1b7f3a; font-weight: 700; }}
    .WARNING {{ color: #9a6a00; font-weight: 700; }}
    .SKIPPED {{ color: #555; font-weight: 700; }}
  </style>
</head>
<body>
  <h1>Summarize Matched RNA-seq Branch</h1>
  <p>Status: <span class="{escape(status)}">{escape(status)}</span></p>
  <p>{escape(message)}</p>

  <h2>Summary</h2>
  {html_table(summary_rows, ["metric", "value"])}

  <h2>Matched Ribo/RNA Samples</h2>
  {html_table(matches, ["pair_id", "riboseq_sample", "rnaseq_sample", "condition", "source"])}

  <h2>Gene Overlap</h2>
  {html_table(overlap_rows, ["comparison", "riboseq_features", "rnaseq_features", "shared_features", "riboseq_only_features", "rnaseq_only_features"])}

  <h2>Output Tables</h2>
  <ul>
    <li><a href="matched_rnaseq_branch_summary.tsv">matched_rnaseq_branch_summary.tsv</a></li>
    <li><a href="matched_riboseq_rnaseq_samples.tsv">matched_riboseq_rnaseq_samples.tsv</a></li>
    <li><a href="tables/riboseq_rnaseq_gene_overlap.tsv">riboseq_rnaseq_gene_overlap.tsv</a></li>
    <li><a href="tables/rnaseq_raw_sample_summary.tsv">rnaseq_raw_sample_summary.tsv</a></li>
    <li><a href="tables/rnaseq_normalized_sample_summary.tsv">rnaseq_normalized_sample_summary.tsv</a></li>
    <li><a href="tables/top_rnaseq_genes.tsv">top_rnaseq_genes.tsv</a></li>
    <li><a href="matched_rnaseq_branch_status.json">matched_rnaseq_branch_status.json</a></li>
    <li><a href="output_manifest.json">output_manifest.json</a></li>
  </ul>

  <h2>Plots</h2>
  <h3>RNA-seq Raw Library Sizes</h3>
  <img src="plots/rnaseq_raw_library_sizes.svg">

  <h3>RNA-seq Detected Genes</h3>
  <img src="plots/rnaseq_detected_genes.svg">

  <h3>Top RNA-seq Genes</h3>
  <img src="plots/rnaseq_top_genes.svg">

  <h3>Ribo-seq/RNA-seq Gene Overlap</h3>
  <img src="plots/riboseq_rnaseq_gene_overlap.svg">
</body>
</html>
"""

REPORT_HTML.write_text(html, encoding="utf-8")

print(f"Matched RNA-seq branch summary: {status}")
print(message)
print(f"Ready for translation efficiency: {ready_for_te}")
print(f"Matched pairs: {len(matches)}")
print(f"Outputs written to: {OUTDIR}")