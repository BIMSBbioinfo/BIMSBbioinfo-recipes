#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import defaultdict
from datetime import datetime
from pathlib import Path


OUTDIR = Path("summarize_expressed_isoforms")
PLOTS_DIR = OUTDIR / "plots"

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

STANDARDIZED_COUNTS = Path("standardize_isoform_count_matrix/standardized_isoform_counts.tsv")
NORMALIZED_COUNTS = Path("normalize_isoform_counts/deseq2_normalized_isoform_counts.tsv")
COLDATA = Path("standardize_isoform_count_matrix/coldata.tsv")
ISOFORM_METADATA = Path("standardize_isoform_count_matrix/isoform_metadata.tsv")

EXPRESSED_ISOFORMS = OUTDIR / "expressed_isoforms.tsv"
HIGH_CONFIDENCE_ISOFORMS = OUTDIR / "high_confidence_expressed_isoforms.tsv"
GENE_EXPRESSION_SUMMARY = OUTDIR / "gene_expression_summary.tsv"
DOMINANT_ISOFORMS = OUTDIR / "dominant_isoforms_by_gene.tsv"
CONDITION_EXPRESSION_SUMMARY = OUTDIR / "condition_expression_summary.tsv"
EXPRESSION_THRESHOLDS = OUTDIR / "expression_thresholds.tsv"
SUMMARY_JSON = OUTDIR / "expressed_isoform_summary.json"
REPORT_HTML = OUTDIR / "report.html"

MIN_TOTAL_COUNT = 10
MIN_SAMPLES_DETECTED = 2
MIN_NORMALIZED_COUNT = 5.0
HIGH_CONF_TOTAL_COUNT = 50
HIGH_CONF_SAMPLES_DETECTED = 3


def read_tsv(path, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            raise SystemExit(f"Required table does not exist: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def as_float(value, default=0.0):
    try:
        return float(value)
    except Exception:
        return default


def median(values):
    values = sorted(float(value) for value in values)
    if not values:
        return 0.0
    mid = len(values) // 2
    if len(values) % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2


def svg_barplot(path, rows, label_col, value_col, title, y_label, color):
    width = 1000
    height = 540
    margin_left = 130
    margin_right = 40
    margin_top = 60
    margin_bottom = 130
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    values = [as_float(row.get(value_col, 0)) for row in rows]
    max_value = max(values + [1.0])
    slot = plot_width / max(1, len(rows))
    bar_width = max(12, min(70, slot * 0.65))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="20">{html.escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<text x="30" y="{margin_top + plot_height / 2}" text-anchor="middle" transform="rotate(-90 30 {margin_top + plot_height / 2})" font-family="Arial" font-size="14">{html.escape(y_label)}</text>',
    ]

    for i, row in enumerate(rows):
        label = str(row.get(label_col, ""))
        value = as_float(row.get(value_col, 0))
        x = margin_left + i * slot + (slot - bar_width) / 2
        bar_height = value / max_value * plot_height if max_value else 0
        y = margin_top + plot_height - bar_height

        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f} {margin_top + plot_height + 18})" '
            f'font-family="Arial" font-size="12">{html.escape(label)}</text>'
        )

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def svg_histogram(path, values, title, x_label, color):
    width = 900
    height = 520
    margin_left = 100
    margin_right = 40
    margin_top = 60
    margin_bottom = 90
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    values = [float(value) for value in values if value is not None]
    if not values:
        values = [0.0]

    bins = 20
    min_value = min(values)
    max_value = max(values)

    if min_value == max_value:
        max_value = min_value + 1.0

    counts = [0 for _ in range(bins)]

    for value in values:
        idx = int((value - min_value) / (max_value - min_value) * bins)
        idx = max(0, min(bins - 1, idx))
        counts[idx] += 1

    max_count = max(counts + [1])
    bar_width = plot_width / bins * 0.85

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="20">{html.escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<text x="{width / 2}" y="{height - 25}" text-anchor="middle" font-family="Arial" font-size="14">{html.escape(x_label)}</text>',
    ]

    for i, count in enumerate(counts):
        x = margin_left + i * (plot_width / bins)
        bar_height = count / max_count * plot_height if max_count else 0
        y = margin_top + plot_height - bar_height
        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


count_fields, count_rows = read_tsv(STANDARDIZED_COUNTS, required=True)
normalized_fields, normalized_rows = read_tsv(NORMALIZED_COUNTS, required=False)
coldata_fields, coldata_rows = read_tsv(COLDATA, required=True)
metadata_fields, metadata_rows = read_tsv(ISOFORM_METADATA, required=False)

if "sample" not in coldata_fields:
    raise SystemExit("coldata.tsv must contain sample column")

sample_order = [row["sample"] for row in coldata_rows if row.get("sample")]
if not sample_order:
    raise SystemExit("No samples found in coldata.tsv")

condition_col = None
for candidate in ["condition", "sample_type", "group", "treatment"]:
    if candidate in coldata_fields:
        condition_col = candidate
        break

condition_by_sample = {
    row["sample"]: row.get(condition_col, "unspecified") if condition_col else "unspecified"
    for row in coldata_rows
    if row.get("sample")
}

metadata_by_isoform = {}
for row in metadata_rows:
    isoform_id = row.get("isoform_id", row.get("transcript_id", ""))
    if isoform_id:
        metadata_by_isoform[isoform_id] = row

normalized_by_isoform = {}
for row in normalized_rows:
    isoform_id = row.get("isoform_id", "")
    if isoform_id:
        normalized_by_isoform[isoform_id] = {
            sample: as_float(row.get(sample, 0.0))
            for sample in sample_order
        }

expressed_rows = []
high_confidence_rows = []
all_total_counts = []
gene_summary = defaultdict(lambda: {
    "gene_id": "",
    "gene_name": "",
    "isoform_count": 0,
    "expressed_isoform_count": 0,
    "high_confidence_isoform_count": 0,
    "total_count": 0.0,
    "max_isoform_total_count": 0.0,
    "dominant_isoform_id": "",
})

condition_summary = defaultdict(lambda: {
    "condition": "",
    "sample_count": 0,
    "expressed_isoform_count_sum": 0,
    "high_confidence_isoform_count_sum": 0,
})

condition_samples = defaultdict(list)
for sample in sample_order:
    condition_samples[condition_by_sample.get(sample, "unspecified")].append(sample)

for condition, samples in condition_samples.items():
    condition_summary[condition]["condition"] = condition
    condition_summary[condition]["sample_count"] = len(samples)

for row in count_rows:
    isoform_id = row.get("isoform_id", row.get("transcript_id", row.get("feature_id", "")))
    if not isoform_id:
        continue

    metadata = metadata_by_isoform.get(isoform_id, {})
    gene_id = row.get("gene_id", metadata.get("gene_id", ""))
    gene_name = row.get("gene_name", metadata.get("gene_name", metadata.get("gene_symbol", "")))
    transcript_length = row.get("transcript_length", row.get("length", metadata.get("transcript_length", metadata.get("length", ""))))

    counts = {sample: as_float(row.get(sample, 0.0)) for sample in sample_order}
    normalized = normalized_by_isoform.get(isoform_id, {})

    total_count = sum(counts.values())
    max_count = max(counts.values()) if counts else 0.0
    mean_count = total_count / len(sample_order) if sample_order else 0.0
    detected_samples = sum(1 for value in counts.values() if value > 0)
    samples_above_threshold = sum(1 for value in counts.values() if value >= MIN_TOTAL_COUNT)

    normalized_values = [normalized.get(sample, 0.0) for sample in sample_order]
    max_normalized = max(normalized_values) if normalized_values else 0.0
    mean_normalized = sum(normalized_values) / len(normalized_values) if normalized_values else 0.0
    samples_normalized_above_threshold = sum(1 for value in normalized_values if value >= MIN_NORMALIZED_COUNT)

    expressed = (
        total_count >= MIN_TOTAL_COUNT and
        detected_samples >= MIN_SAMPLES_DETECTED and
        samples_normalized_above_threshold >= 1
    )

    high_confidence = (
        total_count >= HIGH_CONF_TOTAL_COUNT and
        detected_samples >= HIGH_CONF_SAMPLES_DETECTED and
        max_normalized >= MIN_NORMALIZED_COUNT
    )

    all_total_counts.append(total_count)

    gene_key = gene_id or gene_name or "unannotated"
    gene_summary[gene_key]["gene_id"] = gene_id
    gene_summary[gene_key]["gene_name"] = gene_name
    gene_summary[gene_key]["isoform_count"] += 1
    gene_summary[gene_key]["total_count"] += total_count

    if expressed:
        gene_summary[gene_key]["expressed_isoform_count"] += 1

    if high_confidence:
        gene_summary[gene_key]["high_confidence_isoform_count"] += 1

    if total_count > gene_summary[gene_key]["max_isoform_total_count"]:
        gene_summary[gene_key]["max_isoform_total_count"] = total_count
        gene_summary[gene_key]["dominant_isoform_id"] = isoform_id

    row_out = {
        "isoform_id": isoform_id,
        "gene_id": gene_id,
        "gene_name": gene_name,
        "transcript_length": transcript_length,
        "total_count": int(total_count),
        "mean_count": f"{mean_count:.6f}",
        "max_count": int(max_count),
        "detected_samples": detected_samples,
        "samples_above_count_threshold": samples_above_threshold,
        "mean_normalized_count": f"{mean_normalized:.6f}",
        "max_normalized_count": f"{max_normalized:.6f}",
        "samples_above_normalized_threshold": samples_normalized_above_threshold,
        "expressed": "yes" if expressed else "no",
        "high_confidence": "yes" if high_confidence else "no",
    }

    if expressed:
        expressed_rows.append(row_out)

    if high_confidence:
        high_confidence_rows.append(row_out)

    for condition, samples in condition_samples.items():
        condition_detected = any(counts.get(sample, 0.0) > 0 for sample in samples)
        condition_high = any(counts.get(sample, 0.0) >= MIN_TOTAL_COUNT for sample in samples)

        if condition_detected and expressed:
            condition_summary[condition]["expressed_isoform_count_sum"] += 1

        if condition_high and high_confidence:
            condition_summary[condition]["high_confidence_isoform_count_sum"] += 1

expressed_rows.sort(key=lambda row: (-as_float(row["total_count"]), row["isoform_id"]))
high_confidence_rows.sort(key=lambda row: (-as_float(row["total_count"]), row["isoform_id"]))

gene_rows = []
dominant_rows = []

for gene_key, summary in gene_summary.items():
    gene_rows.append({
        "gene_id": summary["gene_id"],
        "gene_name": summary["gene_name"],
        "isoform_count": summary["isoform_count"],
        "expressed_isoform_count": summary["expressed_isoform_count"],
        "high_confidence_isoform_count": summary["high_confidence_isoform_count"],
        "total_count": int(summary["total_count"]),
        "dominant_isoform_id": summary["dominant_isoform_id"],
        "dominant_isoform_total_count": int(summary["max_isoform_total_count"]),
    })

    if summary["dominant_isoform_id"]:
        dominant_rows.append({
            "gene_id": summary["gene_id"],
            "gene_name": summary["gene_name"],
            "dominant_isoform_id": summary["dominant_isoform_id"],
            "dominant_isoform_total_count": int(summary["max_isoform_total_count"]),
            "gene_total_count": int(summary["total_count"]),
            "dominant_isoform_fraction": f"{summary['max_isoform_total_count'] / summary['total_count']:.6f}" if summary["total_count"] > 0 else "0.000000",
        })

gene_rows.sort(key=lambda row: (-as_float(row["total_count"]), row["gene_id"], row["gene_name"]))
dominant_rows.sort(key=lambda row: (-as_float(row["dominant_isoform_total_count"]), row["gene_id"], row["gene_name"]))

condition_rows = []
for condition, summary in sorted(condition_summary.items()):
    condition_rows.append({
        "condition": condition,
        "sample_count": summary["sample_count"],
        "expressed_isoform_count": summary["expressed_isoform_count_sum"],
        "high_confidence_isoform_count": summary["high_confidence_isoform_count_sum"],
    })

threshold_rows = [
    {"parameter": "min_total_count", "value": MIN_TOTAL_COUNT},
    {"parameter": "min_samples_detected", "value": MIN_SAMPLES_DETECTED},
    {"parameter": "min_normalized_count", "value": MIN_NORMALIZED_COUNT},
    {"parameter": "high_conf_total_count", "value": HIGH_CONF_TOTAL_COUNT},
    {"parameter": "high_conf_samples_detected", "value": HIGH_CONF_SAMPLES_DETECTED},
]

expressed_fields = [
    "isoform_id",
    "gene_id",
    "gene_name",
    "transcript_length",
    "total_count",
    "mean_count",
    "max_count",
    "detected_samples",
    "samples_above_count_threshold",
    "mean_normalized_count",
    "max_normalized_count",
    "samples_above_normalized_threshold",
    "expressed",
    "high_confidence",
]

write_tsv(EXPRESSED_ISOFORMS, expressed_rows, expressed_fields)
write_tsv(HIGH_CONFIDENCE_ISOFORMS, high_confidence_rows, expressed_fields)
write_tsv(
    GENE_EXPRESSION_SUMMARY,
    gene_rows,
    [
        "gene_id",
        "gene_name",
        "isoform_count",
        "expressed_isoform_count",
        "high_confidence_isoform_count",
        "total_count",
        "dominant_isoform_id",
        "dominant_isoform_total_count",
    ],
)
write_tsv(
    DOMINANT_ISOFORMS,
    dominant_rows,
    [
        "gene_id",
        "gene_name",
        "dominant_isoform_id",
        "dominant_isoform_total_count",
        "gene_total_count",
        "dominant_isoform_fraction",
    ],
)
write_tsv(
    CONDITION_EXPRESSION_SUMMARY,
    condition_rows,
    [
        "condition",
        "sample_count",
        "expressed_isoform_count",
        "high_confidence_isoform_count",
    ],
)
write_tsv(EXPRESSION_THRESHOLDS, threshold_rows, ["parameter", "value"])

dominant_plot = PLOTS_DIR / "top_dominant_isoforms.svg"
gene_plot = PLOTS_DIR / "top_expressed_genes.svg"
distribution_plot = PLOTS_DIR / "isoform_total_count_distribution.svg"

svg_barplot(
    dominant_plot,
    dominant_rows[:20],
    "dominant_isoform_id",
    "dominant_isoform_total_count",
    "Top dominant isoforms",
    "Total count",
    "#4C78A8",
)

svg_barplot(
    gene_plot,
    gene_rows[:20],
    "gene_name",
    "total_count",
    "Top expressed genes",
    "Total isoform count",
    "#54A24B",
)

svg_histogram(
    distribution_plot,
    [math.log10(value + 1) for value in all_total_counts],
    "Isoform total count distribution",
    "log10(total count + 1)",
    "#F58518",
)

summary = {
    "status": "PASS",
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "sample_count": len(sample_order),
    "input_isoform_count": len(count_rows),
    "expressed_isoform_count": len(expressed_rows),
    "high_confidence_isoform_count": len(high_confidence_rows),
    "gene_count": len(gene_rows),
    "genes_with_expressed_isoforms": sum(1 for row in gene_rows if int(row["expressed_isoform_count"]) > 0),
    "outputs": {
        "expressed_isoforms": str(EXPRESSED_ISOFORMS),
        "high_confidence_expressed_isoforms": str(HIGH_CONFIDENCE_ISOFORMS),
        "gene_expression_summary": str(GENE_EXPRESSION_SUMMARY),
        "dominant_isoforms_by_gene": str(DOMINANT_ISOFORMS),
        "condition_expression_summary": str(CONDITION_EXPRESSION_SUMMARY),
        "expression_thresholds": str(EXPRESSION_THRESHOLDS),
        "top_dominant_isoforms_plot": str(dominant_plot),
        "top_expressed_genes_plot": str(gene_plot),
        "isoform_total_count_distribution_plot": str(distribution_plot),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

condition_rows_html = []
for row in condition_rows:
    condition_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['sample_count']))}</td>"
        f"<td>{html.escape(str(row['expressed_isoform_count']))}</td>"
        f"<td>{html.escape(str(row['high_confidence_isoform_count']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Expressed isoforms summary</title>
</head>
<body>
  <h1>Expressed isoforms summary</h1>
  <ul>
    <li>Status: <code>PASS</code></li>
    <li>Input isoforms: <code>{len(count_rows)}</code></li>
    <li>Expressed isoforms: <code>{len(expressed_rows)}</code></li>
    <li>High-confidence expressed isoforms: <code>{len(high_confidence_rows)}</code></li>
    <li>Genes: <code>{len(gene_rows)}</code></li>
    <li>Genes with expressed isoforms: <code>{summary["genes_with_expressed_isoforms"]}</code></li>
  </ul>

  <h2>Condition summary</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr>
      <th>Condition</th>
      <th>Samples</th>
      <th>Expressed isoforms</th>
      <th>High-confidence expressed isoforms</th>
    </tr>
    {''.join(condition_rows_html)}
  </table>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/top_dominant_isoforms.svg">Top dominant isoforms</a></li>
    <li><a href="plots/top_expressed_genes.svg">Top expressed genes</a></li>
    <li><a href="plots/isoform_total_count_distribution.svg">Isoform total count distribution</a></li>
  </ul>

  <h2>Output tables</h2>
  <ul>
    <li><a href="expressed_isoforms.tsv">expressed_isoforms.tsv</a></li>
    <li><a href="high_confidence_expressed_isoforms.tsv">high_confidence_expressed_isoforms.tsv</a></li>
    <li><a href="gene_expression_summary.tsv">gene_expression_summary.tsv</a></li>
    <li><a href="dominant_isoforms_by_gene.tsv">dominant_isoforms_by_gene.tsv</a></li>
    <li><a href="condition_expression_summary.tsv">condition_expression_summary.tsv</a></li>
    <li><a href="expression_thresholds.tsv">expression_thresholds.tsv</a></li>
    <li><a href="expressed_isoform_summary.json">expressed_isoform_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Summarized expressed isoforms.")
print(f"Input isoforms: {len(count_rows)}")
print(f"Expressed isoforms: {len(expressed_rows)}")
print(f"High-confidence expressed isoforms: {len(high_confidence_rows)}")
print(f"Outputs written to: {OUTDIR}")