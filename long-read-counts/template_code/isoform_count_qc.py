#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
import statistics
from datetime import datetime
from pathlib import Path


OUTDIR = Path("isoform_count_qc")
PLOTS_DIR = OUTDIR / "plots"

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

STANDARDIZED_COUNTS = Path("standardize_isoform_count_matrix/standardized_isoform_counts.tsv")
DESEQ2_COUNTS = Path("standardize_isoform_count_matrix/deseq2_isoform_count_matrix.tsv")
COLDATA = Path("standardize_isoform_count_matrix/coldata.tsv")
ISOFORM_METADATA = Path("standardize_isoform_count_matrix/isoform_metadata.tsv")
NORMALIZED_COUNTS = Path("normalize_isoform_counts/deseq2_normalized_isoform_counts.tsv")

SAMPLE_QC = OUTDIR / "sample_qc_summary.tsv"
ISOFORM_QC = OUTDIR / "isoform_qc_summary.tsv"
CONDITION_QC = OUTDIR / "condition_qc_summary.tsv"
CORRELATION_MATRIX = OUTDIR / "sample_correlation_matrix.tsv"
THRESHOLD_SUMMARY = OUTDIR / "expression_threshold_summary.tsv"
TOP_ISOFORMS = OUTDIR / "top_isoforms_by_total_count.tsv"
QC_ISSUES = OUTDIR / "qc_issues.csv"
SUMMARY_JSON = OUTDIR / "qc_summary.json"
REPORT_HTML = OUTDIR / "report.html"


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def read_tsv(path, label, issues, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, str(path), "File does not exist")
        return [], []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if reader.fieldnames is None:
                add_issue(issues, "ERROR", label, str(path), "Table has no header")
                return [], []

            rows = [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]

        return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "ERROR", label, str(path), f"Could not read table: {exc}")
        return [], []


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def as_float(value, default=0.0):
    try:
        return float(value)
    except Exception:
        return default


def median(values):
    values = [float(value) for value in values if value is not None]
    if not values:
        return 0.0
    return statistics.median(values)


def pearson(x, y):
    if len(x) != len(y) or len(x) < 2:
        return 0.0

    mean_x = sum(x) / len(x)
    mean_y = sum(y) / len(y)

    num = sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y))
    den_x = math.sqrt(sum((a - mean_x) ** 2 for a in x))
    den_y = math.sqrt(sum((b - mean_y) ** 2 for b in y))

    if den_x == 0 or den_y == 0:
        return 0.0

    return num / (den_x * den_y)


def svg_barplot(path, rows, label_col, value_col, title, y_label, color):
    width = 1000
    height = 520
    margin_left = 120
    margin_right = 40
    margin_top = 60
    margin_bottom = 120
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

    for tick in range(0, 6):
        value = max_value * tick / 5
        y = margin_top + plot_height - (value / max_value * plot_height)
        parts.append(f'<line x1="{margin_left - 5}" y1="{y:.2f}" x2="{margin_left}" y2="{y:.2f}" stroke="#333"/>')
        parts.append(f'<text x="{margin_left - 10}" y="{y + 4:.2f}" text-anchor="end" font-family="Arial" font-size="11">{value:.1f}</text>')
        parts.append(f'<line x1="{margin_left}" y1="{y:.2f}" x2="{margin_left + plot_width}" y2="{y:.2f}" stroke="#e6e6e6"/>')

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
        idx = min(bins - 1, max(0, idx))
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

    parts.append(f'<text x="{margin_left}" y="{margin_top + plot_height + 20}" font-family="Arial" font-size="11">{min_value:.2f}</text>')
    parts.append(f'<text x="{margin_left + plot_width}" y="{margin_top + plot_height + 20}" text-anchor="end" font-family="Arial" font-size="11">{max_value:.2f}</text>')
    parts.append("</svg>")

    Path(path).write_text("\n".join(parts), encoding="utf-8")


def svg_heatmap(path, samples, matrix):
    cell = 62
    margin_left = 150
    margin_top = 120
    width = margin_left + len(samples) * cell + 80
    height = margin_top + len(samples) * cell + 80

    def color(value):
        value = max(-1.0, min(1.0, value))
        scaled = (value + 1.0) / 2.0
        red = int(255 * (1 - scaled) + 60 * scaled)
        green = int(80 * (1 - scaled) + 150 * scaled)
        blue = int(80 * (1 - scaled) + 220 * scaled)
        return f"rgb({red},{green},{blue})"

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="20">Sample correlation heatmap</text>',
    ]

    for i, sample in enumerate(samples):
        x = margin_left + i * cell + cell / 2
        parts.append(
            f'<text x="{x:.2f}" y="{margin_top - 12}" text-anchor="end" '
            f'transform="rotate(-45 {x:.2f} {margin_top - 12})" '
            f'font-family="Arial" font-size="11">{html.escape(sample)}</text>'
        )

        y = margin_top + i * cell + cell / 2 + 4
        parts.append(f'<text x="{margin_left - 10}" y="{y:.2f}" text-anchor="end" font-family="Arial" font-size="11">{html.escape(sample)}</text>')

    for i, sample_i in enumerate(samples):
        for j, sample_j in enumerate(samples):
            value = matrix.get(sample_i, {}).get(sample_j, 0.0)
            x = margin_left + j * cell
            y = margin_top + i * cell
            parts.append(f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{color(value)}" stroke="white"/>')
            parts.append(
                f'<text x="{x + cell / 2}" y="{y + cell / 2 + 4}" text-anchor="middle" '
                f'font-family="Arial" font-size="11" fill="black">{value:.2f}</text>'
            )

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


issues = []

count_fields, count_rows = read_tsv(STANDARDIZED_COUNTS, "STANDARDIZED_COUNTS", issues, required=True)
deseq2_fields, deseq2_rows = read_tsv(DESEQ2_COUNTS, "DESEQ2_COUNTS", issues, required=True)
coldata_fields, coldata_rows = read_tsv(COLDATA, "COLDATA", issues, required=True)
normalized_fields, normalized_rows = read_tsv(NORMALIZED_COUNTS, "NORMALIZED_COUNTS", issues, required=False)
metadata_fields, metadata_rows = read_tsv(ISOFORM_METADATA, "ISOFORM_METADATA", issues, required=False)

if "sample" not in coldata_fields:
    add_issue(issues, "ERROR", "COLDATA", str(COLDATA), "coldata.tsv must contain a sample column")

sample_order = [row.get("sample", "") for row in coldata_rows if row.get("sample", "")]

if not sample_order:
    add_issue(issues, "ERROR", "COLDATA", str(COLDATA), "No samples found in coldata")

missing_samples = [sample for sample in sample_order if sample not in count_fields]
if missing_samples:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_MATCHING",
        "counts_vs_coldata",
        "Samples missing from standardized count matrix: " + ", ".join(missing_samples),
    )

condition_by_sample = {}
condition_col = None

for candidate in ["condition", "sample_type", "group", "treatment"]:
    if candidate in coldata_fields:
        condition_col = candidate
        break

for row in coldata_rows:
    sample = row.get("sample", "")
    condition_by_sample[sample] = row.get(condition_col, "") if condition_col else ""

isoform_rows = []
sample_totals = {sample: 0.0 for sample in sample_order}
sample_detected = {sample: 0 for sample in sample_order}
sample_positive_values = {sample: [] for sample in sample_order}

for row in count_rows:
    isoform_id = row.get("isoform_id", row.get("transcript_id", row.get("feature_id", "")))
    gene_id = row.get("gene_id", "")
    gene_name = row.get("gene_name", "")
    transcript_length = row.get("transcript_length", row.get("length", ""))

    counts = {}
    total_count = 0.0
    detected_samples = 0

    for sample in sample_order:
        value = as_float(row.get(sample, 0), 0.0)
        counts[sample] = value
        total_count += value
        sample_totals[sample] += value

        if value > 0:
            detected_samples += 1
            sample_detected[sample] += 1
            sample_positive_values[sample].append(value)

    isoform_rows.append({
        "isoform_id": isoform_id,
        "gene_id": gene_id,
        "gene_name": gene_name,
        "transcript_length": transcript_length,
        "total_count": total_count,
        "mean_count": total_count / len(sample_order) if sample_order else 0.0,
        "max_count": max(counts.values()) if counts else 0.0,
        "detected_samples": detected_samples,
        "detected_fraction": detected_samples / len(sample_order) if sample_order else 0.0,
        "counts": counts,
    })

if not isoform_rows:
    add_issue(issues, "ERROR", "STANDARDIZED_COUNTS", str(STANDARDIZED_COUNTS), "No isoform rows found")

sample_qc_rows = []

median_total = median(sample_totals.values())
median_detected = median(sample_detected.values())

for sample in sample_order:
    total = sample_totals[sample]
    detected = sample_detected[sample]
    positive_values = sample_positive_values[sample]

    row = {
        "sample": sample,
        "condition": condition_by_sample.get(sample, ""),
        "total_counts": int(total),
        "detected_isoforms": detected,
        "median_positive_count": f"{median(positive_values):.4f}" if positive_values else "0.0000",
        "mean_positive_count": f"{(sum(positive_values) / len(positive_values)):.4f}" if positive_values else "0.0000",
        "fraction_of_median_library_size": f"{(total / median_total):.4f}" if median_total > 0 else "0.0000",
        "fraction_of_median_detected_isoforms": f"{(detected / median_detected):.4f}" if median_detected > 0 else "0.0000",
    }

    sample_qc_rows.append(row)

    if median_total > 0 and total < 0.5 * median_total:
        add_issue(
            issues,
            "WARNING",
            "SAMPLE_QC",
            sample,
            "Library size is below 50% of the median library size",
        )

    if median_detected > 0 and detected < 0.5 * median_detected:
        add_issue(
            issues,
            "WARNING",
            "SAMPLE_QC",
            sample,
            "Detected isoform count is below 50% of the median detected isoform count",
        )

isoform_qc_rows = []

for row in isoform_rows:
    isoform_qc_rows.append({
        "isoform_id": row["isoform_id"],
        "gene_id": row["gene_id"],
        "gene_name": row["gene_name"],
        "transcript_length": row["transcript_length"],
        "total_count": int(row["total_count"]),
        "mean_count": f"{row['mean_count']:.6f}",
        "max_count": int(row["max_count"]),
        "detected_samples": row["detected_samples"],
        "detected_fraction": f"{row['detected_fraction']:.6f}",
    })

isoform_qc_rows.sort(key=lambda row: (-as_float(row["total_count"]), row["isoform_id"]))

condition_summary = {}

for sample in sample_order:
    condition = condition_by_sample.get(sample, "") or "unspecified"
    condition_summary.setdefault(condition, {
        "condition": condition,
        "sample_count": 0,
        "total_counts": 0.0,
        "detected_isoforms_sum": 0,
    })

    condition_summary[condition]["sample_count"] += 1
    condition_summary[condition]["total_counts"] += sample_totals[sample]
    condition_summary[condition]["detected_isoforms_sum"] += sample_detected[sample]

condition_qc_rows = []

for condition, row in sorted(condition_summary.items()):
    sample_count = row["sample_count"]
    condition_qc_rows.append({
        "condition": condition,
        "sample_count": sample_count,
        "mean_total_counts": f"{row['total_counts'] / sample_count:.4f}" if sample_count else "0.0000",
        "mean_detected_isoforms": f"{row['detected_isoforms_sum'] / sample_count:.4f}" if sample_count else "0.0000",
    })

threshold_rows = []

for threshold in [1, 5, 10, 20, 50, 100]:
    for min_samples in [1, 2, 3]:
        passing = 0

        for isoform in isoform_rows:
            detected = sum(1 for sample in sample_order if isoform["counts"].get(sample, 0) >= threshold)
            if detected >= min_samples:
                passing += 1

        threshold_rows.append({
            "count_threshold": threshold,
            "minimum_samples": min_samples,
            "passing_isoforms": passing,
            "passing_fraction": f"{passing / len(isoform_rows):.6f}" if isoform_rows else "0.000000",
        })

top_isoforms = isoform_qc_rows[:50]

library_size_plot = PLOTS_DIR / "library_size.svg"
detected_isoforms_plot = PLOTS_DIR / "detected_isoforms.svg"
count_distribution_plot = PLOTS_DIR / "isoform_total_count_distribution.svg"
correlation_plot = PLOTS_DIR / "sample_correlation_heatmap.svg"

svg_barplot(
    library_size_plot,
    sample_qc_rows,
    "sample",
    "total_counts",
    "Library size by sample",
    "Total isoform counts",
    "#4C78A8",
)

svg_barplot(
    detected_isoforms_plot,
    sample_qc_rows,
    "sample",
    "detected_isoforms",
    "Detected isoforms by sample",
    "Detected isoforms",
    "#54A24B",
)

svg_histogram(
    count_distribution_plot,
    [math.log10(row["total_count"] + 1) for row in isoform_rows],
    "Isoform total count distribution",
    "log10(total count + 1)",
    "#F58518",
)

normalized_map = {}

if normalized_rows and normalized_fields:
    for row in normalized_rows:
        isoform_id = row.get("isoform_id", "")
        if isoform_id:
            normalized_map[isoform_id] = {
                sample: as_float(row.get(sample, 0), 0.0)
                for sample in sample_order
            }

log_vectors = {sample: [] for sample in sample_order}

for isoform in isoform_rows:
    isoform_id = isoform["isoform_id"]

    if normalized_map:
        values = normalized_map.get(isoform_id, {})
        for sample in sample_order:
            log_vectors[sample].append(math.log2(values.get(sample, 0.0) + 1.0))
    else:
        for sample in sample_order:
            total = sample_totals[sample]
            cpm = isoform["counts"].get(sample, 0.0) / total * 1000000 if total > 0 else 0.0
            log_vectors[sample].append(math.log2(cpm + 1.0))

correlation_rows = []
correlation_nested = {}

for sample_i in sample_order:
    correlation_nested[sample_i] = {}

    for sample_j in sample_order:
        corr = pearson(log_vectors[sample_i], log_vectors[sample_j])
        correlation_nested[sample_i][sample_j] = corr

    row = {"sample": sample_i}
    for sample_j in sample_order:
        row[sample_j] = f"{correlation_nested[sample_i][sample_j]:.6f}"
    correlation_rows.append(row)

svg_heatmap(correlation_plot, sample_order, correlation_nested)

write_tsv(
    SAMPLE_QC,
    sample_qc_rows,
    [
        "sample",
        "condition",
        "total_counts",
        "detected_isoforms",
        "median_positive_count",
        "mean_positive_count",
        "fraction_of_median_library_size",
        "fraction_of_median_detected_isoforms",
    ],
)

write_tsv(
    ISOFORM_QC,
    isoform_qc_rows,
    [
        "isoform_id",
        "gene_id",
        "gene_name",
        "transcript_length",
        "total_count",
        "mean_count",
        "max_count",
        "detected_samples",
        "detected_fraction",
    ],
)

write_tsv(
    CONDITION_QC,
    condition_qc_rows,
    [
        "condition",
        "sample_count",
        "mean_total_counts",
        "mean_detected_isoforms",
    ],
)

write_tsv(
    THRESHOLD_SUMMARY,
    threshold_rows,
    [
        "count_threshold",
        "minimum_samples",
        "passing_isoforms",
        "passing_fraction",
    ],
)

write_tsv(
    TOP_ISOFORMS,
    top_isoforms,
    [
        "isoform_id",
        "gene_id",
        "gene_name",
        "transcript_length",
        "total_count",
        "mean_count",
        "max_count",
        "detected_samples",
        "detected_fraction",
    ],
)

write_tsv(CORRELATION_MATRIX, correlation_rows, ["sample"] + sample_order)

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "item": "",
        "message": "No isoform count QC issues found",
    })

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(QC_ISSUES, issues, ["level", "source", "item", "message"])

summary = {
    "status": status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "sample_count": len(sample_order),
    "isoform_count": len(isoform_rows),
    "median_library_size": median_total,
    "median_detected_isoforms": median_detected,
    "warning_count": warning_count,
    "error_count": error_count,
    "used_normalized_counts_for_correlation": bool(normalized_map),
    "outputs": {
        "sample_qc_summary": str(SAMPLE_QC),
        "isoform_qc_summary": str(ISOFORM_QC),
        "condition_qc_summary": str(CONDITION_QC),
        "sample_correlation_matrix": str(CORRELATION_MATRIX),
        "expression_threshold_summary": str(THRESHOLD_SUMMARY),
        "top_isoforms_by_total_count": str(TOP_ISOFORMS),
        "qc_issues": str(QC_ISSUES),
        "library_size_plot": str(library_size_plot),
        "detected_isoforms_plot": str(detected_isoforms_plot),
        "count_distribution_plot": str(count_distribution_plot),
        "correlation_heatmap": str(correlation_plot),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_rows_html = []
for row in sample_qc_rows:
    sample_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['total_counts']))}</td>"
        f"<td>{html.escape(str(row['detected_isoforms']))}</td>"
        f"<td>{html.escape(str(row['fraction_of_median_library_size']))}</td>"
        f"<td>{html.escape(str(row['fraction_of_median_detected_isoforms']))}</td>"
        "</tr>"
    )

issue_rows_html = []
for issue in issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(issue['level']))}</td>"
        f"<td>{html.escape(str(issue['source']))}</td>"
        f"<td>{html.escape(str(issue['item']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Isoform Count QC</title>
</head>
<body>
  <h1>Isoform Count QC</h1>
  <ul>
    <li>Status: <code>{html.escape(status)}</code></li>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Isoforms: <code>{len(isoform_rows)}</code></li>
    <li>Median library size: <code>{median_total:.2f}</code></li>
    <li>Median detected isoforms: <code>{median_detected:.2f}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/library_size.svg">Library size by sample</a></li>
    <li><a href="plots/detected_isoforms.svg">Detected isoforms by sample</a></li>
    <li><a href="plots/isoform_total_count_distribution.svg">Isoform total count distribution</a></li>
    <li><a href="plots/sample_correlation_heatmap.svg">Sample correlation heatmap</a></li>
  </ul>

  <h2>Sample QC</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr>
      <th>Sample</th>
      <th>Condition</th>
      <th>Total counts</th>
      <th>Detected isoforms</th>
      <th>Library size / median</th>
      <th>Detected isoforms / median</th>
    </tr>
    {''.join(sample_rows_html)}
  </table>

  <h2>Issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="sample_qc_summary.tsv">sample_qc_summary.tsv</a></li>
    <li><a href="isoform_qc_summary.tsv">isoform_qc_summary.tsv</a></li>
    <li><a href="condition_qc_summary.tsv">condition_qc_summary.tsv</a></li>
    <li><a href="sample_correlation_matrix.tsv">sample_correlation_matrix.tsv</a></li>
    <li><a href="expression_threshold_summary.tsv">expression_threshold_summary.tsv</a></li>
    <li><a href="top_isoforms_by_total_count.tsv">top_isoforms_by_total_count.tsv</a></li>
    <li><a href="qc_issues.csv">qc_issues.csv</a></li>
    <li><a href="qc_summary.json">qc_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Isoform count QC complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_order)}")
print(f"Isoforms: {len(isoform_rows)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Isoform count QC failed. See isoform_count_qc/qc_issues.csv"
    )