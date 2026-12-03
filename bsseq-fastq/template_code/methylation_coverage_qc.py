#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("methylation_coverage_qc")
PLOTS_DIR = OUTDIR / "plots"

VALIDATED_TOTAL_MATRIX = Path("validate_methylation_count_data/validated_total_coverage_matrix.tsv")
VALIDATED_PERCENT_MATRIX = Path("validate_methylation_count_data/validated_percent_methylation_matrix.tsv")
VALIDATED_ANNOTATION = Path("validate_methylation_count_data/validated_cytosine_annotation.tsv")
SAMPLE_VALIDATION_SUMMARY = Path("validate_methylation_count_data/sample_validation_summary.tsv")
CONTEXT_SUMMARY = Path("validate_methylation_count_data/context_methylation_summary.tsv")
COLDATA = Path("validate_methylation_count_data/coldata.tsv")

LOW_COVERAGE_5X_FRACTION_WARNING = 0.50
HIGH_MISSINGNESS_WARNING = 0.50
LOW_MEAN_COVERAGE_WARNING = 5.0

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader], list(reader.fieldnames or [])


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def parse_float(value):
    value = str(value).strip()
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_int(value):
    numeric = parse_float(value)
    if numeric is None:
        return None
    return int(round(numeric))


def add_issue(issues, severity, sample, metric, message):
    issues.append({
        "severity": severity,
        "sample": sample,
        "metric": metric,
        "message": message,
    })


def svg_bar_chart(path, values, title, y_label, color="#4C78A8", max_y=None):
    width = 900
    height = 480
    margin_left = 80
    margin_right = 40
    margin_top = 60
    margin_bottom = 110

    items = [(key, value) for key, value in values.items() if value is not None]

    if not items:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="180">'
            '<rect width="100%" height="100%" fill="white"/>'
            '<text x="30" y="60" font-family="Arial" font-size="16">No data available</text>'
            '</svg>',
            encoding="utf-8",
        )
        return

    max_value = max_y if max_y is not None else max(value for _, value in items)
    if max_value == 0:
        max_value = 1

    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_gap = 12
    bar_width = max(20, (plot_width - bar_gap * (len(items) - 1)) / len(items))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text transform="translate(20 {height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for idx, (label, value) in enumerate(items):
        x = margin_left + idx * (bar_width + bar_gap)
        bar_height = (value / max_value) * plot_height if max_value else 0
        y = margin_top + plot_height - bar_height

        parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>'
        )
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 18}" '
            f'text-anchor="end" font-size="11" font-family="Arial" '
            f'transform="rotate(-35 {x + bar_width / 2:.2f},{margin_top + plot_height + 18})">'
            f'{html.escape(label)}</text>'
        )
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{y - 5:.2f}" text-anchor="middle" font-size="10" font-family="Arial">'
            f'{value:.2f}</text>'
        )

    parts.append(
        f'<text x="{margin_left - 8}" y="{margin_top + 5}" text-anchor="end" font-size="11" font-family="Arial">{max_value:.2f}</text>'
    )
    parts.append("</svg>")

    path.write_text("\n".join(parts), encoding="utf-8")


def svg_histogram(path, values, title, x_label, y_label, bins=30, color="#4C78A8"):
    width = 900
    height = 480
    margin_left = 80
    margin_right = 40
    margin_top = 60
    margin_bottom = 70

    values = [value for value in values if value is not None]

    if not values:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="180">'
            '<rect width="100%" height="100%" fill="white"/>'
            '<text x="30" y="60" font-family="Arial" font-size="16">No data available</text>'
            '</svg>',
            encoding="utf-8",
        )
        return

    min_value = min(values)
    max_value = max(values)

    if min_value == max_value:
        min_value = min_value - 0.5
        max_value = max_value + 0.5

    bin_width = (max_value - min_value) / bins
    counts = [0] * bins

    for value in values:
        idx = int((value - min_value) / bin_width)
        if idx == bins:
            idx -= 1
        counts[idx] += 1

    max_count = max(counts) if counts else 1
    if max_count == 0:
        max_count = 1

    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_width = plot_width / bins

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{width / 2}" y="{height - 20}" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(x_label)}</text>',
        f'<text transform="translate(20 {height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for idx, count in enumerate(counts):
        x = margin_left + idx * bar_width
        h = (count / max_count) * plot_height
        y = margin_top + plot_height - h
        parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{max(1, bar_width - 1):.2f}" height="{h:.2f}" fill="{color}"/>'
        )

    parts.append(
        f'<text x="{margin_left}" y="{margin_top + plot_height + 18}" text-anchor="middle" font-size="11" font-family="Arial">{min_value:.2f}</text>'
    )
    parts.append(
        f'<text x="{margin_left + plot_width}" y="{margin_top + plot_height + 18}" text-anchor="middle" font-size="11" font-family="Arial">{max_value:.2f}</text>'
    )
    parts.append(
        f'<text x="{margin_left - 8}" y="{margin_top + 5}" text-anchor="end" font-size="11" font-family="Arial">{max_count}</text>'
    )
    parts.append("</svg>")

    path.write_text("\n".join(parts), encoding="utf-8")


if not VALIDATED_TOTAL_MATRIX.exists():
    raise SystemExit(f"Validated total coverage matrix does not exist: {VALIDATED_TOTAL_MATRIX}")

if not VALIDATED_PERCENT_MATRIX.exists():
    raise SystemExit(f"Validated percent methylation matrix does not exist: {VALIDATED_PERCENT_MATRIX}")

if not COLDATA.exists():
    raise SystemExit(f"Validated coldata does not exist: {COLDATA}")

total_rows, total_fields = read_tsv(VALIDATED_TOTAL_MATRIX)
percent_rows, percent_fields = read_tsv(VALIDATED_PERCENT_MATRIX)
coldata_rows, coldata_fields = read_tsv(COLDATA)

if not total_fields or total_fields[0] != "cytosine_id":
    raise SystemExit("validated_total_coverage_matrix.tsv must start with cytosine_id")

if total_fields != percent_fields:
    raise SystemExit("Coverage and percent methylation matrices must have identical columns")

sample_columns = total_fields[1:]
if not sample_columns:
    raise SystemExit("Validated matrices contain no sample columns")

condition_by_sample = {}
for row in coldata_rows:
    sample = row.get("sample", "").strip()
    condition = row.get("condition", "").strip()
    if sample:
        condition_by_sample[sample] = condition

coverage_values_by_sample = defaultdict(list)
percent_values_by_sample = defaultdict(list)
covered_5x_by_sample = Counter()
covered_10x_by_sample = Counter()
covered_by_sample = Counter()
missing_by_sample = Counter()

site_coverage_rows = []
issue_rows = []

percent_by_cytosine = {
    row["cytosine_id"]: row
    for row in percent_rows
}

for row in total_rows:
    cytosine_id = row["cytosine_id"]
    percent_row = percent_by_cytosine.get(cytosine_id, {})

    valid_samples = 0
    samples_5x = 0
    samples_10x = 0
    total_site_coverage = 0

    for sample in sample_columns:
        coverage = parse_int(row.get(sample, ""))
        percent = parse_float(percent_row.get(sample, ""))

        if coverage is None:
            missing_by_sample[sample] += 1
            continue

        covered_by_sample[sample] += 1
        coverage_values_by_sample[sample].append(coverage)
        total_site_coverage += coverage
        valid_samples += 1

        if coverage >= 5:
            covered_5x_by_sample[sample] += 1
            samples_5x += 1

        if coverage >= 10:
            covered_10x_by_sample[sample] += 1
            samples_10x += 1

        if percent is not None:
            percent_values_by_sample[sample].append(percent)

    site_coverage_rows.append({
        "cytosine_id": cytosine_id,
        "valid_samples": valid_samples,
        "samples_5x": samples_5x,
        "samples_10x": samples_10x,
        "mean_coverage": round(total_site_coverage / valid_samples, 6) if valid_samples else "",
        "total_coverage": total_site_coverage,
    })

sample_qc_rows = []
cytosine_count = len(total_rows)

for sample in sample_columns:
    coverage_values = coverage_values_by_sample[sample]
    percent_values = percent_values_by_sample[sample]

    covered = covered_by_sample[sample]
    covered_5x = covered_5x_by_sample[sample]
    covered_10x = covered_10x_by_sample[sample]
    missing = cytosine_count - covered

    coverage_values_sorted = sorted(coverage_values)

    if coverage_values_sorted:
        mean_coverage = sum(coverage_values_sorted) / len(coverage_values_sorted)
        median_coverage = coverage_values_sorted[len(coverage_values_sorted) // 2]
        max_coverage = max(coverage_values_sorted)
    else:
        mean_coverage = 0
        median_coverage = 0
        max_coverage = 0

    if percent_values:
        mean_percent = sum(percent_values) / len(percent_values)
    else:
        mean_percent = ""

    covered_fraction = covered / cytosine_count if cytosine_count else 0
    covered_5x_fraction = covered_5x / cytosine_count if cytosine_count else 0
    covered_10x_fraction = covered_10x / cytosine_count if cytosine_count else 0
    missing_fraction = missing / cytosine_count if cytosine_count else 0

    if mean_coverage < LOW_MEAN_COVERAGE_WARNING:
        add_issue(
            issue_rows,
            "WARNING",
            sample,
            "mean_coverage",
            f"Mean coverage below {LOW_MEAN_COVERAGE_WARNING}: {mean_coverage:.3f}",
        )

    if covered_5x_fraction < LOW_COVERAGE_5X_FRACTION_WARNING:
        add_issue(
            issue_rows,
            "WARNING",
            sample,
            "covered_5x_fraction",
            f"Less than {LOW_COVERAGE_5X_FRACTION_WARNING:.0%} of validated cytosines have at least 5x coverage",
        )

    if missing_fraction > HIGH_MISSINGNESS_WARNING:
        add_issue(
            issue_rows,
            "WARNING",
            sample,
            "missing_fraction",
            f"Missingness above {HIGH_MISSINGNESS_WARNING:.0%}",
        )

    sample_qc_rows.append({
        "sample": sample,
        "condition": condition_by_sample.get(sample, ""),
        "validated_cytosines": cytosine_count,
        "covered_cytosines": covered,
        "covered_fraction": round(covered_fraction, 6),
        "covered_cytosines_5x": covered_5x,
        "covered_5x_fraction": round(covered_5x_fraction, 6),
        "covered_cytosines_10x": covered_10x,
        "covered_10x_fraction": round(covered_10x_fraction, 6),
        "missing_cytosines": missing,
        "missing_fraction": round(missing_fraction, 6),
        "mean_coverage": round(mean_coverage, 6),
        "median_coverage": round(median_coverage, 6),
        "max_coverage": max_coverage,
        "mean_methylation_percentage": round(mean_percent, 6) if mean_percent != "" else "",
    })

write_tsv(
    OUTDIR / "sample_coverage_qc.tsv",
    sample_qc_rows,
    [
        "sample",
        "condition",
        "validated_cytosines",
        "covered_cytosines",
        "covered_fraction",
        "covered_cytosines_5x",
        "covered_5x_fraction",
        "covered_cytosines_10x",
        "covered_10x_fraction",
        "missing_cytosines",
        "missing_fraction",
        "mean_coverage",
        "median_coverage",
        "max_coverage",
        "mean_methylation_percentage",
    ],
)

write_tsv(
    OUTDIR / "cytosine_coverage_qc.tsv",
    site_coverage_rows,
    [
        "cytosine_id",
        "valid_samples",
        "samples_5x",
        "samples_10x",
        "mean_coverage",
        "total_coverage",
    ],
)

if SAMPLE_VALIDATION_SUMMARY.exists():
    rows, fields = read_tsv(SAMPLE_VALIDATION_SUMMARY)
    write_tsv(OUTDIR / "sample_validation_summary.tsv", rows, fields)

if CONTEXT_SUMMARY.exists():
    rows, fields = read_tsv(CONTEXT_SUMMARY)
    write_tsv(OUTDIR / "context_methylation_summary.tsv", rows, fields)

if VALIDATED_ANNOTATION.exists():
    rows, fields = read_tsv(VALIDATED_ANNOTATION)
    write_tsv(OUTDIR / "validated_cytosine_annotation.tsv", rows, fields)

write_csv(
    OUTDIR / "coverage_qc_issues.csv",
    issue_rows,
    ["severity", "sample", "metric", "message"],
)

mean_coverage_values = {
    row["sample"]: parse_float(row["mean_coverage"])
    for row in sample_qc_rows
}

covered_5x_values = {
    row["sample"]: parse_float(row["covered_5x_fraction"])
    for row in sample_qc_rows
}

missingness_values = {
    row["sample"]: parse_float(row["missing_fraction"])
    for row in sample_qc_rows
}

global_methylation_values = {
    row["sample"]: parse_float(row["mean_methylation_percentage"])
    for row in sample_qc_rows
}

all_coverage_values = []
for values in coverage_values_by_sample.values():
    all_coverage_values.extend(values)

all_percent_values = []
for values in percent_values_by_sample.values():
    all_percent_values.extend(values)

svg_bar_chart(
    PLOTS_DIR / "mean_coverage_by_sample.svg",
    mean_coverage_values,
    "Mean Coverage by Sample",
    "Mean coverage",
    color="#4C78A8",
)

svg_bar_chart(
    PLOTS_DIR / "covered_5x_fraction_by_sample.svg",
    covered_5x_values,
    "Fraction of Cytosines Covered at 5x",
    "5x covered fraction",
    color="#54A24B",
    max_y=1,
)

svg_bar_chart(
    PLOTS_DIR / "missing_fraction_by_sample.svg",
    missingness_values,
    "Missing Fraction by Sample",
    "Missing fraction",
    color="#E45756",
    max_y=1,
)

svg_bar_chart(
    PLOTS_DIR / "mean_methylation_by_sample.svg",
    global_methylation_values,
    "Mean Methylation Percentage by Sample",
    "Mean methylation (%)",
    color="#F58518",
    max_y=100,
)

svg_histogram(
    PLOTS_DIR / "coverage_distribution.svg",
    all_coverage_values,
    "Coverage Distribution Across Validated Cytosines",
    "Coverage",
    "Cytosines",
    bins=30,
    color="#4C78A8",
)

svg_histogram(
    PLOTS_DIR / "percent_methylation_distribution.svg",
    all_percent_values,
    "Percent Methylation Distribution",
    "Methylation (%)",
    "Observations",
    bins=30,
    color="#F58518",
)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

summary = {
    "status": status,
    "sample_count": len(sample_columns),
    "validated_cytosine_count": cytosine_count,
    "low_coverage_5x_fraction_warning": LOW_COVERAGE_5X_FRACTION_WARNING,
    "high_missingness_warning": HIGH_MISSINGNESS_WARNING,
    "low_mean_coverage_warning": LOW_MEAN_COVERAGE_WARNING,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "sample_coverage_qc": str(OUTDIR / "sample_coverage_qc.tsv"),
        "cytosine_coverage_qc": str(OUTDIR / "cytosine_coverage_qc.tsv"),
        "coverage_qc_issues": str(OUTDIR / "coverage_qc_issues.csv"),
        "plots_dir": str(PLOTS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "coverage_qc_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in sample_qc_rows:
    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines']))}</td>"
        f"<td>{html.escape(str(row['covered_5x_fraction']))}</td>"
        f"<td>{html.escape(str(row['covered_10x_fraction']))}</td>"
        f"<td>{html.escape(str(row['missing_fraction']))}</td>"
        f"<td>{html.escape(str(row['mean_coverage']))}</td>"
        f"<td>{html.escape(str(row['mean_methylation_percentage']))}</td>"
        "</tr>"
    )

issue_table_rows = []
for row in issue_rows:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['severity']))}</td>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['metric']))}</td>"
        f"<td>{html.escape(str(row['message']))}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"4\">No methylation coverage QC issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq methylation coverage QC</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq methylation coverage QC</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(sample_columns)}</code></li>
    <li>Validated cytosines: <code>{cytosine_count}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/mean_coverage_by_sample.svg">Mean coverage by sample</a></li>
    <li><a href="plots/covered_5x_fraction_by_sample.svg">5x coverage fraction by sample</a></li>
    <li><a href="plots/missing_fraction_by_sample.svg">Missing fraction by sample</a></li>
    <li><a href="plots/mean_methylation_by_sample.svg">Mean methylation by sample</a></li>
    <li><a href="plots/coverage_distribution.svg">Coverage distribution</a></li>
    <li><a href="plots/percent_methylation_distribution.svg">Percent methylation distribution</a></li>
  </ul>

  <h2>Sample QC</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Covered cytosines</th>
        <th>5x fraction</th>
        <th>10x fraction</th>
        <th>Missing fraction</th>
        <th>Mean coverage</th>
        <th>Mean methylation (%)</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Sample</th>
        <th>Metric</th>
        <th>Message</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="sample_coverage_qc.tsv">sample_coverage_qc.tsv</a></li>
    <li><a href="cytosine_coverage_qc.tsv">cytosine_coverage_qc.tsv</a></li>
    <li><a href="coverage_qc_issues.csv">coverage_qc_issues.csv</a></li>
    <li><a href="coverage_qc_manifest.json">coverage_qc_manifest.json</a></li>
    <li><a href="plots/">plots/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq methylation coverage QC complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_columns)}")
print(f"Validated cytosines: {cytosine_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"BS-seq methylation coverage QC failed. See {OUTDIR / 'coverage_qc_issues.csv'}"
    )