#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("protein_abundance_qc")
PLOTS_DIR = OUTDIR / "plots"
OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Input table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def mean(values):
    return sum(values) / len(values) if values else float("nan")


def percentile(values, p):
    if not values:
        return float("nan")

    values = sorted(values)
    k = (len(values) - 1) * p
    lower = math.floor(k)
    upper = math.ceil(k)

    if lower == upper:
        return values[int(k)]

    return values[lower] * (upper - k) + values[upper] * (k - lower)


def median(values):
    return percentile(values, 0.5)


def stdev(values):
    if len(values) < 2:
        return 0.0

    mu = mean(values)
    return math.sqrt(sum((value - mu) ** 2 for value in values) / (len(values) - 1))


def pearson(x, y):
    pairs = [
        (a, b)
        for a, b in zip(x, y)
        if math.isfinite(a) and math.isfinite(b)
    ]

    if len(pairs) < 2:
        return 0.0

    xs = [a for a, b in pairs]
    ys = [b for a, b in pairs]

    mean_x = mean(xs)
    mean_y = mean(ys)

    numerator = sum((a - mean_x) * (b - mean_y) for a, b in pairs)
    denom_x = math.sqrt(sum((a - mean_x) ** 2 for a in xs))
    denom_y = math.sqrt(sum((b - mean_y) ** 2 for b in ys))

    if denom_x == 0 or denom_y == 0:
        return 0.0

    return numerator / (denom_x * denom_y)


def scale(value, data_min, data_max, pixel_min, pixel_max):
    if data_max == data_min:
        return (pixel_min + pixel_max) / 2
    return pixel_min + (value - data_min) / (data_max - data_min) * (pixel_max - pixel_min)


def color_for_correlation(value):
    value = max(-1.0, min(1.0, value))
    if value >= 0:
        intensity = int(255 * (1 - value))
        return f"rgb({intensity},{intensity},255)"
    intensity = int(255 * (1 + value))
    return f"rgb(255,{intensity},{intensity})"


def draw_boxplot(sample_values, sample_order, path):
    width = max(900, 90 * len(sample_order) + 180)
    height = 600
    margin_left = 80
    margin_right = 40
    margin_top = 40
    margin_bottom = 140
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    all_values = [
        value
        for sample in sample_order
        for value in sample_values[sample]
        if math.isfinite(value)
    ]

    if not all_values:
        raise SystemExit("No numeric normalized abundance values available for QC boxplot")

    data_min = min(all_values)
    data_max = max(all_values)
    pad = (data_max - data_min) * 0.05 if data_max > data_min else 1.0
    data_min -= pad
    data_max += pad

    elements = []
    elements.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">')
    elements.append('<rect width="100%" height="100%" fill="white"/>')
    elements.append('<text x="20" y="25" font-family="Arial" font-size="18" font-weight="bold">Normalized protein abundance distributions</text>')

    x0 = margin_left
    y0 = margin_top + plot_height

    elements.append(f'<line x1="{x0}" y1="{margin_top}" x2="{x0}" y2="{y0}" stroke="#333"/>')
    elements.append(f'<line x1="{x0}" y1="{y0}" x2="{width - margin_right}" y2="{y0}" stroke="#333"/>')

    for tick in range(6):
        value = data_min + (data_max - data_min) * tick / 5
        y = scale(value, data_min, data_max, y0, margin_top)
        elements.append(f'<line x1="{x0 - 5}" y1="{y:.1f}" x2="{x0}" y2="{y:.1f}" stroke="#333"/>')
        elements.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-family="Arial" font-size="11">{value:.1f}</text>')
        elements.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{width - margin_right}" y2="{y:.1f}" stroke="#eee"/>')

    step = plot_width / len(sample_order)
    box_width = min(38, step * 0.55)

    for index, sample in enumerate(sample_order):
        values = sorted(sample_values[sample])
        if not values:
            continue

        q1 = percentile(values, 0.25)
        q2 = percentile(values, 0.50)
        q3 = percentile(values, 0.75)
        vmin = min(values)
        vmax = max(values)

        x = margin_left + step * index + step / 2
        y_q1 = scale(q1, data_min, data_max, y0, margin_top)
        y_q2 = scale(q2, data_min, data_max, y0, margin_top)
        y_q3 = scale(q3, data_min, data_max, y0, margin_top)
        y_min = scale(vmin, data_min, data_max, y0, margin_top)
        y_max = scale(vmax, data_min, data_max, y0, margin_top)

        elements.append(f'<line x1="{x:.1f}" y1="{y_min:.1f}" x2="{x:.1f}" y2="{y_max:.1f}" stroke="#333"/>')
        elements.append(f'<line x1="{x - box_width / 3:.1f}" y1="{y_min:.1f}" x2="{x + box_width / 3:.1f}" y2="{y_min:.1f}" stroke="#333"/>')
        elements.append(f'<line x1="{x - box_width / 3:.1f}" y1="{y_max:.1f}" x2="{x + box_width / 3:.1f}" y2="{y_max:.1f}" stroke="#333"/>')
        elements.append(f'<rect x="{x - box_width / 2:.1f}" y="{y_q3:.1f}" width="{box_width:.1f}" height="{max(y_q1 - y_q3, 1):.1f}" fill="#9ecae1" stroke="#333"/>')
        elements.append(f'<line x1="{x - box_width / 2:.1f}" y1="{y_q2:.1f}" x2="{x + box_width / 2:.1f}" y2="{y_q2:.1f}" stroke="#b2182b" stroke-width="2"/>')
        elements.append(f'<text transform="translate({x:.1f},{height - 35}) rotate(-45)" text-anchor="end" font-family="Arial" font-size="11">{html.escape(sample)}</text>')

    elements.append(f'<text x="{width / 2}" y="{height - 8}" text-anchor="middle" font-family="Arial" font-size="12">Samples</text>')
    elements.append(f'<text transform="translate(18,{height / 2}) rotate(-90)" text-anchor="middle" font-family="Arial" font-size="12">log2 normalized abundance</text>')
    elements.append("</svg>")

    path.write_text("\n".join(elements), encoding="utf-8")


def draw_missingness_barplot(sample_metrics, path):
    width = max(800, 90 * len(sample_metrics) + 160)
    height = 450
    margin_left = 70
    margin_right = 40
    margin_top = 45
    margin_bottom = 120
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    max_value = max(
        [float(row["missing_fraction_before_imputation"]) for row in sample_metrics]
        + [0.1]
    )

    elements = []
    elements.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">')
    elements.append('<rect width="100%" height="100%" fill="white"/>')
    elements.append('<text x="20" y="25" font-family="Arial" font-size="18" font-weight="bold">Missing abundance values by sample</text>')

    x0 = margin_left
    y0 = margin_top + plot_height

    elements.append(f'<line x1="{x0}" y1="{margin_top}" x2="{x0}" y2="{y0}" stroke="#333"/>')
    elements.append(f'<line x1="{x0}" y1="{y0}" x2="{width - margin_right}" y2="{y0}" stroke="#333"/>')

    for tick in range(6):
        value = max_value * tick / 5
        y = scale(value, 0, max_value, y0, margin_top)
        elements.append(f'<line x1="{x0 - 5}" y1="{y:.1f}" x2="{x0}" y2="{y:.1f}" stroke="#333"/>')
        elements.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-family="Arial" font-size="11">{value * 100:.0f}%</text>')
        elements.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{width - margin_right}" y2="{y:.1f}" stroke="#eee"/>')

    step = plot_width / len(sample_metrics)
    bar_width = min(45, step * 0.55)

    for index, row in enumerate(sample_metrics):
        sample = row["sample"]
        value = float(row["missing_fraction_before_imputation"])
        x = margin_left + step * index + step / 2
        y = scale(value, 0, max_value, y0, margin_top)
        bar_height = y0 - y

        elements.append(f'<rect x="{x - bar_width / 2:.1f}" y="{y:.1f}" width="{bar_width:.1f}" height="{bar_height:.1f}" fill="#fdae6b" stroke="#333"/>')
        elements.append(f'<text transform="translate({x:.1f},{height - 35}) rotate(-45)" text-anchor="end" font-family="Arial" font-size="11">{html.escape(sample)}</text>')

    elements.append(f'<text transform="translate(18,{height / 2}) rotate(-90)" text-anchor="middle" font-family="Arial" font-size="12">Missing fraction</text>')
    elements.append("</svg>")

    path.write_text("\n".join(elements), encoding="utf-8")


def draw_correlation_heatmap(correlation_rows, sample_order, path):
    cell = 58
    margin_left = 150
    margin_top = 110
    width = margin_left + cell * len(sample_order) + 70
    height = margin_top + cell * len(sample_order) + 100

    corr = {
        (row["sample_a"], row["sample_b"]): float(row["pearson_correlation"])
        for row in correlation_rows
    }

    elements = []
    elements.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">')
    elements.append('<rect width="100%" height="100%" fill="white"/>')
    elements.append('<text x="20" y="25" font-family="Arial" font-size="18" font-weight="bold">Sample correlation heatmap</text>')

    for i, sample in enumerate(sample_order):
        x = margin_left + i * cell + cell / 2
        elements.append(f'<text transform="translate({x:.1f},{margin_top - 12}) rotate(-45)" text-anchor="start" font-family="Arial" font-size="11">{html.escape(sample)}</text>')

    for j, sample in enumerate(sample_order):
        y = margin_top + j * cell + cell / 2 + 4
        elements.append(f'<text x="{margin_left - 10}" y="{y:.1f}" text-anchor="end" font-family="Arial" font-size="11">{html.escape(sample)}</text>')

    for j, sample_b in enumerate(sample_order):
        for i, sample_a in enumerate(sample_order):
            value = corr.get((sample_a, sample_b), corr.get((sample_b, sample_a), 0.0))
            x = margin_left + i * cell
            y = margin_top + j * cell
            color = color_for_correlation(value)
            elements.append(f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{color}" stroke="white"/>')
            elements.append(f'<text x="{x + cell / 2}" y="{y + cell / 2 + 4}" text-anchor="middle" font-family="Arial" font-size="11">{value:.2f}</text>')

    elements.append("</svg>")
    path.write_text("\n".join(elements), encoding="utf-8")


normalized_path = Path("normalize_protein_abundances/normalized_protein_abundance.tsv")
clean_matrix_path = Path("clean_protein_abundance_matrix/clean_protein_abundance.tsv")
sample_missingness_path = Path("clean_protein_abundance_matrix/sample_missingness.tsv")
coldata_path = Path("prepare_sample_metadata/coldata.tsv")

if not normalized_path.exists():
    raise SystemExit(f"Normalized protein abundance table does not exist: {normalized_path}")

if not clean_matrix_path.exists():
    raise SystemExit(f"Clean protein abundance matrix does not exist: {clean_matrix_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {coldata_path}")

normalized_header, normalized_rows = read_tsv(normalized_path)
coldata_header, coldata_rows = read_tsv(coldata_path)

if "sample" not in coldata_header:
    raise SystemExit("prepare_sample_metadata/coldata.tsv must contain a 'sample' column")

sample_order = [row["sample"] for row in coldata_rows if row.get("sample", "").strip()]

if not sample_order:
    raise SystemExit("Prepared sample metadata contains no samples")

missing_samples = [sample for sample in sample_order if sample not in normalized_header]
if missing_samples:
    raise SystemExit(
        "Samples from metadata missing in normalized abundance table: "
        + ", ".join(missing_samples)
    )

sample_values = {sample: [] for sample in sample_order}

for row_number, row in enumerate(normalized_rows, start=2):
    for sample in sample_order:
        try:
            sample_values[sample].append(float(row[sample]))
        except ValueError:
            raise SystemExit(
                f"Non-numeric normalized abundance at row {row_number}, sample {sample}: {row[sample]}"
            )

sample_missingness = {}
if sample_missingness_path.exists():
    _, missingness_rows = read_tsv(sample_missingness_path)
    for row in missingness_rows:
        sample_missingness[row["sample"]] = float(row.get("missing_fraction", 0) or 0)

sample_qc_rows = []

for sample in sample_order:
    values = sample_values[sample]

    sample_qc_rows.append({
        "sample": sample,
        "protein_count": len(values),
        "mean_log2_abundance": f"{mean(values):.6f}",
        "median_log2_abundance": f"{median(values):.6f}",
        "sd_log2_abundance": f"{stdev(values):.6f}",
        "iqr_log2_abundance": f"{percentile(values, 0.75) - percentile(values, 0.25):.6f}",
        "min_log2_abundance": f"{min(values):.6f}",
        "max_log2_abundance": f"{max(values):.6f}",
        "missing_fraction_before_imputation": f"{sample_missingness.get(sample, 0.0):.6f}",
    })

write_tsv(
    OUTDIR / "sample_qc_metrics.tsv",
    sample_qc_rows,
    [
        "sample",
        "protein_count",
        "mean_log2_abundance",
        "median_log2_abundance",
        "sd_log2_abundance",
        "iqr_log2_abundance",
        "min_log2_abundance",
        "max_log2_abundance",
        "missing_fraction_before_imputation",
    ],
)

correlation_rows = []
for sample_a in sample_order:
    for sample_b in sample_order:
        correlation_rows.append({
            "sample_a": sample_a,
            "sample_b": sample_b,
            "pearson_correlation": f"{pearson(sample_values[sample_a], sample_values[sample_b]):.6f}",
        })

write_tsv(
    OUTDIR / "sample_correlations.tsv",
    correlation_rows,
    ["sample_a", "sample_b", "pearson_correlation"],
)

group_rows = []
for column in coldata_header:
    if column == "sample":
        continue

    counts = {}
    for row in coldata_rows:
        value = row.get(column, "")
        if value:
            counts[value] = counts.get(value, 0) + 1

    for value, count in sorted(counts.items()):
        group_rows.append({
            "metadata_column": column,
            "value": value,
            "sample_count": count,
        })

write_tsv(
    OUTDIR / "metadata_group_summary.tsv",
    group_rows,
    ["metadata_column", "value", "sample_count"],
)

boxplot_path = PLOTS_DIR / "normalized_abundance_boxplot.svg"
missingness_plot_path = PLOTS_DIR / "missingness_by_sample.svg"
correlation_plot_path = PLOTS_DIR / "sample_correlation_heatmap.svg"

draw_boxplot(sample_values, sample_order, boxplot_path)
draw_missingness_barplot(sample_qc_rows, missingness_plot_path)
draw_correlation_heatmap(correlation_rows, sample_order, correlation_plot_path)

min_off_diagonal_corr = None
for row in correlation_rows:
    if row["sample_a"] == row["sample_b"]:
        continue

    value = float(row["pearson_correlation"])
    if min_off_diagonal_corr is None or value < min_off_diagonal_corr:
        min_off_diagonal_corr = value

max_missing = max(float(row["missing_fraction_before_imputation"]) for row in sample_qc_rows)

summary = {
    "status": "PASS",
    "normalized_abundance": str(normalized_path),
    "clean_abundance": str(clean_matrix_path),
    "sample_count": len(sample_order),
    "protein_count": len(normalized_rows),
    "max_missing_fraction_before_imputation": max_missing,
    "minimum_pairwise_sample_correlation": min_off_diagonal_corr,
    "outputs": {
        "sample_qc_metrics": str(OUTDIR / "sample_qc_metrics.tsv"),
        "sample_correlations": str(OUTDIR / "sample_correlations.tsv"),
        "metadata_group_summary": str(OUTDIR / "metadata_group_summary.tsv"),
        "boxplot": str(boxplot_path),
        "missingness_plot": str(missingness_plot_path),
        "correlation_heatmap": str(correlation_plot_path),
        "report": str(OUTDIR / "report.html"),
        "summary": str(OUTDIR / "protein_abundance_qc_summary.json"),
    },
}

with (OUTDIR / "protein_abundance_qc_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_rows_html = "\n".join(
    "<tr>"
    + f"<td>{html.escape(row['sample'])}</td>"
    + f"<td>{row['protein_count']}</td>"
    + f"<td>{row['median_log2_abundance']}</td>"
    + f"<td>{row['sd_log2_abundance']}</td>"
    + f"<td>{row['missing_fraction_before_imputation']}</td>"
    + "</tr>"
    for row in sample_qc_rows
)

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Protein Abundance QC</title>
</head>
<body>
  <h1>Protein Abundance QC</h1>
  <p>Quality-control summary for normalized protein abundance values.</p>

  <h2>Summary</h2>
  <ul>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Proteins: <code>{len(normalized_rows)}</code></li>
    <li>Maximum missing fraction before imputation: <code>{max_missing:.3f}</code></li>
    <li>Minimum pairwise sample correlation: <code>{min_off_diagonal_corr:.3f}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/normalized_abundance_boxplot.svg">Normalized abundance boxplot</a></li>
    <li><a href="plots/missingness_by_sample.svg">Missingness by sample</a></li>
    <li><a href="plots/sample_correlation_heatmap.svg">Sample correlation heatmap</a></li>
  </ul>

  <h2>Sample QC Metrics</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Sample</th>
      <th>Proteins</th>
      <th>Median log2 abundance</th>
      <th>SD log2 abundance</th>
      <th>Missing fraction before imputation</th>
    </tr>
    {sample_rows_html}
  </table>

  <h2>Tables</h2>
  <ul>
    <li><a href="sample_qc_metrics.tsv">sample_qc_metrics.tsv</a></li>
    <li><a href="sample_correlations.tsv">sample_correlations.tsv</a></li>
    <li><a href="metadata_group_summary.tsv">metadata_group_summary.tsv</a></li>
    <li><a href="protein_abundance_qc_summary.json">protein_abundance_qc_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("Protein abundance QC complete.")
print(f"Samples: {len(sample_order)}")
print(f"Proteins: {len(normalized_rows)}")
print(f"Outputs written to: {OUTDIR}")