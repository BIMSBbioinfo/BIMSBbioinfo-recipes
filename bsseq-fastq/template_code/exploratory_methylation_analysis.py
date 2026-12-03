#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("exploratory_methylation_analysis")
PLOTS_DIR = OUTDIR / "plots"

PERCENT_MATRIX = Path("validate_methylation_count_data/validated_percent_methylation_matrix.tsv")
TOTAL_MATRIX = Path("validate_methylation_count_data/validated_total_coverage_matrix.tsv")
CYTOSINE_ANNOTATION = Path("validate_methylation_count_data/validated_cytosine_annotation.tsv")
COLDATA = Path("validate_methylation_count_data/coldata.tsv")
COVERAGE_QC = Path("methylation_coverage_qc/sample_coverage_qc.tsv")

MAX_FEATURES_FOR_ORDINATION = 5000
MIN_OBSERVED_SAMPLES = 2
MIN_VARIANCE = 1e-8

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


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


def variance(values):
    values = [v for v in values if v is not None]
    if len(values) < 2:
        return 0.0
    m = sum(values) / len(values)
    return sum((v - m) ** 2 for v in values) / (len(values) - 1)


def pearson(x, y):
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    if len(pairs) < 2:
        return None

    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    sx = math.sqrt(sum((v - mx) ** 2 for v in xs))
    sy = math.sqrt(sum((v - my) ** 2 for v in ys))

    if sx == 0 or sy == 0:
        return None

    return sum((a - mx) * (b - my) for a, b in pairs) / (sx * sy)


def euclidean(x, y):
    pairs = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    if not pairs:
        return None
    return math.sqrt(sum((a - b) ** 2 for a, b in pairs) / len(pairs))


def mat_vec_mul(matrix, vector):
    return [sum(row[i] * vector[i] for i in range(len(vector))) for row in matrix]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def norm(x):
    return math.sqrt(sum(v * v for v in x))


def first_eigenpair(matrix, max_iter=200, tolerance=1e-10):
    n = len(matrix)
    if n == 0:
        return 0.0, []

    vector = [1.0 / math.sqrt(n)] * n

    for _ in range(max_iter):
        next_vector = mat_vec_mul(matrix, vector)
        next_norm = norm(next_vector)

        if next_norm == 0:
            return 0.0, vector

        next_vector = [v / next_norm for v in next_vector]
        delta = math.sqrt(sum((a - b) ** 2 for a, b in zip(vector, next_vector)))
        vector = next_vector

        if delta < tolerance:
            break

    av = mat_vec_mul(matrix, vector)
    eigenvalue = dot(vector, av)
    return eigenvalue, vector


def pca_scores(sample_matrix, samples):
    if not sample_matrix or not sample_matrix[0]:
        return [], []

    n_samples = len(sample_matrix)
    n_features = len(sample_matrix[0])

    feature_means = []
    feature_sds = []

    for j in range(n_features):
        values = [sample_matrix[i][j] for i in range(n_samples)]
        m = sum(values) / len(values)
        var = sum((v - m) ** 2 for v in values) / max(1, len(values) - 1)
        sd = math.sqrt(var)
        feature_means.append(m)
        feature_sds.append(sd if sd > 0 else 1.0)

    scaled = []
    for i in range(n_samples):
        scaled.append([
            (sample_matrix[i][j] - feature_means[j]) / feature_sds[j]
            for j in range(n_features)
        ])

    covariance = []
    for i in range(n_samples):
        row = []
        for j in range(n_samples):
            row.append(sum(scaled[i][k] * scaled[j][k] for k in range(n_features)) / max(1, n_features - 1))
        covariance.append(row)

    eigenvalue1, eigenvector1 = first_eigenpair(covariance)

    deflated = []
    for i in range(n_samples):
        row = []
        for j in range(n_samples):
            row.append(covariance[i][j] - eigenvalue1 * eigenvector1[i] * eigenvector1[j])
        deflated.append(row)

    eigenvalue2, eigenvector2 = first_eigenpair(deflated)

    total_variance = sum(covariance[i][i] for i in range(n_samples))
    pc1_var = eigenvalue1 / total_variance if total_variance else 0
    pc2_var = eigenvalue2 / total_variance if total_variance else 0

    scores = []
    for i, sample in enumerate(samples):
        scores.append({
            "sample": sample,
            "PC1": round(eigenvector1[i] * math.sqrt(abs(eigenvalue1)), 8) if eigenvector1 else 0,
            "PC2": round(eigenvector2[i] * math.sqrt(abs(eigenvalue2)), 8) if eigenvector2 else 0,
        })

    variance_rows = [
        {"component": "PC1", "variance_fraction": round(pc1_var, 8)},
        {"component": "PC2", "variance_fraction": round(pc2_var, 8)},
    ]

    return scores, variance_rows


def hierarchical_order(samples, distance_lookup):
    clusters = [{"label": sample, "members": [sample]} for sample in samples]
    merge_rows = []
    step = 1

    while len(clusters) > 1:
        best = None

        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                distances = []
                for a in clusters[i]["members"]:
                    for b in clusters[j]["members"]:
                        distances.append(distance_lookup.get((a, b), distance_lookup.get((b, a), 0)))

                avg_distance = sum(distances) / len(distances) if distances else 0

                if best is None or avg_distance < best[0]:
                    best = (avg_distance, i, j)

        distance, i, j = best
        left = clusters[i]
        right = clusters[j]
        merged = {
            "label": f"cluster_{step}",
            "members": left["members"] + right["members"],
        }

        merge_rows.append({
            "step": step,
            "left_cluster": left["label"],
            "right_cluster": right["label"],
            "distance": round(distance, 8),
            "members": ",".join(merged["members"]),
        })

        clusters = [
            cluster
            for k, cluster in enumerate(clusters)
            if k not in {i, j}
        ]
        clusters.append(merged)
        step += 1

    order = clusters[0]["members"] if clusters else samples
    return order, merge_rows


def svg_scatter(path, rows, condition_by_sample, title, x_label, y_label):
    width = 780
    height = 620
    margin_left = 80
    margin_right = 180
    margin_top = 60
    margin_bottom = 70

    points = []
    for row in rows:
        x = parse_float(row.get("PC1"))
        y = parse_float(row.get("PC2"))
        if x is not None and y is not None:
            points.append((row["sample"], x, y, condition_by_sample.get(row["sample"], "")))

    if not points:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="780" height="180">'
            '<rect width="100%" height="100%" fill="white"/>'
            '<text x="30" y="60" font-family="Arial" font-size="16">No data available</text>'
            '</svg>',
            encoding="utf-8",
        )
        return

    xs = [p[1] for p in points]
    ys = [p[2] for p in points]

    x_min = min(xs)
    x_max = max(xs)
    y_min = min(ys)
    y_max = max(ys)

    if x_min == x_max:
        x_min -= 1
        x_max += 1
    if y_min == y_max:
        y_min -= 1
        y_max += 1

    x_pad = (x_max - x_min) * 0.08
    y_pad = (y_max - y_min) * 0.08
    x_min -= x_pad
    x_max += x_pad
    y_min -= y_pad
    y_max += y_pad

    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    conditions = sorted(set(p[3] for p in points))
    palette = ["#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2"]
    color_by_condition = {
        condition: palette[i % len(palette)]
        for i, condition in enumerate(conditions)
    }

    def scale_x(x):
        return margin_left + ((x - x_min) / (x_max - x_min)) * plot_width

    def scale_y(y):
        return margin_top + plot_height - ((y - y_min) / (y_max - y_min)) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{margin_left + plot_width / 2}" y="{height - 22}" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(x_label)}</text>',
        f'<text transform="translate(20 {margin_top + plot_height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for sample, x, y, condition in points:
        sx = scale_x(x)
        sy = scale_y(y)
        color = color_by_condition.get(condition, "#555555")
        parts.append(f'<circle cx="{sx:.2f}" cy="{sy:.2f}" r="6" fill="{color}" stroke="#222"/>')
        parts.append(
            f'<text x="{sx + 8:.2f}" y="{sy + 4:.2f}" font-size="11" font-family="Arial">{html.escape(sample)}</text>'
        )

    for idx, condition in enumerate(conditions):
        y = margin_top + 22 * idx
        color = color_by_condition[condition]
        parts.append(f'<rect x="{width - margin_right + 30}" y="{y - 10}" width="12" height="12" fill="{color}"/>')
        parts.append(f'<text x="{width - margin_right + 48}" y="{y}" font-size="12" font-family="Arial">{html.escape(condition)}</text>')

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def svg_heatmap(path, matrix_rows, samples, title, value_column_prefix=""):
    width = 820
    height = 820
    margin_left = 160
    margin_top = 120
    cell_size = min(54, max(24, int((width - margin_left - 60) / max(1, len(samples)))))
    plot_size = cell_size * len(samples)
    height = margin_top + plot_size + 120
    width = margin_left + plot_size + 80

    values = {}
    for row in matrix_rows:
        a = row["sample_a"]
        b = row["sample_b"]
        value = parse_float(row["value"])
        values[(a, b)] = value

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
    ]

    for i, sample in enumerate(samples):
        x = margin_left + i * cell_size + cell_size / 2
        parts.append(
            f'<text x="{x:.2f}" y="{margin_top - 10}" text-anchor="start" font-size="10" font-family="Arial" '
            f'transform="rotate(-45 {x:.2f},{margin_top - 10})">{html.escape(sample)}</text>'
        )

    for j, sample in enumerate(samples):
        y = margin_top + j * cell_size + cell_size / 2 + 4
        parts.append(
            f'<text x="{margin_left - 8}" y="{y:.2f}" text-anchor="end" font-size="10" font-family="Arial">{html.escape(sample)}</text>'
        )

    for i, a in enumerate(samples):
        for j, b in enumerate(samples):
            value = values.get((a, b))
            if value is None:
                color = "#eeeeee"
                label = ""
            else:
                clipped = max(-1, min(1, value))
                if clipped >= 0:
                    red = int(255 - clipped * 120)
                    green = int(255 - clipped * 120)
                    blue = 255
                else:
                    red = 255
                    green = int(255 + clipped * 120)
                    blue = int(255 + clipped * 120)
                color = f"rgb({red},{green},{blue})"
                label = f"{value:.2f}"

            x = margin_left + i * cell_size
            y = margin_top + j * cell_size
            parts.append(
                f'<rect x="{x}" y="{y}" width="{cell_size}" height="{cell_size}" fill="{color}" stroke="white"/>'
            )
            if cell_size >= 32:
                parts.append(
                    f'<text x="{x + cell_size / 2}" y="{y + cell_size / 2 + 4}" text-anchor="middle" '
                    f'font-size="9" font-family="Arial">{html.escape(label)}</text>'
                )

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


if not PERCENT_MATRIX.exists():
    raise SystemExit(f"Validated percent methylation matrix does not exist: {PERCENT_MATRIX}")

if not COLDATA.exists():
    raise SystemExit(f"Validated coldata does not exist: {COLDATA}")

percent_rows, percent_fields = read_tsv(PERCENT_MATRIX)
coldata_rows, coldata_fields = read_tsv(COLDATA)

if not percent_fields or percent_fields[0] != "cytosine_id":
    raise SystemExit("validated_percent_methylation_matrix.tsv must start with cytosine_id")

samples = percent_fields[1:]
if not samples:
    raise SystemExit("Percent methylation matrix contains no sample columns")

condition_by_sample = {
    row.get("sample", "").strip(): row.get("condition", "").strip()
    for row in coldata_rows
    if row.get("sample", "").strip()
}

issues = []

feature_rows = []
raw_values_by_feature = {}

for row in percent_rows:
    cytosine_id = row["cytosine_id"]
    values = [parse_float(row.get(sample, "")) for sample in samples]
    observed_values = [value for value in values if value is not None]

    if len(observed_values) < MIN_OBSERVED_SAMPLES:
        continue

    row_mean = mean(observed_values)
    row_variance = variance(observed_values)
    missing_count = len(samples) - len(observed_values)

    if row_variance < MIN_VARIANCE:
        continue

    raw_values_by_feature[cytosine_id] = values

    feature_rows.append({
        "cytosine_id": cytosine_id,
        "observed_samples": len(observed_values),
        "missing_samples": missing_count,
        "mean_methylation_percentage": round(row_mean, 6),
        "variance": round(row_variance, 8),
    })

feature_rows.sort(key=lambda row: float(row["variance"]), reverse=True)
selected_feature_rows = feature_rows[:MAX_FEATURES_FOR_ORDINATION]
selected_features = [row["cytosine_id"] for row in selected_feature_rows]

if len(selected_features) < 2:
    issues.append({
        "severity": "ERROR",
        "section": "feature_selection",
        "message": "Fewer than two variable cytosines are available for exploratory analysis",
    })

feature_mean = {
    row["cytosine_id"]: float(row["mean_methylation_percentage"])
    for row in selected_feature_rows
}

sample_vectors = {sample: [] for sample in samples}

for cytosine_id in selected_features:
    values = raw_values_by_feature[cytosine_id]
    impute_value = feature_mean[cytosine_id]

    for sample, value in zip(samples, values):
        sample_vectors[sample].append(value if value is not None else impute_value)

sample_matrix = [sample_vectors[sample] for sample in samples]

pca_rows, pca_variance_rows = pca_scores(sample_matrix, samples)

for row in pca_rows:
    row["condition"] = condition_by_sample.get(row["sample"], "")

correlation_rows = []
distance_rows = []
distance_lookup = {}

for sample_a in samples:
    for sample_b in samples:
        corr = pearson(sample_vectors[sample_a], sample_vectors[sample_b])
        dist = euclidean(sample_vectors[sample_a], sample_vectors[sample_b])

        correlation_rows.append({
            "sample_a": sample_a,
            "sample_b": sample_b,
            "value": round(corr, 8) if corr is not None else "",
        })

        distance_rows.append({
            "sample_a": sample_a,
            "sample_b": sample_b,
            "value": round(dist, 8) if dist is not None else "",
        })

        if dist is not None:
            distance_lookup[(sample_a, sample_b)] = dist

cluster_order, cluster_rows = hierarchical_order(samples, distance_lookup)

coverage_qc_rows = []
coverage_qc_fields = []
if COVERAGE_QC.exists():
    coverage_qc_rows, coverage_qc_fields = read_tsv(COVERAGE_QC)

write_tsv(
    OUTDIR / "variable_cytosines.tsv",
    selected_feature_rows,
    [
        "cytosine_id",
        "observed_samples",
        "missing_samples",
        "mean_methylation_percentage",
        "variance",
    ],
)

write_tsv(
    OUTDIR / "pca_scores.tsv",
    pca_rows,
    ["sample", "condition", "PC1", "PC2"],
)

write_tsv(
    OUTDIR / "pca_variance.tsv",
    pca_variance_rows,
    ["component", "variance_fraction"],
)

write_tsv(
    OUTDIR / "sample_correlation_matrix_long.tsv",
    correlation_rows,
    ["sample_a", "sample_b", "value"],
)

write_tsv(
    OUTDIR / "sample_distance_matrix_long.tsv",
    distance_rows,
    ["sample_a", "sample_b", "value"],
)

write_tsv(
    OUTDIR / "hierarchical_clustering.tsv",
    cluster_rows,
    ["step", "left_cluster", "right_cluster", "distance", "members"],
)

write_tsv(
    OUTDIR / "sample_cluster_order.tsv",
    [{"rank": i + 1, "sample": sample, "condition": condition_by_sample.get(sample, "")} for i, sample in enumerate(cluster_order)],
    ["rank", "sample", "condition"],
)

if coverage_qc_rows:
    write_tsv(
        OUTDIR / "sample_coverage_qc.tsv",
        coverage_qc_rows,
        coverage_qc_fields,
    )

write_csv(
    OUTDIR / "exploratory_issues.csv",
    issues,
    ["severity", "section", "message"],
)

pc1_label = "PC1"
pc2_label = "PC2"
if pca_variance_rows:
    pc1 = pca_variance_rows[0]["variance_fraction"]
    pc2 = pca_variance_rows[1]["variance_fraction"] if len(pca_variance_rows) > 1 else 0
    pc1_label = f"PC1 ({float(pc1) * 100:.1f}%)"
    pc2_label = f"PC2 ({float(pc2) * 100:.1f}%)"

svg_scatter(
    PLOTS_DIR / "pca_methylation.svg",
    pca_rows,
    condition_by_sample,
    "Methylation PCA",
    pc1_label,
    pc2_label,
)

svg_heatmap(
    PLOTS_DIR / "sample_correlation_heatmap.svg",
    correlation_rows,
    cluster_order,
    "Sample Methylation Correlation",
)

svg_heatmap(
    PLOTS_DIR / "sample_distance_heatmap.svg",
    distance_rows,
    cluster_order,
    "Sample Methylation Distance",
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

summary = {
    "status": status,
    "sample_count": len(samples),
    "input_cytosines": len(percent_rows),
    "variable_cytosines_used": len(selected_features),
    "max_features_for_ordination": MAX_FEATURES_FOR_ORDINATION,
    "min_observed_samples": MIN_OBSERVED_SAMPLES,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "variable_cytosines": str(OUTDIR / "variable_cytosines.tsv"),
        "pca_scores": str(OUTDIR / "pca_scores.tsv"),
        "pca_variance": str(OUTDIR / "pca_variance.tsv"),
        "sample_correlation_matrix_long": str(OUTDIR / "sample_correlation_matrix_long.tsv"),
        "sample_distance_matrix_long": str(OUTDIR / "sample_distance_matrix_long.tsv"),
        "hierarchical_clustering": str(OUTDIR / "hierarchical_clustering.tsv"),
        "sample_cluster_order": str(OUTDIR / "sample_cluster_order.tsv"),
        "plots_dir": str(PLOTS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "exploratory_methylation_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

pca_table_rows = []
for row in pca_rows:
    pca_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['PC1']))}</td>"
        f"<td>{html.escape(str(row['PC2']))}</td>"
        "</tr>"
    )

issue_table_rows = []
for issue in issues:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(issue['severity']))}</td>"
        f"<td>{html.escape(str(issue['section']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"3\">No exploratory analysis issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq exploratory methylation analysis</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq exploratory methylation analysis</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Input cytosines: <code>{len(percent_rows)}</code></li>
    <li>Variable cytosines used: <code>{len(selected_features)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/pca_methylation.svg">PCA plot</a></li>
    <li><a href="plots/sample_correlation_heatmap.svg">Sample correlation heatmap</a></li>
    <li><a href="plots/sample_distance_heatmap.svg">Sample distance heatmap</a></li>
  </ul>

  <h2>PCA scores</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>PC1</th>
        <th>PC2</th>
      </tr>
    </thead>
    <tbody>
      {''.join(pca_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Section</th>
        <th>Message</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="variable_cytosines.tsv">variable_cytosines.tsv</a></li>
    <li><a href="pca_scores.tsv">pca_scores.tsv</a></li>
    <li><a href="pca_variance.tsv">pca_variance.tsv</a></li>
    <li><a href="sample_correlation_matrix_long.tsv">sample_correlation_matrix_long.tsv</a></li>
    <li><a href="sample_distance_matrix_long.tsv">sample_distance_matrix_long.tsv</a></li>
    <li><a href="hierarchical_clustering.tsv">hierarchical_clustering.tsv</a></li>
    <li><a href="sample_cluster_order.tsv">sample_cluster_order.tsv</a></li>
    <li><a href="exploratory_methylation_manifest.json">exploratory_methylation_manifest.json</a></li>
    <li><a href="plots/">plots/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq exploratory methylation analysis complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Variable cytosines used: {len(selected_features)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"BS-seq exploratory methylation analysis failed. See {OUTDIR / 'exploratory_issues.csv'}"
    )