#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import defaultdict
from pathlib import Path


OUTDIR = Path("sample_qc_report")
PLOTS_DIR = OUTDIR / "plots"
OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

SAMPLE_QC_METRICS = OUTDIR / "sample_qc_metrics.tsv"
SAMPLE_QC_STATUS = OUTDIR / "sample_qc_status.tsv"
QC_ISSUES = OUTDIR / "sample_qc_issues.csv"
QC_SUMMARY = OUTDIR / "sample_qc_report_summary.json"
REPORT_HTML = OUTDIR / "report.html"

BREADTH_PLOT = PLOTS_DIR / "sample_coverage_breadth.svg"
DEPTH_PLOT = PLOTS_DIR / "sample_mean_depth.svg"
QC_STATUS_PLOT = PLOTS_DIR / "sample_qc_status.svg"

MIN_Q30_FRACTION = 0.70
MIN_TRIM_RETAINED_FRACTION = 0.50
MIN_MAPPED_PERCENT = 50.0
MIN_MEAN_DEPTH = 20.0
MIN_BREADTH_GE10X = 0.80
MIN_TRACKED_SITE_FRACTION = 0.80


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()

        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore",
        )
        writer.writeheader()

        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def to_float(value):
    try:
        if value in ("", None):
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def to_int(value):
    try:
        if value in ("", None):
            return 0
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def pick(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in ("", None):
            return str(value).strip()
    return default


def index_by_sample(rows):
    out = {}
    for row in rows:
        sample = pick(row, ["sample", "name", "sample_id"])
        if sample:
            out[sample] = row
    return out


def load_sample_metadata():
    for path in [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    ]:
        rows = read_tsv(path)
        if rows:
            return index_by_sample(rows)
    return {}


def html_table(rows, fields, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
        + suffix
    )


def add_review(issues, sample, metric, value, threshold, message):
    issues.append({
        "severity": "REVIEW",
        "sample": sample,
        "metric": metric,
        "value": value,
        "threshold": threshold,
        "issue": message,
    })


def draw_barplot(path, rows, value_key, title, threshold=None, x_label="value"):
    width = 1100
    left = 220
    right = 90
    top = 62
    bar_h = 28
    gap = 13
    plot_w = width - left - right
    height = top + max(1, len(rows)) * (bar_h + gap) + 60

    values = []
    for row in rows:
        value = to_float(row.get(value_key))
        if value is not None:
            values.append(value)

    max_value = max(values + [1.0])

    if threshold is not None and threshold <= 1.0:
        max_value = max(max_value, 1.0)

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="20" y="34" font-family="Arial" font-size="21" font-weight="bold">{html.escape(title)}</text>',
    ]

    if threshold is not None:
        tx = left + min(threshold / max_value, 1.0) * plot_w
        svg.append(f'<line x1="{tx:.2f}" y1="{top - 10}" x2="{tx:.2f}" y2="{height - 45}" stroke="#C62828" stroke-dasharray="4,4"/>')
        svg.append(f'<text x="{tx + 5:.2f}" y="{top - 16}" font-family="Arial" font-size="12">threshold {threshold}</text>')

    for i, row in enumerate(rows):
        sample = row.get("sample", "")
        value = to_float(row.get(value_key))
        value = 0.0 if value is None else value

        y = top + i * (bar_h + gap)
        bar_w = min(value / max_value, 1.0) * plot_w

        color = "#2E7D32"
        if threshold is not None and value < threshold:
            color = "#F9A825"

        svg.append(f'<text x="20" y="{y + 19}" font-family="Arial" font-size="13">{html.escape(sample)}</text>')
        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" fill="#EEEEEE"/>')
        svg.append(f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{bar_h}" fill="{color}"/>')
        svg.append(f'<text x="{left + plot_w + 8}" y="{y + 19}" font-family="Arial" font-size="12">{value:.4g}</text>')

    svg.append(f'<text x="{left}" y="{height - 18}" font-family="Arial" font-size="12">{html.escape(x_label)}</text>')
    svg.append("</svg>")

    path.write_text("\n".join(svg), encoding="utf-8")


def draw_status_plot(path, status_rows):
    counts = defaultdict(int)
    for row in status_rows:
        counts[row.get("qc_status", "UNKNOWN")] += 1

    labels = ["PASS", "REVIEW", "INSUFFICIENT_DATA"]
    colors = {
        "PASS": "#2E7D32",
        "REVIEW": "#F9A825",
        "INSUFFICIENT_DATA": "#757575",
    }

    width = 760
    height = 260
    left = 210
    top = 60
    bar_h = 36
    gap = 18
    plot_w = 420
    max_count = max(counts.values() or [1])

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="34" font-family="Arial" font-size="21" font-weight="bold">Sample QC status</text>',
    ]

    for i, label in enumerate(labels):
        y = top + i * (bar_h + gap)
        count = counts.get(label, 0)
        bar_w = plot_w * count / max_count if max_count else 0

        svg.append(f'<text x="20" y="{y + 24}" font-family="Arial" font-size="14">{label}</text>')
        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" fill="#EEEEEE"/>')
        svg.append(f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{bar_h}" fill="{colors[label]}"/>')
        svg.append(f'<text x="{left + bar_w + 8}" y="{y + 24}" font-family="Arial" font-size="13">{count}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


required_qc_path = Path("alignment_and_coverage_qc/sample_alignment_qc.tsv")
if not required_qc_path.exists():
    raise SystemExit(
        "Required upstream QC table does not exist: "
        "alignment_and_coverage_qc/sample_alignment_qc.tsv"
    )

alignment_qc = index_by_sample(read_tsv(required_qc_path))
genome_qc = index_by_sample(read_tsv(Path("alignment_and_coverage_qc/genome_coverage_summary.tsv")))
fastq_qc = index_by_sample(read_tsv(Path("inspect_fastq_files/per_sample_fastq_qc.tsv")))
trim_qc = index_by_sample(read_tsv(Path("trim_reads/trimming_summary.tsv")))
metadata = load_sample_metadata()

samples = sorted(set(alignment_qc) | set(genome_qc) | set(fastq_qc) | set(trim_qc) | set(metadata))

metrics_rows = []
status_rows = []
issues = []

for sample in samples:
    aln = alignment_qc.get(sample, {})
    genome = genome_qc.get(sample, {})
    fastq = fastq_qc.get(sample, {})
    trim = trim_qc.get(sample, {})
    meta = metadata.get(sample, {})

    r1_q30 = to_float(fastq.get("r1_q30_fraction"))
    r2_q30 = to_float(fastq.get("r2_q30_fraction"))
    retained = to_float(trim.get("retained_fraction"))
    mapped_percent = to_float(aln.get("mapped_percent"))
    mean_depth = to_float(aln.get("mean_depth") or genome.get("mean_depth"))
    median_depth = to_float(aln.get("median_depth") or genome.get("median_depth"))
    breadth_ge10x = to_float(aln.get("breadth_ge10x") or genome.get("breadth_ge10x"))
    breadth_ge20x = to_float(genome.get("breadth_ge20x"))
    tracked_fraction = to_float(aln.get("tracked_sites_passing_fraction"))

    sample_issues_before = len(issues)

    if r1_q30 is not None and r1_q30 < MIN_Q30_FRACTION:
        add_review(
            issues,
            sample,
            "r1_q30_fraction",
            r1_q30,
            MIN_Q30_FRACTION,
            "R1 Q30 fraction is below reporting threshold",
        )

    if r2_q30 is not None and r2_q30 < MIN_Q30_FRACTION:
        add_review(
            issues,
            sample,
            "r2_q30_fraction",
            r2_q30,
            MIN_Q30_FRACTION,
            "R2 Q30 fraction is below reporting threshold",
        )

    if retained is not None and retained < MIN_TRIM_RETAINED_FRACTION:
        add_review(
            issues,
            sample,
            "retained_fraction",
            retained,
            MIN_TRIM_RETAINED_FRACTION,
            "Read retention after trimming is below reporting threshold",
        )

    if mapped_percent is not None and mapped_percent < MIN_MAPPED_PERCENT:
        add_review(
            issues,
            sample,
            "mapped_percent",
            mapped_percent,
            MIN_MAPPED_PERCENT,
            "Mapped read percentage is below reporting threshold",
        )

    if mean_depth is not None and mean_depth < MIN_MEAN_DEPTH:
        add_review(
            issues,
            sample,
            "mean_depth",
            mean_depth,
            MIN_MEAN_DEPTH,
            "Mean SARS-CoV-2 genome depth is below reporting threshold",
        )

    if breadth_ge10x is not None and breadth_ge10x < MIN_BREADTH_GE10X:
        add_review(
            issues,
            sample,
            "breadth_ge10x",
            breadth_ge10x,
            MIN_BREADTH_GE10X,
            "Genome breadth covered at >=10x is below reporting threshold",
        )

    if tracked_fraction is not None and tracked_fraction < MIN_TRACKED_SITE_FRACTION:
        add_review(
            issues,
            sample,
            "tracked_sites_passing_fraction",
            tracked_fraction,
            MIN_TRACKED_SITE_FRACTION,
            "Tracked mutation-site coverage fraction is below reporting threshold",
        )

    available_metric_count = sum(
        value is not None
        for value in [
            r1_q30,
            r2_q30,
            retained,
            mapped_percent,
            mean_depth,
            breadth_ge10x,
            tracked_fraction,
        ]
    )

    if available_metric_count == 0:
        qc_status = "INSUFFICIENT_DATA"
    elif len(issues) > sample_issues_before:
        qc_status = "REVIEW"
    else:
        qc_status = "PASS"

    metrics_rows.append({
        "sample": sample,
        "collection_date": pick(meta, ["collection_date", "date", "sampling_date"]),
        "location_name": pick(meta, ["location_name", "location", "site"]),
        "r1_reads": fastq.get("r1_reads", ""),
        "r2_reads": fastq.get("r2_reads", ""),
        "read_pairs": fastq.get("read_pairs", ""),
        "r1_q30_fraction": "" if r1_q30 is None else r1_q30,
        "r2_q30_fraction": "" if r2_q30 is None else r2_q30,
        "trim_input_reads": trim.get("input_reads", ""),
        "trim_output_reads": trim.get("output_reads", ""),
        "trim_retained_fraction": "" if retained is None else retained,
        "mapped_reads": aln.get("mapped_reads", ""),
        "mapped_percent": "" if mapped_percent is None else mapped_percent,
        "properly_paired_percent": aln.get("properly_paired_percent", ""),
        "mean_depth": "" if mean_depth is None else mean_depth,
        "median_depth": "" if median_depth is None else median_depth,
        "breadth_ge10x": "" if breadth_ge10x is None else breadth_ge10x,
        "breadth_ge20x": "" if breadth_ge20x is None else breadth_ge20x,
        "tracked_sites_passing_fraction": "" if tracked_fraction is None else tracked_fraction,
        "tracked_sites_passing_10x": aln.get("tracked_sites_passing_10x", ""),
        "tracked_sites_total": aln.get("tracked_sites_total", ""),
        "bam": aln.get("bam", ""),
    })

    status_rows.append({
        "sample": sample,
        "qc_status": qc_status,
        "review_issue_count": len(issues) - sample_issues_before,
        "available_metric_count": available_metric_count,
    })

write_tsv(
    SAMPLE_QC_METRICS,
    metrics_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "r1_reads",
        "r2_reads",
        "read_pairs",
        "r1_q30_fraction",
        "r2_q30_fraction",
        "trim_input_reads",
        "trim_output_reads",
        "trim_retained_fraction",
        "mapped_reads",
        "mapped_percent",
        "properly_paired_percent",
        "mean_depth",
        "median_depth",
        "breadth_ge10x",
        "breadth_ge20x",
        "tracked_sites_passing_fraction",
        "tracked_sites_passing_10x",
        "tracked_sites_total",
        "bam",
    ],
)

write_tsv(
    SAMPLE_QC_STATUS,
    status_rows,
    [
        "sample",
        "qc_status",
        "review_issue_count",
        "available_metric_count",
    ],
)

write_csv(
    QC_ISSUES,
    issues,
    [
        "severity",
        "sample",
        "metric",
        "value",
        "threshold",
        "issue",
    ],
)

draw_barplot(
    BREADTH_PLOT,
    metrics_rows,
    "breadth_ge10x",
    "SARS-CoV-2 genome breadth covered at >=10x",
    threshold=MIN_BREADTH_GE10X,
    x_label="fraction of reference genome",
)

draw_barplot(
    DEPTH_PLOT,
    metrics_rows,
    "mean_depth",
    "Mean SARS-CoV-2 genome depth",
    threshold=MIN_MEAN_DEPTH,
    x_label="mean depth",
)

draw_status_plot(QC_STATUS_PLOT, status_rows)

status_counts = defaultdict(int)
for row in status_rows:
    status_counts[row["qc_status"]] += 1

workflow_status = "PASS"
if status_counts.get("REVIEW", 0) or status_counts.get("INSUFFICIENT_DATA", 0):
    workflow_status = "WARNING"

summary = {
    "status": workflow_status,
    "sample_count": len(samples),
    "pass_samples": status_counts.get("PASS", 0),
    "review_samples": status_counts.get("REVIEW", 0),
    "insufficient_data_samples": status_counts.get("INSUFFICIENT_DATA", 0),
    "review_issue_count": len(issues),
    "thresholds": {
        "min_q30_fraction": MIN_Q30_FRACTION,
        "min_trim_retained_fraction": MIN_TRIM_RETAINED_FRACTION,
        "min_mapped_percent": MIN_MAPPED_PERCENT,
        "min_mean_depth": MIN_MEAN_DEPTH,
        "min_breadth_ge10x": MIN_BREADTH_GE10X,
        "min_tracked_site_fraction": MIN_TRACKED_SITE_FRACTION,
    },
    "outputs": {
        "sample_qc_metrics": str(SAMPLE_QC_METRICS),
        "sample_qc_status": str(SAMPLE_QC_STATUS),
        "sample_qc_issues": str(QC_ISSUES),
        "coverage_breadth_plot": str(BREADTH_PLOT),
        "mean_depth_plot": str(DEPTH_PLOT),
        "qc_status_plot": str(QC_STATUS_PLOT),
        "report": str(REPORT_HTML),
    },
}

with QC_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 sample QC report</title>
</head>
<body>
  <h1>SARS-CoV-2 sample QC report</h1>
  <p>Status: <strong>{html.escape(workflow_status)}</strong></p>

  <p>
    QC flags are reporting flags only. This node does not remove samples from
    downstream analysis.
  </p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>PASS samples: <code>{status_counts.get("PASS", 0)}</code></li>
    <li>Review samples: <code>{status_counts.get("REVIEW", 0)}</code></li>
    <li>Insufficient-data samples: <code>{status_counts.get("INSUFFICIENT_DATA", 0)}</code></li>
    <li>Review issues: <code>{len(issues)}</code></li>
  </ul>

  <h2>Plots</h2>
  <p><img src="plots/sample_qc_status.svg" alt="Sample QC status" width="720"></p>
  <p><img src="plots/sample_coverage_breadth.svg" alt="Coverage breadth" width="950"></p>
  <p><img src="plots/sample_mean_depth.svg" alt="Mean depth" width="950"></p>

  <h2>Sample Status</h2>
  {html_table(status_rows, ["sample", "qc_status", "review_issue_count", "available_metric_count"])}

  <h2>Sample Metrics</h2>
  {html_table(metrics_rows, ["sample", "collection_date", "location_name", "r1_q30_fraction", "r2_q30_fraction", "trim_retained_fraction", "mapped_percent", "mean_depth", "breadth_ge10x", "tracked_sites_passing_fraction"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="sample_qc_metrics.tsv">sample_qc_metrics.tsv</a></li>
    <li><a href="sample_qc_status.tsv">sample_qc_status.tsv</a></li>
    <li><a href="sample_qc_issues.csv">sample_qc_issues.csv</a></li>
    <li><a href="sample_qc_report_summary.json">sample_qc_report_summary.json</a></li>
    <li><a href="plots/sample_qc_status.svg">sample_qc_status.svg</a></li>
    <li><a href="plots/sample_coverage_breadth.svg">sample_coverage_breadth.svg</a></li>
    <li><a href="plots/sample_mean_depth.svg">sample_mean_depth.svg</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 sample QC report complete.")
print(f"Status: {workflow_status}")
print(f"Samples: {len(samples)}")
print(f"Review samples: {status_counts.get('REVIEW', 0)}")
print(f"Outputs written to: {OUTDIR}")