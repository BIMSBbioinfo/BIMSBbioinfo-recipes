#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("ripseq_qc")
OUTDIR.mkdir(parents=True, exist_ok=True)

RAW_COUNTS_PATH = Path("standardize_rip_count_matrix/standardized_counts.tsv")
NORMALIZED_COUNTS_PATH = Path("normalize_rip_counts/normalized_counts.tsv")
LOG2_COUNTS_PATH = Path("normalize_rip_counts/log2_normalized_counts.tsv")
SIZE_FACTORS_PATH = Path("normalize_rip_counts/size_factors.tsv")
COLDATA_PATH = Path("prepare_sample_metadata/coldata.tsv")

SAMPLE_QC_OUT = OUTDIR / "sample_qc_metrics.tsv"
GROUP_QC_OUT = OUTDIR / "group_qc_summary.tsv"
CORRELATION_MATRIX_OUT = OUTDIR / "sample_correlation_matrix.tsv"
CORRELATION_LONG_OUT = OUTDIR / "sample_correlation_pairs.tsv"
RIP_INPUT_SIGNAL_OUT = OUTDIR / "rip_input_signal_summary.tsv"
SUMMARY_JSON_OUT = OUTDIR / "ripseq_qc_summary.json"
REPORT_HTML_OUT = OUTDIR / "report.html"

LIBRARY_SIZE_PLOT = OUTDIR / "library_size_plot.svg"
DETECTED_GENES_PLOT = OUTDIR / "detected_genes_plot.svg"
SIZE_FACTOR_PLOT = OUTDIR / "size_factor_plot.svg"
CORRELATION_HEATMAP = OUTDIR / "sample_correlation_heatmap.svg"
RIP_INPUT_SIGNAL_PLOT = OUTDIR / "rip_input_signal_plot.svg"

ISSUES_OUT = OUTDIR / "qc_issues.csv"


def write_issues(rows):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["level", "item", "message"])
        writer.writeheader()
        if rows:
            writer.writerows(rows)
        else:
            writer.writerow({
                "level": "PASS",
                "item": "ripseq_qc",
                "message": "No issues found"
            })


def fail(message, item="ripseq_qc"):
    write_issues([{
        "level": "ERROR",
        "item": item,
        "message": message
    }])
    raise SystemExit(message)


def read_tsv_rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            fail(f"File has no header: {path}", str(path))
        return list(reader), list(reader.fieldnames)


def parse_float(value, item):
    try:
        parsed = float(str(value).strip())
    except ValueError:
        fail(f"Non-numeric value in {item}: {value}", item)

    if not math.isfinite(parsed):
        fail(f"Non-finite value in {item}: {value}", item)

    return parsed


def mean(values):
    return sum(values) / len(values) if values else float("nan")


def median(values):
    if not values:
        return float("nan")

    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2

    if n % 2:
        return ordered[mid]

    return (ordered[mid - 1] + ordered[mid]) / 2.0


def sample_sd(values):
    if len(values) < 2:
        return 0.0

    m = mean(values)
    variance = sum((value - m) ** 2 for value in values) / (len(values) - 1)
    return math.sqrt(variance)


def pearson(x, y):
    if len(x) != len(y) or len(x) < 2:
        return float("nan")

    mx = mean(x)
    my = mean(y)

    dx = [value - mx for value in x]
    dy = [value - my for value in y]

    denom_x = math.sqrt(sum(value * value for value in dx))
    denom_y = math.sqrt(sum(value * value for value in dy))

    if denom_x == 0 or denom_y == 0:
        return float("nan")

    return sum(a * b for a, b in zip(dx, dy)) / (denom_x * denom_y)


def format_number(value):
    if value is None:
        return ""
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return f"{value:.6g}"
    return str(value)


def load_count_table(path):
    rows, fields = read_tsv_rows(path)

    if "gene_id" not in fields:
        fail(f"Count table must contain gene_id column: {path}", str(path))

    sample_fields = [field for field in fields if field not in ("gene_id", "gene_name")]

    genes = []
    seen = set()

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        if gene_id in seen:
            fail(f"Duplicate gene_id in count table: {gene_id}", gene_id)

        seen.add(gene_id)

        gene_name = (row.get("gene_name") or "").strip()
        values = {
            sample: parse_float(row.get(sample, ""), f"{gene_id}/{sample}")
            for sample in sample_fields
        }

        genes.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "values": values
        })

    if not genes:
        fail(f"Count table contains no genes: {path}", str(path))

    return genes, sample_fields


def load_size_factors(path):
    rows, fields = read_tsv_rows(path)

    if "sample" not in fields or "size_factor" not in fields:
        fail("size_factors.tsv must contain sample and size_factor columns", str(path))

    size_factors = {}
    raw_totals = {}

    for row in rows:
        sample = (row.get("sample") or "").strip()
        if not sample:
            continue

        size_factors[sample] = parse_float(row.get("size_factor", ""), f"{sample}/size_factor")

        if "raw_total_counts" in fields:
            raw_totals[sample] = parse_float(row.get("raw_total_counts", ""), f"{sample}/raw_total_counts")

    return size_factors, raw_totals


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: format_number(row.get(field, ""))
                for field in fields
            })


def color_for_group(condition, assay):
    assay = assay.lower()
    condition = condition.lower()

    if assay == "rip" and condition == "treatment":
        return "#C62828"
    if assay == "rip":
        return "#D95F02"
    if assay == "input" and condition == "treatment":
        return "#4C78A8"
    if assay == "input":
        return "#72B7B2"
    return "#666666"


def draw_barplot(path, title, rows, label_key, value_key, color_key=None, y_label="Value"):
    width = 1000
    height = 460
    left = 90
    right = 40
    top = 60
    bottom = 130
    plot_width = width - left - right
    plot_height = height - top - bottom

    values = [float(row[value_key]) for row in rows]
    max_value = max(values + [1.0])
    step = plot_width / max(len(rows), 1)
    bar_width = step * 0.65

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="18">{html.escape(title)}</text>',
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="#333"/>',
        f'<text x="22" y="{top + plot_height / 2}" text-anchor="middle" transform="rotate(-90 22,{top + plot_height / 2})" font-family="Arial" font-size="13">{html.escape(y_label)}</text>'
    ]

    for i, row in enumerate(rows):
        value = float(row[value_key])
        label = str(row[label_key])

        if color_key:
            color = row[color_key]
        else:
            color = "#4C78A8"

        bar_height = 0 if max_value == 0 else value / max_value * plot_height
        x = left + i * step + (step - bar_width) / 2
        y = top + plot_height - bar_height

        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')
        parts.append(f'<text x="{x + bar_width / 2:.2f}" y="{y - 6:.2f}" text-anchor="middle" font-family="Arial" font-size="10">{format_number(value)}</text>')
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f},{top + plot_height + 18})" '
            f'font-family="Arial" font-size="11">{html.escape(label)}</text>'
        )

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def correlation_color(value):
    if not math.isfinite(value):
        return "#DDDDDD"

    value = max(min(value, 1.0), -1.0)

    if value >= 0:
        intensity = int(255 - value * 160)
        return f"rgb({intensity},{intensity},255)"

    intensity = int(255 + value * 160)
    return f"rgb(255,{intensity},{intensity})"


def draw_heatmap(path, title, samples, matrix):
    cell = 42
    left = 170
    top = 90
    right = 40
    bottom = 170
    width = left + right + cell * len(samples)
    height = top + bottom + cell * len(samples)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="18">{html.escape(title)}</text>'
    ]

    for i, sample_y in enumerate(samples):
        y = top + i * cell
        parts.append(f'<text x="{left - 8}" y="{y + cell / 2 + 4}" text-anchor="end" font-family="Arial" font-size="11">{html.escape(sample_y)}</text>')

        for j, sample_x in enumerate(samples):
            x = left + j * cell
            value = matrix[sample_y][sample_x]
            color = correlation_color(value)

            parts.append(f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" fill="{color}" stroke="white"/>')
            parts.append(f'<text x="{x + cell / 2}" y="{y + cell / 2 + 4}" text-anchor="middle" font-family="Arial" font-size="9">{format_number(value)}</text>')

    for j, sample in enumerate(samples):
        x = left + j * cell + cell / 2
        y = top + len(samples) * cell + 8
        parts.append(
            f'<text x="{x}" y="{y}" text-anchor="end" transform="rotate(-45 {x},{y})" '
            f'font-family="Arial" font-size="11">{html.escape(sample)}</text>'
        )

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


if not RAW_COUNTS_PATH.exists():
    fail(f"Standardized raw count matrix does not exist: {RAW_COUNTS_PATH}", str(RAW_COUNTS_PATH))

if not NORMALIZED_COUNTS_PATH.exists():
    fail(f"Normalized count matrix does not exist: {NORMALIZED_COUNTS_PATH}", str(NORMALIZED_COUNTS_PATH))

if not LOG2_COUNTS_PATH.exists():
    fail(f"Log2 normalized count matrix does not exist: {LOG2_COUNTS_PATH}", str(LOG2_COUNTS_PATH))

if not SIZE_FACTORS_PATH.exists():
    fail(f"Size factor table does not exist: {SIZE_FACTORS_PATH}", str(SIZE_FACTORS_PATH))

if not COLDATA_PATH.exists():
    fail(f"Prepared sample metadata does not exist: {COLDATA_PATH}", str(COLDATA_PATH))

raw_genes, raw_samples = load_count_table(RAW_COUNTS_PATH)
normalized_genes, normalized_samples = load_count_table(NORMALIZED_COUNTS_PATH)
log2_genes, log2_samples = load_count_table(LOG2_COUNTS_PATH)

coldata_rows, coldata_fields = read_tsv_rows(COLDATA_PATH)

if "sample" not in coldata_fields:
    fail("Prepared sample metadata must contain sample column", str(COLDATA_PATH))

sample_metadata = {}
sample_order = []

for row in coldata_rows:
    sample = (row.get("sample") or "").strip()
    if not sample:
        continue

    if sample in sample_metadata:
        fail(f"Duplicate sample in prepared metadata: {sample}", sample)

    sample_metadata[sample] = {
        key: (row.get(key) or "").strip()
        for key in coldata_fields
    }
    sample_order.append(sample)

if not sample_order:
    fail("Prepared sample metadata contains no samples", str(COLDATA_PATH))

for sample in sample_order:
    if sample not in raw_samples:
        fail(f"Sample missing from raw counts: {sample}", str(RAW_COUNTS_PATH))
    if sample not in normalized_samples:
        fail(f"Sample missing from normalized counts: {sample}", str(NORMALIZED_COUNTS_PATH))
    if sample not in log2_samples:
        fail(f"Sample missing from log2 normalized counts: {sample}", str(LOG2_COUNTS_PATH))

size_factors, size_factor_raw_totals = load_size_factors(SIZE_FACTORS_PATH)

raw_by_sample = {sample: [] for sample in sample_order}
normalized_by_sample = {sample: [] for sample in sample_order}
log2_by_sample = {sample: [] for sample in sample_order}

for gene in raw_genes:
    for sample in sample_order:
        raw_by_sample[sample].append(gene["values"][sample])

for gene in normalized_genes:
    for sample in sample_order:
        normalized_by_sample[sample].append(gene["values"][sample])

for gene in log2_genes:
    for sample in sample_order:
        log2_by_sample[sample].append(gene["values"][sample])

sample_qc_rows = []

for sample in sample_order:
    metadata = sample_metadata[sample]
    raw_values = raw_by_sample[sample]
    normalized_values = normalized_by_sample[sample]
    log2_values = log2_by_sample[sample]

    raw_total = sum(raw_values)
    normalized_total = sum(normalized_values)
    detected_genes = sum(1 for value in raw_values if value > 0)
    genes_count_10 = sum(1 for value in raw_values if value >= 10)

    sample_qc_rows.append({
        "sample": sample,
        "condition": metadata.get("condition", ""),
        "assay": metadata.get("assay", ""),
        "replicate": metadata.get("replicate", ""),
        "raw_total_counts": raw_total,
        "normalized_total_counts": normalized_total,
        "size_factor": size_factors.get(sample, float("nan")),
        "detected_genes": detected_genes,
        "genes_with_count_at_least_10": genes_count_10,
        "median_log2_normalized_count": median(log2_values),
        "mean_log2_normalized_count": mean(log2_values),
        "sd_log2_normalized_count": sample_sd(log2_values),
        "plot_color": color_for_group(metadata.get("condition", ""), metadata.get("assay", ""))
    })

sample_qc_fields = [
    "sample",
    "condition",
    "assay",
    "replicate",
    "raw_total_counts",
    "normalized_total_counts",
    "size_factor",
    "detected_genes",
    "genes_with_count_at_least_10",
    "median_log2_normalized_count",
    "mean_log2_normalized_count",
    "sd_log2_normalized_count"
]

write_tsv(SAMPLE_QC_OUT, sample_qc_rows, sample_qc_fields)

grouped = {}

for row in sample_qc_rows:
    key = (row["condition"], row["assay"])
    grouped.setdefault(key, []).append(row)

group_rows = []

for (condition, assay), rows in sorted(grouped.items()):
    group_rows.append({
        "condition": condition,
        "assay": assay,
        "sample_count": len(rows),
        "mean_raw_total_counts": mean([float(row["raw_total_counts"]) for row in rows]),
        "mean_normalized_total_counts": mean([float(row["normalized_total_counts"]) for row in rows]),
        "mean_detected_genes": mean([float(row["detected_genes"]) for row in rows]),
        "mean_size_factor": mean([float(row["size_factor"]) for row in rows]),
        "median_log2_normalized_count": median([float(row["median_log2_normalized_count"]) for row in rows])
    })

group_fields = [
    "condition",
    "assay",
    "sample_count",
    "mean_raw_total_counts",
    "mean_normalized_total_counts",
    "mean_detected_genes",
    "mean_size_factor",
    "median_log2_normalized_count"
]

write_tsv(GROUP_QC_OUT, group_rows, group_fields)

correlation_matrix = {
    sample_a: {}
    for sample_a in sample_order
}

correlation_pairs = []

for sample_a in sample_order:
    for sample_b in sample_order:
        value = pearson(log2_by_sample[sample_a], log2_by_sample[sample_b])
        correlation_matrix[sample_a][sample_b] = value

for i, sample_a in enumerate(sample_order):
    for sample_b in sample_order[i + 1:]:
        same_condition = sample_metadata[sample_a].get("condition", "") == sample_metadata[sample_b].get("condition", "")
        same_assay = sample_metadata[sample_a].get("assay", "") == sample_metadata[sample_b].get("assay", "")

        correlation_pairs.append({
            "sample_a": sample_a,
            "sample_b": sample_b,
            "condition_a": sample_metadata[sample_a].get("condition", ""),
            "condition_b": sample_metadata[sample_b].get("condition", ""),
            "assay_a": sample_metadata[sample_a].get("assay", ""),
            "assay_b": sample_metadata[sample_b].get("assay", ""),
            "same_condition": "yes" if same_condition else "no",
            "same_assay": "yes" if same_assay else "no",
            "pearson_correlation": correlation_matrix[sample_a][sample_b]
        })

with CORRELATION_MATRIX_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["sample"] + sample_order)

    for sample_a in sample_order:
        writer.writerow(
            [sample_a] + [format_number(correlation_matrix[sample_a][sample_b]) for sample_b in sample_order]
        )

correlation_pair_fields = [
    "sample_a",
    "sample_b",
    "condition_a",
    "condition_b",
    "assay_a",
    "assay_b",
    "same_condition",
    "same_assay",
    "pearson_correlation"
]

write_tsv(CORRELATION_LONG_OUT, correlation_pairs, correlation_pair_fields)

conditions = sorted({
    sample_metadata[sample].get("condition", "")
    for sample in sample_order
    if sample_metadata[sample].get("condition", "")
})

rip_input_signal_rows = []

for condition in conditions:
    rip_samples = [
        sample for sample in sample_order
        if sample_metadata[sample].get("condition", "") == condition
        and sample_metadata[sample].get("assay", "").lower() == "rip"
    ]

    input_samples = [
        sample for sample in sample_order
        if sample_metadata[sample].get("condition", "") == condition
        and sample_metadata[sample].get("assay", "").lower() == "input"
    ]

    if not rip_samples or not input_samples:
        continue

    gene_ratios = []

    for gene in normalized_genes:
        values = gene["values"]
        rip_mean = mean([values[sample] for sample in rip_samples])
        input_mean = mean([values[sample] for sample in input_samples])
        gene_ratios.append(math.log2((rip_mean + 1.0) / (input_mean + 1.0)))

    rip_input_signal_rows.append({
        "condition": condition,
        "rip_sample_count": len(rip_samples),
        "input_sample_count": len(input_samples),
        "median_log2_rip_over_input": median(gene_ratios),
        "mean_log2_rip_over_input": mean(gene_ratios),
        "genes_with_log2_rip_over_input_at_least_1": sum(1 for value in gene_ratios if value >= 1.0),
        "genes_with_log2_rip_over_input_at_most_minus_1": sum(1 for value in gene_ratios if value <= -1.0)
    })

rip_input_signal_fields = [
    "condition",
    "rip_sample_count",
    "input_sample_count",
    "median_log2_rip_over_input",
    "mean_log2_rip_over_input",
    "genes_with_log2_rip_over_input_at_least_1",
    "genes_with_log2_rip_over_input_at_most_minus_1"
]

write_tsv(RIP_INPUT_SIGNAL_OUT, rip_input_signal_rows, rip_input_signal_fields)

plot_rows = [
    {**row, "sample_label": row["sample"]}
    for row in sample_qc_rows
]

draw_barplot(
    LIBRARY_SIZE_PLOT,
    "RIP-seq raw library sizes",
    plot_rows,
    "sample_label",
    "raw_total_counts",
    "plot_color",
    "Raw total counts"
)

draw_barplot(
    DETECTED_GENES_PLOT,
    "Detected genes per sample",
    plot_rows,
    "sample_label",
    "detected_genes",
    "plot_color",
    "Detected genes"
)

draw_barplot(
    SIZE_FACTOR_PLOT,
    "RIP-seq normalization size factors",
    plot_rows,
    "sample_label",
    "size_factor",
    "plot_color",
    "Size factor"
)

draw_heatmap(
    CORRELATION_HEATMAP,
    "Sample correlation heatmap",
    sample_order,
    correlation_matrix
)

if rip_input_signal_rows:
    signal_plot_rows = [
        {
            "condition": row["condition"],
            "median_log2_rip_over_input": row["median_log2_rip_over_input"],
            "plot_color": "#D95F02"
        }
        for row in rip_input_signal_rows
    ]

    draw_barplot(
        RIP_INPUT_SIGNAL_PLOT,
        "Median RIP/Input signal by condition",
        signal_plot_rows,
        "condition",
        "median_log2_rip_over_input",
        "plot_color",
        "Median log2 RIP/Input"
    )
else:
    RIP_INPUT_SIGNAL_PLOT.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="700" height="180">'
        '<rect width="100%" height="100%" fill="white"/>'
        '<text x="350" y="90" text-anchor="middle" font-family="Arial" font-size="16">'
        'No matched RIP/Input groups available</text></svg>',
        encoding="utf-8"
    )

correlations_same_assay_condition = [
    float(row["pearson_correlation"])
    for row in correlation_pairs
    if row["same_condition"] == "yes"
    and row["same_assay"] == "yes"
    and format_number(row["pearson_correlation"]) != ""
]

warnings = []

if correlations_same_assay_condition:
    min_replicate_corr = min(correlations_same_assay_condition)
    median_replicate_corr = median(correlations_same_assay_condition)

    if min_replicate_corr < 0.75:
        warnings.append({
            "level": "WARNING",
            "item": "replicate_correlation",
            "message": f"At least one same-condition same-assay sample pair has correlation below 0.75: {format_number(min_replicate_corr)}"
        })
else:
    min_replicate_corr = None
    median_replicate_corr = None
    warnings.append({
        "level": "WARNING",
        "item": "replicate_correlation",
        "message": "No same-condition same-assay sample pairs available for replicate correlation QC"
    })

raw_totals = [float(row["raw_total_counts"]) for row in sample_qc_rows]
library_size_ratio = max(raw_totals) / min(raw_totals) if min(raw_totals) > 0 else float("inf")

if library_size_ratio > 5:
    warnings.append({
        "level": "WARNING",
        "item": "library_size",
        "message": f"Maximum/minimum library size ratio is high: {format_number(library_size_ratio)}"
    })

detected_genes = [float(row["detected_genes"]) for row in sample_qc_rows]
detected_ratio = max(detected_genes) / min(detected_genes) if min(detected_genes) > 0 else float("inf")

if detected_ratio > 2:
    warnings.append({
        "level": "WARNING",
        "item": "detected_genes",
        "message": f"Maximum/minimum detected gene ratio is high: {format_number(detected_ratio)}"
    })

summary = {
    "status": "WARNING" if warnings else "PASS",
    "sample_count": len(sample_order),
    "gene_count": len(raw_genes),
    "conditions": conditions,
    "assays": sorted({
        sample_metadata[sample].get("assay", "")
        for sample in sample_order
        if sample_metadata[sample].get("assay", "")
    }),
    "library_size_ratio_max_over_min": library_size_ratio,
    "detected_gene_ratio_max_over_min": detected_ratio,
    "median_replicate_correlation": median_replicate_corr,
    "minimum_replicate_correlation": min_replicate_corr,
    "outputs": {
        "sample_qc_metrics": str(SAMPLE_QC_OUT),
        "group_qc_summary": str(GROUP_QC_OUT),
        "sample_correlation_matrix": str(CORRELATION_MATRIX_OUT),
        "sample_correlation_pairs": str(CORRELATION_LONG_OUT),
        "rip_input_signal_summary": str(RIP_INPUT_SIGNAL_OUT),
        "library_size_plot": str(LIBRARY_SIZE_PLOT),
        "detected_genes_plot": str(DETECTED_GENES_PLOT),
        "size_factor_plot": str(SIZE_FACTOR_PLOT),
        "sample_correlation_heatmap": str(CORRELATION_HEATMAP),
        "rip_input_signal_plot": str(RIP_INPUT_SIGNAL_PLOT),
        "html_report": str(REPORT_HTML_OUT)
    }
}

with SUMMARY_JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues(warnings)

qc_rows_html = []
for row in sample_qc_rows:
    qc_rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(row['assay'])}</td>"
        f"<td>{html.escape(str(row['replicate']))}</td>"
        f"<td>{format_number(row['raw_total_counts'])}</td>"
        f"<td>{format_number(row['detected_genes'])}</td>"
        f"<td>{format_number(row['size_factor'])}</td>"
        "</tr>"
    )

warning_html = ""
if warnings:
    warning_html = "<h2>Warnings</h2><ul>" + "".join(
        f"<li><strong>{html.escape(row['item'])}</strong>: {html.escape(row['message'])}</li>"
        for row in warnings
    ) + "</ul>"

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq QC</title>
</head>
<body>
  <h1>RIP-seq QC</h1>
  <p>
    Quality-control summary for the RIP-seq count workflow after count standardization
    and normalization.
  </p>

  <h2>Status</h2>
  <ul>
    <li>Status: <code>{summary['status']}</code></li>
    <li>Samples: <code>{summary['sample_count']}</code></li>
    <li>Genes: <code>{summary['gene_count']}</code></li>
    <li>Library size max/min ratio: <code>{format_number(library_size_ratio)}</code></li>
    <li>Detected gene max/min ratio: <code>{format_number(detected_ratio)}</code></li>
    <li>Median replicate correlation: <code>{format_number(median_replicate_corr)}</code></li>
  </ul>

  {warning_html}

  <h2>Plots</h2>
  <ul>
    <li><a href="library_size_plot.svg">Library size plot</a></li>
    <li><a href="detected_genes_plot.svg">Detected genes plot</a></li>
    <li><a href="size_factor_plot.svg">Size factor plot</a></li>
    <li><a href="sample_correlation_heatmap.svg">Sample correlation heatmap</a></li>
    <li><a href="rip_input_signal_plot.svg">RIP/Input signal plot</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="sample_qc_metrics.tsv">Sample QC metrics</a></li>
    <li><a href="group_qc_summary.tsv">Group QC summary</a></li>
    <li><a href="sample_correlation_matrix.tsv">Sample correlation matrix</a></li>
    <li><a href="sample_correlation_pairs.tsv">Sample correlation pairs</a></li>
    <li><a href="rip_input_signal_summary.tsv">RIP/Input signal summary</a></li>
    <li><a href="ripseq_qc_summary.json">QC JSON summary</a></li>
  </ul>

  <h2>Sample Metrics</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>sample</th>
      <th>condition</th>
      <th>assay</th>
      <th>replicate</th>
      <th>raw total counts</th>
      <th>detected genes</th>
      <th>size factor</th>
    </tr>
    {''.join(qc_rows_html)}
  </table>
</body>
</html>
"""

REPORT_HTML_OUT.write_text(report_html, encoding="utf-8")

print("RIP-seq QC complete.")
print(f"Status: {summary['status']}")
print(f"Samples: {len(sample_order)}")
print(f"Genes: {len(raw_genes)}")
print(f"Outputs written to: {OUTDIR}")