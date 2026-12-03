#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import math
from pathlib import Path


OUTDIR = Path("inspect_fastq_files")
OUTDIR.mkdir(parents=True, exist_ok=True)

SAMPLE_SHEET_DEFAULT = Path("input/sample_sheet.csv")

FILE_QC_OUT = OUTDIR / "fastq_file_qc.tsv"
SAMPLE_QC_OUT = OUTDIR / "sample_fastq_qc.tsv"
ADAPTER_SUMMARY_OUT = OUTDIR / "adapter_summary.tsv"
BASE_COMPOSITION_OUT = OUTDIR / "base_composition_by_cycle.tsv"
LENGTH_DISTRIBUTION_OUT = OUTDIR / "read_length_distribution.tsv"
ISSUES_OUT = OUTDIR / "fastq_qc_issues.csv"
SUMMARY_JSON_OUT = OUTDIR / "fastq_qc_summary.json"
REPORT_HTML_OUT = OUTDIR / "report.html"

READ_COUNT_PLOT = OUTDIR / "read_count_plot.svg"
MEAN_QUALITY_PLOT = OUTDIR / "mean_quality_plot.svg"
GC_CONTENT_PLOT = OUTDIR / "gc_content_plot.svg"
ADAPTER_SIGNAL_PLOT = OUTDIR / "adapter_signal_plot.svg"


ADAPTER_SEQUENCES = {
    "illumina_truseq_universal": "AGATCGGAAGAG",
    "illumina_truseq_read1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "illumina_truseq_read2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    "nextera_transposase": "CTGTCTCTTATACACATCT"
}


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        return {}

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_text_auto(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def mean(values):
    return sum(values) / len(values) if values else 0.0


def median(values):
    if not values:
        return 0.0

    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2

    if n % 2:
        return ordered[mid]

    return (ordered[mid - 1] + ordered[mid]) / 2.0


def format_number(value):
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return f"{value:.6g}"
    return str(value)


def phred_scores(quality):
    return [ord(char) - 33 for char in quality]


def detect_adapter(seq):
    seq_upper = seq.upper()
    hits = []

    for adapter_name, adapter_seq in ADAPTER_SEQUENCES.items():
        seed = adapter_seq[:12]
        if seed in seq_upper:
            hits.append(adapter_name)

    return hits


def iter_fastq_records(path, max_records):
    with open_text_auto(path) as fh:
        records = 0

        while records < max_records:
            header = fh.readline()
            if header == "":
                break

            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()

            if not seq or not plus or not qual:
                yield {
                    "error": f"Incomplete FASTQ record after {records} complete records"
                }
                break

            records += 1

            yield {
                "header": header.rstrip("\n\r"),
                "seq": seq.rstrip("\n\r"),
                "plus": plus.rstrip("\n\r"),
                "qual": qual.rstrip("\n\r")
            }


def inspect_fastq(path, sample, mate, max_records):
    metrics = {
        "sample": sample,
        "mate": mate,
        "path": str(path),
        "exists": path.exists(),
        "records_inspected": 0,
        "format_ok": True,
        "error": "",
        "read_length_min": "",
        "read_length_median": "",
        "read_length_max": "",
        "mean_read_length": "",
        "mean_gc_fraction": "",
        "mean_quality": "",
        "median_quality": "",
        "low_quality_read_fraction": "",
        "ambiguous_base_fraction": "",
        "adapter_read_fraction": "",
        "adapter_hit_count": 0,
        "truseq_universal_hits": 0,
        "truseq_read1_hits": 0,
        "truseq_read2_hits": 0,
        "nextera_hits": 0
    }

    length_counts = {}
    cycle_counts = {}
    qualities = []
    read_mean_qualities = []
    lengths = []
    gc_fractions = []
    ambiguous_bases = 0
    total_bases = 0
    low_quality_reads = 0
    adapter_reads = 0
    adapter_hit_counter = {name: 0 for name in ADAPTER_SEQUENCES}

    if not path.exists():
        metrics["format_ok"] = False
        metrics["error"] = "File does not exist"
        return metrics, length_counts, cycle_counts

    for record in iter_fastq_records(path, max_records):
        if "error" in record:
            metrics["format_ok"] = False
            metrics["error"] = record["error"]
            break

        header = record["header"]
        seq = record["seq"]
        plus = record["plus"]
        qual = record["qual"]

        if not header.startswith("@"):
            metrics["format_ok"] = False
            metrics["error"] = f"Header does not start with @ at inspected record {metrics['records_inspected'] + 1}"
            break

        if not plus.startswith("+"):
            metrics["format_ok"] = False
            metrics["error"] = f"Separator does not start with + at inspected record {metrics['records_inspected'] + 1}"
            break

        if len(seq) != len(qual):
            metrics["format_ok"] = False
            metrics["error"] = f"Sequence and quality length differ at inspected record {metrics['records_inspected'] + 1}"
            break

        metrics["records_inspected"] += 1

        seq_upper = seq.upper()
        length = len(seq_upper)
        lengths.append(length)
        length_counts[length] = length_counts.get(length, 0) + 1

        gc_count = seq_upper.count("G") + seq_upper.count("C")
        n_count = seq_upper.count("N") + seq_upper.count(".")
        ambiguous_bases += n_count
        total_bases += length

        if length > 0:
            gc_fractions.append(gc_count / length)

        scores = phred_scores(qual)
        qualities.extend(scores)

        read_mean_quality = mean(scores)
        read_mean_qualities.append(read_mean_quality)

        if read_mean_quality < 20:
            low_quality_reads += 1

        adapter_hits = detect_adapter(seq_upper)
        if adapter_hits:
            adapter_reads += 1
            for adapter_name in adapter_hits:
                adapter_hit_counter[adapter_name] += 1

        for cycle, base in enumerate(seq_upper, start=1):
            if cycle not in cycle_counts:
                cycle_counts[cycle] = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "other": 0}

            if base in {"A", "C", "G", "T"}:
                cycle_counts[cycle][base] += 1
            elif base in {"N", "."}:
                cycle_counts[cycle]["N"] += 1
            else:
                cycle_counts[cycle]["other"] += 1

    inspected = metrics["records_inspected"]

    if inspected == 0 and metrics["format_ok"]:
        metrics["format_ok"] = False
        metrics["error"] = "No records inspected"

    if inspected > 0:
        metrics["read_length_min"] = min(lengths)
        metrics["read_length_median"] = median(lengths)
        metrics["read_length_max"] = max(lengths)
        metrics["mean_read_length"] = mean(lengths)
        metrics["mean_gc_fraction"] = mean(gc_fractions)
        metrics["mean_quality"] = mean(qualities)
        metrics["median_quality"] = median(qualities)
        metrics["low_quality_read_fraction"] = low_quality_reads / inspected
        metrics["ambiguous_base_fraction"] = ambiguous_bases / total_bases if total_bases else 0.0
        metrics["adapter_read_fraction"] = adapter_reads / inspected
        metrics["adapter_hit_count"] = adapter_reads
        metrics["truseq_universal_hits"] = adapter_hit_counter["illumina_truseq_universal"]
        metrics["truseq_read1_hits"] = adapter_hit_counter["illumina_truseq_read1"]
        metrics["truseq_read2_hits"] = adapter_hit_counter["illumina_truseq_read2"]
        metrics["nextera_hits"] = adapter_hit_counter["nextera_transposase"]

    return metrics, length_counts, cycle_counts


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: format_number(row.get(field, ""))
                for field in fields
            })


def draw_barplot(path, title, rows, label_key, value_key, color="#4C78A8", y_label="Value"):
    width = 1000
    height = 460
    left = 90
    right = 40
    top = 60
    bottom = 140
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
        label = str(row[label_key])
        value = float(row[value_key])
        x = left + i * step + (step - bar_width) / 2
        bar_height = 0 if max_value == 0 else value / max_value * plot_height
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


def add_issue(issues, severity, item, message):
    issues.append({
        "severity": severity,
        "item": item,
        "message": message
    })


inputs = read_input_json()
sample_sheet_path = Path(get_input_value(inputs, "SAMPLE_SHEET", str(SAMPLE_SHEET_DEFAULT)))
max_records = int(get_input_value(inputs, "FASTQ_QC_MAX_RECORDS", 200000))

issues = []

if not sample_sheet_path.exists():
    add_issue(issues, "ERROR", "SAMPLE_SHEET", f"Sample sheet does not exist: {sample_sheet_path}")

    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
        writer.writeheader()
        writer.writerows(issues)

    raise SystemExit(f"Sample sheet does not exist: {sample_sheet_path}")

with sample_sheet_path.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh)
    sample_rows = list(reader)
    sample_fields = reader.fieldnames or []

required_fields = {"sample", "condition", "assay", "replicate", "read_layout", "fastq_1"}
missing_fields = sorted(required_fields - set(sample_fields))

if missing_fields:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_SHEET",
        "Missing required sample sheet columns: " + ", ".join(missing_fields)
    )

if "fastq_2" not in sample_fields:
    add_issue(issues, "ERROR", "SAMPLE_SHEET", "Missing fastq_2 column")

if any(issue["severity"] == "ERROR" for issue in issues):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
        writer.writeheader()
        writer.writerows(issues)
    raise SystemExit(f"FASTQ inspection failed before reading files. See {ISSUES_OUT}")

file_rows = []
sample_qc_rows = []
adapter_rows = []
length_rows = []
base_rows = []

sample_to_file_metrics = {}

for row in sample_rows:
    sample = (row.get("sample") or "").strip()
    condition = (row.get("condition") or "").strip()
    assay = (row.get("assay") or "").strip()
    replicate = (row.get("replicate") or "").strip()
    read_layout = (row.get("read_layout") or "").strip().lower()
    fastq_1 = Path((row.get("fastq_1") or "").strip())
    fastq_2_text = (row.get("fastq_2") or "").strip()
    fastq_2 = Path(fastq_2_text) if fastq_2_text else None

    if not sample:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", "Encountered row with empty sample")
        continue

    mates = [("R1", fastq_1)]

    if read_layout == "paired_end":
        if fastq_2 is None:
            add_issue(issues, "ERROR", sample, "paired_end sample missing fastq_2")
        else:
            mates.append(("R2", fastq_2))

    sample_to_file_metrics[sample] = []

    for mate, fastq_path in mates:
        metrics, length_counts, cycle_counts = inspect_fastq(
            fastq_path,
            sample,
            mate,
            max_records=max_records
        )

        file_rows.append(metrics)
        sample_to_file_metrics[sample].append(metrics)

        if not metrics["format_ok"]:
            add_issue(issues, "ERROR", f"{sample}/{mate}", metrics["error"])

        if metrics["format_ok"]:
            if metrics["mean_quality"] != "" and float(metrics["mean_quality"]) < 25:
                add_issue(
                    issues,
                    "WARNING",
                    f"{sample}/{mate}",
                    "Mean base quality below 25"
                )

            if metrics["adapter_read_fraction"] != "" and float(metrics["adapter_read_fraction"]) > 0.05:
                add_issue(
                    issues,
                    "WARNING",
                    f"{sample}/{mate}",
                    "More than 5% of inspected reads contain adapter-like sequence"
                )

            if metrics["ambiguous_base_fraction"] != "" and float(metrics["ambiguous_base_fraction"]) > 0.01:
                add_issue(
                    issues,
                    "WARNING",
                    f"{sample}/{mate}",
                    "More than 1% ambiguous bases"
                )

        for length, count in sorted(length_counts.items()):
            length_rows.append({
                "sample": sample,
                "condition": condition,
                "assay": assay,
                "mate": mate,
                "read_length": length,
                "count": count
            })

        for cycle, counts in sorted(cycle_counts.items()):
            total = sum(counts.values())
            base_rows.append({
                "sample": sample,
                "condition": condition,
                "assay": assay,
                "mate": mate,
                "cycle": cycle,
                "A": counts["A"],
                "C": counts["C"],
                "G": counts["G"],
                "T": counts["T"],
                "N": counts["N"],
                "other": counts["other"],
                "total": total,
                "gc_fraction": ((counts["G"] + counts["C"]) / total) if total else 0.0
            })

        adapter_rows.append({
            "sample": sample,
            "condition": condition,
            "assay": assay,
            "mate": mate,
            "adapter_read_fraction": metrics["adapter_read_fraction"],
            "adapter_hit_count": metrics["adapter_hit_count"],
            "truseq_universal_hits": metrics["truseq_universal_hits"],
            "truseq_read1_hits": metrics["truseq_read1_hits"],
            "truseq_read2_hits": metrics["truseq_read2_hits"],
            "nextera_hits": metrics["nextera_hits"]
        })

for row in sample_rows:
    sample = (row.get("sample") or "").strip()
    if not sample:
        continue

    condition = (row.get("condition") or "").strip()
    assay = (row.get("assay") or "").strip()
    replicate = (row.get("replicate") or "").strip()
    read_layout = (row.get("read_layout") or "").strip().lower()

    metrics = sample_to_file_metrics.get(sample, [])

    inspected_counts = [
        int(metric["records_inspected"])
        for metric in metrics
        if metric["records_inspected"] != ""
    ]

    mean_lengths = [
        float(metric["mean_read_length"])
        for metric in metrics
        if metric["mean_read_length"] != ""
    ]

    mean_qualities = [
        float(metric["mean_quality"])
        for metric in metrics
        if metric["mean_quality"] != ""
    ]

    gc_values = [
        float(metric["mean_gc_fraction"])
        for metric in metrics
        if metric["mean_gc_fraction"] != ""
    ]

    adapter_values = [
        float(metric["adapter_read_fraction"])
        for metric in metrics
        if metric["adapter_read_fraction"] != ""
    ]

    paired_record_difference = ""
    if read_layout == "paired_end" and len(inspected_counts) == 2:
        paired_record_difference = abs(inspected_counts[0] - inspected_counts[1])
        if paired_record_difference != 0:
            add_issue(
                issues,
                "ERROR",
                sample,
                "Inspected R1/R2 record counts differ"
            )

    sample_qc_rows.append({
        "sample": sample,
        "condition": condition,
        "assay": assay,
        "replicate": replicate,
        "read_layout": read_layout,
        "mates_inspected": len(metrics),
        "records_inspected_min": min(inspected_counts) if inspected_counts else "",
        "records_inspected_max": max(inspected_counts) if inspected_counts else "",
        "paired_record_difference": paired_record_difference,
        "mean_read_length": mean(mean_lengths),
        "mean_quality": mean(mean_qualities),
        "mean_gc_fraction": mean(gc_values),
        "max_adapter_read_fraction": max(adapter_values) if adapter_values else "",
        "all_files_format_ok": "yes" if all(metric["format_ok"] for metric in metrics) else "no"
    })

file_fields = [
    "sample",
    "mate",
    "path",
    "exists",
    "records_inspected",
    "format_ok",
    "error",
    "read_length_min",
    "read_length_median",
    "read_length_max",
    "mean_read_length",
    "mean_gc_fraction",
    "mean_quality",
    "median_quality",
    "low_quality_read_fraction",
    "ambiguous_base_fraction",
    "adapter_read_fraction",
    "adapter_hit_count",
    "truseq_universal_hits",
    "truseq_read1_hits",
    "truseq_read2_hits",
    "nextera_hits"
]

sample_fields_out = [
    "sample",
    "condition",
    "assay",
    "replicate",
    "read_layout",
    "mates_inspected",
    "records_inspected_min",
    "records_inspected_max",
    "paired_record_difference",
    "mean_read_length",
    "mean_quality",
    "mean_gc_fraction",
    "max_adapter_read_fraction",
    "all_files_format_ok"
]

adapter_fields = [
    "sample",
    "condition",
    "assay",
    "mate",
    "adapter_read_fraction",
    "adapter_hit_count",
    "truseq_universal_hits",
    "truseq_read1_hits",
    "truseq_read2_hits",
    "nextera_hits"
]

length_fields = [
    "sample",
    "condition",
    "assay",
    "mate",
    "read_length",
    "count"
]

base_fields = [
    "sample",
    "condition",
    "assay",
    "mate",
    "cycle",
    "A",
    "C",
    "G",
    "T",
    "N",
    "other",
    "total",
    "gc_fraction"
]

write_tsv(FILE_QC_OUT, file_rows, file_fields)
write_tsv(SAMPLE_QC_OUT, sample_qc_rows, sample_fields_out)
write_tsv(ADAPTER_SUMMARY_OUT, adapter_rows, adapter_fields)
write_tsv(LENGTH_DISTRIBUTION_OUT, length_rows, length_fields)
write_tsv(BASE_COMPOSITION_OUT, base_rows, base_fields)

plot_rows = [
    {
        "label": f"{row['sample']}_{row['mate']}",
        "records": int(row["records_inspected"]) if row["records_inspected"] != "" else 0,
        "mean_quality": float(row["mean_quality"]) if row["mean_quality"] != "" else 0,
        "mean_gc_percent": float(row["mean_gc_fraction"]) * 100 if row["mean_gc_fraction"] != "" else 0,
        "adapter_percent": float(row["adapter_read_fraction"]) * 100 if row["adapter_read_fraction"] != "" else 0
    }
    for row in file_rows
]

draw_barplot(
    READ_COUNT_PLOT,
    "Inspected FASTQ records",
    plot_rows,
    "label",
    "records",
    color="#4C78A8",
    y_label="Records inspected"
)

draw_barplot(
    MEAN_QUALITY_PLOT,
    "Mean FASTQ base quality",
    plot_rows,
    "label",
    "mean_quality",
    color="#72B7B2",
    y_label="Mean Phred quality"
)

draw_barplot(
    GC_CONTENT_PLOT,
    "FASTQ GC content",
    plot_rows,
    "label",
    "mean_gc_percent",
    color="#59A14F",
    y_label="Mean GC percent"
)

draw_barplot(
    ADAPTER_SIGNAL_PLOT,
    "Adapter-like reads",
    plot_rows,
    "label",
    "adapter_percent",
    color="#D95F02",
    y_label="Adapter-like reads percent"
)

if not issues:
    issues_to_write = [{
        "severity": "PASS",
        "item": "ALL",
        "message": "No FASTQ QC issues found"
    }]
else:
    issues_to_write = issues

with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
    writer.writeheader()
    writer.writerows(issues_to_write)

status = "FAIL" if any(issue["severity"] == "ERROR" for issue in issues) else ("WARNING" if issues else "PASS")

summary = {
    "status": status,
    "sample_sheet": str(sample_sheet_path),
    "sample_count": len(sample_qc_rows),
    "fastq_file_count": len(file_rows),
    "max_records_per_file": max_records,
    "error_count": sum(1 for issue in issues if issue["severity"] == "ERROR"),
    "warning_count": sum(1 for issue in issues if issue["severity"] == "WARNING"),
    "outputs": {
        "fastq_file_qc": str(FILE_QC_OUT),
        "sample_fastq_qc": str(SAMPLE_QC_OUT),
        "adapter_summary": str(ADAPTER_SUMMARY_OUT),
        "base_composition_by_cycle": str(BASE_COMPOSITION_OUT),
        "read_length_distribution": str(LENGTH_DISTRIBUTION_OUT),
        "issues": str(ISSUES_OUT),
        "read_count_plot": str(READ_COUNT_PLOT),
        "mean_quality_plot": str(MEAN_QUALITY_PLOT),
        "gc_content_plot": str(GC_CONTENT_PLOT),
        "adapter_signal_plot": str(ADAPTER_SIGNAL_PLOT),
        "report": str(REPORT_HTML_OUT)
    }
}

with SUMMARY_JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_html = ""
if issues:
    issue_html = "<h2>Issues</h2><ul>" + "".join(
        f"<li><strong>{html.escape(issue['severity'])}</strong> "
        f"{html.escape(issue['item'])}: {html.escape(issue['message'])}</li>"
        for issue in issues
    ) + "</ul>"

sample_rows_html = []
for row in sample_qc_rows:
    sample_rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(row['assay'])}</td>"
        f"<td>{html.escape(row['replicate'])}</td>"
        f"<td>{html.escape(row['read_layout'])}</td>"
        f"<td>{format_number(row['records_inspected_min'])}</td>"
        f"<td>{format_number(row['mean_quality'])}</td>"
        f"<td>{format_number(float(row['mean_gc_fraction']) * 100 if row['mean_gc_fraction'] != '' else '')}</td>"
        f"<td>{format_number(float(row['max_adapter_read_fraction']) * 100 if row['max_adapter_read_fraction'] != '' else '')}</td>"
        f"<td>{html.escape(row['all_files_format_ok'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq FASTQ inspection</title>
</head>
<body>
  <h1>RIP-seq FASTQ inspection</h1>
  <p>This report summarizes FASTQ-level QC metrics before trimming, contaminant depletion, and alignment.</p>

  <h2>Status</h2>
  <ul>
    <li>Status: <code>{summary['status']}</code></li>
    <li>Samples: <code>{summary['sample_count']}</code></li>
    <li>FASTQ files: <code>{summary['fastq_file_count']}</code></li>
    <li>Maximum inspected records per file: <code>{summary['max_records_per_file']}</code></li>
    <li>Warnings: <code>{summary['warning_count']}</code></li>
    <li>Errors: <code>{summary['error_count']}</code></li>
  </ul>

  {issue_html}

  <h2>Plots</h2>
  <ul>
    <li><a href="read_count_plot.svg">Read count plot</a></li>
    <li><a href="mean_quality_plot.svg">Mean quality plot</a></li>
    <li><a href="gc_content_plot.svg">GC content plot</a></li>
    <li><a href="adapter_signal_plot.svg">Adapter signal plot</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="fastq_file_qc.tsv">FASTQ file QC</a></li>
    <li><a href="sample_fastq_qc.tsv">Sample FASTQ QC</a></li>
    <li><a href="adapter_summary.tsv">Adapter summary</a></li>
    <li><a href="base_composition_by_cycle.tsv">Base composition by cycle</a></li>
    <li><a href="read_length_distribution.tsv">Read length distribution</a></li>
    <li><a href="fastq_qc_summary.json">JSON summary</a></li>
  </ul>

  <h2>Sample Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>sample</th>
      <th>condition</th>
      <th>assay</th>
      <th>replicate</th>
      <th>layout</th>
      <th>records inspected</th>
      <th>mean quality</th>
      <th>GC percent</th>
      <th>max adapter percent</th>
      <th>format OK</th>
    </tr>
    {''.join(sample_rows_html)}
  </table>
</body>
</html>
"""

REPORT_HTML_OUT.write_text(report_html, encoding="utf-8")

print("Inspected RIP-seq FASTQ files.")
print(f"Status: {status}")
print(f"Samples: {len(sample_qc_rows)}")
print(f"FASTQ files: {len(file_rows)}")
print(f"Outputs written to: {OUTDIR}")

if any(issue["severity"] == "ERROR" for issue in issues):
    raise SystemExit(f"FASTQ inspection failed with errors. See {ISSUES_OUT}")