#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import math
from pathlib import Path


OUTDIR = Path("inspect_longread_fastq_files")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATED_SAMPLES = Path("validate_longread_fastq_inputs/validated_samples.tsv")
INPUT_SUMMARY = Path("validate_longread_fastq_inputs/input_summary.json")

READ_SUMMARY = OUTDIR / "read_summary.tsv"
LENGTH_DISTRIBUTION = OUTDIR / "read_length_distribution.tsv"
QUALITY_SUMMARY = OUTDIR / "quality_summary.tsv"
QC_ISSUES = OUTDIR / "qc_issues.csv"
SUMMARY_JSON = OUTDIR / "inspect_fastq_summary.json"
REPORT_HTML = OUTDIR / "report.html"

LENGTH_BINS = [
    (0, 199),
    (200, 499),
    (500, 999),
    (1000, 1999),
    (2000, 4999),
    (5000, 9999),
    (10000, 24999),
    (25000, 10**12),
]


def add_issue(issues, level, sample, message):
    issues.append({
        "level": level,
        "sample": sample,
        "message": message,
    })


def clean_row(row, fieldnames):
    return {field: row.get(field, "") for field in fieldnames}


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def open_text_auto(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def n50(lengths):
    if not lengths:
        return 0

    total = sum(lengths)
    threshold = total / 2
    running = 0

    for length in sorted(lengths, reverse=True):
        running += length
        if running >= threshold:
            return length

    return 0


def percentile(values, pct):
    if not values:
        return 0

    ordered = sorted(values)
    idx = (len(ordered) - 1) * pct / 100
    lower = math.floor(idx)
    upper = math.ceil(idx)

    if lower == upper:
        return ordered[int(idx)]

    return ordered[lower] * (upper - idx) + ordered[upper] * (idx - lower)


def phred_quality_stats(quality_string):
    scores = [ord(ch) - 33 for ch in quality_string]
    if not scores:
        return 0, 0, 0

    mean_q = sum(scores) / len(scores)
    min_q = min(scores)
    max_q = max(scores)
    return mean_q, min_q, max_q


def inspect_fastq(sample, fastq_path, max_records=500000):
    lengths = []
    q_means = []
    q_mins = []
    q_maxs = []
    records = 0
    bases = 0
    gc_bases = 0
    n_bases = 0
    truncated = False

    with open_text_auto(fastq_path) as fh:
        while True:
            header = fh.readline()

            if header == "":
                break

            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()

            if not seq or not plus or not qual:
                raise ValueError(f"Incomplete FASTQ record after {records} complete records")

            records += 1

            seq = seq.rstrip("\n\r").upper()
            qual = qual.rstrip("\n\r")

            if len(seq) != len(qual):
                raise ValueError(f"Sequence and quality lengths differ at record {records}")

            read_len = len(seq)
            lengths.append(read_len)
            bases += read_len
            gc_bases += seq.count("G") + seq.count("C")
            n_bases += seq.count("N")

            mean_q, min_q, max_q = phred_quality_stats(qual)
            q_means.append(mean_q)
            q_mins.append(min_q)
            q_maxs.append(max_q)

            if records >= max_records:
                truncated = True
                break

    if records == 0:
        raise ValueError("FASTQ file contains no reads")

    length_bins = []
    for low, high in LENGTH_BINS:
        label = f"{low}-{high}" if high < 10**12 else f">={low}"
        count = sum(1 for value in lengths if low <= value <= high)
        length_bins.append({
            "sample": sample,
            "bin": label,
            "read_count": count,
            "fraction": round(count / records, 6),
        })

    summary = {
        "sample": sample,
        "fastq": str(fastq_path),
        "reads_inspected": records,
        "bases_inspected": bases,
        "truncated_at_record_limit": truncated,
        "read_length_min": min(lengths),
        "read_length_p10": round(percentile(lengths, 10), 2),
        "read_length_median": round(percentile(lengths, 50), 2),
        "read_length_mean": round(sum(lengths) / len(lengths), 2),
        "read_length_p90": round(percentile(lengths, 90), 2),
        "read_length_max": max(lengths),
        "read_length_n50": n50(lengths),
        "gc_fraction": round(gc_bases / bases, 6) if bases else 0,
        "n_fraction": round(n_bases / bases, 6) if bases else 0,
        "mean_quality": round(sum(q_means) / len(q_means), 3),
        "min_observed_quality": min(q_mins),
        "max_observed_quality": max(q_maxs),
    }

    quality = {
        "sample": sample,
        "mean_quality": summary["mean_quality"],
        "min_observed_quality": summary["min_observed_quality"],
        "max_observed_quality": summary["max_observed_quality"],
        "reads_inspected": records,
        "bases_inspected": bases,
    }

    return summary, length_bins, quality


if not VALIDATED_SAMPLES.exists():
    raise SystemExit(f"Validated sample table does not exist: {VALIDATED_SAMPLES}")

sample_fields, sample_rows = read_tsv(VALIDATED_SAMPLES)

required = {"sample", "fastq", "condition"}
missing = required - set(sample_fields)
if missing:
    raise SystemExit(
        "validated_samples.tsv missing required columns: "
        + ", ".join(sorted(missing))
    )

input_summary = {}
if INPUT_SUMMARY.exists():
    with INPUT_SUMMARY.open("r", encoding="utf-8") as fh:
        input_summary = json.load(fh)

read_rows = []
length_rows = []
quality_rows = []
issues = []

for row in sample_rows:
    sample = row["sample"]
    fastq_path = Path(row["fastq"])

    if not fastq_path.exists():
        add_issue(issues, "ERROR", sample, f"FASTQ file does not exist: {fastq_path}")
        continue

    try:
        read_summary, length_distribution, quality_summary = inspect_fastq(sample, fastq_path)

        read_rows.append(read_summary)
        length_rows.extend(length_distribution)
        quality_rows.append(quality_summary)

        if read_summary["reads_inspected"] < 100:
            add_issue(
                issues,
                "WARNING",
                sample,
                "Fewer than 100 reads inspected; downstream statistics may be unstable",
            )

        if read_summary["read_length_n50"] < 200:
            add_issue(
                issues,
                "WARNING",
                sample,
                f"Read N50 is low for long-read RNA-seq: {read_summary['read_length_n50']}",
            )

        if read_summary["mean_quality"] < 10:
            add_issue(
                issues,
                "WARNING",
                sample,
                f"Mean base quality is low: {read_summary['mean_quality']}",
            )

        if read_summary["n_fraction"] > 0.05:
            add_issue(
                issues,
                "WARNING",
                sample,
                f"More than 5% of inspected bases are N: {read_summary['n_fraction']}",
            )

    except Exception as exc:
        add_issue(issues, "ERROR", sample, f"FASTQ inspection failed: {exc}")

if not read_rows:
    raise SystemExit("No FASTQ files were successfully inspected.")

write_tsv(
    READ_SUMMARY,
    read_rows,
    [
        "sample",
        "fastq",
        "reads_inspected",
        "bases_inspected",
        "truncated_at_record_limit",
        "read_length_min",
        "read_length_p10",
        "read_length_median",
        "read_length_mean",
        "read_length_p90",
        "read_length_max",
        "read_length_n50",
        "gc_fraction",
        "n_fraction",
        "mean_quality",
        "min_observed_quality",
        "max_observed_quality",
    ],
)

write_tsv(
    LENGTH_DISTRIBUTION,
    length_rows,
    ["sample", "bin", "read_count", "fraction"],
)

write_tsv(
    QUALITY_SUMMARY,
    quality_rows,
    [
        "sample",
        "mean_quality",
        "min_observed_quality",
        "max_observed_quality",
        "reads_inspected",
        "bases_inspected",
    ],
)

if not issues:
    issues.append({
        "level": "PASS",
        "sample": "ALL",
        "message": "No FASTQ QC issues found",
    })

write_csv(
    QC_ISSUES,
    issues,
    ["level", "sample", "message"],
)

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

total_reads = sum(int(row["reads_inspected"]) for row in read_rows)
total_bases = sum(int(row["bases_inspected"]) for row in read_rows)
median_n50 = percentile([float(row["read_length_n50"]) for row in read_rows], 50)
median_quality = percentile([float(row["mean_quality"]) for row in read_rows], 50)

summary = {
    "status": status,
    "sample_count": len(read_rows),
    "total_reads_inspected": total_reads,
    "total_bases_inspected": total_bases,
    "median_read_n50": round(median_n50, 2),
    "median_mean_quality": round(median_quality, 3),
    "error_count": error_count,
    "warning_count": warning_count,
    "upstream_validation_status": input_summary.get("status", ""),
    "outputs": {
        "read_summary": str(READ_SUMMARY),
        "read_length_distribution": str(LENGTH_DISTRIBUTION),
        "quality_summary": str(QUALITY_SUMMARY),
        "qc_issues": str(QC_ISSUES),
        "summary": str(SUMMARY_JSON),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_rows_html = []
for row in read_rows:
    sample_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{row['reads_inspected']}</td>"
        f"<td>{row['read_length_n50']}</td>"
        f"<td>{row['read_length_median']}</td>"
        f"<td>{row['read_length_max']}</td>"
        f"<td>{row['mean_quality']}</td>"
        f"<td>{row['gc_fraction']}</td>"
        "</tr>"
    )

issue_rows_html = []
for issue in issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(issue['level']))}</td>"
        f"<td>{html.escape(str(issue['sample']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read FASTQ inspection</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>Long-read FASTQ inspection</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Samples inspected: <code>{len(read_rows)}</code></li>
    <li>Total reads inspected: <code>{total_reads}</code></li>
    <li>Total bases inspected: <code>{total_bases}</code></li>
    <li>Median read N50: <code>{round(median_n50, 2)}</code></li>
    <li>Median mean quality: <code>{round(median_quality, 3)}</code></li>
  </ul>

  <h2>Per-sample metrics</h2>
  <table>
    <tr>
      <th>Sample</th>
      <th>Reads</th>
      <th>N50</th>
      <th>Median length</th>
      <th>Max length</th>
      <th>Mean quality</th>
      <th>GC fraction</th>
    </tr>
    {''.join(sample_rows_html)}
  </table>

  <h2>QC issues</h2>
  <table>
    <tr><th>Level</th><th>Sample</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="read_summary.tsv">read_summary.tsv</a></li>
    <li><a href="read_length_distribution.tsv">read_length_distribution.tsv</a></li>
    <li><a href="quality_summary.tsv">quality_summary.tsv</a></li>
    <li><a href="qc_issues.csv">qc_issues.csv</a></li>
    <li><a href="inspect_fastq_summary.json">inspect_fastq_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Inspected long-read FASTQ files.")
print(f"Status: {status}")
print(f"Samples: {len(read_rows)}")
print(f"Reads inspected: {total_reads}")
print(f"Median read N50: {round(median_n50, 2)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Long-read FASTQ inspection failed. "
        "See inspect_longread_fastq_files/qc_issues.csv"
    )