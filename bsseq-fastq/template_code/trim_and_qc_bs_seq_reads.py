#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path


OUTDIR = Path("trim_and_qc_bsseq_reads")
TRIMMED_DIR = OUTDIR / "trimmed_reads"
FASTP_REPORTS_DIR = OUTDIR / "fastp_reports"
LOGS_DIR = OUTDIR / "logs"

METADATA_PATH = Path("prepare_sample_metadata/sample_metadata.tsv")

MIN_LENGTH = 30
QUALIFIED_QUALITY = 20
UNQUALIFIED_PERCENT_LIMIT = 40
THREADS = 2
MAX_QC_READS = 50000

OUTDIR.mkdir(parents=True, exist_ok=True)
TRIMMED_DIR.mkdir(parents=True, exist_ok=True)
FASTP_REPORTS_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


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


def open_fastq(path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def count_fastq_reads(path):
    line_count = 0
    with open_fastq(path) as fh:
        for line_count, _ in enumerate(fh, start=1):
            pass
    return line_count // 4


def inspect_fastq(path):
    read_count = 0
    total_bases = 0
    gc_bases = 0
    c_bases = 0
    n_bases = 0
    q20 = 0
    q30 = 0
    q_total = 0
    q_n = 0
    lengths = Counter()

    if not path.exists():
        return {
            "read_count": 0,
            "mean_length": "",
            "median_length": "",
            "min_length": "",
            "max_length": "",
            "mean_quality": "",
            "q20_fraction": "",
            "q30_fraction": "",
            "gc_fraction": "",
            "c_fraction": "",
            "n_fraction": "",
        }

    with open_fastq(path) as fh:
        while read_count < MAX_QC_READS:
            header = fh.readline()
            if not header:
                break

            seq = fh.readline().strip().upper()
            plus = fh.readline()
            qual = fh.readline().strip()

            if not seq or not qual:
                break

            read_count += 1
            length = len(seq)
            lengths[length] += 1
            total_bases += length
            gc_bases += seq.count("G") + seq.count("C")
            c_bases += seq.count("C")
            n_bases += seq.count("N")

            qualities = [ord(ch) - 33 for ch in qual]
            q20 += sum(1 for q in qualities if q >= 20)
            q30 += sum(1 for q in qualities if q >= 30)
            q_total += sum(qualities)
            q_n += len(qualities)

    expanded = []
    for length, count in lengths.items():
        expanded.extend([length] * count)

    if expanded:
        expanded.sort()
        mean_length = sum(expanded) / len(expanded)
        mid = len(expanded) // 2
        if len(expanded) % 2:
            median_length = expanded[mid]
        else:
            median_length = (expanded[mid - 1] + expanded[mid]) / 2
        min_length = min(expanded)
        max_length = max(expanded)
    else:
        mean_length = ""
        median_length = ""
        min_length = ""
        max_length = ""

    return {
        "read_count": read_count,
        "mean_length": round(mean_length, 3) if mean_length != "" else "",
        "median_length": round(median_length, 3) if median_length != "" else "",
        "min_length": min_length,
        "max_length": max_length,
        "mean_quality": round(q_total / q_n, 3) if q_n else "",
        "q20_fraction": round(q20 / q_n, 6) if q_n else "",
        "q30_fraction": round(q30 / q_n, 6) if q_n else "",
        "gc_fraction": round(gc_bases / total_bases, 6) if total_bases else "",
        "c_fraction": round(c_bases / total_bases, 6) if total_bases else "",
        "n_fraction": round(n_bases / total_bases, 6) if total_bases else "",
    }


def require_executable(name):
    exe = shutil.which(name)
    if exe is None:
        raise SystemExit(f"Required executable not found: {name}")
    return exe


def safe_relative(path, start):
    try:
        return str(Path(path).relative_to(start))
    except ValueError:
        return str(path)


def read_fastp_json(path):
    if not path.exists():
        return {}

    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def run_fastp(sample, read1, read2, out_r1, out_r2, json_report, html_report):
    fastp = require_executable("fastp")

    cmd = [
        fastp,
        "--in1", str(read1),
        "--in2", str(read2),
        "--out1", str(out_r1),
        "--out2", str(out_r2),
        "--json", str(json_report),
        "--html", str(html_report),
        "--detect_adapter_for_pe",
        "--qualified_quality_phred", str(QUALIFIED_QUALITY),
        "--unqualified_percent_limit", str(UNQUALIFIED_PERCENT_LIMIT),
        "--length_required", str(MIN_LENGTH),
        "--thread", str(THREADS),
    ]

    result = subprocess.run(cmd, text=True, capture_output=True)

    log_path = LOGS_DIR / f"{sample}.fastp.log"
    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result.returncode, log_path


if not METADATA_PATH.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {METADATA_PATH}")

metadata_rows, metadata_fields = read_tsv(METADATA_PATH)

required = {"sample", "condition", "read1", "read2", "library_layout"}
missing = required - set(metadata_fields)
if missing:
    raise SystemExit("sample_metadata.tsv missing columns: " + ", ".join(sorted(missing)))

trimmed_manifest_rows = []
qc_rows = []
issue_rows = []
failed_samples = []

for row in metadata_rows:
    sample = row["sample"].strip()
    condition = row.get("condition", "").strip()
    read1 = Path(row["read1"].strip())
    read2 = Path(row["read2"].strip())
    layout = row.get("library_layout", "paired_end").strip()
    library_type = row.get("library_type", "").strip()
    assay = row.get("assay", "").strip()

    if layout != "paired_end":
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "This node expects paired_end BS-seq libraries",
        })
        failed_samples.append(sample)
        continue

    if not read1.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"read1 does not exist: {read1}",
        })
        failed_samples.append(sample)
        continue

    if not read2.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"read2 does not exist: {read2}",
        })
        failed_samples.append(sample)
        continue

    input_r1_reads = count_fastq_reads(read1)
    input_r2_reads = count_fastq_reads(read2)

    if input_r1_reads != input_r2_reads:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Input R1/R2 read counts differ: {input_r1_reads} vs {input_r2_reads}",
        })
        failed_samples.append(sample)
        continue

    out_r1 = TRIMMED_DIR / f"{sample}_R1.trimmed.fastq.gz"
    out_r2 = TRIMMED_DIR / f"{sample}_R2.trimmed.fastq.gz"
    json_report = FASTP_REPORTS_DIR / f"{sample}.fastp.json"
    html_report = FASTP_REPORTS_DIR / f"{sample}.fastp.html"

    returncode, log_path = run_fastp(sample, read1, read2, out_r1, out_r2, json_report, html_report)

    if returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"fastp failed; see {log_path}",
        })
        failed_samples.append(sample)
        continue

    if not out_r1.exists() or not out_r2.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "fastp completed but trimmed FASTQ output is missing",
        })
        failed_samples.append(sample)
        continue

    trimmed_r1_reads = count_fastq_reads(out_r1)
    trimmed_r2_reads = count_fastq_reads(out_r2)

    if trimmed_r1_reads != trimmed_r2_reads:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Trimmed R1/R2 read counts differ: {trimmed_r1_reads} vs {trimmed_r2_reads}",
        })
        failed_samples.append(sample)
        continue

    retained_fraction = trimmed_r1_reads / input_r1_reads if input_r1_reads else 0

    if retained_fraction < 0.5:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": f"Less than 50% of read pairs retained after trimming: {retained_fraction:.3f}",
        })

    fastp_data = read_fastp_json(json_report)
    summary = fastp_data.get("summary", {})
    before = summary.get("before_filtering", {})
    after = summary.get("after_filtering", {})

    r1_qc = inspect_fastq(out_r1)
    r2_qc = inspect_fastq(out_r2)

    trimmed_manifest_rows.append({
        "sample": sample,
        "condition": condition,
        "library_type": library_type,
        "assay": assay,
        "read1_trimmed": str(out_r1),
        "read2_trimmed": str(out_r2),
        "paired_end": "yes",
        "input_read_pairs": input_r1_reads,
        "trimmed_read_pairs": trimmed_r1_reads,
        "retained_fraction": round(retained_fraction, 6),
        "fastp_before_total_reads": before.get("total_reads", ""),
        "fastp_after_total_reads": after.get("total_reads", ""),
        "fastp_before_q30_rate": before.get("q30_rate", ""),
        "fastp_after_q30_rate": after.get("q30_rate", ""),
        "fastp_before_gc_content": before.get("gc_content", ""),
        "fastp_after_gc_content": after.get("gc_content", ""),
        "fastp_json": str(json_report),
        "fastp_html": str(html_report),
        "fastp_log": str(log_path),
    })

    for mate, path, metrics in [
        ("R1", out_r1, r1_qc),
        ("R2", out_r2, r2_qc),
    ]:
        qc_rows.append({
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "inspected_reads": metrics["read_count"],
            "min_length": metrics["min_length"],
            "median_length": metrics["median_length"],
            "mean_length": metrics["mean_length"],
            "max_length": metrics["max_length"],
            "mean_quality": metrics["mean_quality"],
            "q20_fraction": metrics["q20_fraction"],
            "q30_fraction": metrics["q30_fraction"],
            "gc_fraction": metrics["gc_fraction"],
            "c_fraction": metrics["c_fraction"],
            "n_fraction": metrics["n_fraction"],
        })

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "trimmed_fastq_manifest.tsv",
    trimmed_manifest_rows,
    [
        "sample",
        "condition",
        "library_type",
        "assay",
        "read1_trimmed",
        "read2_trimmed",
        "paired_end",
        "input_read_pairs",
        "trimmed_read_pairs",
        "retained_fraction",
        "fastp_before_total_reads",
        "fastp_after_total_reads",
        "fastp_before_q30_rate",
        "fastp_after_q30_rate",
        "fastp_before_gc_content",
        "fastp_after_gc_content",
        "fastp_json",
        "fastp_html",
        "fastp_log",
    ],
)

write_tsv(
    OUTDIR / "trimmed_fastq_qc.tsv",
    qc_rows,
    [
        "sample",
        "mate",
        "fastq_path",
        "inspected_reads",
        "min_length",
        "median_length",
        "mean_length",
        "max_length",
        "mean_quality",
        "q20_fraction",
        "q30_fraction",
        "gc_fraction",
        "c_fraction",
        "n_fraction",
    ],
)

write_csv(
    OUTDIR / "trimming_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

summary = {
    "status": status,
    "sample_count": len(metadata_rows),
    "trimmed_sample_count": len(trimmed_manifest_rows),
    "failed_sample_count": len(set(failed_samples)),
    "trimmer": "fastp",
    "min_length": MIN_LENGTH,
    "qualified_quality_phred": QUALIFIED_QUALITY,
    "unqualified_percent_limit": UNQUALIFIED_PERCENT_LIMIT,
    "threads": THREADS,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "trimmed_fastq_manifest": str(OUTDIR / "trimmed_fastq_manifest.tsv"),
        "trimmed_fastq_qc": str(OUTDIR / "trimmed_fastq_qc.tsv"),
        "trimming_issues": str(OUTDIR / "trimming_issues.csv"),
        "trimmed_reads_dir": str(TRIMMED_DIR),
        "fastp_reports_dir": str(FASTP_REPORTS_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "trimming_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

manifest_table = []
for row in trimmed_manifest_rows:
    manifest_table.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['input_read_pairs']))}</td>"
        f"<td>{html.escape(str(row['trimmed_read_pairs']))}</td>"
        f"<td>{html.escape(str(row['retained_fraction']))}</td>"
        f"<td>{html.escape(str(row['fastp_after_q30_rate']))}</td>"
        f"<td><a href=\"{html.escape(safe_relative(row['fastp_html'], OUTDIR))}\">HTML</a></td>"
        f"<td><a href=\"{html.escape(safe_relative(row['fastp_log'], OUTDIR))}\">log</a></td>"
        "</tr>"
    )

issue_table = []
for row in issue_rows:
    issue_table.append(
        "<tr>"
        f"<td>{html.escape(row['severity'])}</td>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['issue'])}</td>"
        "</tr>"
    )

if not issue_table:
    issue_table.append("<tr><td colspan=\"3\">No trimming issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq read trimming and QC</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq read trimming and QC</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Trimmer: <code>fastp</code></li>
    <li>Samples: <code>{len(metadata_rows)}</code></li>
    <li>Trimmed samples: <code>{len(trimmed_manifest_rows)}</code></li>
    <li>Minimum read length: <code>{MIN_LENGTH}</code></li>
    <li>Qualified quality threshold: <code>{QUALIFIED_QUALITY}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Trimmed read pairs</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Input pairs</th>
        <th>Trimmed pairs</th>
        <th>Retained fraction</th>
        <th>fastp Q30 rate</th>
        <th>fastp report</th>
        <th>Log</th>
      </tr>
    </thead>
    <tbody>
      {''.join(manifest_table)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Sample</th>
        <th>Issue</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="trimmed_fastq_manifest.tsv">trimmed_fastq_manifest.tsv</a></li>
    <li><a href="trimmed_fastq_qc.tsv">trimmed_fastq_qc.tsv</a></li>
    <li><a href="trimming_issues.csv">trimming_issues.csv</a></li>
    <li><a href="trimming_summary.json">trimming_summary.json</a></li>
    <li><a href="trimmed_reads/">trimmed_reads/</a></li>
    <li><a href="fastp_reports/">fastp_reports/</a></li>
    <li><a href="logs/">logs/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq trimming and QC complete.")
print(f"Status: {status}")
print("Trimmer: fastp")
print(f"Samples: {len(metadata_rows)}")
print(f"Trimmed samples: {len(trimmed_manifest_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"BS-seq trimming failed. See {OUTDIR / 'trimming_issues.csv'}")