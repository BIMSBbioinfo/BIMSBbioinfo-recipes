#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


OUTDIR = Path("trim_and_qc_reads")
TRIMMED_DIR = OUTDIR / "trimmed_reads"
UNPAIRED_DIR = OUTDIR / "unpaired_reads"
LOGS_DIR = OUTDIR / "logs"
QC_DIR = OUTDIR / "qc"

for directory in [OUTDIR, TRIMMED_DIR, UNPAIRED_DIR, LOGS_DIR, QC_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

SAMPLE_SHEET_DEFAULT = Path("input/sample_sheet.csv")

ADAPTERS_FASTA = OUTDIR / "trimmomatic_adapters.fa"
MANIFEST_OUT = OUTDIR / "trimmed_reads_manifest.tsv"
SAMPLE_SUMMARY_OUT = OUTDIR / "trimming_summary.tsv"
FASTQ_COUNTS_OUT = OUTDIR / "fastq_read_counts.tsv"
ISSUES_OUT = OUTDIR / "trim_and_qc_issues.csv"
SUMMARY_JSON_OUT = OUTDIR / "trim_and_qc_summary.json"
REPORT_HTML_OUT = OUTDIR / "report.html"

READ_RETENTION_PLOT = OUTDIR / "read_retention_plot.svg"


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


def add_issue(issues, severity, item, message):
    issues.append({
        "severity": severity,
        "item": item,
        "message": message
    })


def write_issues(issues):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
        writer.writeheader()

        if issues:
            writer.writerows(issues)
        else:
            writer.writerow({
                "severity": "PASS",
                "item": "ALL",
                "message": "No trimming issues found"
            })


def open_text_auto(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def count_fastq_records(path):
    if path is None or str(path) == "" or not Path(path).exists():
        return 0

    path = Path(path)
    lines = 0

    with open_text_auto(path) as fh:
        for _ in fh:
            lines += 1

    return lines // 4


def write_adapters(path):
    adapters = {
        "TruSeq_Universal_Adapter": "AGATCGGAAGAG",
        "TruSeq_Read1_Adapter": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        "TruSeq_Read2_Adapter": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        "Nextera_Transposase_Adapter": "CTGTCTCTTATACACATCT"
    }

    with path.open("w", encoding="utf-8") as fh:
        for name, sequence in adapters.items():
            fh.write(f">{name}\n{sequence}\n")


def find_trimmomatic_command():
    direct = shutil.which("trimmomatic")
    if direct:
        return [direct], "executable"

    conda_prefix = os.environ.get("CONDA_PREFIX", "")
    candidates = []

    if conda_prefix:
        candidates.extend([
            Path(conda_prefix) / "share" / "trimmomatic" / "trimmomatic.jar",
            Path(conda_prefix) / "share" / "trimmomatic-0.40-0" / "trimmomatic.jar",
            Path(conda_prefix) / "share" / "trimmomatic-0.39-2" / "trimmomatic.jar"
        ])

    for root in [
        Path(sys.prefix),
        Path(sys.prefix).parent,
        Path("/usr/share"),
        Path("/usr/local/share")
    ]:
        candidates.extend([
            root / "trimmomatic" / "trimmomatic.jar",
            root / "trimmomatic-0.40-0" / "trimmomatic.jar",
            root / "trimmomatic-0.39-2" / "trimmomatic.jar"
        ])

    for candidate in candidates:
        if candidate.exists():
            java = shutil.which("java")
            if not java:
                return None, "trimmomatic jar found but java is missing"
            return [java, "-jar", str(candidate)], "jar"

    return None, "Trimmomatic executable or jar not found"


def run_command(cmd, log_path):
    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    with log_path.open("w", encoding="utf-8") as fh:
        fh.write("COMMAND:\n")
        fh.write(" ".join(cmd))
        fh.write("\n\nSTDOUT:\n")
        fh.write(result.stdout)
        fh.write("\n\nSTDERR:\n")
        fh.write(result.stderr)

    return result.returncode


def format_number(value):
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: format_number(row.get(field, ""))
                for field in fields
            })


def draw_retention_plot(path, rows):
    width = 1000
    height = 460
    left = 90
    right = 40
    top = 60
    bottom = 130
    plot_width = width - left - right
    plot_height = height - top - bottom

    values = [float(row["retained_percent"]) for row in rows]
    max_value = max(values + [100.0])
    step = plot_width / max(len(rows), 1)
    bar_width = step * 0.65

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="18">Trimmed read retention</text>',
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="#333"/>',
        f'<text x="22" y="{top + plot_height / 2}" text-anchor="middle" transform="rotate(-90 22,{top + plot_height / 2})" font-family="Arial" font-size="13">Retained percent</text>'
    ]

    for i, row in enumerate(rows):
        sample = row["sample"]
        value = float(row["retained_percent"])
        x = left + i * step + (step - bar_width) / 2
        bar_height = 0 if max_value == 0 else value / max_value * plot_height
        y = top + plot_height - bar_height

        color = "#4C78A8" if row.get("assay") == "INPUT" else "#D95F02"

        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')
        parts.append(f'<text x="{x + bar_width / 2:.2f}" y="{y - 6:.2f}" text-anchor="middle" font-family="Arial" font-size="10">{value:.1f}</text>')
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f},{top + plot_height + 18})" '
            f'font-family="Arial" font-size="11">{html.escape(sample)}</text>'
        )

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


inputs = read_input_json()

sample_sheet_path = Path(get_input_value(inputs, "SAMPLE_SHEET", str(SAMPLE_SHEET_DEFAULT)))
threads = str(get_input_value(inputs, "THREADS", "2"))
phred = str(get_input_value(inputs, "PHRED_ENCODING", "phred33")).strip().lower()
sliding_window = str(get_input_value(inputs, "TRIM_SLIDING_WINDOW", "4:20"))
min_len = str(get_input_value(inputs, "TRIM_MINLEN", "25"))
leading = str(get_input_value(inputs, "TRIM_LEADING", "3"))
trailing = str(get_input_value(inputs, "TRIM_TRAILING", "3"))

if phred not in {"phred33", "phred64"}:
    phred = "phred33"

phred_arg = "-phred33" if phred == "phred33" else "-phred64"

issues = []

if not sample_sheet_path.exists():
    add_issue(issues, "ERROR", "SAMPLE_SHEET", f"Sample sheet does not exist: {sample_sheet_path}")
    write_issues(issues)
    raise SystemExit(f"Sample sheet does not exist: {sample_sheet_path}")

with sample_sheet_path.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh)
    sample_rows = list(reader)
    sample_fields = reader.fieldnames or []

required_fields = {"sample", "condition", "assay", "replicate", "read_layout", "fastq_1"}
missing = sorted(required_fields - set(sample_fields))

if missing:
    add_issue(issues, "ERROR", "SAMPLE_SHEET", "Missing required columns: " + ", ".join(missing))
    write_issues(issues)
    raise SystemExit(f"Sample sheet missing required columns. See {ISSUES_OUT}")

write_adapters(ADAPTERS_FASTA)

trimmomatic_base, trimmomatic_mode = find_trimmomatic_command()
if trimmomatic_base is None:
    add_issue(issues, "ERROR", "trimmomatic", trimmomatic_mode)
    write_issues(issues)
    raise SystemExit(trimmomatic_mode)

manifest_rows = []
summary_rows = []
count_rows = []

failed_samples = []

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

    if read_layout not in {"single_end", "paired_end"}:
        add_issue(issues, "ERROR", sample, "read_layout must be single_end or paired_end")
        failed_samples.append(sample)
        continue

    if not fastq_1.exists():
        add_issue(issues, "ERROR", sample, f"fastq_1 does not exist: {fastq_1}")
        failed_samples.append(sample)
        continue

    input_r1_count = count_fastq_records(fastq_1)
    input_r2_count = ""

    log_path = LOGS_DIR / f"{sample}.trimmomatic.log"

    if read_layout == "paired_end":
        if fastq_2 is None or not fastq_2.exists():
            add_issue(issues, "ERROR", sample, f"fastq_2 does not exist: {fastq_2}")
            failed_samples.append(sample)
            continue

        input_r2_count = count_fastq_records(fastq_2)

        out_r1_paired = TRIMMED_DIR / f"{sample}_R1.trimmed.fastq"
        out_r1_unpaired = UNPAIRED_DIR / f"{sample}_R1.unpaired.fastq"
        out_r2_paired = TRIMMED_DIR / f"{sample}_R2.trimmed.fastq"
        out_r2_unpaired = UNPAIRED_DIR / f"{sample}_R2.unpaired.fastq"

        cmd = (
            trimmomatic_base
            + [
                "PE",
                "-threads", threads,
                phred_arg,
                str(fastq_1),
                str(fastq_2),
                str(out_r1_paired),
                str(out_r1_unpaired),
                str(out_r2_paired),
                str(out_r2_unpaired),
                f"ILLUMINACLIP:{ADAPTERS_FASTA}:2:30:10",
                f"LEADING:{leading}",
                f"TRAILING:{trailing}",
                f"SLIDINGWINDOW:{sliding_window}",
                f"MINLEN:{min_len}"
            ]
        )

        returncode = run_command(cmd, log_path)

        paired_r1_count = count_fastq_records(out_r1_paired)
        paired_r2_count = count_fastq_records(out_r2_paired)
        unpaired_r1_count = count_fastq_records(out_r1_unpaired)
        unpaired_r2_count = count_fastq_records(out_r2_unpaired)

        retained_pairs = min(paired_r1_count, paired_r2_count)
        input_pairs = min(input_r1_count, input_r2_count)
        retained_percent = retained_pairs / input_pairs * 100 if input_pairs else 0.0

        if returncode != 0:
            add_issue(issues, "ERROR", sample, f"Trimmomatic failed. See {log_path}")
            failed_samples.append(sample)

        if paired_r1_count != paired_r2_count:
            add_issue(issues, "ERROR", sample, "Trimmed paired R1/R2 counts differ")
            failed_samples.append(sample)

        manifest_rows.append({
            "sample": sample,
            "condition": condition,
            "assay": assay,
            "replicate": replicate,
            "read_layout": "paired_end",
            "fastq_1": str(out_r1_paired),
            "fastq_2": str(out_r2_paired),
            "unpaired_fastq_1": str(out_r1_unpaired),
            "unpaired_fastq_2": str(out_r2_unpaired),
            "input_fastq_1": str(fastq_1),
            "input_fastq_2": str(fastq_2),
            "log": str(log_path),
            "status": "PASS" if returncode == 0 and paired_r1_count == paired_r2_count else "FAIL"
        })

        count_rows.extend([
            {"sample": sample, "file_type": "input_R1", "path": str(fastq_1), "reads": input_r1_count},
            {"sample": sample, "file_type": "input_R2", "path": str(fastq_2), "reads": input_r2_count},
            {"sample": sample, "file_type": "trimmed_R1_paired", "path": str(out_r1_paired), "reads": paired_r1_count},
            {"sample": sample, "file_type": "trimmed_R2_paired", "path": str(out_r2_paired), "reads": paired_r2_count},
            {"sample": sample, "file_type": "trimmed_R1_unpaired", "path": str(out_r1_unpaired), "reads": unpaired_r1_count},
            {"sample": sample, "file_type": "trimmed_R2_unpaired", "path": str(out_r2_unpaired), "reads": unpaired_r2_count}
        ])

        summary_rows.append({
            "sample": sample,
            "condition": condition,
            "assay": assay,
            "replicate": replicate,
            "read_layout": "paired_end",
            "input_read_pairs": input_pairs,
            "trimmed_read_pairs": retained_pairs,
            "unpaired_reads": unpaired_r1_count + unpaired_r2_count,
            "retained_percent": retained_percent,
            "returncode": returncode,
            "status": "PASS" if returncode == 0 and paired_r1_count == paired_r2_count else "FAIL"
        })

    else:
        out_r1 = TRIMMED_DIR / f"{sample}.trimmed.fastq"

        cmd = (
            trimmomatic_base
            + [
                "SE",
                "-threads", threads,
                phred_arg,
                str(fastq_1),
                str(out_r1),
                f"ILLUMINACLIP:{ADAPTERS_FASTA}:2:30:10",
                f"LEADING:{leading}",
                f"TRAILING:{trailing}",
                f"SLIDINGWINDOW:{sliding_window}",
                f"MINLEN:{min_len}"
            ]
        )

        returncode = run_command(cmd, log_path)

        trimmed_count = count_fastq_records(out_r1)
        retained_percent = trimmed_count / input_r1_count * 100 if input_r1_count else 0.0

        if returncode != 0:
            add_issue(issues, "ERROR", sample, f"Trimmomatic failed. See {log_path}")
            failed_samples.append(sample)

        manifest_rows.append({
            "sample": sample,
            "condition": condition,
            "assay": assay,
            "replicate": replicate,
            "read_layout": "single_end",
            "fastq_1": str(out_r1),
            "fastq_2": "",
            "unpaired_fastq_1": "",
            "unpaired_fastq_2": "",
            "input_fastq_1": str(fastq_1),
            "input_fastq_2": "",
            "log": str(log_path),
            "status": "PASS" if returncode == 0 else "FAIL"
        })

        count_rows.extend([
            {"sample": sample, "file_type": "input_R1", "path": str(fastq_1), "reads": input_r1_count},
            {"sample": sample, "file_type": "trimmed_single_end", "path": str(out_r1), "reads": trimmed_count}
        ])

        summary_rows.append({
            "sample": sample,
            "condition": condition,
            "assay": assay,
            "replicate": replicate,
            "read_layout": "single_end",
            "input_read_pairs": input_r1_count,
            "trimmed_read_pairs": trimmed_count,
            "unpaired_reads": "",
            "retained_percent": retained_percent,
            "returncode": returncode,
            "status": "PASS" if returncode == 0 else "FAIL"
        })

for row in summary_rows:
    retained = float(row["retained_percent"])
    if retained < 50:
        add_issue(
            issues,
            "WARNING",
            row["sample"],
            f"Less than 50% of reads retained after trimming: {retained:.1f}%"
        )

manifest_fields = [
    "sample",
    "condition",
    "assay",
    "replicate",
    "read_layout",
    "fastq_1",
    "fastq_2",
    "unpaired_fastq_1",
    "unpaired_fastq_2",
    "input_fastq_1",
    "input_fastq_2",
    "log",
    "status"
]

summary_fields = [
    "sample",
    "condition",
    "assay",
    "replicate",
    "read_layout",
    "input_read_pairs",
    "trimmed_read_pairs",
    "unpaired_reads",
    "retained_percent",
    "returncode",
    "status"
]

count_fields = [
    "sample",
    "file_type",
    "path",
    "reads"
]

write_tsv(MANIFEST_OUT, manifest_rows, manifest_fields)
write_tsv(SAMPLE_SUMMARY_OUT, summary_rows, summary_fields)
write_tsv(FASTQ_COUNTS_OUT, count_rows, count_fields)

draw_retention_plot(READ_RETENTION_PLOT, summary_rows)

status = "FAIL" if any(issue["severity"] == "ERROR" for issue in issues) else ("WARNING" if issues else "PASS")

write_issues(issues)

summary = {
    "status": status,
    "sample_count": len(summary_rows),
    "failed_sample_count": len(set(failed_samples)),
    "trimmomatic_mode": trimmomatic_mode,
    "threads": threads,
    "phred": phred,
    "sliding_window": sliding_window,
    "min_len": min_len,
    "outputs": {
        "trimmed_reads_manifest": str(MANIFEST_OUT),
        "trimming_summary": str(SAMPLE_SUMMARY_OUT),
        "fastq_read_counts": str(FASTQ_COUNTS_OUT),
        "issues": str(ISSUES_OUT),
        "read_retention_plot": str(READ_RETENTION_PLOT),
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

rows_html = []
for row in summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(row['assay'])}</td>"
        f"<td>{html.escape(row['read_layout'])}</td>"
        f"<td>{format_number(row['input_read_pairs'])}</td>"
        f"<td>{format_number(row['trimmed_read_pairs'])}</td>"
        f"<td>{format_number(row['retained_percent'])}</td>"
        f"<td>{html.escape(row['status'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq read trimming</title>
</head>
<body>
  <h1>RIP-seq read trimming</h1>
  <p>Adapter and quality trimming of RIP-seq FASTQ reads with Trimmomatic.</p>

  <h2>Status</h2>
  <ul>
    <li>Status: <code>{summary['status']}</code></li>
    <li>Samples: <code>{summary['sample_count']}</code></li>
    <li>Failed samples: <code>{summary['failed_sample_count']}</code></li>
    <li>Trimmomatic mode: <code>{html.escape(str(trimmomatic_mode))}</code></li>
    <li>Threads: <code>{threads}</code></li>
    <li>Minimum length: <code>{min_len}</code></li>
  </ul>

  {issue_html}

  <h2>Plots</h2>
  <ul>
    <li><a href="read_retention_plot.svg">Read retention plot</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="trimmed_reads_manifest.tsv">Trimmed reads manifest</a></li>
    <li><a href="trimming_summary.tsv">Trimming summary</a></li>
    <li><a href="fastq_read_counts.tsv">FASTQ read counts</a></li>
    <li><a href="trim_and_qc_summary.json">JSON summary</a></li>
    <li><a href="trim_and_qc_issues.csv">Issues</a></li>
  </ul>

  <h2>Sample Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>sample</th>
      <th>condition</th>
      <th>assay</th>
      <th>layout</th>
      <th>input pairs/reads</th>
      <th>trimmed pairs/reads</th>
      <th>retained percent</th>
      <th>status</th>
    </tr>
    {''.join(rows_html)}
  </table>
</body>
</html>
"""

REPORT_HTML_OUT.write_text(report_html, encoding="utf-8")

print("Trimmed and QC-checked RIP-seq reads.")
print(f"Status: {status}")
print(f"Samples: {len(summary_rows)}")
print(f"Failed samples: {len(set(failed_samples))}")
print(f"Outputs written to: {OUTDIR}")

if any(issue["severity"] == "ERROR" for issue in issues):
    raise SystemExit(f"Trim and QC reads failed. See {ISSUES_OUT}")