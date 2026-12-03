#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("deduplicate_alignments")
DEDUP_OUTPUT_DIR = OUTDIR / "bismark_dedup_outputs"
DEDUP_BAM_DIR = OUTDIR / "deduplicated_bam"
SORTED_BAM_DIR = OUTDIR / "sorted_deduplicated_bam"
LOGS_DIR = OUTDIR / "logs"

ALIGNMENT_MANIFEST = Path("align_bisulfite_reads/bismark_bam_manifest.tsv")

THREADS = 2

OUTDIR.mkdir(parents=True, exist_ok=True)
DEDUP_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
DEDUP_BAM_DIR.mkdir(parents=True, exist_ok=True)
SORTED_BAM_DIR.mkdir(parents=True, exist_ok=True)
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


def require_executable(name):
    exe = shutil.which(name)
    if exe is None:
        raise SystemExit(f"Required executable not found: {name}")
    return exe


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(str(x) for x in cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


def safe_relative(path, start):
    try:
        return str(Path(path).relative_to(start))
    except ValueError:
        return str(path)


def find_deduplicated_bam(sample_outdir):
    candidates = sorted(
        sample_outdir.glob("*deduplicated*.bam"),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    return candidates[0] if candidates else None


def find_dedup_report(sample_outdir):
    patterns = [
        "*deduplication_report.txt",
        "*deduplication*.txt",
        "*deduplicat*.txt",
    ]

    reports = []
    for pattern in patterns:
        reports.extend(sample_outdir.glob(pattern))

    reports = sorted(set(reports), key=lambda path: path.stat().st_mtime, reverse=True)
    return reports[0] if reports else None


def parse_dedup_report(report_path):
    metrics = {
        "total_alignments": "",
        "duplicates_removed": "",
        "remaining_alignments": "",
        "duplicate_fraction": "",
    }

    if report_path is None or not report_path.exists():
        return metrics

    text = report_path.read_text(encoding="utf-8", errors="replace")

    total_patterns = [
        r"Total number of alignments analysed.*?:\s*([0-9,]+)",
        r"Total number of alignments analysed:\s*([0-9,]+)",
    ]

    duplicate_patterns = [
        r"Total number duplicated alignments removed:\s*([0-9,]+)",
        r"Total number of duplicated alignments removed:\s*([0-9,]+)",
        r"Duplicated alignments removed:\s*([0-9,]+)",
    ]

    remaining_patterns = [
        r"Total count of deduplicated leftover sequences:\s*([0-9,]+)",
        r"Remaining alignments after deduplication:\s*([0-9,]+)",
    ]

    for pattern in total_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            metrics["total_alignments"] = match.group(1).replace(",", "")
            break

    for pattern in duplicate_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            metrics["duplicates_removed"] = match.group(1).replace(",", "")
            break

    for pattern in remaining_patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            metrics["remaining_alignments"] = match.group(1).replace(",", "")
            break

    try:
        total = int(metrics["total_alignments"])
        duplicates = int(metrics["duplicates_removed"]) if metrics["duplicates_removed"] != "" else 0
        remaining = total - duplicates

        if metrics["remaining_alignments"] == "":
            metrics["remaining_alignments"] = str(remaining)

        metrics["duplicate_fraction"] = round(duplicates / total, 6) if total else ""
    except Exception:
        pass

    return metrics


def parse_flagstat_total(flagstat_text):
    first_line = flagstat_text.splitlines()[0] if flagstat_text.splitlines() else ""
    match = re.match(r"(\d+)\s+\+\s+\d+\s+in total", first_line)
    if match:
        return match.group(1)
    return ""


if not ALIGNMENT_MANIFEST.exists():
    raise SystemExit(f"Alignment manifest does not exist: {ALIGNMENT_MANIFEST}")

deduplicate_bismark = require_executable("deduplicate_bismark")
samtools = require_executable("samtools")

alignment_rows, alignment_fields = read_tsv(ALIGNMENT_MANIFEST)

required_cols = {"sample", "bismark_bam"}
missing_cols = required_cols - set(alignment_fields)
if missing_cols:
    raise SystemExit(
        "bismark_bam_manifest.tsv missing columns: " + ", ".join(sorted(missing_cols))
    )

dedup_rows = []
issue_rows = []

for row in alignment_rows:
    sample = row["sample"].strip()
    condition = row.get("condition", "").strip()
    library_type = row.get("library_type", "").strip()
    bismark_bam = Path(row["bismark_bam"].strip())

    if not bismark_bam.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Bismark BAM does not exist: {bismark_bam}",
        })
        continue

    sample_outdir = DEDUP_OUTPUT_DIR / sample
    sample_outdir.mkdir(parents=True, exist_ok=True)

    cmd = [
        deduplicate_bismark,
        "--bam",
        "--paired",
        "--output_dir", str(sample_outdir),
        str(bismark_bam),
    ]

    dedup_log = LOGS_DIR / f"{sample}.deduplicate_bismark.log"
    result = run_command(cmd, dedup_log)

    if result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"deduplicate_bismark failed; see {dedup_log}",
        })
        continue

    dedup_bam_source = find_deduplicated_bam(sample_outdir)
    dedup_report = find_dedup_report(sample_outdir)

    if dedup_bam_source is None:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"deduplicate_bismark completed but no deduplicated BAM was found in {sample_outdir}",
        })
        continue

    standardized_dedup_bam = DEDUP_BAM_DIR / f"{sample}.deduplicated.bam"
    if dedup_bam_source.resolve() != standardized_dedup_bam.resolve():
        shutil.copyfile(dedup_bam_source, standardized_dedup_bam)

    sorted_dedup_bam = SORTED_BAM_DIR / f"{sample}.deduplicated.sorted.bam"

    sort_log = LOGS_DIR / f"{sample}.deduplicated.samtools_sort.log"
    sort_cmd = [
        samtools,
        "sort",
        "-@", str(THREADS),
        "-o", str(sorted_dedup_bam),
        str(standardized_dedup_bam),
    ]
    sort_result = run_command(sort_cmd, sort_log)

    if sort_result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools sort failed for deduplicated BAM; see {sort_log}",
        })
        continue

    index_log = LOGS_DIR / f"{sample}.deduplicated.samtools_index.log"
    index_cmd = [
        samtools,
        "index",
        str(sorted_dedup_bam),
    ]
    index_result = run_command(index_cmd, index_log)

    if index_result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools index failed for deduplicated BAM; see {index_log}",
        })
        continue

    flagstat_log = LOGS_DIR / f"{sample}.deduplicated.samtools_flagstat.log"
    flagstat_cmd = [
        samtools,
        "flagstat",
        str(sorted_dedup_bam),
    ]
    flagstat_result = run_command(flagstat_cmd, flagstat_log)
    flagstat_total = parse_flagstat_total(flagstat_result.stdout)

    metrics = parse_dedup_report(dedup_report)

    duplicate_fraction = metrics.get("duplicate_fraction", "")
    if duplicate_fraction != "":
        try:
            if float(duplicate_fraction) > 0.5:
                issue_rows.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Duplicate fraction above 50%: {duplicate_fraction}",
                })
        except ValueError:
            pass

    dedup_rows.append({
        "sample": sample,
        "condition": condition,
        "library_type": library_type,
        "input_bismark_bam": str(bismark_bam),
        "deduplicated_bam": str(standardized_dedup_bam),
        "sorted_deduplicated_bam": str(sorted_dedup_bam),
        "sorted_deduplicated_bam_index": str(sorted_dedup_bam) + ".bai",
        "deduplication_report": str(dedup_report) if dedup_report else "",
        "deduplication_log": str(dedup_log),
        "sort_log": str(sort_log),
        "index_log": str(index_log),
        "flagstat_log": str(flagstat_log),
        "total_alignments": metrics.get("total_alignments", ""),
        "duplicates_removed": metrics.get("duplicates_removed", ""),
        "remaining_alignments": metrics.get("remaining_alignments", ""),
        "duplicate_fraction": metrics.get("duplicate_fraction", ""),
        "flagstat_total_records": flagstat_total,
    })

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "deduplicated_bam_manifest.tsv",
    dedup_rows,
    [
        "sample",
        "condition",
        "library_type",
        "input_bismark_bam",
        "deduplicated_bam",
        "sorted_deduplicated_bam",
        "sorted_deduplicated_bam_index",
        "deduplication_report",
        "deduplication_log",
        "sort_log",
        "index_log",
        "flagstat_log",
        "total_alignments",
        "duplicates_removed",
        "remaining_alignments",
        "duplicate_fraction",
        "flagstat_total_records",
    ],
)

write_tsv(
    OUTDIR / "deduplication_summary.tsv",
    dedup_rows,
    [
        "sample",
        "condition",
        "total_alignments",
        "duplicates_removed",
        "remaining_alignments",
        "duplicate_fraction",
        "flagstat_total_records",
    ],
)

write_csv(
    OUTDIR / "deduplication_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

summary = {
    "status": status,
    "sample_count": len(alignment_rows),
    "deduplicated_sample_count": len(dedup_rows),
    "deduplicate_bismark": deduplicate_bismark,
    "samtools": samtools,
    "threads": THREADS,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "deduplicated_bam_manifest": str(OUTDIR / "deduplicated_bam_manifest.tsv"),
        "deduplication_summary": str(OUTDIR / "deduplication_summary.tsv"),
        "deduplication_issues": str(OUTDIR / "deduplication_issues.csv"),
        "deduplicated_bam_dir": str(DEDUP_BAM_DIR),
        "sorted_deduplicated_bam_dir": str(SORTED_BAM_DIR),
        "bismark_dedup_outputs_dir": str(DEDUP_OUTPUT_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "deduplication_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

dedup_table_rows = []
for row in dedup_rows:
    report_link = ""
    if row["deduplication_report"]:
        report_link = f'<a href="{html.escape(safe_relative(row["deduplication_report"], OUTDIR))}">report</a>'

    dedup_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(str(row['total_alignments']))}</td>"
        f"<td>{html.escape(str(row['duplicates_removed']))}</td>"
        f"<td>{html.escape(str(row['remaining_alignments']))}</td>"
        f"<td>{html.escape(str(row['duplicate_fraction']))}</td>"
        f"<td>{report_link}</td>"
        "</tr>"
    )

issue_table_rows = []
for row in issue_rows:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['severity'])}</td>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['issue'])}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"3\">No deduplication issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq alignment deduplication</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq alignment deduplication</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(alignment_rows)}</code></li>
    <li>Deduplicated samples: <code>{len(dedup_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Deduplication summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Total alignments</th>
        <th>Duplicates removed</th>
        <th>Remaining alignments</th>
        <th>Duplicate fraction</th>
        <th>Report</th>
      </tr>
    </thead>
    <tbody>
      {''.join(dedup_table_rows)}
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
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="deduplicated_bam_manifest.tsv">deduplicated_bam_manifest.tsv</a></li>
    <li><a href="deduplication_summary.tsv">deduplication_summary.tsv</a></li>
    <li><a href="deduplication_issues.csv">deduplication_issues.csv</a></li>
    <li><a href="deduplication_manifest.json">deduplication_manifest.json</a></li>
    <li><a href="deduplicated_bam/">deduplicated_bam/</a></li>
    <li><a href="sorted_deduplicated_bam/">sorted_deduplicated_bam/</a></li>
    <li><a href="bismark_dedup_outputs/">bismark_dedup_outputs/</a></li>
    <li><a href="logs/">logs/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq alignment deduplication complete.")
print(f"Status: {status}")
print(f"Samples: {len(alignment_rows)}")
print(f"Deduplicated samples: {len(dedup_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"BS-seq deduplication failed. See {OUTDIR / 'deduplication_issues.csv'}")