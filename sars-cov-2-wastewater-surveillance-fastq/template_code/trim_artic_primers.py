#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("trim_artic_primers")
TRIMMED_BAM_DIR = OUTDIR / "primer_trimmed_bam"
RAW_IVAR_DIR = OUTDIR / "ivar_raw_bam"
LOGS_DIR = OUTDIR / "logs"
FLAGSTAT_DIR = OUTDIR / "flagstat"

for directory in [OUTDIR, TRIMMED_BAM_DIR, RAW_IVAR_DIR, LOGS_DIR, FLAGSTAT_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

PRIMER_TRIMMED_MANIFEST = OUTDIR / "primer_trimmed_bam_manifest.tsv"
PRIMER_TRIMMING_SUMMARY = OUTDIR / "primer_trimming_summary.tsv"
ISSUES_CSV = OUTDIR / "primer_trimming_issues.csv"
SUMMARY_JSON = OUTDIR / "trim_artic_primers_summary.json"
REPORT_HTML = OUTDIR / "report.html"


def read_tsv(path):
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


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


def load_primer_bed():
    resource_manifest = Path("check_sarscov2_reference_resources/resource_manifest.json")
    if resource_manifest.exists():
        with resource_manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        primer_bed = data.get("inputs", {}).get("artic_primer_bed")
        if primer_bed:
            return Path(primer_bed)

    input_json = Path("input.json")
    if input_json.exists():
        with input_json.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        value = data.get("ARTIC_PRIMER_BED", "input/reference/nCoV-2019_NCref.bed")
        if isinstance(value, dict):
            value = value.get("value", value.get("path", "input/reference/nCoV-2019_NCref.bed"))
        return Path(value)

    return Path("input/reference/nCoV-2019_NCref.bed")


def parse_flagstat(path):
    metrics = {
        "total_reads": "",
        "mapped_reads": "",
        "mapped_percent": "",
        "properly_paired_reads": "",
        "properly_paired_percent": "",
        "singleton_reads": "",
    }

    if not path.exists():
        return metrics

    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()

        if " in total " in stripped:
            metrics["total_reads"] = stripped.split(" + ", 1)[0]

        elif " mapped (" in stripped and "primary mapped" not in stripped:
            metrics["mapped_reads"] = stripped.split(" + ", 1)[0]
            if "(" in stripped and "%" in stripped:
                metrics["mapped_percent"] = stripped.split("(", 1)[1].split("%", 1)[0]

        elif " properly paired (" in stripped:
            metrics["properly_paired_reads"] = stripped.split(" + ", 1)[0]
            if "(" in stripped and "%" in stripped:
                metrics["properly_paired_percent"] = stripped.split("(", 1)[1].split("%", 1)[0]

        elif " singletons (" in stripped:
            metrics["singleton_reads"] = stripped.split(" + ", 1)[0]

    return metrics


def count_bam_records(samtools, bam_path, log_path):
    result = run_command(
        [samtools, "view", "-c", str(bam_path)],
        log_path,
    )

    if result.returncode != 0:
        return ""

    try:
        return int(result.stdout.strip())
    except ValueError:
        return ""


def html_table(rows, fields):
    if not rows:
        return "<p>No rows.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
    )


ivar = shutil.which("ivar")
samtools = shutil.which("samtools")

issues = []

if ivar is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: ivar",
    })

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: samtools",
    })

primer_bed = load_primer_bed()

if not primer_bed.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(primer_bed),
        "issue": "ARTIC primer BED file does not exist",
    })

input_manifest = Path("filter_aligned_and_unaligned_reads/aligned_bam_manifest.tsv")

if not input_manifest.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(input_manifest),
        "issue": "Filtered aligned BAM manifest does not exist",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"ARTIC primer trimming setup failed. See {ISSUES_CSV}")

input_rows = read_tsv(input_manifest)

required_cols = {"sample", "bam"}
missing_cols = required_cols - set(input_rows[0].keys() if input_rows else [])

if missing_cols:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(input_manifest),
        "issue": "Aligned BAM manifest missing columns: " + ", ".join(sorted(missing_cols)),
    })

if not input_rows:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(input_manifest),
        "issue": "Aligned BAM manifest contains no samples",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"ARTIC primer trimming setup failed. See {ISSUES_CSV}")

manifest_rows = []
summary_rows = []

for row in input_rows:
    sample = (row.get("sample") or "").strip()
    input_bam = Path((row.get("bam") or "").strip())

    if not sample:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "file": str(input_manifest),
            "issue": "Manifest contains row with empty sample name",
        })
        continue

    if not input_bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(input_bam),
            "issue": "Input filtered BAM does not exist",
        })
        continue

    raw_prefix = RAW_IVAR_DIR / f"{sample}.primer_trimmed.raw"
    raw_bam = Path(str(raw_prefix) + ".bam")
    sorted_bam = TRIMMED_BAM_DIR / f"{sample}.primer_trimmed.sorted.bam"
    sorted_bai = Path(str(sorted_bam) + ".bai")

    ivar_log = LOGS_DIR / f"{sample}.ivar_trim.log"
    sort_log = LOGS_DIR / f"{sample}.samtools_sort.log"
    index_log = LOGS_DIR / f"{sample}.samtools_index.log"
    flagstat_log = LOGS_DIR / f"{sample}.samtools_flagstat.log"
    input_count_log = LOGS_DIR / f"{sample}.input_count.log"
    trimmed_count_log = LOGS_DIR / f"{sample}.trimmed_count.log"

    flagstat_path = FLAGSTAT_DIR / f"{sample}.primer_trimmed.flagstat.txt"

    input_records = count_bam_records(samtools, input_bam, input_count_log)

    ivar_cmd = [
        ivar,
        "trim",
        "-i",
        str(input_bam),
        "-b",
        str(primer_bed),
        "-p",
        str(raw_prefix),
        "-m",
        "30",
        "-q",
        "20",
        "-s",
        "4",
        "-e",
    ]

    result = run_command(ivar_cmd, ivar_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(input_bam),
            "issue": f"ivar trim failed. See {ivar_log}",
        })
        continue

    if not raw_bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(raw_bam),
            "issue": "ivar trim completed but output BAM was not created",
        })
        continue

    sort_cmd = [
        samtools,
        "sort",
        "-@",
        "2",
        "-o",
        str(sorted_bam),
        str(raw_bam),
    ]

    result = run_command(sort_cmd, sort_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools sort failed after primer trimming. See {sort_log}",
        })
        continue

    index_cmd = [
        samtools,
        "index",
        str(sorted_bam),
    ]

    result = run_command(index_cmd, index_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools index failed after primer trimming. See {index_log}",
        })
        continue

    flagstat_result = subprocess.run(
        [samtools, "flagstat", str(sorted_bam)],
        text=True,
        capture_output=True,
    )

    flagstat_path.write_text(flagstat_result.stdout, encoding="utf-8")

    with flagstat_log.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join([samtools, "flagstat", str(sorted_bam)]))
        log.write("\n\nSTDOUT:\n")
        log.write(flagstat_result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(flagstat_result.stderr)

    if flagstat_result.returncode != 0:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools flagstat failed. See {flagstat_log}",
        })

    trimmed_records = count_bam_records(samtools, sorted_bam, trimmed_count_log)
    metrics = parse_flagstat(flagstat_path)

    retained_fraction = ""
    try:
        if input_records:
            retained_fraction = round(float(trimmed_records) / float(input_records), 5)
    except (TypeError, ValueError, ZeroDivisionError):
        retained_fraction = ""

    if trimmed_records == 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": "No reads remain after ARTIC primer trimming",
        })

    if retained_fraction != "" and retained_fraction < 0.5:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": "Less than 50% of filtered mapped reads remain after primer trimming",
        })

    manifest_rows.append({
        "sample": sample,
        "input_bam": str(input_bam),
        "primer_trimmed_bam": str(sorted_bam),
        "primer_trimmed_bai": str(sorted_bai),
        "bam": str(sorted_bam),
        "bai": str(sorted_bai),
        "paired_end": row.get("paired_end", "yes"),
        "primer_bed": str(primer_bed),
        "flagstat": str(flagstat_path),
        "ivar_log": str(ivar_log),
        "sort_log": str(sort_log),
        "index_log": str(index_log),
    })

    summary_row = {
        "sample": sample,
        "input_bam": str(input_bam),
        "primer_trimmed_bam": str(sorted_bam),
        "input_records": input_records,
        "primer_trimmed_records": trimmed_records,
        "retained_fraction": retained_fraction,
        "bam_size_bytes": sorted_bam.stat().st_size if sorted_bam.exists() else "",
        "bai_size_bytes": sorted_bai.stat().st_size if sorted_bai.exists() else "",
    }
    summary_row.update(metrics)
    summary_rows.append(summary_row)

write_tsv(
    PRIMER_TRIMMED_MANIFEST,
    manifest_rows,
    [
        "sample",
        "input_bam",
        "primer_trimmed_bam",
        "primer_trimmed_bai",
        "bam",
        "bai",
        "paired_end",
        "primer_bed",
        "flagstat",
        "ivar_log",
        "sort_log",
        "index_log",
    ],
)

write_tsv(
    PRIMER_TRIMMING_SUMMARY,
    summary_rows,
    [
        "sample",
        "input_bam",
        "primer_trimmed_bam",
        "input_records",
        "primer_trimmed_records",
        "retained_fraction",
        "total_reads",
        "mapped_reads",
        "mapped_percent",
        "properly_paired_reads",
        "properly_paired_percent",
        "singleton_reads",
        "bam_size_bytes",
        "bai_size_bytes",
    ],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "sample", "file", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

summary = {
    "status": status,
    "sample_count": len(input_rows),
    "processed_samples": len(manifest_rows),
    "warnings": warning_count,
    "errors": error_count,
    "ivar": ivar,
    "samtools": samtools,
    "primer_bed": str(primer_bed),
    "outputs": {
        "primer_trimmed_bam_manifest": str(PRIMER_TRIMMED_MANIFEST),
        "primer_trimming_summary": str(PRIMER_TRIMMING_SUMMARY),
        "issues": str(ISSUES_CSV),
        "primer_trimmed_bam_dir": str(TRIMMED_BAM_DIR),
        "raw_ivar_bam_dir": str(RAW_IVAR_DIR),
        "logs_dir": str(LOGS_DIR),
        "flagstat_dir": str(FLAGSTAT_DIR),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 ARTIC primer trimming</title>
</head>
<body>
  <h1>SARS-CoV-2 ARTIC primer trimming</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Input samples: <code>{len(input_rows)}</code></li>
    <li>Processed samples: <code>{len(manifest_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>Primer BED: <code>{html.escape(str(primer_bed))}</code></li>
    <li>ivar: <code>{html.escape(str(ivar))}</code></li>
    <li>samtools: <code>{html.escape(str(samtools))}</code></li>
  </ul>

  <h2>Primer Trimming Summary</h2>
  {html_table(summary_rows, ["sample", "input_records", "primer_trimmed_records", "retained_fraction", "mapped_percent"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="primer_trimmed_bam_manifest.tsv">primer_trimmed_bam_manifest.tsv</a></li>
    <li><a href="primer_trimming_summary.tsv">primer_trimming_summary.tsv</a></li>
    <li><a href="primer_trimming_issues.csv">primer_trimming_issues.csv</a></li>
    <li><a href="trim_artic_primers_summary.json">trim_artic_primers_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 ARTIC primer trimming complete.")
print(f"Status: {status}")
print(f"Input samples: {len(input_rows)}")
print(f"Processed samples: {len(manifest_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 ARTIC primer trimming failed. See {ISSUES_CSV}")