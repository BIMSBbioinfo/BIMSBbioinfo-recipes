#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("filter_aligned_and_unaligned_reads")
FILTERED_BAM_DIR = OUTDIR / "filtered_bam"
UNALIGNED_BAM_DIR = OUTDIR / "unaligned_bam"
UNALIGNED_FASTQ_DIR = OUTDIR / "unaligned_reads"
LOGS_DIR = OUTDIR / "logs"
FLAGSTAT_DIR = OUTDIR / "flagstat"

for directory in [OUTDIR, FILTERED_BAM_DIR, UNALIGNED_BAM_DIR, UNALIGNED_FASTQ_DIR, LOGS_DIR, FLAGSTAT_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

FILTERED_ALIGNMENT_MANIFEST = OUTDIR / "filtered_alignment_manifest.tsv"
ALIGNED_BAM_MANIFEST = OUTDIR / "aligned_bam_manifest.tsv"
UNALIGNED_READ_MANIFEST = OUTDIR / "unaligned_read_manifest.tsv"
FILTERING_SUMMARY = OUTDIR / "filtering_summary.tsv"
ISSUES_CSV = OUTDIR / "filtering_issues.csv"
SUMMARY_JSON = OUTDIR / "filter_aligned_and_unaligned_reads_summary.json"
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
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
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
    cmd = [samtools, "view", "-c", str(bam_path)]
    result = run_command(cmd, log_path)

    if result.returncode != 0:
        return ""

    try:
        return int(result.stdout.strip())
    except ValueError:
        return ""


def gzip_file(path):
    gz_path = Path(str(path) + ".gz")

    with path.open("rb") as source, gzip.open(gz_path, "wb") as target:
        shutil.copyfileobj(source, target)

    path.unlink()
    return gz_path


def html_table(rows, fields):
    if not rows:
        return "<p>No rows.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body_rows = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body_rows.append(f"<tr>{cells}</tr>")

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body_rows)
        + "</table>"
    )


samtools = shutil.which("samtools")
issues = []

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: samtools",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Filtering setup failed. See {ISSUES_CSV}")

bam_manifest_path = Path("align_reads_to_sarscov2_reference/bam_manifest.tsv")

if not bam_manifest_path.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(bam_manifest_path),
        "issue": "Input BAM manifest does not exist",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Filtering setup failed. See {ISSUES_CSV}")

bam_manifest = read_tsv(bam_manifest_path)

required_cols = {"sample", "bam"}
missing_cols = required_cols - set(bam_manifest[0].keys() if bam_manifest else [])

if missing_cols:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(bam_manifest_path),
        "issue": "BAM manifest missing columns: " + ", ".join(sorted(missing_cols)),
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Filtering setup failed. See {ISSUES_CSV}")

filtered_manifest_rows = []
aligned_bam_rows = []
unaligned_manifest_rows = []
summary_rows = []

for row in bam_manifest:
    sample = (row.get("sample") or "").strip()
    input_bam = Path((row.get("bam") or "").strip())

    if not sample:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "file": str(bam_manifest_path),
            "issue": "BAM manifest contains row with empty sample name",
        })
        continue

    if not input_bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(input_bam),
            "issue": "Input BAM does not exist",
        })
        continue

    filtered_unsorted_bam = FILTERED_BAM_DIR / f"{sample}.primary_mapped.unsorted.bam"
    filtered_bam = FILTERED_BAM_DIR / f"{sample}.primary_mapped.sorted.bam"
    filtered_bai = Path(str(filtered_bam) + ".bai")

    unaligned_bam = UNALIGNED_BAM_DIR / f"{sample}.unaligned.bam"
    unaligned_r1_plain = UNALIGNED_FASTQ_DIR / f"{sample}_R1.unaligned.fastq"
    unaligned_r2_plain = UNALIGNED_FASTQ_DIR / f"{sample}_R2.unaligned.fastq"
    unaligned_singletons_plain = UNALIGNED_FASTQ_DIR / f"{sample}.singletons.unaligned.fastq"
    unaligned_other_plain = UNALIGNED_FASTQ_DIR / f"{sample}.other.unaligned.fastq"

    filtered_flagstat = FLAGSTAT_DIR / f"{sample}.primary_mapped.flagstat.txt"
    unaligned_flagstat = FLAGSTAT_DIR / f"{sample}.unaligned.flagstat.txt"

    filter_log = LOGS_DIR / f"{sample}.filter_primary_mapped.log"
    sort_log = LOGS_DIR / f"{sample}.sort_primary_mapped.log"
    index_log = LOGS_DIR / f"{sample}.index_primary_mapped.log"
    unaligned_log = LOGS_DIR / f"{sample}.extract_unaligned.log"
    fastq_log = LOGS_DIR / f"{sample}.unaligned_fastq.log"
    filtered_flagstat_log = LOGS_DIR / f"{sample}.primary_mapped_flagstat.log"
    unaligned_flagstat_log = LOGS_DIR / f"{sample}.unaligned_flagstat.log"
    count_input_log = LOGS_DIR / f"{sample}.input_count.log"
    count_filtered_log = LOGS_DIR / f"{sample}.filtered_count.log"
    count_unaligned_log = LOGS_DIR / f"{sample}.unaligned_count.log"

    # Keep primary mapped reads. Exclude unmapped reads, secondary alignments,
    # QC-fail reads, duplicates, and supplementary alignments.
    filter_cmd = [
        samtools,
        "view",
        "-@",
        "2",
        "-b",
        "-F",
        "3844",
        "-o",
        str(filtered_unsorted_bam),
        str(input_bam),
    ]

    result = run_command(filter_cmd, filter_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(input_bam),
            "issue": f"samtools view primary-mapped filtering failed. See {filter_log}",
        })
        continue

    sort_cmd = [
        samtools,
        "sort",
        "-@",
        "2",
        "-o",
        str(filtered_bam),
        str(filtered_unsorted_bam),
    ]

    result = run_command(sort_cmd, sort_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(filtered_bam),
            "issue": f"samtools sort failed for filtered BAM. See {sort_log}",
        })
        continue

    if filtered_unsorted_bam.exists():
        filtered_unsorted_bam.unlink()

    index_cmd = [
        samtools,
        "index",
        str(filtered_bam),
    ]

    result = run_command(index_cmd, index_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(filtered_bam),
            "issue": f"samtools index failed for filtered BAM. See {index_log}",
        })
        continue

    # Extract reads where this record is unmapped. These are kept for the taxonomy branch.
    unaligned_cmd = [
        samtools,
        "view",
        "-@",
        "2",
        "-b",
        "-f",
        "4",
        "-o",
        str(unaligned_bam),
        str(input_bam),
    ]

    result = run_command(unaligned_cmd, unaligned_log)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(input_bam),
            "issue": f"samtools view unaligned extraction failed. See {unaligned_log}",
        })
        continue

    fastq_cmd = [
        samtools,
        "fastq",
        "-@",
        "2",
        "-1",
        str(unaligned_r1_plain),
        "-2",
        str(unaligned_r2_plain),
        "-s",
        str(unaligned_singletons_plain),
        "-0",
        str(unaligned_other_plain),
        "-n",
        str(unaligned_bam),
    ]

    result = run_command(fastq_cmd, fastq_log)

    if result.returncode != 0:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(unaligned_bam),
            "issue": f"samtools fastq failed for unaligned reads. See {fastq_log}",
        })

    unaligned_r1 = gzip_file(unaligned_r1_plain) if unaligned_r1_plain.exists() else ""
    unaligned_r2 = gzip_file(unaligned_r2_plain) if unaligned_r2_plain.exists() else ""
    unaligned_singletons = gzip_file(unaligned_singletons_plain) if unaligned_singletons_plain.exists() else ""
    unaligned_other = gzip_file(unaligned_other_plain) if unaligned_other_plain.exists() else ""

    filtered_flagstat_result = subprocess.run(
        [samtools, "flagstat", str(filtered_bam)],
        text=True,
        capture_output=True,
    )

    filtered_flagstat.write_text(filtered_flagstat_result.stdout, encoding="utf-8")

    with filtered_flagstat_log.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join([samtools, "flagstat", str(filtered_bam)]))
        log.write("\n\nSTDOUT:\n")
        log.write(filtered_flagstat_result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(filtered_flagstat_result.stderr)

    unaligned_flagstat_result = subprocess.run(
        [samtools, "flagstat", str(unaligned_bam)],
        text=True,
        capture_output=True,
    )

    unaligned_flagstat.write_text(unaligned_flagstat_result.stdout, encoding="utf-8")

    with unaligned_flagstat_log.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join([samtools, "flagstat", str(unaligned_bam)]))
        log.write("\n\nSTDOUT:\n")
        log.write(unaligned_flagstat_result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(unaligned_flagstat_result.stderr)

    input_records = count_bam_records(samtools, input_bam, count_input_log)
    filtered_records = count_bam_records(samtools, filtered_bam, count_filtered_log)
    unaligned_records = count_bam_records(samtools, unaligned_bam, count_unaligned_log)

    filtered_metrics = parse_flagstat(filtered_flagstat)
    unaligned_metrics = parse_flagstat(unaligned_flagstat)

    mapped_retained_fraction = ""
    unaligned_fraction = ""

    try:
        if input_records:
            mapped_retained_fraction = round(float(filtered_records) / float(input_records), 5)
            unaligned_fraction = round(float(unaligned_records) / float(input_records), 5)
    except (TypeError, ValueError, ZeroDivisionError):
        pass

    if filtered_records == 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(filtered_bam),
            "issue": "No primary mapped reads retained after filtering",
        })

    filtered_manifest_rows.append({
        "sample": sample,
        "input_bam": str(input_bam),
        "filtered_bam": str(filtered_bam),
        "filtered_bai": str(filtered_bai),
        "unaligned_bam": str(unaligned_bam),
        "unaligned_r1_fastq": str(unaligned_r1),
        "unaligned_r2_fastq": str(unaligned_r2),
        "unaligned_singletons_fastq": str(unaligned_singletons),
        "unaligned_other_fastq": str(unaligned_other),
        "filtered_flagstat": str(filtered_flagstat),
        "unaligned_flagstat": str(unaligned_flagstat),
    })

    aligned_bam_rows.append({
        "sample": sample,
        "bam": str(filtered_bam),
        "bai": str(filtered_bai),
        "paired_end": row.get("paired_end", "yes"),
        "filter": "primary_mapped_non_duplicate_non_supplementary",
        "flagstat": str(filtered_flagstat),
    })

    unaligned_manifest_rows.append({
        "sample": sample,
        "unaligned_bam": str(unaligned_bam),
        "r1_unaligned_fastq": str(unaligned_r1),
        "r2_unaligned_fastq": str(unaligned_r2),
        "singletons_unaligned_fastq": str(unaligned_singletons),
        "other_unaligned_fastq": str(unaligned_other),
        "flagstat": str(unaligned_flagstat),
    })

    summary_rows.append({
        "sample": sample,
        "input_bam": str(input_bam),
        "input_records": input_records,
        "primary_mapped_records": filtered_records,
        "unaligned_records": unaligned_records,
        "mapped_retained_fraction": mapped_retained_fraction,
        "unaligned_fraction": unaligned_fraction,
        "filtered_mapped_reads": filtered_metrics.get("mapped_reads", ""),
        "filtered_mapped_percent": filtered_metrics.get("mapped_percent", ""),
        "unaligned_bam_records": unaligned_metrics.get("total_reads", ""),
    })

write_tsv(
    FILTERED_ALIGNMENT_MANIFEST,
    filtered_manifest_rows,
    [
        "sample",
        "input_bam",
        "filtered_bam",
        "filtered_bai",
        "unaligned_bam",
        "unaligned_r1_fastq",
        "unaligned_r2_fastq",
        "unaligned_singletons_fastq",
        "unaligned_other_fastq",
        "filtered_flagstat",
        "unaligned_flagstat",
    ],
)

write_tsv(
    ALIGNED_BAM_MANIFEST,
    aligned_bam_rows,
    ["sample", "bam", "bai", "paired_end", "filter", "flagstat"],
)

write_tsv(
    UNALIGNED_READ_MANIFEST,
    unaligned_manifest_rows,
    [
        "sample",
        "unaligned_bam",
        "r1_unaligned_fastq",
        "r2_unaligned_fastq",
        "singletons_unaligned_fastq",
        "other_unaligned_fastq",
        "flagstat",
    ],
)

write_tsv(
    FILTERING_SUMMARY,
    summary_rows,
    [
        "sample",
        "input_bam",
        "input_records",
        "primary_mapped_records",
        "unaligned_records",
        "mapped_retained_fraction",
        "unaligned_fraction",
        "filtered_mapped_reads",
        "filtered_mapped_percent",
        "unaligned_bam_records",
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
    "sample_count": len(bam_manifest),
    "processed_samples": len(filtered_manifest_rows),
    "warnings": warning_count,
    "errors": error_count,
    "samtools": samtools,
    "outputs": {
        "filtered_alignment_manifest": str(FILTERED_ALIGNMENT_MANIFEST),
        "aligned_bam_manifest": str(ALIGNED_BAM_MANIFEST),
        "unaligned_read_manifest": str(UNALIGNED_READ_MANIFEST),
        "filtering_summary": str(FILTERING_SUMMARY),
        "issues": str(ISSUES_CSV),
        "filtered_bam_dir": str(FILTERED_BAM_DIR),
        "unaligned_bam_dir": str(UNALIGNED_BAM_DIR),
        "unaligned_fastq_dir": str(UNALIGNED_FASTQ_DIR),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 aligned and unaligned read filtering</title>
</head>
<body>
  <h1>SARS-CoV-2 aligned and unaligned read filtering</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Input samples: <code>{len(bam_manifest)}</code></li>
    <li>Processed samples: <code>{len(filtered_manifest_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>samtools: <code>{html.escape(str(samtools))}</code></li>
  </ul>

  <h2>Filtering Summary</h2>
  {html_table(summary_rows, ["sample", "input_records", "primary_mapped_records", "unaligned_records", "mapped_retained_fraction", "unaligned_fraction"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="filtered_alignment_manifest.tsv">filtered_alignment_manifest.tsv</a></li>
    <li><a href="aligned_bam_manifest.tsv">aligned_bam_manifest.tsv</a></li>
    <li><a href="unaligned_read_manifest.tsv">unaligned_read_manifest.tsv</a></li>
    <li><a href="filtering_summary.tsv">filtering_summary.tsv</a></li>
    <li><a href="filtering_issues.csv">filtering_issues.csv</a></li>
    <li><a href="filter_aligned_and_unaligned_reads_summary.json">filter_aligned_and_unaligned_reads_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 aligned/unaligned read filtering complete.")
print(f"Status: {status}")
print(f"Input samples: {len(bam_manifest)}")
print(f"Processed samples: {len(filtered_manifest_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 aligned/unaligned read filtering failed. See {ISSUES_CSV}")