#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("align_reads_to_sarscov2_reference")
BAM_DIR = OUTDIR / "bam"
LOGS_DIR = OUTDIR / "logs"
FLAGSTAT_DIR = OUTDIR / "flagstat"

for directory in [OUTDIR, BAM_DIR, LOGS_DIR, FLAGSTAT_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

ALIGNMENT_MANIFEST = OUTDIR / "alignment_manifest.tsv"
BAM_MANIFEST = OUTDIR / "bam_manifest.tsv"
ALIGNMENT_SUMMARY = OUTDIR / "alignment_summary.tsv"
ISSUES_CSV = OUTDIR / "alignment_issues.csv"
SUMMARY_JSON = OUTDIR / "align_reads_summary.json"
REPORT_HTML = OUTDIR / "report.html"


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


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def load_trimmed_reads():
    manifest = Path("trim_reads/trimmed_read_manifest.tsv")
    if not manifest.exists():
        raise SystemExit(f"Trimmed read manifest not found: {manifest}")

    rows = read_tsv(manifest)
    samples = []

    for row in rows:
        sample = (row.get("sample") or "").strip()
        r1 = (row.get("r1_trimmed_fastq") or "").strip()
        r2 = (row.get("r2_trimmed_fastq") or "").strip()

        if sample and r1 and r2:
            samples.append({
                "sample": sample,
                "r1": Path(r1),
                "r2": Path(r2),
            })

    if not samples:
        raise SystemExit(f"No paired trimmed reads found in {manifest}")

    return samples


def load_index_manifest():
    manifest = Path("build_bwa_reference_index/bwa_reference_index_manifest.json")
    if not manifest.exists():
        raise SystemExit(f"BWA reference index manifest not found: {manifest}")

    with manifest.open("r", encoding="utf-8") as fh:
        data = json.load(fh)

    index_prefix = data.get("bwa_index_prefix")
    reference_fasta = data.get("reference_fasta")
    reference_fai = data.get("reference_fasta_index")

    if not index_prefix:
        raise SystemExit(f"Missing bwa_index_prefix in {manifest}")

    return {
        "index_prefix": Path(index_prefix),
        "reference_fasta": Path(reference_fasta) if reference_fasta else "",
        "reference_fai": Path(reference_fai) if reference_fai else "",
    }


def parse_flagstat(path):
    metrics = {
        "total_reads": "",
        "primary_reads": "",
        "mapped_reads": "",
        "mapped_percent": "",
        "properly_paired_reads": "",
        "properly_paired_percent": "",
        "singleton_reads": "",
        "paired_in_sequencing": "",
    }

    if not path.exists():
        return metrics

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    for line in lines:
        stripped = line.strip()

        if " in total " in stripped:
            metrics["total_reads"] = stripped.split(" + ", 1)[0]

        elif " primary" in stripped and "primary mapped" not in stripped:
            metrics["primary_reads"] = stripped.split(" + ", 1)[0]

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

        elif " paired in sequencing" in stripped:
            metrics["paired_in_sequencing"] = stripped.split(" + ", 1)[0]

    return metrics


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


bwa = shutil.which("bwa")
samtools = shutil.which("samtools")

issues = []

if bwa is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: bwa",
    })

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: samtools",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Alignment setup failed. See {ISSUES_CSV}")

samples = load_trimmed_reads()
index_info = load_index_manifest()
index_prefix = index_info["index_prefix"]

expected_index_files = [
    Path(str(index_prefix) + suffix)
    for suffix in [".amb", ".ann", ".bwt", ".pac", ".sa"]
]

for path in expected_index_files:
    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "file": str(path),
            "issue": "Expected BWA index file does not exist",
        })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Alignment setup failed. See {ISSUES_CSV}")

manifest_rows = []
summary_rows = []

for item in samples:
    sample = item["sample"]
    r1 = item["r1"]
    r2 = item["r2"]

    if not r1.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r1),
            "issue": "Trimmed R1 FASTQ does not exist",
        })
        continue

    if not r2.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r2),
            "issue": "Trimmed R2 FASTQ does not exist",
        })
        continue

    unsorted_bam = BAM_DIR / f"{sample}.unsorted.bam"
    sorted_bam = BAM_DIR / f"{sample}.sorted.bam"
    bai = Path(str(sorted_bam) + ".bai")
    bwa_log = LOGS_DIR / f"{sample}.bwa_mem.log"
    view_log = LOGS_DIR / f"{sample}.samtools_view.log"
    sort_log = LOGS_DIR / f"{sample}.samtools_sort.log"
    index_log = LOGS_DIR / f"{sample}.samtools_index.log"
    flagstat_path = FLAGSTAT_DIR / f"{sample}.flagstat.txt"
    flagstat_log = LOGS_DIR / f"{sample}.samtools_flagstat.log"

    bwa_cmd = [
        bwa,
        "mem",
        "-t",
        "2",
        str(index_prefix),
        str(r1),
        str(r2),
    ]

    view_cmd = [
        samtools,
        "view",
        "-@",
        "2",
        "-b",
        "-o",
        str(unsorted_bam),
        "-",
    ]

    with bwa_log.open("w", encoding="utf-8") as bwa_log_fh, view_log.open("w", encoding="utf-8") as view_log_fh:
        bwa_log_fh.write("COMMAND:\n")
        bwa_log_fh.write(" ".join(bwa_cmd))
        bwa_log_fh.write("\n\nSTDERR:\n")

        view_log_fh.write("COMMAND:\n")
        view_log_fh.write(" ".join(view_cmd))
        view_log_fh.write("\n\nSTDERR:\n")

        bwa_process = subprocess.Popen(
            bwa_cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        view_process = subprocess.Popen(
            view_cmd,
            stdin=bwa_process.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        if bwa_process.stdout is not None:
            bwa_process.stdout.close()

        view_stdout, view_stderr = view_process.communicate()
        bwa_stderr = bwa_process.stderr.read() if bwa_process.stderr else b""
        bwa_returncode = bwa_process.wait()
        view_returncode = view_process.returncode

        bwa_log_fh.write(bwa_stderr.decode("utf-8", errors="replace"))
        view_log_fh.write(view_stderr.decode("utf-8", errors="replace"))

        if view_stdout:
            view_log_fh.write("\n\nSTDOUT:\n")
            view_log_fh.write(view_stdout.decode("utf-8", errors="replace"))

    if bwa_returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r1),
            "issue": f"bwa mem failed. See {bwa_log}",
        })
        continue

    if view_returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(unsorted_bam),
            "issue": f"samtools view failed. See {view_log}",
        })
        continue

    if not unsorted_bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(unsorted_bam),
            "issue": "Unsorted BAM was not created",
        })
        continue

    sort_cmd = [
        samtools,
        "sort",
        "-@",
        "2",
        "-o",
        str(sorted_bam),
        str(unsorted_bam),
    ]

    sort_result = run_command(sort_cmd, sort_log)

    if sort_result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools sort failed. See {sort_log}",
        })
        continue

    if unsorted_bam.exists():
        unsorted_bam.unlink()

    index_cmd = [
        samtools,
        "index",
        str(sorted_bam),
    ]

    index_result = run_command(index_cmd, index_log)

    if index_result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools index failed. See {index_log}",
        })
        continue

    flagstat_cmd = [
        samtools,
        "flagstat",
        str(sorted_bam),
    ]

    flagstat_result = subprocess.run(flagstat_cmd, text=True, capture_output=True)

    with flagstat_path.open("w", encoding="utf-8") as fh:
        fh.write(flagstat_result.stdout)

    with flagstat_log.open("w", encoding="utf-8") as fh:
        fh.write("COMMAND:\n")
        fh.write(" ".join(flagstat_cmd))
        fh.write("\n\nSTDOUT:\n")
        fh.write(flagstat_result.stdout)
        fh.write("\n\nSTDERR:\n")
        fh.write(flagstat_result.stderr)

    if flagstat_result.returncode != 0:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(sorted_bam),
            "issue": f"samtools flagstat failed. See {flagstat_log}",
        })

    metrics = parse_flagstat(flagstat_path)

    try:
        mapped_percent = float(metrics.get("mapped_percent", ""))
        if mapped_percent < 50:
            issues.append({
                "severity": "WARNING",
                "sample": sample,
                "file": str(sorted_bam),
                "issue": f"Mapped read percentage is below 50%: {mapped_percent}",
            })
    except ValueError:
        pass

    manifest_rows.append({
        "sample": sample,
        "r1_trimmed_fastq": str(r1),
        "r2_trimmed_fastq": str(r2),
        "bam": str(sorted_bam),
        "bai": str(bai),
        "paired_end": "yes",
        "reference_index_prefix": str(index_prefix),
        "flagstat": str(flagstat_path),
        "bwa_log": str(bwa_log),
        "sort_log": str(sort_log),
        "index_log": str(index_log),
    })

    summary_row = {
        "sample": sample,
        "bam": str(sorted_bam),
        "bai": str(bai),
        "bam_size_bytes": sorted_bam.stat().st_size if sorted_bam.exists() else "",
        "bai_size_bytes": bai.stat().st_size if bai.exists() else "",
    }
    summary_row.update(metrics)
    summary_rows.append(summary_row)

write_tsv(
    ALIGNMENT_MANIFEST,
    manifest_rows,
    [
        "sample",
        "r1_trimmed_fastq",
        "r2_trimmed_fastq",
        "bam",
        "bai",
        "paired_end",
        "reference_index_prefix",
        "flagstat",
        "bwa_log",
        "sort_log",
        "index_log",
    ],
)

write_tsv(
    BAM_MANIFEST,
    manifest_rows,
    [
        "sample",
        "bam",
        "bai",
        "paired_end",
        "reference_index_prefix",
        "flagstat",
    ],
)

write_tsv(
    ALIGNMENT_SUMMARY,
    summary_rows,
    [
        "sample",
        "bam",
        "bai",
        "bam_size_bytes",
        "bai_size_bytes",
        "total_reads",
        "primary_reads",
        "mapped_reads",
        "mapped_percent",
        "properly_paired_reads",
        "properly_paired_percent",
        "singleton_reads",
        "paired_in_sequencing",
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
    "sample_count": len(samples),
    "aligned_samples": len(manifest_rows),
    "warnings": warning_count,
    "errors": error_count,
    "bwa": bwa,
    "samtools": samtools,
    "reference_index_prefix": str(index_prefix),
    "outputs": {
        "alignment_manifest": str(ALIGNMENT_MANIFEST),
        "bam_manifest": str(BAM_MANIFEST),
        "alignment_summary": str(ALIGNMENT_SUMMARY),
        "issues": str(ISSUES_CSV),
        "bam_dir": str(BAM_DIR),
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
  <title>SARS-CoV-2 read alignment</title>
</head>
<body>
  <h1>SARS-CoV-2 read alignment</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Input samples: <code>{len(samples)}</code></li>
    <li>Aligned samples: <code>{len(manifest_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>BWA: <code>{html.escape(str(bwa))}</code></li>
    <li>samtools: <code>{html.escape(str(samtools))}</code></li>
  </ul>

  <h2>Output Files</h2>
  <ul>
    <li><a href="alignment_manifest.tsv">alignment_manifest.tsv</a></li>
    <li><a href="bam_manifest.tsv">bam_manifest.tsv</a></li>
    <li><a href="alignment_summary.tsv">alignment_summary.tsv</a></li>
    <li><a href="alignment_issues.csv">alignment_issues.csv</a></li>
    <li><a href="align_reads_summary.json">align_reads_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 read alignment complete.")
print(f"Status: {status}")
print(f"Input samples: {len(samples)}")
print(f"Aligned samples: {len(manifest_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 read alignment failed. See {ISSUES_CSV}")