#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("align_bisulfite_reads")
BISMARK_OUTPUT_DIR = OUTDIR / "bismark_outputs"
BAM_DIR = OUTDIR / "bam"
SORTED_BAM_DIR = OUTDIR / "sorted_bam"
LOGS_DIR = OUTDIR / "logs"

TRIMMED_MANIFEST = Path("trim_and_qc_bsseq_reads/trimmed_fastq_manifest.tsv")
INDEX_MANIFEST = Path("build_bisulfite_genome_index/bisulfite_genome_index_manifest.json")

THREADS = 2

OUTDIR.mkdir(parents=True, exist_ok=True)
BISMARK_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
BAM_DIR.mkdir(parents=True, exist_ok=True)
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


def read_json(path):
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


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


def find_bismark_bam(sample_dir):
    bam_files = sorted(
        sample_dir.glob("*.bam"),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )

    if not bam_files:
        return None

    filtered = [
        path for path in bam_files
        if not path.name.endswith(".sorted.bam")
        and "deduplicated" not in path.name
    ]

    return filtered[0] if filtered else bam_files[0]


def find_bismark_report(sample_dir):
    report_patterns = [
        "*PE_report.txt",
        "*SE_report.txt",
        "*bismark_bt2*.txt",
        "*report.txt",
    ]

    reports = []
    for pattern in report_patterns:
        reports.extend(sample_dir.glob(pattern))

    reports = sorted(set(reports), key=lambda path: path.stat().st_mtime, reverse=True)
    return reports[0] if reports else None


def parse_bismark_report(report_path):
    metrics = {
        "sequence_pairs_analysed": "",
        "unique_best_alignments": "",
        "mapping_efficiency": "",
        "ambiguous_alignments": "",
        "unmapped_pairs": "",
    }

    if report_path is None or not report_path.exists():
        return metrics

    text = report_path.read_text(encoding="utf-8", errors="replace")

    patterns = {
        "sequence_pairs_analysed": r"Sequence pairs analysed in total:\s*([0-9,]+)",
        "unique_best_alignments": r"Number of paired-end alignments with a unique best hit:\s*([0-9,]+)",
        "mapping_efficiency": r"Mapping efficiency:\s*([0-9.]+%)",
        "ambiguous_alignments": r"Sequence pairs with ambiguous mapping:\s*([0-9,]+)",
        "unmapped_pairs": r"Sequence pairs with no alignments under any condition:\s*([0-9,]+)",
    }

    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        if match:
            metrics[key] = match.group(1).replace(",", "")

    return metrics


def parse_flagstat_total(flagstat_text):
    first_line = flagstat_text.splitlines()[0] if flagstat_text.splitlines() else ""
    match = re.match(r"(\d+)\s+\+\s+\d+\s+in total", first_line)
    if match:
        return match.group(1)
    return ""


def percent_to_float(value):
    if value is None or value == "":
        return None
    try:
        return float(str(value).replace("%", ""))
    except ValueError:
        return None


if not TRIMMED_MANIFEST.exists():
    raise SystemExit(f"Trimmed FASTQ manifest does not exist: {TRIMMED_MANIFEST}")

if not INDEX_MANIFEST.exists():
    raise SystemExit(f"Bisulfite genome index manifest does not exist: {INDEX_MANIFEST}")

bismark = require_executable("bismark")
samtools = require_executable("samtools")

index_manifest = read_json(INDEX_MANIFEST)
reference_dir = Path(
    index_manifest.get(
        "bismark_reference_dir",
        index_manifest.get("reference_dir", "build_bisulfite_genome_index/bismark_reference"),
    )
)

if not reference_dir.exists():
    raise SystemExit(f"Bismark reference directory does not exist: {reference_dir}")

trimmed_rows, trimmed_fields = read_tsv(TRIMMED_MANIFEST)

required_cols = {"sample", "read1_trimmed", "read2_trimmed", "paired_end"}
missing_cols = required_cols - set(trimmed_fields)
if missing_cols:
    raise SystemExit(
        "trimmed_fastq_manifest.tsv missing columns: " + ", ".join(sorted(missing_cols))
    )

alignment_rows = []
issue_rows = []

for row in trimmed_rows:
    sample = row["sample"].strip()
    condition = row.get("condition", "").strip()
    library_type = row.get("library_type", "").strip().lower()
    read1 = Path(row["read1_trimmed"].strip())
    read2 = Path(row["read2_trimmed"].strip())
    paired_end = row.get("paired_end", "yes").strip().lower()

    if paired_end not in {"yes", "true", "1", "paired", "paired_end"}:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "This alignment node expects paired-end trimmed reads",
        })
        continue

    if not read1.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Trimmed read1 does not exist: {read1}",
        })
        continue

    if not read2.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Trimmed read2 does not exist: {read2}",
        })
        continue

    sample_outdir = BISMARK_OUTPUT_DIR / sample
    sample_outdir.mkdir(parents=True, exist_ok=True)

    cmd = [
        bismark,
        "--genome", str(reference_dir),
        "--bowtie2",
        "--multicore", str(THREADS),
        "--output_dir", str(sample_outdir),
        "--basename", sample,
        "-1", str(read1),
        "-2", str(read2),
    ]

    if library_type in {"non_directional", "nondirectional", "non-directional"}:
        cmd.insert(1, "--non_directional")

    align_log = LOGS_DIR / f"{sample}.bismark_alignment.log"
    result = run_command(cmd, align_log)

    if result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Bismark alignment failed; see {align_log}",
        })
        continue

    bismark_bam = find_bismark_bam(sample_outdir)
    bismark_report = find_bismark_report(sample_outdir)

    if bismark_bam is None:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Bismark completed but no BAM file was found in {sample_outdir}",
        })
        continue

    standardized_bam = BAM_DIR / f"{sample}.bismark.bam"
    if bismark_bam.resolve() != standardized_bam.resolve():
        shutil.copyfile(bismark_bam, standardized_bam)

    sorted_bam = SORTED_BAM_DIR / f"{sample}.bismark.sorted.bam"
    sort_log = LOGS_DIR / f"{sample}.samtools_sort.log"
    sort_cmd = [
        samtools,
        "sort",
        "-@", str(THREADS),
        "-o", str(sorted_bam),
        str(standardized_bam),
    ]
    sort_result = run_command(sort_cmd, sort_log)

    if sort_result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools sort failed; see {sort_log}",
        })
        continue

    index_log = LOGS_DIR / f"{sample}.samtools_index.log"
    index_cmd = [
        samtools,
        "index",
        str(sorted_bam),
    ]
    index_result = run_command(index_cmd, index_log)

    if index_result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools index failed; see {index_log}",
        })
        continue

    flagstat_log = LOGS_DIR / f"{sample}.samtools_flagstat.log"
    flagstat_cmd = [
        samtools,
        "flagstat",
        str(sorted_bam),
    ]
    flagstat_result = run_command(flagstat_cmd, flagstat_log)
    flagstat_total = parse_flagstat_total(flagstat_result.stdout)

    report_metrics = parse_bismark_report(bismark_report)
    mapping_efficiency_float = percent_to_float(report_metrics.get("mapping_efficiency"))

    if mapping_efficiency_float is not None and mapping_efficiency_float < 50:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": f"Bismark mapping efficiency below 50%: {report_metrics.get('mapping_efficiency')}",
        })

    alignment_rows.append({
        "sample": sample,
        "condition": condition,
        "library_type": library_type,
        "read1_trimmed": str(read1),
        "read2_trimmed": str(read2),
        "bismark_bam": str(standardized_bam),
        "sorted_bam": str(sorted_bam),
        "sorted_bam_index": str(sorted_bam) + ".bai",
        "bismark_report": str(bismark_report) if bismark_report else "",
        "alignment_log": str(align_log),
        "sort_log": str(sort_log),
        "index_log": str(index_log),
        "flagstat_log": str(flagstat_log),
        "sequence_pairs_analysed": report_metrics.get("sequence_pairs_analysed", ""),
        "unique_best_alignments": report_metrics.get("unique_best_alignments", ""),
        "mapping_efficiency": report_metrics.get("mapping_efficiency", ""),
        "ambiguous_alignments": report_metrics.get("ambiguous_alignments", ""),
        "unmapped_pairs": report_metrics.get("unmapped_pairs", ""),
        "flagstat_total_records": flagstat_total,
    })

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "bismark_bam_manifest.tsv",
    alignment_rows,
    [
        "sample",
        "condition",
        "library_type",
        "read1_trimmed",
        "read2_trimmed",
        "bismark_bam",
        "sorted_bam",
        "sorted_bam_index",
        "bismark_report",
        "alignment_log",
        "sort_log",
        "index_log",
        "flagstat_log",
        "sequence_pairs_analysed",
        "unique_best_alignments",
        "mapping_efficiency",
        "ambiguous_alignments",
        "unmapped_pairs",
        "flagstat_total_records",
    ],
)

write_tsv(
    OUTDIR / "alignment_summary.tsv",
    alignment_rows,
    [
        "sample",
        "condition",
        "sequence_pairs_analysed",
        "unique_best_alignments",
        "mapping_efficiency",
        "ambiguous_alignments",
        "unmapped_pairs",
        "flagstat_total_records",
    ],
)

write_csv(
    OUTDIR / "alignment_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

summary = {
    "status": status,
    "sample_count": len(trimmed_rows),
    "aligned_sample_count": len(alignment_rows),
    "reference_dir": str(reference_dir),
    "bismark": bismark,
    "samtools": samtools,
    "threads": THREADS,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "bismark_bam_manifest": str(OUTDIR / "bismark_bam_manifest.tsv"),
        "alignment_summary": str(OUTDIR / "alignment_summary.tsv"),
        "alignment_issues": str(OUTDIR / "alignment_issues.csv"),
        "bam_dir": str(BAM_DIR),
        "sorted_bam_dir": str(SORTED_BAM_DIR),
        "bismark_outputs_dir": str(BISMARK_OUTPUT_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "alignment_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

alignment_table_rows = []
for row in alignment_rows:
    report_link = ""
    if row["bismark_report"]:
        report_link = f'<a href="{html.escape(safe_relative(row["bismark_report"], OUTDIR))}">report</a>'

    alignment_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(row['sequence_pairs_analysed'])}</td>"
        f"<td>{html.escape(row['unique_best_alignments'])}</td>"
        f"<td>{html.escape(row['mapping_efficiency'])}</td>"
        f"<td>{html.escape(row['ambiguous_alignments'])}</td>"
        f"<td>{html.escape(row['unmapped_pairs'])}</td>"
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
    issue_table_rows.append("<tr><td colspan=\"3\">No alignment issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq bisulfite alignment</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq bisulfite alignment</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(trimmed_rows)}</code></li>
    <li>Aligned samples: <code>{len(alignment_rows)}</code></li>
    <li>Reference directory: <code>{html.escape(str(reference_dir))}</code></li>
    <li>Threads: <code>{THREADS}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Alignment summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Pairs analysed</th>
        <th>Unique best alignments</th>
        <th>Mapping efficiency</th>
        <th>Ambiguous</th>
        <th>Unmapped</th>
        <th>Bismark report</th>
      </tr>
    </thead>
    <tbody>
      {''.join(alignment_table_rows)}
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
    <li><a href="bismark_bam_manifest.tsv">bismark_bam_manifest.tsv</a></li>
    <li><a href="alignment_summary.tsv">alignment_summary.tsv</a></li>
    <li><a href="alignment_issues.csv">alignment_issues.csv</a></li>
    <li><a href="alignment_manifest.json">alignment_manifest.json</a></li>
    <li><a href="bam/">bam/</a></li>
    <li><a href="sorted_bam/">sorted_bam/</a></li>
    <li><a href="bismark_outputs/">bismark_outputs/</a></li>
    <li><a href="logs/">logs/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq bisulfite alignment complete.")
print(f"Status: {status}")
print(f"Samples: {len(trimmed_rows)}")
print(f"Aligned samples: {len(alignment_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"BS-seq alignment failed. See {OUTDIR / 'alignment_issues.csv'}")