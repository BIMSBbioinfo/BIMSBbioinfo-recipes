#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import re
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("extract_methylation_calls")
EXTRACT_OUTPUT_DIR = OUTDIR / "bismark_methylation_outputs"
LOGS_DIR = OUTDIR / "logs"

DEDUP_MANIFEST = Path("deduplicate_alignments/deduplicated_bam_manifest.tsv")
INDEX_MANIFEST = Path("build_bisulfite_genome_index/bisulfite_genome_index_manifest.json")
ALIGNMENT_QC_MANIFEST = Path("alignment_qc/alignment_qc_manifest.json")

THREADS = 2

OUTDIR.mkdir(parents=True, exist_ok=True)
EXTRACT_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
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


def collect_files(directory, patterns):
    files = []
    seen = set()

    for pattern in patterns:
        for path in directory.glob(pattern):
            if path.is_file() and path not in seen:
                files.append(path)
                seen.add(path)

    return sorted(files, key=lambda path: str(path))


def first_path(files):
    return str(files[0]) if files else ""


def join_paths(files):
    return ";".join(str(path) for path in files)


def parse_integer(value):
    if value is None:
        return ""
    value = str(value).strip().replace(",", "")
    if value == "":
        return ""
    try:
        return int(value)
    except ValueError:
        return ""


def parse_splitting_report(report_path):
    metrics = {
        "total_cytosines_analysed": "",
        "methylated_cpg": "",
        "methylated_chg": "",
        "methylated_chh": "",
        "unmethylated_cpg": "",
        "unmethylated_chg": "",
        "unmethylated_chh": "",
        "percent_methylated_cpg": "",
        "percent_methylated_chg": "",
        "percent_methylated_chh": "",
    }

    if report_path is None or not report_path.exists():
        return metrics

    opener = gzip.open if str(report_path).endswith(".gz") else open
    with opener(report_path, "rt", encoding="utf-8", errors="replace") as fh:
        text = fh.read()

    patterns = {
        "total_cytosines_analysed": r"Total number of C'?s analy[sz]ed:\s*([0-9,]+)",
        "methylated_cpg": r"Total methylated C'?s in CpG context:\s*([0-9,]+)",
        "methylated_chg": r"Total methylated C'?s in CHG context:\s*([0-9,]+)",
        "methylated_chh": r"Total methylated C'?s in CHH context:\s*([0-9,]+)",
        "unmethylated_cpg": r"Total unmethylated C'?s in CpG context:\s*([0-9,]+)",
        "unmethylated_chg": r"Total unmethylated C'?s in CHG context:\s*([0-9,]+)",
        "unmethylated_chh": r"Total unmethylated C'?s in CHH context:\s*([0-9,]+)",
        "percent_methylated_cpg": r"C methylated in CpG context:\s*([0-9.]+%)",
        "percent_methylated_chg": r"C methylated in CHG context:\s*([0-9.]+%)",
        "percent_methylated_chh": r"C methylated in CHH context:\s*([0-9.]+%)",
    }

    for key, pattern in patterns.items():
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            value = match.group(1)
            if key.startswith("percent"):
                metrics[key] = value
            else:
                metrics[key] = parse_integer(value)

    return metrics


if not DEDUP_MANIFEST.exists():
    raise SystemExit(f"Deduplicated BAM manifest does not exist: {DEDUP_MANIFEST}")

if not INDEX_MANIFEST.exists():
    raise SystemExit(f"Bisulfite genome index manifest does not exist: {INDEX_MANIFEST}")

bismark_methylation_extractor = require_executable("bismark_methylation_extractor")

index_manifest = read_json(INDEX_MANIFEST)
reference_dir = Path(
    index_manifest.get(
        "bismark_reference_dir",
        index_manifest.get("reference_dir", "build_bisulfite_genome_index/bismark_reference"),
    )
)

if not reference_dir.exists():
    raise SystemExit(f"Bismark reference directory does not exist: {reference_dir}")

alignment_qc_status = ""
if ALIGNMENT_QC_MANIFEST.exists():
    alignment_qc_status = read_json(ALIGNMENT_QC_MANIFEST).get("status", "")

dedup_rows, dedup_fields = read_tsv(DEDUP_MANIFEST)

required_cols = {"sample", "deduplicated_bam"}
missing_cols = required_cols - set(dedup_fields)
if missing_cols:
    raise SystemExit(
        "deduplicated_bam_manifest.tsv missing columns: " + ", ".join(sorted(missing_cols))
    )

methylation_rows = []
issue_rows = []

for row in dedup_rows:
    sample = row["sample"].strip()
    condition = row.get("condition", "").strip()
    library_type = row.get("library_type", "").strip()
    deduplicated_bam = Path(row["deduplicated_bam"].strip())

    if not deduplicated_bam.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Deduplicated BAM does not exist: {deduplicated_bam}",
        })
        continue

    sample_outdir = EXTRACT_OUTPUT_DIR / sample
    sample_outdir.mkdir(parents=True, exist_ok=True)

    cmd = [
        bismark_methylation_extractor,
        "--paired-end",
        "--bedGraph",
        "--counts",
        "--CX",
        "--cytosine_report",
        "--genome_folder", str(reference_dir),
        "--parallel", str(THREADS),
        "--gzip",
        "--output_dir", str(sample_outdir),
        str(deduplicated_bam),
    ]

    extract_log = LOGS_DIR / f"{sample}.bismark_methylation_extractor.log"
    result = run_command(cmd, extract_log)

    if result.returncode != 0:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"bismark_methylation_extractor failed; see {extract_log}",
        })
        continue

    coverage_files = collect_files(
        sample_outdir,
        [
            "*.bismark.cov",
            "*.bismark.cov.gz",
            "*.cov",
            "*.cov.gz",
        ],
    )

    bedgraph_files = collect_files(
        sample_outdir,
        [
            "*.bedGraph",
            "*.bedGraph.gz",
            "*.bedgraph",
            "*.bedgraph.gz",
        ],
    )

    cytosine_report_files = collect_files(
        sample_outdir,
        [
            "*CX_report.txt",
            "*CX_report.txt.gz",
            "*CpG_report.txt",
            "*CpG_report.txt.gz",
            "*cytosine_report*.txt",
            "*cytosine_report*.txt.gz",
        ],
    )

    context_files = collect_files(
        sample_outdir,
        [
            "CpG_*",
            "CHG_*",
            "CHH_*",
            "*CpG_context*",
            "*CHG_context*",
            "*CHH_context*",
        ],
    )

    mbias_files = collect_files(
        sample_outdir,
        [
            "*M-bias.txt",
            "*M-bias.txt.gz",
            "*M_bias.txt",
            "*M_bias.txt.gz",
        ],
    )

    splitting_reports = collect_files(
        sample_outdir,
        [
            "*splitting_report.txt",
            "*splitting_report.txt.gz",
        ],
    )

    if not coverage_files:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": "No Bismark coverage file was detected after methylation extraction",
        })

    if not cytosine_report_files:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": "No cytosine report file was detected after methylation extraction",
        })

    if not splitting_reports:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": "No methylation splitting report was detected",
        })

    splitting_report = splitting_reports[0] if splitting_reports else None
    metrics = parse_splitting_report(splitting_report)

    methylation_rows.append({
        "sample": sample,
        "condition": condition,
        "library_type": library_type,
        "deduplicated_bam": str(deduplicated_bam),
        "sample_output_dir": str(sample_outdir),
        "coverage_file": first_path(coverage_files),
        "cytosine_report_file": first_path(cytosine_report_files),
        "bedgraph_file": first_path(bedgraph_files),
        "m_bias_file": first_path(mbias_files),
        "splitting_report": str(splitting_report) if splitting_report else "",
        "all_coverage_files": join_paths(coverage_files),
        "all_cytosine_report_files": join_paths(cytosine_report_files),
        "all_bedgraph_files": join_paths(bedgraph_files),
        "all_context_files": join_paths(context_files),
        "all_m_bias_files": join_paths(mbias_files),
        "extraction_log": str(extract_log),
        "total_cytosines_analysed": metrics["total_cytosines_analysed"],
        "methylated_cpg": metrics["methylated_cpg"],
        "methylated_chg": metrics["methylated_chg"],
        "methylated_chh": metrics["methylated_chh"],
        "unmethylated_cpg": metrics["unmethylated_cpg"],
        "unmethylated_chg": metrics["unmethylated_chg"],
        "unmethylated_chh": metrics["unmethylated_chh"],
        "percent_methylated_cpg": metrics["percent_methylated_cpg"],
        "percent_methylated_chg": metrics["percent_methylated_chg"],
        "percent_methylated_chh": metrics["percent_methylated_chh"],
    })

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "methylation_calls_manifest.tsv",
    methylation_rows,
    [
        "sample",
        "condition",
        "library_type",
        "deduplicated_bam",
        "sample_output_dir",
        "coverage_file",
        "cytosine_report_file",
        "bedgraph_file",
        "m_bias_file",
        "splitting_report",
        "all_coverage_files",
        "all_cytosine_report_files",
        "all_bedgraph_files",
        "all_context_files",
        "all_m_bias_files",
        "extraction_log",
        "total_cytosines_analysed",
        "methylated_cpg",
        "methylated_chg",
        "methylated_chh",
        "unmethylated_cpg",
        "unmethylated_chg",
        "unmethylated_chh",
        "percent_methylated_cpg",
        "percent_methylated_chg",
        "percent_methylated_chh",
    ],
)

write_tsv(
    OUTDIR / "methylation_extraction_summary.tsv",
    methylation_rows,
    [
        "sample",
        "condition",
        "total_cytosines_analysed",
        "methylated_cpg",
        "methylated_chg",
        "methylated_chh",
        "unmethylated_cpg",
        "unmethylated_chg",
        "unmethylated_chh",
        "percent_methylated_cpg",
        "percent_methylated_chg",
        "percent_methylated_chh",
    ],
)

write_csv(
    OUTDIR / "methylation_extraction_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

summary = {
    "status": status,
    "sample_count": len(dedup_rows),
    "extracted_sample_count": len(methylation_rows),
    "reference_dir": str(reference_dir),
    "alignment_qc_status": alignment_qc_status,
    "bismark_methylation_extractor": bismark_methylation_extractor,
    "threads": THREADS,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "methylation_calls_manifest": str(OUTDIR / "methylation_calls_manifest.tsv"),
        "methylation_extraction_summary": str(OUTDIR / "methylation_extraction_summary.tsv"),
        "methylation_extraction_issues": str(OUTDIR / "methylation_extraction_issues.csv"),
        "bismark_methylation_outputs_dir": str(EXTRACT_OUTPUT_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "methylation_extraction_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in methylation_rows:
    coverage_link = ""
    if row["coverage_file"]:
        coverage_link = f'<a href="{html.escape(safe_relative(row["coverage_file"], OUTDIR))}">coverage</a>'

    cytosine_link = ""
    if row["cytosine_report_file"]:
        cytosine_link = f'<a href="{html.escape(safe_relative(row["cytosine_report_file"], OUTDIR))}">cytosine report</a>'

    splitting_link = ""
    if row["splitting_report"]:
        splitting_link = f'<a href="{html.escape(safe_relative(row["splitting_report"], OUTDIR))}">splitting report</a>'

    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(str(row['total_cytosines_analysed']))}</td>"
        f"<td>{html.escape(str(row['percent_methylated_cpg']))}</td>"
        f"<td>{html.escape(str(row['percent_methylated_chg']))}</td>"
        f"<td>{html.escape(str(row['percent_methylated_chh']))}</td>"
        f"<td>{coverage_link}</td>"
        f"<td>{cytosine_link}</td>"
        f"<td>{splitting_link}</td>"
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
    issue_table_rows.append("<tr><td colspan=\"3\">No methylation extraction issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq methylation extraction</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq methylation extraction</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(dedup_rows)}</code></li>
    <li>Extracted samples: <code>{len(methylation_rows)}</code></li>
    <li>Reference directory: <code>{html.escape(str(reference_dir))}</code></li>
    <li>Threads: <code>{THREADS}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Sample methylation summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Cytosines analysed</th>
        <th>CpG methylation</th>
        <th>CHG methylation</th>
        <th>CHH methylation</th>
        <th>Coverage</th>
        <th>Cytosine report</th>
        <th>Splitting report</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_table_rows)}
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
    <li><a href="methylation_calls_manifest.tsv">methylation_calls_manifest.tsv</a></li>
    <li><a href="methylation_extraction_summary.tsv">methylation_extraction_summary.tsv</a></li>
    <li><a href="methylation_extraction_issues.csv">methylation_extraction_issues.csv</a></li>
    <li><a href="methylation_extraction_manifest.json">methylation_extraction_manifest.json</a></li>
    <li><a href="bismark_methylation_outputs/">bismark_methylation_outputs/</a></li>
    <li><a href="logs/">logs/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq methylation extraction complete.")
print(f"Status: {status}")
print(f"Samples: {len(dedup_rows)}")
print(f"Extracted samples: {len(methylation_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"BS-seq methylation extraction failed. See {OUTDIR / 'methylation_extraction_issues.csv'}"
    )