#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("trim_reads")
TRIMMED_DIR = OUTDIR / "trimmed_reads"
FASTP_JSON_DIR = OUTDIR / "fastp_json"
FASTP_HTML_DIR = OUTDIR / "fastp_html"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, TRIMMED_DIR, FASTP_JSON_DIR, FASTP_HTML_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH = OUTDIR / "trimmed_read_manifest.tsv"
SUMMARY_PATH = OUTDIR / "trimming_summary.tsv"
ISSUES_PATH = OUTDIR / "trimming_issues.csv"
RUN_SUMMARY_JSON = OUTDIR / "trim_reads_summary.json"
REPORT_HTML = OUTDIR / "report.html"


def input_value(inputs, keys, default=None):
    for key in keys:
        if key in inputs:
            value = inputs[key]
            if isinstance(value, dict):
                for nested in ("value", "path", "input", "default"):
                    if nested in value:
                        return value[nested]
                return default
            return value
    return default


def load_inputs():
    for path in [Path("validate_sarscov2_inputs/resolved_inputs.json"), Path("input.json")]:
        if path.exists():
            with path.open("r", encoding="utf-8") as fh:
                data = json.load(fh)

            if isinstance(data, dict):
                for wrapper in ("inputs", "resolved_inputs", "input"):
                    if isinstance(data.get(wrapper), dict):
                        return data[wrapper]
                return data

    return {}


def detect_delimiter(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        sample = fh.read(4096)

    if "\t" in sample and sample.count("\t") >= sample.count(","):
        return "\t"
    return ","


def pick_column(fieldnames, candidates):
    lower_map = {field.lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def resolve_path(value, base_dir=None):
    path = Path(str(value))

    if path.is_absolute():
        return path

    if path.exists():
        return path

    if base_dir is not None:
        return Path(base_dir) / path

    return path


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader if any((value or "").strip() for value in row.values())]


def read_samples_from_inspection():
    path = Path("inspect_fastq_files/per_sample_fastq_qc.tsv")
    if not path.exists():
        return []

    rows = read_tsv(path)
    samples = []

    for row in rows:
        sample = (row.get("sample") or "").strip()
        r1 = (row.get("r1_fastq") or "").strip()
        r2 = (row.get("r2_fastq") or "").strip()

        if sample and r1 and r2:
            samples.append({
                "sample": sample,
                "r1": Path(r1),
                "r2": Path(r2),
            })

    return samples


def read_samples_from_sample_sheet(inputs):
    sample_sheet = resolve_path(
        input_value(inputs, ["SAMPLE_SHEET", "sample_sheet"], "input/sample_sheet.csv")
    )

    reads_dir = resolve_path(
        input_value(inputs, ["READS_DIR", "reads_dir"], "input/reads")
    )

    if not sample_sheet.exists():
        raise SystemExit(f"Sample sheet does not exist: {sample_sheet}")

    delimiter = detect_delimiter(sample_sheet)

    with sample_sheet.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        fieldnames = reader.fieldnames or []

        sample_col = pick_column(fieldnames, ["sample", "sample_id", "name", "id"])
        r1_col = pick_column(
            fieldnames,
            ["reads", "r1", "read1", "fastq_1", "fastq1", "read_1", "fastq_r1", "fq1"],
        )
        r2_col = pick_column(
            fieldnames,
            ["reads2", "r2", "read2", "fastq_2", "fastq2", "read_2", "fastq_r2", "fq2"],
        )

        if sample_col is None:
            raise SystemExit("Sample sheet must contain a sample/name column.")

        if r1_col is None or r2_col is None:
            raise SystemExit("Sample sheet must contain paired FASTQ columns such as reads/reads2 or r1/r2.")

        samples = []
        for row_number, row in enumerate(reader, start=2):
            sample = (row.get(sample_col) or "").strip()
            r1 = (row.get(r1_col) or "").strip()
            r2 = (row.get(r2_col) or "").strip()

            if not sample:
                raise SystemExit(f"Sample sheet row {row_number} has empty sample name.")

            if not r1 or not r2:
                raise SystemExit(f"Sample {sample} is missing R1 or R2 FASTQ path.")

            samples.append({
                "sample": sample,
                "r1": resolve_path(r1, reads_dir),
                "r2": resolve_path(r2, reads_dir),
            })

    return samples


def fastq_read_count(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    count = 0

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for count, _ in enumerate(fh, start=1):
            pass

    return count // 4


def parse_fastp_json(path):
    if not path.exists():
        return {}

    with path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)

    before = data.get("summary", {}).get("before_filtering", {})
    after = data.get("summary", {}).get("after_filtering", {})

    filtering = data.get("filtering_result", {})

    return {
        "input_reads": before.get("total_reads", ""),
        "input_bases": before.get("total_bases", ""),
        "input_q20_rate": before.get("q20_rate", ""),
        "input_q30_rate": before.get("q30_rate", ""),
        "input_gc_content": before.get("gc_content", ""),
        "output_reads": after.get("total_reads", ""),
        "output_bases": after.get("total_bases", ""),
        "output_q20_rate": after.get("q20_rate", ""),
        "output_q30_rate": after.get("q30_rate", ""),
        "output_gc_content": after.get("gc_content", ""),
        "passed_filter_reads": filtering.get("passed_filter_reads", ""),
        "low_quality_reads": filtering.get("low_quality_reads", ""),
        "too_many_n_reads": filtering.get("too_many_N_reads", ""),
        "too_short_reads": filtering.get("too_short_reads", ""),
    }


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


inputs = load_inputs()
fastp_path = shutil.which("fastp")

if fastp_path is None:
    raise SystemExit(
        "Required executable not found: fastp. Install fastp in the ROLV Python environment "
        "used by this recipe, then rerun this node."
    )

samples = read_samples_from_inspection()

if not samples:
    samples = read_samples_from_sample_sheet(inputs)

if not samples:
    raise SystemExit("No samples found for trimming.")

issues = []
manifest_rows = []
summary_rows = []

for item in samples:
    sample = item["sample"]
    r1 = Path(item["r1"])
    r2 = Path(item["r2"])

    if not r1.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r1),
            "issue": "R1 FASTQ does not exist",
        })
        continue

    if not r2.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r2),
            "issue": "R2 FASTQ does not exist",
        })
        continue

    out_r1 = TRIMMED_DIR / f"{sample}_R1.trimmed.fastq.gz"
    out_r2 = TRIMMED_DIR / f"{sample}_R2.trimmed.fastq.gz"
    unpaired_r1 = TRIMMED_DIR / f"{sample}_R1.unpaired.fastq.gz"
    unpaired_r2 = TRIMMED_DIR / f"{sample}_R2.unpaired.fastq.gz"
    json_report = FASTP_JSON_DIR / f"{sample}.fastp.json"
    html_report = FASTP_HTML_DIR / f"{sample}.fastp.html"
    log_path = LOGS_DIR / f"{sample}.fastp.log"

    cmd = [
        fastp_path,
        "-i", str(r1),
        "-I", str(r2),
        "-o", str(out_r1),
        "-O", str(out_r2),
        "--unpaired1", str(unpaired_r1),
        "--unpaired2", str(unpaired_r2),
        "--detect_adapter_for_pe",
        "--cut_front",
        "--cut_tail",
        "--cut_window_size", "4",
        "--cut_mean_quality", "20",
        "--length_required", "50",
        "--qualified_quality_phred", "20",
        "--unqualified_percent_limit", "40",
        "--n_base_limit", "5",
        "--thread", "2",
        "--json", str(json_report),
        "--html", str(html_report),
        "--report_title", f"{sample} fastp report",
    ]

    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(r1),
            "issue": f"fastp failed. See {log_path}",
        })
        continue

    if not out_r1.exists() or not out_r2.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": "",
            "issue": "fastp completed but trimmed paired FASTQ files were not created",
        })
        continue

    parsed = parse_fastp_json(json_report)

    output_reads = parsed.get("output_reads", "")
    retained_fraction = ""

    try:
        input_reads = float(parsed.get("input_reads", ""))
        output_reads_float = float(parsed.get("output_reads", ""))
        if input_reads > 0:
            retained_fraction = round(output_reads_float / input_reads, 5)
    except (TypeError, ValueError):
        input_reads = ""
        output_reads_float = ""

    if retained_fraction != "" and retained_fraction < 0.5:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": "",
            "issue": "Less than 50% of reads retained after trimming",
        })

    manifest_rows.append({
        "sample": sample,
        "r1_trimmed_fastq": str(out_r1),
        "r2_trimmed_fastq": str(out_r2),
        "r1_unpaired_fastq": str(unpaired_r1) if unpaired_r1.exists() else "",
        "r2_unpaired_fastq": str(unpaired_r2) if unpaired_r2.exists() else "",
        "fastp_json": str(json_report),
        "fastp_html": str(html_report),
        "log": str(log_path),
    })

    summary_row = {
        "sample": sample,
        "input_r1": str(r1),
        "input_r2": str(r2),
        "output_r1": str(out_r1),
        "output_r2": str(out_r2),
        "retained_fraction": retained_fraction,
        "fastp_returncode": result.returncode,
    }
    summary_row.update(parsed)
    summary_rows.append(summary_row)

write_tsv(
    MANIFEST_PATH,
    manifest_rows,
    [
        "sample",
        "r1_trimmed_fastq",
        "r2_trimmed_fastq",
        "r1_unpaired_fastq",
        "r2_unpaired_fastq",
        "fastp_json",
        "fastp_html",
        "log",
    ],
)

write_tsv(
    SUMMARY_PATH,
    summary_rows,
    [
        "sample",
        "input_r1",
        "input_r2",
        "output_r1",
        "output_r2",
        "input_reads",
        "input_bases",
        "input_q20_rate",
        "input_q30_rate",
        "input_gc_content",
        "output_reads",
        "output_bases",
        "output_q20_rate",
        "output_q30_rate",
        "output_gc_content",
        "passed_filter_reads",
        "low_quality_reads",
        "too_many_n_reads",
        "too_short_reads",
        "retained_fraction",
        "fastp_returncode",
    ],
)

write_csv(
    ISSUES_PATH,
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

run_summary = {
    "status": status,
    "sample_count": len(samples),
    "processed_samples": len(manifest_rows),
    "warnings": warning_count,
    "errors": error_count,
    "fastp": fastp_path,
    "outputs": {
        "trimmed_read_manifest": str(MANIFEST_PATH),
        "trimming_summary": str(SUMMARY_PATH),
        "trimming_issues": str(ISSUES_PATH),
        "trimmed_reads_dir": str(TRIMMED_DIR),
        "fastp_json_dir": str(FASTP_JSON_DIR),
        "fastp_html_dir": str(FASTP_HTML_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(REPORT_HTML),
    },
}

with RUN_SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(run_summary, fh, indent=2)

summary_fields = [
    "sample",
    "input_reads",
    "output_reads",
    "retained_fraction",
    "output_q30_rate",
    "too_short_reads",
]

issue_fields = ["severity", "sample", "file", "issue"]

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 read trimming</title>
</head>
<body>
  <h1>SARS-CoV-2 read trimming</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Processed samples: <code>{len(manifest_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>Tool: <code>{html.escape(fastp_path)}</code></li>
  </ul>

  <h2>Trimming Summary</h2>
  {html_table(summary_rows, summary_fields)}

  <h2>Issues</h2>
  {html_table(issues, issue_fields)}

  <h2>Output Files</h2>
  <ul>
    <li><a href="trimmed_read_manifest.tsv">trimmed_read_manifest.tsv</a></li>
    <li><a href="trimming_summary.tsv">trimming_summary.tsv</a></li>
    <li><a href="trimming_issues.csv">trimming_issues.csv</a></li>
    <li><a href="trim_reads_summary.json">trim_reads_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 read trimming complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Processed samples: {len(manifest_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Read trimming failed. See {ISSUES_PATH}")