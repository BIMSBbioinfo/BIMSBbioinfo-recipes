#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("inspect_fastq_files")
OUTDIR.mkdir(parents=True, exist_ok=True)

PER_FASTQ_QC = OUTDIR / "per_fastq_qc.tsv"
PER_SAMPLE_QC = OUTDIR / "per_sample_fastq_qc.tsv"
LENGTH_DISTRIBUTION = OUTDIR / "read_length_distribution.tsv"
BASE_QUALITY_SUMMARY = OUTDIR / "base_quality_summary.tsv"
ADAPTER_SUMMARY = OUTDIR / "adapter_summary.tsv"
ISSUES_PATH = OUTDIR / "fastq_qc_issues.csv"
SUMMARY_JSON = OUTDIR / "fastq_qc_summary.json"
REPORT_HTML = OUTDIR / "report.html"

VALID_BASES = set("ACGTNacgtnRYKMSWBDHVrykmswbdhv")

ADAPTER_PATTERNS = {
    "illumina_universal": "AGATCGGAAGAGC",
    "nextera_transposase": "CTGTCTCTTATA",
    "poly_g_12": "GGGGGGGGGGGG",
    "poly_a_12": "AAAAAAAAAAAA",
}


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
    candidates = [
        Path("validate_sarscov2_inputs/resolved_inputs.json"),
        Path("input.json"),
    ]

    for path in candidates:
        if path.exists():
            with path.open("r", encoding="utf-8") as fh:
                data = json.load(fh)

            if isinstance(data, dict):
                for wrapper in ("inputs", "resolved_inputs", "input"):
                    if isinstance(data.get(wrapper), dict):
                        return data[wrapper]
                return data

    raise SystemExit(
        "No input configuration found. Expected input.json or "
        "validate_sarscov2_inputs/resolved_inputs.json"
    )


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
        candidate = Path(base_dir) / path
        return candidate

    return path


def read_sample_sheet(sample_sheet, reads_dir):
    delimiter = detect_delimiter(sample_sheet)

    with sample_sheet.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        fieldnames = reader.fieldnames or []

        sample_col = pick_column(
            fieldnames,
            ["sample", "sample_id", "name", "id"],
        )

        r1_col = pick_column(
            fieldnames,
            [
                "reads",
                "r1",
                "read1",
                "fastq_1",
                "fastq1",
                "read_1",
                "fastq_r1",
                "fq1",
            ],
        )

        r2_col = pick_column(
            fieldnames,
            [
                "reads2",
                "r2",
                "read2",
                "fastq_2",
                "fastq2",
                "read_2",
                "fastq_r2",
                "fq2",
            ],
        )

        if sample_col is None:
            raise SystemExit(
                "Sample sheet must contain a sample column. Accepted names: "
                "sample, sample_id, name, id."
            )

        if r1_col is None or r2_col is None:
            raise SystemExit(
                "Sample sheet must contain paired FASTQ columns. Accepted R1 names: "
                "reads, r1, read1, fastq_1, fastq1, read_1, fastq_r1, fq1. "
                "Accepted R2 names: reads2, r2, read2, fastq_2, fastq2, read_2, fastq_r2, fq2."
            )

        rows = []
        for row_number, row in enumerate(reader, start=2):
            sample = (row.get(sample_col) or "").strip()
            r1_value = (row.get(r1_col) or "").strip()
            r2_value = (row.get(r2_col) or "").strip()

            if not sample:
                raise SystemExit(f"Sample sheet row {row_number} has empty sample name.")

            if not r1_value or not r2_value:
                raise SystemExit(f"Sample {sample} is missing R1 or R2 FASTQ path.")

            rows.append({
                "sample": sample,
                "r1": resolve_path(r1_value, reads_dir),
                "r2": resolve_path(r2_value, reads_dir),
            })

    if not rows:
        raise SystemExit("Sample sheet contains no samples.")

    return rows


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def median_or_empty(values):
    if not values:
        return ""
    return round(statistics.median(values), 3)


def mean_or_empty(total, count):
    if count == 0:
        return ""
    return round(total / count, 3)


def inspect_fastq(path, sample, mate):
    issues = []
    length_counts = Counter()
    adapter_counts = Counter()
    quality_sums = defaultdict(int)
    quality_counts = defaultdict(int)

    read_count = 0
    total_bases = 0
    gc_bases = 0
    n_bases = 0
    q20_bases = 0
    q30_bases = 0
    low_quality_reads = 0
    lengths = []
    min_quality = None
    max_quality = None

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": "FASTQ file does not exist",
        })
        return None, [], [], [], issues

    try:
        with open_text(path) as fh:
            while True:
                header = fh.readline()
                if not header:
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                if not seq or not plus or not qual:
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "file": str(path),
                        "issue": f"Incomplete FASTQ record after read {read_count + 1}",
                    })
                    break

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                read_count += 1

                if not header.startswith("@"):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "file": str(path),
                        "issue": f"Read {read_count} header does not start with @",
                    })

                if not plus.startswith("+"):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "file": str(path),
                        "issue": f"Read {read_count} separator does not start with +",
                    })

                if len(seq) != len(qual):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "file": str(path),
                        "issue": f"Read {read_count} sequence and quality lengths differ",
                    })
                    continue

                invalid_bases = sorted(set(seq) - VALID_BASES)
                if invalid_bases:
                    issues.append({
                        "severity": "WARNING",
                        "sample": sample,
                        "file": str(path),
                        "issue": f"Read {read_count} contains unexpected bases: {''.join(invalid_bases)}",
                    })

                seq_upper = seq.upper()
                read_len = len(seq_upper)

                lengths.append(read_len)
                length_counts[read_len] += 1
                total_bases += read_len
                gc_bases += seq_upper.count("G") + seq_upper.count("C")
                n_bases += seq_upper.count("N")

                for adapter_name, pattern in ADAPTER_PATTERNS.items():
                    if pattern in seq_upper:
                        adapter_counts[adapter_name] += 1

                read_q_sum = 0
                read_q_count = 0

                for position, char in enumerate(qual, start=1):
                    q = ord(char) - 33

                    read_q_sum += q
                    read_q_count += 1

                    quality_sums[position] += q
                    quality_counts[position] += 1

                    if min_quality is None or q < min_quality:
                        min_quality = q

                    if max_quality is None or q > max_quality:
                        max_quality = q

                    if q >= 20:
                        q20_bases += 1

                    if q >= 30:
                        q30_bases += 1

                if read_q_count and (read_q_sum / read_q_count) < 20:
                    low_quality_reads += 1

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": f"FASTQ inspection failed: {exc}",
        })

    mean_length = mean_or_empty(total_bases, read_count)
    median_length = median_or_empty(lengths)

    qc_row = {
        "sample": sample,
        "mate": mate,
        "fastq": str(path),
        "reads": read_count,
        "bases": total_bases,
        "mean_read_length": mean_length,
        "median_read_length": median_length,
        "min_read_length": min(lengths) if lengths else "",
        "max_read_length": max(lengths) if lengths else "",
        "gc_fraction": round(gc_bases / total_bases, 5) if total_bases else "",
        "n_fraction": round(n_bases / total_bases, 5) if total_bases else "",
        "q20_fraction": round(q20_bases / total_bases, 5) if total_bases else "",
        "q30_fraction": round(q30_bases / total_bases, 5) if total_bases else "",
        "low_quality_read_fraction": round(low_quality_reads / read_count, 5) if read_count else "",
        "min_phred": min_quality if min_quality is not None else "",
        "max_phred": max_quality if max_quality is not None else "",
    }

    if read_count == 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": "FASTQ file contains zero reads",
        })

    if total_bases and n_bases / total_bases > 0.05:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(path),
            "issue": "More than 5% of bases are N",
        })

    if total_bases and q30_bases / total_bases < 0.70:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": str(path),
            "issue": "Less than 70% of bases have Phred quality >= 30",
        })

    length_rows = [
        {
            "sample": sample,
            "mate": mate,
            "read_length": length,
            "read_count": count,
        }
        for length, count in sorted(length_counts.items())
    ]

    quality_rows = [
        {
            "sample": sample,
            "mate": mate,
            "position": position,
            "mean_phred": round(quality_sums[position] / quality_counts[position], 3),
            "base_count": quality_counts[position],
        }
        for position in sorted(quality_sums)
    ]

    adapter_rows = []
    for adapter_name in ADAPTER_PATTERNS:
        count = adapter_counts[adapter_name]
        adapter_rows.append({
            "sample": sample,
            "mate": mate,
            "adapter_signal": adapter_name,
            "read_count": count,
            "read_fraction": round(count / read_count, 5) if read_count else "",
        })

        if read_count and count / read_count > 0.05:
            issues.append({
                "severity": "WARNING",
                "sample": sample,
                "file": str(path),
                "issue": f"More than 5% of reads contain {adapter_name} signal",
            })

    return qc_row, length_rows, quality_rows, adapter_rows, issues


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


inputs = load_inputs()

sample_sheet = resolve_path(
    input_value(inputs, ["SAMPLE_SHEET", "sample_sheet"], "input/sample_sheet.csv")
)

reads_dir = resolve_path(
    input_value(inputs, ["READS_DIR", "reads_dir"], "input/reads")
)

if not sample_sheet.exists():
    raise SystemExit(f"Sample sheet does not exist: {sample_sheet}")

if not reads_dir.exists():
    raise SystemExit(f"Reads directory does not exist: {reads_dir}")

samples = read_sample_sheet(sample_sheet, reads_dir)

fastq_rows = []
sample_rows = []
length_rows = []
quality_rows = []
adapter_rows = []
issues = []

for sample_info in samples:
    sample = sample_info["sample"]

    r1_qc, r1_lengths, r1_qualities, r1_adapters, r1_issues = inspect_fastq(
        sample_info["r1"],
        sample,
        "R1",
    )

    r2_qc, r2_lengths, r2_qualities, r2_adapters, r2_issues = inspect_fastq(
        sample_info["r2"],
        sample,
        "R2",
    )

    issues.extend(r1_issues)
    issues.extend(r2_issues)

    if r1_qc:
        fastq_rows.append(r1_qc)
        length_rows.extend(r1_lengths)
        quality_rows.extend(r1_qualities)
        adapter_rows.extend(r1_adapters)

    if r2_qc:
        fastq_rows.append(r2_qc)
        length_rows.extend(r2_lengths)
        quality_rows.extend(r2_qualities)
        adapter_rows.extend(r2_adapters)

    r1_reads = int(r1_qc["reads"]) if r1_qc else 0
    r2_reads = int(r2_qc["reads"]) if r2_qc else 0

    if r1_reads != r2_reads:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": "",
            "issue": f"R1/R2 read counts differ: R1={r1_reads}, R2={r2_reads}",
        })

    sample_rows.append({
        "sample": sample,
        "r1_fastq": str(sample_info["r1"]),
        "r2_fastq": str(sample_info["r2"]),
        "r1_reads": r1_reads,
        "r2_reads": r2_reads,
        "read_pairs": min(r1_reads, r2_reads),
        "paired_read_count_match": "yes" if r1_reads == r2_reads else "no",
        "r1_mean_length": r1_qc["mean_read_length"] if r1_qc else "",
        "r2_mean_length": r2_qc["mean_read_length"] if r2_qc else "",
        "r1_q30_fraction": r1_qc["q30_fraction"] if r1_qc else "",
        "r2_q30_fraction": r2_qc["q30_fraction"] if r2_qc else "",
        "r1_n_fraction": r1_qc["n_fraction"] if r1_qc else "",
        "r2_n_fraction": r2_qc["n_fraction"] if r2_qc else "",
    })

write_tsv(
    PER_FASTQ_QC,
    fastq_rows,
    [
        "sample",
        "mate",
        "fastq",
        "reads",
        "bases",
        "mean_read_length",
        "median_read_length",
        "min_read_length",
        "max_read_length",
        "gc_fraction",
        "n_fraction",
        "q20_fraction",
        "q30_fraction",
        "low_quality_read_fraction",
        "min_phred",
        "max_phred",
    ],
)

write_tsv(
    PER_SAMPLE_QC,
    sample_rows,
    [
        "sample",
        "r1_fastq",
        "r2_fastq",
        "r1_reads",
        "r2_reads",
        "read_pairs",
        "paired_read_count_match",
        "r1_mean_length",
        "r2_mean_length",
        "r1_q30_fraction",
        "r2_q30_fraction",
        "r1_n_fraction",
        "r2_n_fraction",
    ],
)

write_tsv(
    LENGTH_DISTRIBUTION,
    length_rows,
    ["sample", "mate", "read_length", "read_count"],
)

write_tsv(
    BASE_QUALITY_SUMMARY,
    quality_rows,
    ["sample", "mate", "position", "mean_phred", "base_count"],
)

write_tsv(
    ADAPTER_SUMMARY,
    adapter_rows,
    ["sample", "mate", "adapter_signal", "read_count", "read_fraction"],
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

summary = {
    "status": status,
    "sample_count": len(samples),
    "fastq_file_count": len(fastq_rows),
    "total_read_pairs": sum(int(row["read_pairs"]) for row in sample_rows),
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "per_fastq_qc": str(PER_FASTQ_QC),
        "per_sample_fastq_qc": str(PER_SAMPLE_QC),
        "read_length_distribution": str(LENGTH_DISTRIBUTION),
        "base_quality_summary": str(BASE_QUALITY_SUMMARY),
        "adapter_summary": str(ADAPTER_SUMMARY),
        "issues": str(ISSUES_PATH),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_items = []
for row in sample_rows:
    sample_items.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{row['read_pairs']}</td>"
        f"<td>{html.escape(row['paired_read_count_match'])}</td>"
        f"<td>{row['r1_q30_fraction']}</td>"
        f"<td>{row['r2_q30_fraction']}</td>"
        "</tr>"
    )

issue_items = []
for issue in issues[:200]:
    issue_items.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['sample'])}</td>"
        f"<td>{html.escape(issue['file'])}</td>"
        f"<td>{html.escape(issue['issue'])}</td>"
        "</tr>"
    )

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 FASTQ inspection</title>
</head>
<body>
  <h1>SARS-CoV-2 FASTQ inspection</h1>
  <p>Status: <strong>{status}</strong></p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>FASTQ files: <code>{len(fastq_rows)}</code></li>
    <li>Total read pairs: <code>{summary["total_read_pairs"]}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Sample Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Sample</th>
      <th>Read pairs</th>
      <th>R1/R2 match</th>
      <th>R1 Q30 fraction</th>
      <th>R2 Q30 fraction</th>
    </tr>
    {''.join(sample_items)}
  </table>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="per_fastq_qc.tsv">per_fastq_qc.tsv</a></li>
    <li><a href="per_sample_fastq_qc.tsv">per_sample_fastq_qc.tsv</a></li>
    <li><a href="read_length_distribution.tsv">read_length_distribution.tsv</a></li>
    <li><a href="base_quality_summary.tsv">base_quality_summary.tsv</a></li>
    <li><a href="adapter_summary.tsv">adapter_summary.tsv</a></li>
    <li><a href="fastq_qc_issues.csv">fastq_qc_issues.csv</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Severity</th>
      <th>Sample</th>
      <th>File</th>
      <th>Issue</th>
    </tr>
    {''.join(issue_items)}
  </table>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 FASTQ inspection complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"FASTQ files: {len(fastq_rows)}")
print(f"Total read pairs: {summary['total_read_pairs']}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"FASTQ inspection failed. See {ISSUES_PATH}")