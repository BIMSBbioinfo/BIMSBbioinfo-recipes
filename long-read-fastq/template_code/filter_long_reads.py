#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from datetime import datetime
from pathlib import Path


OUTDIR = Path("filter_long_reads")
FILTERED_DIR = OUTDIR / "filtered_reads"

OUTDIR.mkdir(parents=True, exist_ok=True)
FILTERED_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_MIN_READ_LENGTH = 100
DEFAULT_MIN_MEAN_QUALITY = 7.0
DEFAULT_MAX_READS = None


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def parse_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(value)
    except Exception:
        return default


def parse_float(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except Exception:
        return default


def safe_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = value.strip("_")
    return value or "sample"


def detect_delimiter(path):
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        header = fh.readline()
    if "\t" in header:
        return "\t"
    return ","


def read_table(path):
    path = Path(path)
    delimiter = detect_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def open_text(path, mode):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t", encoding="utf-8", errors="replace")
    return path.open(mode, encoding="utf-8", errors="replace")


def open_output_fastq(path):
    return gzip.open(path, "wt", encoding="utf-8")


def find_column(fieldnames, candidates):
    lower_map = {field.lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def read_samples():
    candidates = [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/coldata.tsv"),
        Path("validate_longread_fastq_inputs/validated_samples.tsv"),
    ]

    metadata_path = next((path for path in candidates if path.exists()), None)
    if metadata_path is None:
        raise SystemExit(
            "No prepared sample metadata found. Expected prepare_sample_metadata/sample_metadata.tsv"
        )

    fieldnames, rows = read_table(metadata_path)

    sample_col = find_column(fieldnames, ["sample", "sample_id", "name"])
    fastq_col = find_column(
        fieldnames,
        [
            "fastq",
            "fastq_path",
            "read_path",
            "reads",
            "read_file",
            "file",
            "path",
        ],
    )

    if sample_col is None:
        raise SystemExit(f"Sample metadata does not contain a sample column: {metadata_path}")

    if fastq_col is None:
        raise SystemExit(
            "Sample metadata does not contain a FASTQ path column. "
            f"Columns found: {', '.join(fieldnames)}"
        )

    samples = []
    seen = set()

    for row_number, row in enumerate(rows, start=2):
        sample = row.get(sample_col, "").strip()
        fastq = row.get(fastq_col, "").strip()

        if not sample:
            raise SystemExit(f"Missing sample ID at metadata row {row_number}")

        if sample in seen:
            raise SystemExit(f"Duplicate sample ID in metadata: {sample}")

        if not fastq:
            raise SystemExit(f"Missing FASTQ path for sample {sample}")

        fastq_path = Path(fastq)
        if not fastq_path.exists():
            raise SystemExit(f"FASTQ file does not exist for sample {sample}: {fastq_path}")

        samples.append(
            {
                "sample": sample,
                "fastq": str(fastq_path),
                "condition": row.get("condition", row.get("sample_type", "")),
                "replicate": row.get("replicate", ""),
                "platform": row.get("platform", ""),
                "read_type": row.get("read_type", ""),
            }
        )
        seen.add(sample)

    if not samples:
        raise SystemExit("Sample metadata contains no samples.")

    return metadata_path, samples


def mean_quality(quality):
    if not quality:
        return 0.0
    return sum(ord(char) - 33 for char in quality) / len(quality)


def filter_fastq(sample, input_fastq, output_fastq, min_length, min_mean_quality, max_reads):
    input_reads = 0
    passed_reads = 0
    failed_length = 0
    failed_quality = 0
    malformed_records = 0
    input_bases = 0
    output_bases = 0
    input_length_sum = 0
    passed_length_sum = 0
    min_seen_length = None
    max_seen_length = 0

    with open_text(input_fastq, "r") as inp, open_output_fastq(output_fastq) as out:
        while True:
            header = inp.readline()
            if not header:
                break

            sequence = inp.readline()
            plus = inp.readline()
            quality = inp.readline()

            if not sequence or not plus or not quality:
                malformed_records += 1
                break

            input_reads += 1

            header = header.rstrip("\n\r")
            sequence = sequence.rstrip("\n\r")
            plus = plus.rstrip("\n\r")
            quality = quality.rstrip("\n\r")

            if not header.startswith("@") or not plus.startswith("+"):
                malformed_records += 1
                continue

            if len(sequence) != len(quality):
                malformed_records += 1
                continue

            read_length = len(sequence)
            read_quality = mean_quality(quality)

            input_bases += read_length
            input_length_sum += read_length
            min_seen_length = read_length if min_seen_length is None else min(min_seen_length, read_length)
            max_seen_length = max(max_seen_length, read_length)

            if read_length < min_length:
                failed_length += 1
                continue

            if read_quality < min_mean_quality:
                failed_quality += 1
                continue

            out.write(header + "\n")
            out.write(sequence + "\n")
            out.write(plus + "\n")
            out.write(quality + "\n")

            passed_reads += 1
            output_bases += read_length
            passed_length_sum += read_length

            if max_reads is not None and passed_reads >= max_reads:
                break

    mean_input_length = input_length_sum / input_reads if input_reads else 0
    mean_passed_length = passed_length_sum / passed_reads if passed_reads else 0
    retention_fraction = passed_reads / input_reads if input_reads else 0

    return {
        "sample": sample,
        "input_fastq": str(input_fastq),
        "output_fastq": str(output_fastq),
        "input_reads": input_reads,
        "passed_reads": passed_reads,
        "failed_length": failed_length,
        "failed_quality": failed_quality,
        "malformed_records": malformed_records,
        "input_bases": input_bases,
        "output_bases": output_bases,
        "retention_fraction": f"{retention_fraction:.6f}",
        "mean_input_length": f"{mean_input_length:.2f}",
        "mean_passed_length": f"{mean_passed_length:.2f}",
        "min_read_length_observed": min_seen_length if min_seen_length is not None else 0,
        "max_read_length_observed": max_seen_length,
    }


input_json = read_json("input.json")

min_read_length = parse_int(
    get_input_value(input_json, "MIN_READ_LENGTH", DEFAULT_MIN_READ_LENGTH),
    DEFAULT_MIN_READ_LENGTH,
)

min_mean_quality = parse_float(
    get_input_value(input_json, "MIN_MEAN_QUALITY", DEFAULT_MIN_MEAN_QUALITY),
    DEFAULT_MIN_MEAN_QUALITY,
)

max_reads_raw = get_input_value(input_json, "MAX_FILTERED_READS_PER_SAMPLE", DEFAULT_MAX_READS)
max_reads = None if max_reads_raw in (None, "", "none", "None") else parse_int(max_reads_raw, None)

metadata_path, samples = read_samples()

summary_rows = []
manifest_rows = []
issue_rows = []

for sample_info in samples:
    sample = sample_info["sample"]
    input_fastq = Path(sample_info["fastq"])
    output_fastq = FILTERED_DIR / f"{safe_name(sample)}.filtered.fastq.gz"

    stats = filter_fastq(
        sample=sample,
        input_fastq=input_fastq,
        output_fastq=output_fastq,
        min_length=min_read_length,
        min_mean_quality=min_mean_quality,
        max_reads=max_reads,
    )

    summary_rows.append(stats)

    manifest_rows.append(
        {
            "sample": sample,
            "filtered_fastq": str(output_fastq),
            "input_fastq": str(input_fastq),
            "condition": sample_info.get("condition", ""),
            "replicate": sample_info.get("replicate", ""),
            "platform": sample_info.get("platform", ""),
            "read_type": sample_info.get("read_type", ""),
            "passed_reads": stats["passed_reads"],
            "output_bases": stats["output_bases"],
        }
    )

    if stats["input_reads"] == 0:
        issue_rows.append(
            {
                "severity": "ERROR",
                "sample": sample,
                "issue": "Input FASTQ contains no readable records",
            }
        )

    if stats["passed_reads"] == 0:
        issue_rows.append(
            {
                "severity": "ERROR",
                "sample": sample,
                "issue": "No reads passed filtering",
            }
        )

    retention = float(stats["retention_fraction"])
    if retention < 0.2 and stats["input_reads"] > 0:
        issue_rows.append(
            {
                "severity": "WARNING",
                "sample": sample,
                "issue": f"Low read retention after filtering: {retention:.3f}",
            }
        )

    if stats["malformed_records"] > 0:
        issue_rows.append(
            {
                "severity": "WARNING",
                "sample": sample,
                "issue": f"Malformed FASTQ records skipped: {stats['malformed_records']}",
            }
        )

summary_fields = [
    "sample",
    "input_fastq",
    "output_fastq",
    "input_reads",
    "passed_reads",
    "failed_length",
    "failed_quality",
    "malformed_records",
    "input_bases",
    "output_bases",
    "retention_fraction",
    "mean_input_length",
    "mean_passed_length",
    "min_read_length_observed",
    "max_read_length_observed",
]

manifest_fields = [
    "sample",
    "filtered_fastq",
    "input_fastq",
    "condition",
    "replicate",
    "platform",
    "read_type",
    "passed_reads",
    "output_bases",
]

write_tsv(OUTDIR / "filter_summary.tsv", summary_rows, summary_fields)
write_tsv(OUTDIR / "filtered_reads_manifest.tsv", manifest_rows, manifest_fields)
write_tsv(OUTDIR / "filtered_sample_metadata.tsv", manifest_rows, manifest_fields)

write_csv(
    OUTDIR / "filter_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

parameters = {
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "input_metadata": str(metadata_path),
    "min_read_length": min_read_length,
    "min_mean_quality": min_mean_quality,
    "max_filtered_reads_per_sample": max_reads,
}

with (OUTDIR / "filter_parameters.json").open("w", encoding="utf-8") as fh:
    json.dump(parameters, fh, indent=2)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")

run_summary = {
    "status": "ERROR" if error_count else ("WARNING" if warning_count else "PASS"),
    "sample_count": len(samples),
    "total_input_reads": sum(int(row["input_reads"]) for row in summary_rows),
    "total_passed_reads": sum(int(row["passed_reads"]) for row in summary_rows),
    "total_input_bases": sum(int(row["input_bases"]) for row in summary_rows),
    "total_output_bases": sum(int(row["output_bases"]) for row in summary_rows),
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "filter_summary": str(OUTDIR / "filter_summary.tsv"),
        "filtered_reads_manifest": str(OUTDIR / "filtered_reads_manifest.tsv"),
        "filtered_sample_metadata": str(OUTDIR / "filtered_sample_metadata.tsv"),
        "filter_issues": str(OUTDIR / "filter_issues.csv"),
        "filtered_reads_dir": str(FILTERED_DIR),
    },
}

with (OUTDIR / "filter_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(run_summary, fh, indent=2)

rows_html = []
for row in summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{row['sample']}</td>"
        f"<td>{row['input_reads']}</td>"
        f"<td>{row['passed_reads']}</td>"
        f"<td>{row['retention_fraction']}</td>"
        f"<td>{row['mean_passed_length']}</td>"
        f"<td>{row['output_fastq']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read filtering</title>
</head>
<body>
  <h1>Long-read filtering</h1>
  <ul>
    <li>Status: <code>{run_summary["status"]}</code></li>
    <li>Samples: <code>{run_summary["sample_count"]}</code></li>
    <li>Total input reads: <code>{run_summary["total_input_reads"]}</code></li>
    <li>Total passed reads: <code>{run_summary["total_passed_reads"]}</code></li>
    <li>Minimum read length: <code>{min_read_length}</code></li>
    <li>Minimum mean quality: <code>{min_mean_quality}</code></li>
  </ul>

  <h2>Per-sample filtering</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Input reads</th>
        <th>Passed reads</th>
        <th>Retention fraction</th>
        <th>Mean passed length</th>
        <th>Filtered FASTQ</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="filter_summary.tsv">filter_summary.tsv</a></li>
    <li><a href="filtered_reads_manifest.tsv">filtered_reads_manifest.tsv</a></li>
    <li><a href="filtered_sample_metadata.tsv">filtered_sample_metadata.tsv</a></li>
    <li><a href="filter_issues.csv">filter_issues.csv</a></li>
    <li><a href="filter_summary.json">filter_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("Long-read filtering complete.")
print(f"Status: {run_summary['status']}")
print(f"Samples: {run_summary['sample_count']}")
print(f"Total input reads: {run_summary['total_input_reads']}")
print(f"Total passed reads: {run_summary['total_passed_reads']}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"Long-read filtering found {error_count} error(s). See {OUTDIR / 'filter_issues.csv'}"
    )