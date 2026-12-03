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
VALIDATE_DIR = Path("validate_riboseq_inputs")

OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
RIBO_MANIFEST = VALIDATE_DIR / "riboseq_fastq_manifest.tsv"
RNASEQ_MANIFEST = VALIDATE_DIR / "rnaseq_fastq_manifest.tsv"
PARAMETER_SUMMARY = VALIDATE_DIR / "parameter_summary.tsv"
OPTIONAL_STATUS = VALIDATE_DIR / "optional_branch_status.json"

DEFAULT_READ_LENGTH_MIN = 25
DEFAULT_READ_LENGTH_MAX = 35
DEFAULT_ADAPTER = "AGATCGGAAGAGCACACGTCT"
DEFAULT_MAX_INSPECT_READS = 100000
DEFAULT_MAX_BASE_POSITIONS = 100


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def load_input_json():
    if not INPUT_JSON.exists():
        return {}
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def load_parameter_summary():
    params = {}
    if not PARAMETER_SUMMARY.exists():
        return params

    with PARAMETER_SUMMARY.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return params

        fields = [field.strip() for field in reader.fieldnames]
        key_field = "parameter" if "parameter" in fields else fields[0]
        value_field = "value" if "value" in fields else fields[1] if len(fields) > 1 else None

        if value_field is None:
            return params

        for row in reader:
            key = (row.get(key_field) or "").strip()
            value = (row.get(value_field) or "").strip()
            if key:
                params[key] = value

    return params


def as_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(float(str(value).strip()))
    except Exception:
        return default


def read_manifest(path, assay, optional=False):
    rows = []
    issues = []

    if not path or str(path).strip() == "":
        if not optional:
            issues.append({
                "severity": "ERROR",
                "sample": "",
                "file": "",
                "issue": f"{assay} manifest path is empty"
            })
        return rows, issues

    manifest_path = Path(path)

    if not manifest_path.exists():
        if optional:
            issues.append({
                "severity": "INFO",
                "sample": "",
                "file": str(manifest_path),
                "issue": f"Optional {assay} manifest not found; branch will be skipped"
            })
            return rows, issues

        issues.append({
            "severity": "ERROR",
            "sample": "",
            "file": str(manifest_path),
            "issue": f"Required {assay} manifest not found"
        })
        return rows, issues

    with manifest_path.open("r", encoding="utf-8-sig", newline="") as fh:
        first_line = fh.readline()
        delimiter = "\t" if "\t" in first_line else ","
        fh.seek(0)

        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            issues.append({
                "severity": "ERROR",
                "sample": "",
                "file": str(manifest_path),
                "issue": f"{assay} manifest has no header"
            })
            return rows, issues

        fastq_columns = [
            ("fastq", "fastq"),
            ("fastq_path", "fastq"),
            ("path", "fastq"),
            ("fastq_1", "R1"),
            ("r1", "R1"),
            ("read1", "R1"),
            ("fastq_2", "R2"),
            ("r2", "R2"),
            ("read2", "R2"),
        ]

        for row_number, raw_row in enumerate(reader, start=2):
            row = {
                (key or "").strip().lower(): (value or "").strip()
                for key, value in raw_row.items()
            }

            if not any(row.values()):
                continue

            sample = row.get("sample") or row.get("name") or row.get("sample_id")
            biological_sample = row.get("biological_sample", sample)
            condition = row.get("condition", "")
            replicate = row.get("replicate", "")

            if not sample:
                issues.append({
                    "severity": "ERROR",
                    "sample": "",
                    "file": str(manifest_path),
                    "issue": f"Missing sample name at manifest row {row_number}"
                })
                continue

            fastq_values = []
            for column, label in fastq_columns:
                value = row.get(column, "")
                if value:
                    fastq_values.append((label, value))

            if not fastq_values:
                issues.append({
                    "severity": "ERROR",
                    "sample": sample,
                    "file": str(manifest_path),
                    "issue": f"No FASTQ path found at manifest row {row_number}"
                })
                continue

            for label, fastq_path in fastq_values:
                rows.append({
                    "assay": assay,
                    "sample": sample,
                    "biological_sample": biological_sample,
                    "condition": condition,
                    "replicate": replicate,
                    "fastq_label": label,
                    "fastq": fastq_path
                })

    return rows, issues


def open_fastq(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def mean_phred33(quality):
    if not quality:
        return None
    scores = [ord(char) - 33 for char in quality]
    return sum(scores) / len(scores)


def inspect_fastq(entry, params):
    path = Path(entry["fastq"])
    assay = entry["assay"]
    sample = entry["sample"]
    label = entry["fastq_label"]

    read_length_min = params["read_length_min"]
    read_length_max = params["read_length_max"]
    adapter = params["adapter_sequence"].upper()
    adapter_prefix = adapter[:10] if len(adapter) >= 10 else adapter
    max_reads = params["max_inspect_reads"]
    max_base_positions = params["max_base_positions"]

    issues = []
    length_counts = Counter()
    base_counts = defaultdict(Counter)

    lengths = []
    invalid_records = 0
    inspected_reads = 0
    adapter_full_reads = 0
    adapter_prefix_reads = 0
    low_quality_reads = 0
    phred_sum = 0.0
    footprint_window_reads = 0
    issue_examples = 0

    if not path.exists():
        return None, [], [], [], issues + [{
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": "FASTQ file does not exist"
        }]

    try:
        with open_fastq(path) as fh:
            while inspected_reads < max_reads:
                header = fh.readline()
                if not header:
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                record_number = inspected_reads + 1

                if not seq or not plus or not qual:
                    invalid_records += 1
                    if issue_examples < 5:
                        issues.append({
                            "severity": "ERROR",
                            "sample": sample,
                            "file": str(path),
                            "issue": f"Incomplete FASTQ record at inspected record {record_number}"
                        })
                        issue_examples += 1
                    break

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r").upper()
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                inspected_reads += 1

                if not header.startswith("@"):
                    invalid_records += 1
                    if issue_examples < 5:
                        issues.append({
                            "severity": "ERROR",
                            "sample": sample,
                            "file": str(path),
                            "issue": f"FASTQ header does not start with @ at record {record_number}"
                        })
                        issue_examples += 1

                if not plus.startswith("+"):
                    invalid_records += 1
                    if issue_examples < 5:
                        issues.append({
                            "severity": "ERROR",
                            "sample": sample,
                            "file": str(path),
                            "issue": f"FASTQ separator does not start with + at record {record_number}"
                        })
                        issue_examples += 1

                if len(seq) != len(qual):
                    invalid_records += 1
                    if issue_examples < 5:
                        issues.append({
                            "severity": "ERROR",
                            "sample": sample,
                            "file": str(path),
                            "issue": f"Sequence and quality lengths differ at record {record_number}"
                        })
                        issue_examples += 1
                    continue

                read_length = len(seq)
                lengths.append(read_length)
                length_counts[read_length] += 1

                if read_length_min <= read_length <= read_length_max:
                    footprint_window_reads += 1

                if adapter and adapter in seq:
                    adapter_full_reads += 1

                if adapter_prefix and adapter_prefix in seq:
                    adapter_prefix_reads += 1

                mean_q = mean_phred33(qual)
                if mean_q is not None:
                    phred_sum += mean_q
                    if mean_q < 20:
                        low_quality_reads += 1

                for position, base in enumerate(seq[:max_base_positions], start=1):
                    if base not in ("A", "C", "G", "T"):
                        base = "N"
                    base_counts[position][base] += 1

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": f"Could not inspect FASTQ: {exc}"
        })

    if inspected_reads == 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(path),
            "issue": "No FASTQ reads were inspected"
        })

    mean_length = sum(lengths) / len(lengths) if lengths else ""
    median_length = statistics.median(lengths) if lengths else ""
    mean_quality = phred_sum / inspected_reads if inspected_reads else ""
    footprint_fraction = footprint_window_reads / inspected_reads if inspected_reads else 0.0
    low_quality_fraction = low_quality_reads / inspected_reads if inspected_reads else 0.0
    adapter_full_fraction = adapter_full_reads / inspected_reads if inspected_reads else 0.0
    adapter_prefix_fraction = adapter_prefix_reads / inspected_reads if inspected_reads else 0.0

    status = "PASS"

    if invalid_records > 0:
        status = "WARN"

    if mean_quality != "" and mean_quality < 20:
        status = "WARN"
        issues.append({
            "severity": "WARN",
            "sample": sample,
            "file": str(path),
            "issue": "Mean read quality is below Q20"
        })

    if assay == "riboseq" and inspected_reads > 0 and footprint_fraction < 0.50:
        status = "WARN"
        issues.append({
            "severity": "WARN",
            "sample": sample,
            "file": str(path),
            "issue": "Less than 50 percent of inspected reads fall inside the expected Ribo-seq footprint length range"
        })

    if any(item["severity"] == "ERROR" for item in issues):
        status = "ERROR"

    top_lengths = ";".join(
        f"{length}:{count}" for length, count in length_counts.most_common(8)
    )

    sample_row = {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry["biological_sample"],
        "condition": entry["condition"],
        "replicate": entry["replicate"],
        "fastq_label": label,
        "fastq": str(path),
        "status": status,
        "inspected_reads": inspected_reads,
        "inspection_limit_reached": "yes" if inspected_reads >= max_reads else "no",
        "invalid_records": invalid_records,
        "min_length": min(lengths) if lengths else "",
        "max_length": max(lengths) if lengths else "",
        "mean_length": round(mean_length, 3) if mean_length != "" else "",
        "median_length": round(median_length, 3) if median_length != "" else "",
        "mean_phred": round(mean_quality, 3) if mean_quality != "" else "",
        "low_quality_read_fraction": round(low_quality_fraction, 6),
        "adapter_full_read_fraction": round(adapter_full_fraction, 6),
        "adapter_prefix_read_fraction": round(adapter_prefix_fraction, 6),
        "footprint_window_reads": footprint_window_reads,
        "footprint_window_fraction": round(footprint_fraction, 6),
        "top_read_lengths": top_lengths
    }

    length_rows = []
    for read_length, count in sorted(length_counts.items()):
        length_rows.append({
            "assay": assay,
            "sample": sample,
            "fastq_label": label,
            "read_length": read_length,
            "count": count
        })

    base_rows = []
    for position in sorted(base_counts):
        counts = base_counts[position]
        total = sum(counts.values())
        base_rows.append({
            "assay": assay,
            "sample": sample,
            "fastq_label": label,
            "position": position,
            "A": counts.get("A", 0),
            "C": counts.get("C", 0),
            "G": counts.get("G", 0),
            "T": counts.get("T", 0),
            "N": counts.get("N", 0),
            "total": total
        })

    adapter_row = {
        "assay": assay,
        "sample": sample,
        "fastq_label": label,
        "adapter_sequence": adapter,
        "adapter_prefix": adapter_prefix,
        "inspected_reads": inspected_reads,
        "adapter_full_reads": adapter_full_reads,
        "adapter_full_read_fraction": round(adapter_full_fraction, 6),
        "adapter_prefix_reads": adapter_prefix_reads,
        "adapter_prefix_read_fraction": round(adapter_prefix_fraction, 6)
    }

    footprint_row = {
        "sample": sample,
        "fastq_label": label,
        "read_length_min": read_length_min,
        "read_length_max": read_length_max,
        "inspected_reads": inspected_reads,
        "footprint_window_reads": footprint_window_reads,
        "footprint_window_fraction": round(footprint_fraction, 6),
        "top_read_lengths": top_lengths,
        "status": status
    }

    return sample_row, length_rows, base_rows, adapter_row, issues, footprint_row


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def html_table(rows, fieldnames):
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fieldnames)
    body_rows = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fieldnames
        )
        body_rows.append(f"<tr>{cells}</tr>")

    return "<table><thead><tr>" + header + "</tr></thead><tbody>" + "".join(body_rows) + "</tbody></table>"


inputs = load_input_json()
parameter_file_values = load_parameter_summary()

read_length_min = as_int(
    parameter_file_values.get("READ_LENGTH_MIN", get_input_value(inputs, "READ_LENGTH_MIN", DEFAULT_READ_LENGTH_MIN)),
    DEFAULT_READ_LENGTH_MIN
)

read_length_max = as_int(
    parameter_file_values.get("READ_LENGTH_MAX", get_input_value(inputs, "READ_LENGTH_MAX", DEFAULT_READ_LENGTH_MAX)),
    DEFAULT_READ_LENGTH_MAX
)

adapter_sequence = str(
    parameter_file_values.get("ADAPTER_SEQUENCE", get_input_value(inputs, "ADAPTER_SEQUENCE", DEFAULT_ADAPTER))
).strip()

max_inspect_reads = as_int(
    get_input_value(inputs, "MAX_INSPECT_READS_PER_FILE", DEFAULT_MAX_INSPECT_READS),
    DEFAULT_MAX_INSPECT_READS
)

max_base_positions = as_int(
    get_input_value(inputs, "MAX_BASE_POSITIONS", DEFAULT_MAX_BASE_POSITIONS),
    DEFAULT_MAX_BASE_POSITIONS
)

params = {
    "read_length_min": read_length_min,
    "read_length_max": read_length_max,
    "adapter_sequence": adapter_sequence,
    "max_inspect_reads": max_inspect_reads,
    "max_base_positions": max_base_positions
}

ribo_manifest_path = RIBO_MANIFEST if RIBO_MANIFEST.exists() else Path(
    get_input_value(inputs, "RIBO_FASTQ_MANIFEST", "input/riboseq_fastq_manifest.tsv")
)

rnaseq_manifest_path = RNASEQ_MANIFEST if RNASEQ_MANIFEST.exists() else Path(
    get_input_value(inputs, "RNASEQ_FASTQ_MANIFEST", "")
)

all_issues = []

ribo_entries, issues = read_manifest(ribo_manifest_path, "riboseq", optional=False)
all_issues.extend(issues)

rnaseq_entries, issues = read_manifest(rnaseq_manifest_path, "rnaseq", optional=True)
all_issues.extend(issues)

all_entries = ribo_entries + rnaseq_entries

sample_rows = []
length_rows = []
base_rows = []
adapter_rows = []
footprint_rows = []

for entry in all_entries:
    result = inspect_fastq(entry, params)

    sample_row = result[0]
    per_file_length_rows = result[1]
    per_file_base_rows = result[2]
    adapter_row = result[3]
    issues = result[4]
    footprint_row = result[5] if len(result) > 5 else None

    all_issues.extend(issues)

    if sample_row is not None:
        sample_rows.append(sample_row)
        length_rows.extend(per_file_length_rows)
        base_rows.extend(per_file_base_rows)
        adapter_rows.append(adapter_row)

        if entry["assay"] == "riboseq" and footprint_row is not None:
            footprint_rows.append(footprint_row)

sample_qc_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "fastq_label",
    "fastq",
    "status",
    "inspected_reads",
    "inspection_limit_reached",
    "invalid_records",
    "min_length",
    "max_length",
    "mean_length",
    "median_length",
    "mean_phred",
    "low_quality_read_fraction",
    "adapter_full_read_fraction",
    "adapter_prefix_read_fraction",
    "footprint_window_reads",
    "footprint_window_fraction",
    "top_read_lengths"
]

write_tsv(
    OUTDIR / "sample_fastq_qc.tsv",
    sample_rows,
    sample_qc_fields
)

write_tsv(
    OUTDIR / "read_length_distribution.tsv",
    length_rows,
    ["assay", "sample", "fastq_label", "read_length", "count"]
)

write_tsv(
    OUTDIR / "base_composition.tsv",
    base_rows,
    ["assay", "sample", "fastq_label", "position", "A", "C", "G", "T", "N", "total"]
)

write_tsv(
    OUTDIR / "adapter_content.tsv",
    adapter_rows,
    [
        "assay",
        "sample",
        "fastq_label",
        "adapter_sequence",
        "adapter_prefix",
        "inspected_reads",
        "adapter_full_reads",
        "adapter_full_read_fraction",
        "adapter_prefix_reads",
        "adapter_prefix_read_fraction"
    ]
)

write_tsv(
    OUTDIR / "riboseq_footprint_window_qc.tsv",
    footprint_rows,
    [
        "sample",
        "fastq_label",
        "read_length_min",
        "read_length_max",
        "inspected_reads",
        "footprint_window_reads",
        "footprint_window_fraction",
        "top_read_lengths",
        "status"
    ]
)

write_csv(
    OUTDIR / "fastq_qc_issues.csv",
    all_issues,
    ["severity", "sample", "file", "issue"]
)

ribo_reads = sum(int(row["inspected_reads"]) for row in sample_rows if row["assay"] == "riboseq")
ribo_window_reads = sum(int(row["footprint_window_reads"]) for row in sample_rows if row["assay"] == "riboseq")
rnaseq_reads = sum(int(row["inspected_reads"]) for row in sample_rows if row["assay"] == "rnaseq")

summary = {
    "riboseq_fastq_files": len(ribo_entries),
    "rnaseq_fastq_files": len(rnaseq_entries),
    "rnaseq_branch_available": len(rnaseq_entries) > 0,
    "inspected_riboseq_reads": ribo_reads,
    "inspected_rnaseq_reads": rnaseq_reads,
    "riboseq_footprint_window_fraction": round(ribo_window_reads / ribo_reads, 6) if ribo_reads else None,
    "read_length_min": read_length_min,
    "read_length_max": read_length_max,
    "adapter_sequence": adapter_sequence,
    "max_inspect_reads_per_file": max_inspect_reads,
    "max_base_positions": max_base_positions,
    "error_count": sum(1 for issue in all_issues if issue["severity"] == "ERROR"),
    "warning_count": sum(1 for issue in all_issues if issue["severity"] == "WARN"),
    "outputs": {
        "sample_fastq_qc": str(OUTDIR / "sample_fastq_qc.tsv"),
        "read_length_distribution": str(OUTDIR / "read_length_distribution.tsv"),
        "base_composition": str(OUTDIR / "base_composition.tsv"),
        "adapter_content": str(OUTDIR / "adapter_content.tsv"),
        "riboseq_footprint_window_qc": str(OUTDIR / "riboseq_footprint_window_qc.tsv"),
        "issues": str(OUTDIR / "fastq_qc_issues.csv")
    }
}

with (OUTDIR / "fastq_qc_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_fields = [
    "assay",
    "sample",
    "fastq_label",
    "status",
    "inspected_reads",
    "mean_length",
    "mean_phred",
    "footprint_window_fraction",
    "adapter_prefix_read_fraction",
    "top_read_lengths"
]

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Ribo-seq FASTQ inspection report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Ribo-seq FASTQ inspection report</h1>
  <p>Inspected Ribo-seq FASTQ files and optional matched RNA-seq FASTQ files.</p>
  <ul>
    <li>Ribo-seq FASTQ files: <code>{summary["riboseq_fastq_files"]}</code></li>
    <li>RNA-seq FASTQ files: <code>{summary["rnaseq_fastq_files"]}</code></li>
    <li>Expected Ribo-seq footprint window: <code>{read_length_min}-{read_length_max} nt</code></li>
    <li>Adapter sequence: <code>{html.escape(adapter_sequence)}</code></li>
    <li>Errors: <code>{summary["error_count"]}</code></li>
    <li>Warnings: <code>{summary["warning_count"]}</code></li>
  </ul>
  <h2>Per-file QC</h2>
  {html_table(sample_rows, report_fields)}
</body>
</html>
"""

(OUTDIR / "fastq_qc_report.html").write_text(html_report, encoding="utf-8")

errors = [issue for issue in all_issues if issue["severity"] == "ERROR"]

print(f"Inspected {len(sample_rows)} FASTQ file(s).")
print(f"Ribo-seq inspected reads: {ribo_reads}")
print(f"RNA-seq inspected reads: {rnaseq_reads}")
print(f"Outputs written to: {OUTDIR}")

if errors:
    raise SystemExit(
        f"FASTQ inspection found {len(errors)} error(s). See {OUTDIR / 'fastq_qc_issues.csv'}"
    )