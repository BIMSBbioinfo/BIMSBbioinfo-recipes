#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
from collections import Counter
from pathlib import Path


OUTDIR = Path("trim_adapter_and_size_select_reads")
VALIDATE_DIR = Path("validate_riboseq_inputs")
INSPECT_DIR = Path("inspect_fastq_files")

TRIMMED_DIR = OUTDIR / "trimmed_reads"
RIBO_TRIMMED_DIR = TRIMMED_DIR / "riboseq"
RNASEQ_TRIMMED_DIR = TRIMMED_DIR / "rnaseq"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, TRIMMED_DIR, RIBO_TRIMMED_DIR, RNASEQ_TRIMMED_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_MANIFEST = VALIDATE_DIR / "riboseq_fastq_manifest.tsv"
RNASEQ_MANIFEST = VALIDATE_DIR / "rnaseq_fastq_manifest.tsv"
PARAMETER_SUMMARY = VALIDATE_DIR / "parameter_summary.tsv"
INSPECT_QC = INSPECT_DIR / "sample_fastq_qc.tsv"

DEFAULT_ADAPTER = "AGATCGGAAGAGCACACGTCT"
DEFAULT_READ_LENGTH_MIN = 25
DEFAULT_READ_LENGTH_MAX = 35
DEFAULT_RNASEQ_MIN_LENGTH = 30
DEFAULT_MIN_ADAPTER_MATCH = 8


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def as_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(float(str(value).strip()))
    except Exception:
        return default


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


def read_manifest(path, assay, optional=False):
    rows = []

    if not path.exists():
        if optional:
            return rows
        raise SystemExit(f"Required {assay} manifest does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
        delimiter = "\t" if "\t" in first else ","
        fh.seek(0)

        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            raise SystemExit(f"{assay} manifest has no header: {path}")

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
                raise SystemExit(f"{assay} manifest row {row_number} has no sample name")

            fastq = (
                row.get("fastq")
                or row.get("fastq_path")
                or row.get("path")
                or row.get("fastq_1")
                or row.get("r1")
                or row.get("read1")
            )

            if not fastq:
                raise SystemExit(f"{assay} manifest row {row_number} has no FASTQ path")

            rows.append({
                "assay": assay,
                "sample": sample,
                "biological_sample": biological_sample,
                "condition": condition,
                "replicate": replicate,
                "fastq": fastq
            })

    return rows


def open_fastq_for_reading(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def find_adapter_start(sequence, adapter, min_adapter_match):
    sequence = sequence.upper()
    adapter = adapter.upper()

    if not adapter:
        return None

    full_match = sequence.find(adapter)
    if full_match >= 0:
        return full_match

    max_k = min(len(adapter), len(sequence), 18)
    for k in range(max_k, min_adapter_match - 1, -1):
        adapter_prefix = adapter[:k]
        match = sequence.find(adapter_prefix)
        if match >= 0:
            return match

    return None


def trim_record(sequence, quality, adapter, min_adapter_match):
    adapter_start = find_adapter_start(sequence, adapter, min_adapter_match)

    if adapter_start is None:
        return sequence, quality, "no_adapter"

    return sequence[:adapter_start], quality[:adapter_start], "adapter_trimmed"


def safe_sample_filename(sample):
    safe = []
    for char in sample:
        if char.isalnum() or char in ("_", "-", "."):
            safe.append(char)
        else:
            safe.append("_")
    return "".join(safe)


def process_fastq(entry, params):
    assay = entry["assay"]
    sample = entry["sample"]
    fastq_path = Path(entry["fastq"])

    if assay == "riboseq":
        out_fastq = RIBO_TRIMMED_DIR / f"{safe_sample_filename(sample)}.trimmed_size_selected.fastq"
        min_len = params["read_length_min"]
        max_len = params["read_length_max"]
    else:
        out_fastq = RNASEQ_TRIMMED_DIR / f"{safe_sample_filename(sample)}.trimmed.fastq"
        min_len = params["rnaseq_min_length"]
        max_len = None

    if not fastq_path.exists():
        raise SystemExit(f"FASTQ file does not exist for sample {sample}: {fastq_path}")

    counters = Counter()
    length_distribution = Counter()
    log_lines = []

    with open_fastq_for_reading(fastq_path) as in_fh, out_fastq.open("w", encoding="utf-8", newline="") as out_fh:
        record_number = 0

        while True:
            header = in_fh.readline()
            if not header:
                break

            sequence = in_fh.readline()
            plus = in_fh.readline()
            quality = in_fh.readline()

            record_number += 1

            if not sequence or not plus or not quality:
                raise SystemExit(f"Incomplete FASTQ record in {fastq_path} at record {record_number}")

            header = header.rstrip("\n\r")
            sequence = sequence.rstrip("\n\r")
            plus = plus.rstrip("\n\r")
            quality = quality.rstrip("\n\r")

            counters["input_reads"] += 1

            if not header.startswith("@"):
                raise SystemExit(f"FASTQ header does not start with @ in {fastq_path} at record {record_number}")

            if not plus.startswith("+"):
                raise SystemExit(f"FASTQ separator does not start with + in {fastq_path} at record {record_number}")

            if len(sequence) != len(quality):
                raise SystemExit(f"Sequence and quality length differ in {fastq_path} at record {record_number}")

            trimmed_sequence, trimmed_quality, trim_status = trim_record(
                sequence,
                quality,
                params["adapter_sequence"],
                params["min_adapter_match"]
            )

            counters[trim_status] += 1

            trimmed_length = len(trimmed_sequence)

            if trimmed_length < min_len:
                counters["discarded_too_short"] += 1
                continue

            if max_len is not None and trimmed_length > max_len:
                counters["discarded_too_long"] += 1
                continue

            if trimmed_length == 0:
                counters["discarded_empty"] += 1
                continue

            counters["kept_reads"] += 1
            length_distribution[trimmed_length] += 1

            out_fh.write(header + "\n")
            out_fh.write(trimmed_sequence + "\n")
            out_fh.write("+\n")
            out_fh.write(trimmed_quality + "\n")

    if counters["input_reads"] == 0:
        raise SystemExit(f"No reads found in FASTQ file for sample {sample}: {fastq_path}")

    kept_fraction = counters["kept_reads"] / counters["input_reads"]
    adapter_fraction = counters["adapter_trimmed"] / counters["input_reads"]

    if assay == "riboseq" and counters["kept_reads"] == 0:
        raise SystemExit(
            f"No Ribo-seq reads survived adapter trimming and size selection for sample {sample}"
        )

    if assay == "rnaseq" and counters["kept_reads"] == 0:
        raise SystemExit(
            f"No RNA-seq reads survived adapter trimming for sample {sample}"
        )

    log_lines.append(f"sample\t{sample}")
    log_lines.append(f"assay\t{assay}")
    log_lines.append(f"input_fastq\t{fastq_path}")
    log_lines.append(f"output_fastq\t{out_fastq}")
    for key in sorted(counters):
        log_lines.append(f"{key}\t{counters[key]}")

    log_path = LOGS_DIR / f"{safe_sample_filename(sample)}.{assay}.trim.log"
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    summary_row = {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry["biological_sample"],
        "condition": entry["condition"],
        "replicate": entry["replicate"],
        "input_fastq": str(fastq_path),
        "output_fastq": str(out_fastq),
        "input_reads": counters["input_reads"],
        "kept_reads": counters["kept_reads"],
        "kept_fraction": round(kept_fraction, 6),
        "adapter_trimmed_reads": counters["adapter_trimmed"],
        "adapter_trimmed_fraction": round(adapter_fraction, 6),
        "no_adapter_reads": counters["no_adapter"],
        "discarded_too_short": counters["discarded_too_short"],
        "discarded_too_long": counters["discarded_too_long"],
        "discarded_empty": counters["discarded_empty"],
        "minimum_length": min_len,
        "maximum_length": max_len if max_len is not None else "",
        "log": str(log_path)
    }

    manifest_row = {
        "sample": sample,
        "biological_sample": entry["biological_sample"],
        "condition": entry["condition"],
        "replicate": entry["replicate"],
        "fastq": str(out_fastq)
    }

    length_rows = []
    for read_length, count in sorted(length_distribution.items()):
        length_rows.append({
            "assay": assay,
            "sample": sample,
            "read_length": read_length,
            "count": count
        })

    return summary_row, manifest_row, length_rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def html_table(rows, fieldnames):
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fieldnames)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fieldnames
        )
        body.append(f"<tr>{cells}</tr>")

    return "<table><thead><tr>" + header + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"


inputs = load_input_json()
parameter_values = load_parameter_summary()

params = {
    "adapter_sequence": str(
        parameter_values.get(
            "ADAPTER_SEQUENCE",
            get_input_value(inputs, "ADAPTER_SEQUENCE", DEFAULT_ADAPTER)
        )
    ).strip(),
    "read_length_min": as_int(
        parameter_values.get(
            "READ_LENGTH_MIN",
            get_input_value(inputs, "READ_LENGTH_MIN", DEFAULT_READ_LENGTH_MIN)
        ),
        DEFAULT_READ_LENGTH_MIN
    ),
    "read_length_max": as_int(
        parameter_values.get(
            "READ_LENGTH_MAX",
            get_input_value(inputs, "READ_LENGTH_MAX", DEFAULT_READ_LENGTH_MAX)
        ),
        DEFAULT_READ_LENGTH_MAX
    ),
    "rnaseq_min_length": as_int(
        get_input_value(inputs, "RNASEQ_MIN_LENGTH", DEFAULT_RNASEQ_MIN_LENGTH),
        DEFAULT_RNASEQ_MIN_LENGTH
    ),
    "min_adapter_match": as_int(
        get_input_value(inputs, "MIN_ADAPTER_MATCH", DEFAULT_MIN_ADAPTER_MATCH),
        DEFAULT_MIN_ADAPTER_MATCH
    )
}

if params["read_length_min"] > params["read_length_max"]:
    raise SystemExit("READ_LENGTH_MIN cannot be greater than READ_LENGTH_MAX")

if not RIBO_MANIFEST.exists():
    raise SystemExit(f"Validated Ribo-seq manifest not found: {RIBO_MANIFEST}")

ribo_entries = read_manifest(RIBO_MANIFEST, "riboseq", optional=False)
rnaseq_entries = read_manifest(RNASEQ_MANIFEST, "rnaseq", optional=True)

if not ribo_entries:
    raise SystemExit("No Ribo-seq FASTQ entries found to trim")

all_entries = ribo_entries + rnaseq_entries

summary_rows = []
ribo_manifest_rows = []
rnaseq_manifest_rows = []
length_rows = []

for entry in all_entries:
    summary_row, manifest_row, sample_length_rows = process_fastq(entry, params)
    summary_rows.append(summary_row)
    length_rows.extend(sample_length_rows)

    if entry["assay"] == "riboseq":
        ribo_manifest_rows.append(manifest_row)
    else:
        rnaseq_manifest_rows.append(manifest_row)

manifest_fields = ["sample", "biological_sample", "condition", "replicate", "fastq"]

write_tsv(
    OUTDIR / "riboseq_trimmed_manifest.tsv",
    ribo_manifest_rows,
    manifest_fields
)

write_tsv(
    OUTDIR / "rnaseq_trimmed_manifest.tsv",
    rnaseq_manifest_rows,
    manifest_fields
)

summary_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "input_fastq",
    "output_fastq",
    "input_reads",
    "kept_reads",
    "kept_fraction",
    "adapter_trimmed_reads",
    "adapter_trimmed_fraction",
    "no_adapter_reads",
    "discarded_too_short",
    "discarded_too_long",
    "discarded_empty",
    "minimum_length",
    "maximum_length",
    "log"
]

write_tsv(
    OUTDIR / "trim_summary.tsv",
    summary_rows,
    summary_fields
)

write_tsv(
    OUTDIR / "length_distribution_after_trimming.tsv",
    length_rows,
    ["assay", "sample", "read_length", "count"]
)

total_input = sum(int(row["input_reads"]) for row in summary_rows)
total_kept = sum(int(row["kept_reads"]) for row in summary_rows)
ribo_input = sum(int(row["input_reads"]) for row in summary_rows if row["assay"] == "riboseq")
ribo_kept = sum(int(row["kept_reads"]) for row in summary_rows if row["assay"] == "riboseq")
rnaseq_input = sum(int(row["input_reads"]) for row in summary_rows if row["assay"] == "rnaseq")
rnaseq_kept = sum(int(row["kept_reads"]) for row in summary_rows if row["assay"] == "rnaseq")

workflow_summary = {
    "adapter_sequence": params["adapter_sequence"],
    "minimum_adapter_match": params["min_adapter_match"],
    "riboseq_size_selection": {
        "minimum_length": params["read_length_min"],
        "maximum_length": params["read_length_max"]
    },
    "rnaseq_minimum_length": params["rnaseq_min_length"],
    "riboseq_samples": len(ribo_manifest_rows),
    "rnaseq_samples": len(rnaseq_manifest_rows),
    "rnaseq_branch_available": len(rnaseq_manifest_rows) > 0,
    "total_input_reads": total_input,
    "total_kept_reads": total_kept,
    "total_kept_fraction": round(total_kept / total_input, 6) if total_input else None,
    "riboseq_input_reads": ribo_input,
    "riboseq_kept_reads": ribo_kept,
    "riboseq_kept_fraction": round(ribo_kept / ribo_input, 6) if ribo_input else None,
    "rnaseq_input_reads": rnaseq_input,
    "rnaseq_kept_reads": rnaseq_kept,
    "rnaseq_kept_fraction": round(rnaseq_kept / rnaseq_input, 6) if rnaseq_input else None,
    "inspect_fastq_qc_available": INSPECT_QC.exists(),
    "outputs": {
        "riboseq_trimmed_manifest": str(OUTDIR / "riboseq_trimmed_manifest.tsv"),
        "rnaseq_trimmed_manifest": str(OUTDIR / "rnaseq_trimmed_manifest.tsv"),
        "trim_summary": str(OUTDIR / "trim_summary.tsv"),
        "length_distribution_after_trimming": str(OUTDIR / "length_distribution_after_trimming.tsv"),
        "trimmed_reads": str(TRIMMED_DIR),
        "logs": str(LOGS_DIR)
    }
}

with (OUTDIR / "trim_adapter_and_size_select_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(workflow_summary, fh, indent=2)

report_fields = [
    "assay",
    "sample",
    "input_reads",
    "kept_reads",
    "kept_fraction",
    "adapter_trimmed_fraction",
    "discarded_too_short",
    "discarded_too_long",
    "minimum_length",
    "maximum_length"
]

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Adapter trimming and size-selection report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Adapter trimming and size-selection report</h1>
  <p>Ribo-seq reads were adapter-trimmed and size-selected to the expected footprint range.</p>
  <ul>
    <li>Adapter: <code>{html.escape(params["adapter_sequence"])}</code></li>
    <li>Ribo-seq size range: <code>{params["read_length_min"]}-{params["read_length_max"]} nt</code></li>
    <li>RNA-seq minimum retained length: <code>{params["rnaseq_min_length"]} nt</code></li>
    <li>Ribo-seq samples: <code>{len(ribo_manifest_rows)}</code></li>
    <li>RNA-seq samples: <code>{len(rnaseq_manifest_rows)}</code></li>
  </ul>
  <h2>Per-sample summary</h2>
  {html_table(summary_rows, report_fields)}
</body>
</html>
"""

(OUTDIR / "trim_report.html").write_text(html_report, encoding="utf-8")

print(f"Trimmed and size-selected {len(ribo_manifest_rows)} Ribo-seq sample(s).")
print(f"Trimmed {len(rnaseq_manifest_rows)} optional RNA-seq sample(s).")
print(f"Outputs written to: {OUTDIR}")