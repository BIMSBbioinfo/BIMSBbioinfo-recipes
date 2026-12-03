#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from datetime import datetime
from html import escape
from pathlib import Path


OUTDIR = Path("validate_bsseq_fastq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATION_ISSUES = OUTDIR / "validation_issues.csv"
SAMPLE_SUMMARY = OUTDIR / "sample_summary.tsv"
FASTQ_FILE_SUMMARY = OUTDIR / "fastq_file_summary.tsv"
REFERENCE_SUMMARY = OUTDIR / "reference_summary.tsv"
CONTRAST_SUMMARY = OUTDIR / "contrast_summary.tsv"
VALIDATED_SAMPLES = OUTDIR / "validated_samples.tsv"
VALIDATED_PATHS = OUTDIR / "validated_paths.tsv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
REPORT_HTML = OUTDIR / "report.html"

FASTQ_RECORDS_TO_INSPECT = 2000

DEFAULTS = {
    "SAMPLE_SHEET": "input/sample_sheet.csv",
    "READS_DIR": "input/reads",
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION": "input/reference/annotation.gtf",
    "CONTRASTS": "input/contrasts.tsv",
    "GENE_SETS": "input/reference/gene_sets.gmt",
}


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def read_input_json():
    path = Path("input.json")

    if not path.exists():
        return {}

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def normalize_path(value):
    return Path(str(value).strip())


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def write_table(path, rows, fieldnames, delimiter="\t"):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter=delimiter)
        writer.writeheader()

        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_delimited_table(path, delimiter=None):
    path = Path(path)

    if delimiter is None:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)

        if reader.fieldnames is None:
            return [], []

        rows = [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

        return reader.fieldnames, rows


def open_maybe_gzip(path):
    path = Path(path)

    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")

    return path.open("r", encoding="utf-8", errors="replace")


def inspect_fastq(path, max_records=FASTQ_RECORDS_TO_INSPECT):
    path = Path(path)

    result = {
        "path": str(path),
        "exists": path.exists(),
        "size_bytes": path.stat().st_size if path.exists() else "",
        "records_inspected": 0,
        "min_read_length": "",
        "median_read_length": "",
        "max_read_length": "",
        "mean_read_length": "",
        "format_status": "NOT_FOUND" if not path.exists() else "PASS",
        "message": "",
    }

    if not path.exists():
        result["message"] = "FASTQ file does not exist"
        return result

    lengths = []

    try:
        with open_maybe_gzip(path) as fh:
            line_number = 0

            while result["records_inspected"] < max_records:
                header = fh.readline()
                if not header:
                    break

                sequence = fh.readline()
                plus = fh.readline()
                quality = fh.readline()
                line_number += 4

                if not sequence or not plus or not quality:
                    result["format_status"] = "FAIL"
                    result["message"] = f"Incomplete FASTQ record ending near line {line_number}"
                    return result

                header = header.rstrip("\n\r")
                sequence = sequence.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                quality = quality.rstrip("\n\r")

                if not header.startswith("@"):
                    result["format_status"] = "FAIL"
                    result["message"] = f"FASTQ header does not start with @ near line {line_number - 3}"
                    return result

                if not plus.startswith("+"):
                    result["format_status"] = "FAIL"
                    result["message"] = f"FASTQ separator does not start with + near line {line_number - 1}"
                    return result

                if len(sequence) != len(quality):
                    result["format_status"] = "FAIL"
                    result["message"] = f"Sequence/quality length mismatch near line {line_number - 3}"
                    return result

                if not sequence:
                    result["format_status"] = "FAIL"
                    result["message"] = f"Empty sequence near line {line_number - 3}"
                    return result

                if re.search(r"[^ACGTNacgtn.]", sequence):
                    result["format_status"] = "WARNING"
                    result["message"] = "Read sequence contains characters outside A/C/G/T/N"

                lengths.append(len(sequence))
                result["records_inspected"] += 1

    except Exception as exc:
        result["format_status"] = "FAIL"
        result["message"] = f"Could not read FASTQ file: {exc}"
        return result

    if not lengths:
        result["format_status"] = "FAIL"
        result["message"] = "No FASTQ records found"
        return result

    sorted_lengths = sorted(lengths)
    midpoint = len(sorted_lengths) // 2

    if len(sorted_lengths) % 2 == 0:
        median = (sorted_lengths[midpoint - 1] + sorted_lengths[midpoint]) / 2
    else:
        median = sorted_lengths[midpoint]

    result["min_read_length"] = min(lengths)
    result["median_read_length"] = median
    result["max_read_length"] = max(lengths)
    result["mean_read_length"] = round(sum(lengths) / len(lengths), 2)

    if result["format_status"] == "PASS":
        result["message"] = "FASTQ structure passed inspection"

    return result


def read_fasta_summary(path):
    path = Path(path)
    records = []
    current_name = None
    current_length = 0
    total_bases = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_name is not None:
                    records.append({
                        "sequence_name": current_name,
                        "length": current_length,
                    })

                current_name = line[1:].split()[0]
                current_length = 0
            else:
                current_length += len(line)
                total_bases += len(line)

        if current_name is not None:
            records.append({
                "sequence_name": current_name,
                "length": current_length,
            })

    return records, total_bases


def parse_gtf_attributes(attributes):
    parsed = {}

    for key, value in re.findall(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"', attributes):
        parsed[key] = value

    return parsed


def summarize_gtf(path):
    path = Path(path)
    feature_counts = {}
    gene_ids = set()
    seqnames = set()
    rows = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")

            if len(parts) < 9:
                continue

            rows += 1
            seqnames.add(parts[0])
            feature = parts[2]
            feature_counts[feature] = feature_counts.get(feature, 0) + 1

            attrs = parse_gtf_attributes(parts[8])
            gene_id = attrs.get("gene_id", "")

            if gene_id:
                gene_ids.add(gene_id)

    return {
        "feature_rows": rows,
        "feature_counts": feature_counts,
        "gene_count": len(gene_ids),
        "seqnames": sorted(seqnames),
    }


def parse_gmt(path):
    rows = []
    with Path(path).open("r", encoding="utf-8-sig") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")

            if not line:
                continue

            parts = line.split("\t")

            if len(parts) < 3:
                rows.append({
                    "line": line_number,
                    "gene_set": "",
                    "description": "",
                    "gene_count": 0,
                    "status": "FAIL",
                })
                continue

            genes = [gene.strip() for gene in parts[2:] if gene.strip()]
            rows.append({
                "line": line_number,
                "gene_set": parts[0].strip(),
                "description": parts[1].strip(),
                "gene_count": len(genes),
                "status": "PASS" if parts[0].strip() and genes else "FAIL",
            })

    return rows


inputs = read_input_json()

sample_sheet_path = normalize_path(get_input_value(inputs, "SAMPLE_SHEET", DEFAULTS["SAMPLE_SHEET"]))
reads_dir = normalize_path(get_input_value(inputs, "READS_DIR", DEFAULTS["READS_DIR"]))
genome_fasta_path = normalize_path(get_input_value(inputs, "GENOME_FASTA", DEFAULTS["GENOME_FASTA"]))
gene_annotation_path = normalize_path(get_input_value(inputs, "GENE_ANNOTATION", DEFAULTS["GENE_ANNOTATION"]))
contrasts_path = normalize_path(get_input_value(inputs, "CONTRASTS", DEFAULTS["CONTRASTS"]))
gene_sets_path = normalize_path(get_input_value(inputs, "GENE_SETS", DEFAULTS["GENE_SETS"]))

issues = []

for label, path in [
    ("SAMPLE_SHEET", sample_sheet_path),
    ("READS_DIR", reads_dir),
    ("GENOME_FASTA", genome_fasta_path),
    ("GENE_ANNOTATION", gene_annotation_path),
    ("CONTRASTS", contrasts_path),
    ("GENE_SETS", gene_sets_path),
]:
    if label == "READS_DIR":
        if not path.exists() or not path.is_dir():
            add_issue(issues, "ERROR", "INPUT", label, f"Directory does not exist: {path}")
    else:
        if not path.exists() or not path.is_file():
            add_issue(issues, "ERROR", "INPUT", label, f"File does not exist: {path}")

sample_rows = []
sample_summary_rows = []
fastq_summary_rows = []
contrast_summary_rows = []
reference_summary_rows = []
validated_sample_rows = []

sample_conditions = {}
sample_names = set()

if sample_sheet_path.exists():
    sample_fields, sample_rows = read_delimited_table(sample_sheet_path, delimiter=",")

    required_sample_cols = {
        "sample",
        "condition",
        "replicate",
        "read1",
        "read2",
        "library_layout",
        "library_type",
    }

    missing_sample_cols = sorted(required_sample_cols - set(sample_fields))

    for col in missing_sample_cols:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", str(sample_sheet_path), f"Missing required column: {col}")

    for i, row in enumerate(sample_rows, start=2):
        sample = (row.get("sample") or "").strip()
        condition = (row.get("condition") or "").strip()
        replicate = (row.get("replicate") or "").strip()
        read1 = (row.get("read1") or "").strip()
        read2 = (row.get("read2") or "").strip()
        library_layout = (row.get("library_layout") or "").strip()
        library_type = (row.get("library_type") or "").strip()
        assay = (row.get("assay") or "").strip()

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", f"row_{i}", "Missing sample name")
            continue

        if sample in sample_names:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", sample, "Duplicate sample name")

        sample_names.add(sample)

        if not condition:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", sample, "Missing condition")

        sample_conditions[sample] = condition

        if library_layout and library_layout != "paired_end":
            add_issue(
                issues,
                "WARNING",
                "SAMPLE_SHEET",
                sample,
                f"Expected paired_end library_layout for this recipe, found: {library_layout}"
            )

        if library_type and library_type not in {"directional", "nondirectional", "pbat"}:
            add_issue(
                issues,
                "WARNING",
                "SAMPLE_SHEET",
                sample,
                f"Unrecognized bisulfite library_type: {library_type}"
            )

        read1_path = Path(read1)
        read2_path = Path(read2)

        if not read1_path.exists() and reads_dir.exists():
            read1_path = reads_dir / Path(read1).name

        if not read2_path.exists() and reads_dir.exists():
            read2_path = reads_dir / Path(read2).name

        if not read1:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", sample, "Missing read1 path")
        if not read2:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", sample, "Missing read2 path")

        if read1 and not read1_path.exists():
            add_issue(issues, "ERROR", "FASTQ", sample, f"read1 file does not exist: {read1}")

        if read2 and not read2_path.exists():
            add_issue(issues, "ERROR", "FASTQ", sample, f"read2 file does not exist: {read2}")

        sample_summary_rows.append({
            "sample": sample,
            "condition": condition,
            "replicate": replicate,
            "read1": str(read1_path),
            "read2": str(read2_path),
            "library_layout": library_layout,
            "library_type": library_type,
            "assay": assay,
        })

        for mate, fastq_path in [("read1", read1_path), ("read2", read2_path)]:
            summary = inspect_fastq(fastq_path)
            summary["sample"] = sample
            summary["mate"] = mate
            fastq_summary_rows.append(summary)

            if summary["format_status"] == "FAIL":
                add_issue(issues, "ERROR", "FASTQ", f"{sample}:{mate}", summary["message"])
            elif summary["format_status"] == "WARNING":
                add_issue(issues, "WARNING", "FASTQ", f"{sample}:{mate}", summary["message"])

        validated_sample_rows.append({
            "sample": sample,
            "condition": condition,
            "replicate": replicate,
            "read1": str(read1_path),
            "read2": str(read2_path),
            "library_layout": library_layout or "paired_end",
            "library_type": library_type or "directional",
            "assay": assay or "BS-seq",
        })

if not sample_rows and sample_sheet_path.exists():
    add_issue(issues, "ERROR", "SAMPLE_SHEET", str(sample_sheet_path), "Sample sheet contains no sample rows")

if len(set(sample_conditions.values())) < 2 and sample_conditions:
    add_issue(issues, "WARNING", "SAMPLE_SHEET", "condition", "Fewer than two conditions were found")

if genome_fasta_path.exists():
    try:
        fasta_records, total_bases = read_fasta_summary(genome_fasta_path)

        if not fasta_records:
            add_issue(issues, "ERROR", "GENOME_FASTA", str(genome_fasta_path), "No FASTA records found")

        reference_summary_rows.append({
            "resource": "genome_fasta",
            "path": str(genome_fasta_path),
            "records": len(fasta_records),
            "total_bases": total_bases,
            "details": ",".join(f"{row['sequence_name']}:{row['length']}" for row in fasta_records),
            "status": "PASS" if fasta_records else "FAIL",
        })

    except Exception as exc:
        add_issue(issues, "ERROR", "GENOME_FASTA", str(genome_fasta_path), f"Could not parse FASTA: {exc}")

if gene_annotation_path.exists():
    try:
        gtf_summary = summarize_gtf(gene_annotation_path)

        if gtf_summary["feature_rows"] == 0:
            add_issue(issues, "ERROR", "GENE_ANNOTATION", str(gene_annotation_path), "No valid GTF feature rows found")

        if gtf_summary["gene_count"] == 0:
            add_issue(issues, "WARNING", "GENE_ANNOTATION", str(gene_annotation_path), "No gene_id attributes found")

        reference_summary_rows.append({
            "resource": "gene_annotation",
            "path": str(gene_annotation_path),
            "records": gtf_summary["feature_rows"],
            "total_bases": "",
            "details": "features=" + ",".join(
                f"{key}:{value}" for key, value in sorted(gtf_summary["feature_counts"].items())
            ),
            "status": "PASS" if gtf_summary["feature_rows"] > 0 else "FAIL",
        })

    except Exception as exc:
        add_issue(issues, "ERROR", "GENE_ANNOTATION", str(gene_annotation_path), f"Could not parse GTF: {exc}")

contrast_rows = []

if contrasts_path.exists():
    contrast_fields, contrast_rows = read_delimited_table(contrasts_path, delimiter="\t")

    required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
    missing_contrast_cols = sorted(required_contrast_cols - set(contrast_fields))

    for col in missing_contrast_cols:
        add_issue(issues, "ERROR", "CONTRASTS", str(contrasts_path), f"Missing required column: {col}")

    sample_fieldnames = set(sample_rows[0].keys()) if sample_rows else set()

    for i, row in enumerate(contrast_rows, start=2):
        contrast_name = (row.get("contrast_name") or "").strip()
        variable = (row.get("variable") or "").strip()
        numerator = (row.get("numerator") or "").strip()
        denominator = (row.get("denominator") or "").strip()

        if not contrast_name:
            add_issue(issues, "ERROR", "CONTRASTS", f"row_{i}", "Missing contrast_name")

        if variable and variable not in sample_fieldnames:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name or f"row_{i}",
                f"Contrast variable not found in sample sheet: {variable}"
            )

        numerator_samples = []
        denominator_samples = []

        if variable in sample_fieldnames:
            numerator_samples = [
                (sample.get("sample") or "").strip()
                for sample in sample_rows
                if (sample.get(variable) or "").strip() == numerator
            ]
            denominator_samples = [
                (sample.get("sample") or "").strip()
                for sample in sample_rows
                if (sample.get(variable) or "").strip() == denominator
            ]

            if not numerator_samples:
                add_issue(
                    issues,
                    "ERROR",
                    "CONTRASTS",
                    contrast_name,
                    f"No samples found for numerator label '{numerator}' in variable '{variable}'"
                )

            if not denominator_samples:
                add_issue(
                    issues,
                    "ERROR",
                    "CONTRASTS",
                    contrast_name,
                    f"No samples found for denominator label '{denominator}' in variable '{variable}'"
                )

        contrast_summary_rows.append({
            "contrast_name": contrast_name,
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
            "numerator_sample_count": len(numerator_samples),
            "denominator_sample_count": len(denominator_samples),
            "numerator_samples": ",".join(numerator_samples),
            "denominator_samples": ",".join(denominator_samples),
        })

if not contrast_rows and contrasts_path.exists():
    add_issue(issues, "ERROR", "CONTRASTS", str(contrasts_path), "Contrast table contains no contrast rows")

if gene_sets_path.exists():
    try:
        gene_set_rows = parse_gmt(gene_sets_path)

        if not gene_set_rows:
            add_issue(issues, "WARNING", "GENE_SETS", str(gene_sets_path), "No gene sets found")

        failed_gene_sets = [row for row in gene_set_rows if row["status"] != "PASS"]

        if failed_gene_sets:
            add_issue(
                issues,
                "WARNING",
                "GENE_SETS",
                str(gene_sets_path),
                f"{len(failed_gene_sets)} gene-set rows are malformed or empty"
            )

        reference_summary_rows.append({
            "resource": "gene_sets",
            "path": str(gene_sets_path),
            "records": len(gene_set_rows),
            "total_bases": "",
            "details": ",".join(
                f"{row['gene_set']}:{row['gene_count']}"
                for row in gene_set_rows
                if row["gene_set"]
            ),
            "status": "PASS" if gene_set_rows and not failed_gene_sets else "WARNING",
        })

    except Exception as exc:
        add_issue(issues, "ERROR", "GENE_SETS", str(gene_sets_path), f"Could not parse GMT: {exc}")

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

if not issues:
    add_issue(issues, "PASS", "ALL", "", "No BS-seq FASTQ input validation issues found")

write_table(
    VALIDATION_ISSUES,
    issues,
    ["level", "source", "item", "message"],
    delimiter=",",
)

write_table(
    SAMPLE_SUMMARY,
    sample_summary_rows,
    [
        "sample",
        "condition",
        "replicate",
        "read1",
        "read2",
        "library_layout",
        "library_type",
        "assay",
    ],
)

write_table(
    FASTQ_FILE_SUMMARY,
    fastq_summary_rows,
    [
        "sample",
        "mate",
        "path",
        "exists",
        "size_bytes",
        "records_inspected",
        "min_read_length",
        "median_read_length",
        "max_read_length",
        "mean_read_length",
        "format_status",
        "message",
    ],
)

write_table(
    REFERENCE_SUMMARY,
    reference_summary_rows,
    [
        "resource",
        "path",
        "records",
        "total_bases",
        "details",
        "status",
    ],
)

write_table(
    CONTRAST_SUMMARY,
    contrast_summary_rows,
    [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "numerator_sample_count",
        "denominator_sample_count",
        "numerator_samples",
        "denominator_samples",
    ],
)

write_table(
    VALIDATED_SAMPLES,
    validated_sample_rows,
    [
        "sample",
        "condition",
        "replicate",
        "read1",
        "read2",
        "library_layout",
        "library_type",
        "assay",
    ],
)

validated_paths = [
    {"name": "SAMPLE_SHEET", "path": str(sample_sheet_path)},
    {"name": "READS_DIR", "path": str(reads_dir)},
    {"name": "GENOME_FASTA", "path": str(genome_fasta_path)},
    {"name": "GENE_ANNOTATION", "path": str(gene_annotation_path)},
    {"name": "CONTRASTS", "path": str(contrasts_path)},
    {"name": "GENE_SETS", "path": str(gene_sets_path)},
    {"name": "VALIDATED_SAMPLES", "path": str(VALIDATED_SAMPLES)},
]

write_table(
    VALIDATED_PATHS,
    validated_paths,
    ["name", "path"],
)

summary = {
    "status": status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "sample_count": len(validated_sample_rows),
    "condition_count": len(set(row["condition"] for row in validated_sample_rows if row["condition"])),
    "conditions": sorted(set(row["condition"] for row in validated_sample_rows if row["condition"])),
    "fastq_file_count": len(fastq_summary_rows),
    "contrast_count": len(contrast_summary_rows),
    "error_count": error_count,
    "warning_count": warning_count,
    "inputs": {
        "sample_sheet": str(sample_sheet_path),
        "reads_dir": str(reads_dir),
        "genome_fasta": str(genome_fasta_path),
        "gene_annotation": str(gene_annotation_path),
        "contrasts": str(contrasts_path),
        "gene_sets": str(gene_sets_path),
    },
    "outputs": {
        "validation_issues": str(VALIDATION_ISSUES),
        "sample_summary": str(SAMPLE_SUMMARY),
        "fastq_file_summary": str(FASTQ_FILE_SUMMARY),
        "reference_summary": str(REFERENCE_SUMMARY),
        "contrast_summary": str(CONTRAST_SUMMARY),
        "validated_samples": str(VALIDATED_SAMPLES),
        "validated_paths": str(VALIDATED_PATHS),
        "input_summary": str(INPUT_SUMMARY),
        "report": str(REPORT_HTML),
    },
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows = []
for issue in issues:
    issue_rows.append(
        "<tr>"
        f"<td>{escape(issue['level'])}</td>"
        f"<td>{escape(issue['source'])}</td>"
        f"<td>{escape(issue['item'])}</td>"
        f"<td>{escape(issue['message'])}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq FASTQ input validation</title>
</head>
<body>
  <h1>BS-seq FASTQ input validation</h1>
  <ul>
    <li>Status: <code>{escape(status)}</code></li>
    <li>Samples: <code>{len(validated_sample_rows)}</code></li>
    <li>FASTQ files checked: <code>{len(fastq_summary_rows)}</code></li>
    <li>Contrasts: <code>{len(contrast_summary_rows)}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
  </ul>

  <h2>Output files</h2>
  <ul>
    <li><a href="validation_issues.csv">validation_issues.csv</a></li>
    <li><a href="sample_summary.tsv">sample_summary.tsv</a></li>
    <li><a href="fastq_file_summary.tsv">fastq_file_summary.tsv</a></li>
    <li><a href="reference_summary.tsv">reference_summary.tsv</a></li>
    <li><a href="contrast_summary.tsv">contrast_summary.tsv</a></li>
    <li><a href="validated_samples.tsv">validated_samples.tsv</a></li>
    <li><a href="validated_paths.tsv">validated_paths.tsv</a></li>
    <li><a href="input_summary.json">input_summary.json</a></li>
  </ul>

  <h2>Validation issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Level</th>
        <th>Source</th>
        <th>Item</th>
        <th>Message</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_rows)}
    </tbody>
  </table>
</body>
</html>
"""

REPORT_HTML.write_text(html, encoding="utf-8")

print("BS-seq FASTQ input validation complete.")
print(f"Status: {status}")
print(f"Samples: {len(validated_sample_rows)}")
print(f"FASTQ files checked: {len(fastq_summary_rows)}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"BS-seq FASTQ input validation failed. See {VALIDATION_ISSUES}")