#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
from collections import Counter, defaultdict
from pathlib import Path


INPUT_JSON = Path("input.json")
VALIDATED_SAMPLES = Path("validate_bsseq_fastq_inputs/validated_samples.tsv")
OUTDIR = Path("prepare_sample_metadata")

OUTDIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    if not INPUT_JSON.exists():
        return {}
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def detect_delimiter(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
    if "\t" in first and "," not in first:
        return "\t"
    return ","


def read_table(path, delimiter=None):
    if delimiter is None:
        delimiter = detect_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        rows = [dict(row) for row in reader if any((v or "").strip() for v in row.values())]
        fields = list(reader.fieldnames or [])

    return rows, fields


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


def first_nonempty(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value is not None and str(value).strip() != "":
            return str(value).strip()
    return default


def sanitize_sample_id(value):
    value = str(value).strip()
    value = value.replace(" ", "_")
    return "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value)


def add_issue(issues, severity, section, item, message):
    issues.append({
        "severity": severity,
        "section": section,
        "item": item,
        "message": message,
    })


inputs = read_input_json()

sample_sheet_path = Path(get_input_value(inputs, "SAMPLE_SHEET", "input/sample_sheet.csv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

issues = []

if VALIDATED_SAMPLES.exists():
    source_sample_path = VALIDATED_SAMPLES
    sample_rows, sample_fields = read_table(VALIDATED_SAMPLES, delimiter="\t")
else:
    source_sample_path = sample_sheet_path
    if not sample_sheet_path.exists():
        raise SystemExit(f"Sample sheet does not exist: {sample_sheet_path}")
    sample_rows, sample_fields = read_table(sample_sheet_path)

if not sample_rows:
    raise SystemExit(f"Sample metadata source has no rows: {source_sample_path}")

prepared_rows = []
seen_samples = set()

for row_index, row in enumerate(sample_rows, start=2):
    raw_sample = first_nonempty(row, ["sample", "name", "sample_id", "Sample", "Name"])
    sample = sanitize_sample_id(raw_sample)

    condition = first_nonempty(row, ["condition", "sample_type", "group", "treatment"], "NA")
    replicate = first_nonempty(row, ["replicate", "rep", "biological_replicate"], "")
    batch = first_nonempty(row, ["batch", "sequencing_batch"], "")
    read1 = first_nonempty(row, ["read1", "r1", "R1", "fastq_1", "fastq1"])
    read2 = first_nonempty(row, ["read2", "r2", "R2", "fastq_2", "fastq2"])
    library_layout = first_nonempty(row, ["library_layout", "layout"], "paired_end" if read2 else "single_end")
    library_type = first_nonempty(row, ["library_type", "bisulfite_library_type"], "directional")
    assay = first_nonempty(row, ["assay"], "WGBS")

    if not sample:
        add_issue(issues, "ERROR", "sample_sheet", f"row_{row_index}", "Missing sample ID")
        continue

    if sample in seen_samples:
        add_issue(issues, "ERROR", "sample_sheet", sample, "Duplicate sample ID")

    seen_samples.add(sample)

    if raw_sample and sample != raw_sample:
        add_issue(
            issues,
            "WARNING",
            "sample_sheet",
            raw_sample,
            f"Sample ID was normalized to {sample}",
        )

    if not condition or condition == "NA":
        add_issue(issues, "ERROR", "sample_sheet", sample, "Missing condition value")

    if library_layout not in {"paired_end", "single_end"}:
        add_issue(
            issues,
            "WARNING",
            "sample_sheet",
            sample,
            f"Unexpected library_layout '{library_layout}'; expected paired_end or single_end",
        )

    if library_layout == "paired_end" and not read2:
        add_issue(issues, "ERROR", "sample_sheet", sample, "Paired-end sample is missing read2")

    if not read1:
        add_issue(issues, "ERROR", "sample_sheet", sample, "Missing read1 FASTQ path")

    if read1 and not Path(read1).exists():
        add_issue(issues, "ERROR", "sample_sheet", sample, f"read1 file does not exist: {read1}")

    if read2 and not Path(read2).exists():
        add_issue(issues, "ERROR", "sample_sheet", sample, f"read2 file does not exist: {read2}")

    prepared_rows.append({
        "sample": sample,
        "condition": condition,
        "replicate": replicate,
        "batch": batch,
        "read1": read1,
        "read2": read2,
        "library_layout": library_layout,
        "library_type": library_type,
        "assay": assay,
    })

if not prepared_rows:
    raise SystemExit("No valid sample rows could be prepared.")

condition_counts = Counter(row["condition"] for row in prepared_rows)
if len(condition_counts) < 2:
    add_issue(
        issues,
        "WARNING",
        "sample_design",
        "condition",
        "Only one condition is present; differential methylation analysis needs at least two groups",
    )

for condition, count in condition_counts.items():
    if count < 2:
        add_issue(
            issues,
            "WARNING",
            "sample_design",
            condition,
            f"Condition has fewer than two samples: {count}",
        )

contrast_rows = []
standardized_contrasts = []

if not contrasts_path.exists():
    add_issue(issues, "ERROR", "contrasts", str(contrasts_path), "Contrast file does not exist")
else:
    contrast_rows, contrast_fields = read_table(contrasts_path, delimiter="\t")

    if not contrast_rows:
        add_issue(issues, "ERROR", "contrasts", str(contrasts_path), "Contrast file has no rows")

    for idx, row in enumerate(contrast_rows, start=2):
        contrast_name = first_nonempty(row, ["contrast_name", "name", "contrast"], f"contrast_{idx - 1}")
        variable = first_nonempty(row, ["variable", "factor"], "condition")
        numerator = first_nonempty(row, ["numerator", "case", "treated", "group1"])
        denominator = first_nonempty(row, ["denominator", "control", "reference", "group2"])

        if not contrast_name:
            add_issue(issues, "ERROR", "contrasts", f"row_{idx}", "Missing contrast_name")

        if not variable:
            add_issue(issues, "ERROR", "contrasts", contrast_name, "Missing contrast variable")

        if not numerator:
            add_issue(issues, "ERROR", "contrasts", contrast_name, "Missing numerator group")

        if not denominator:
            add_issue(issues, "ERROR", "contrasts", contrast_name, "Missing denominator group")

        if variable != "condition":
            available_values = {row.get(variable, "") for row in prepared_rows}
        else:
            available_values = {row["condition"] for row in prepared_rows}

        if numerator and numerator not in available_values:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                f"Numerator group '{numerator}' is not present in metadata column '{variable}'",
            )

        if denominator and denominator not in available_values:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                f"Denominator group '{denominator}' is not present in metadata column '{variable}'",
            )

        if numerator and denominator and numerator == denominator:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                "Numerator and denominator groups are identical",
            )

        standardized_contrasts.append({
            "contrast_name": contrast_name,
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
        })

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

metadata_fields = [
    "sample",
    "condition",
    "replicate",
    "batch",
    "read1",
    "read2",
    "library_layout",
    "library_type",
    "assay",
]

coldata_fields = [
    "sample",
    "condition",
    "replicate",
    "batch",
    "library_layout",
    "library_type",
    "assay",
]

write_tsv(OUTDIR / "sample_metadata.tsv", prepared_rows, metadata_fields)
write_tsv(OUTDIR / "coldata.tsv", prepared_rows, coldata_fields)
write_tsv(
    OUTDIR / "contrasts.tsv",
    standardized_contrasts,
    ["contrast_name", "variable", "numerator", "denominator"],
)

condition_summary_rows = [
    {
        "condition": condition,
        "sample_count": count,
    }
    for condition, count in sorted(condition_counts.items())
]

write_tsv(
    OUTDIR / "condition_summary.tsv",
    condition_summary_rows,
    ["condition", "sample_count"],
)

write_csv(
    OUTDIR / "design_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
)

sample_groups = defaultdict(list)
for row in prepared_rows:
    sample_groups[row["condition"]].append(row["sample"])

summary = {
    "status": status,
    "source_sample_metadata": str(source_sample_path),
    "source_contrasts": str(contrasts_path),
    "sample_count": len(prepared_rows),
    "condition_count": len(condition_counts),
    "conditions": dict(sorted(condition_counts.items())),
    "contrasts": standardized_contrasts,
    "sample_groups": {key: sorted(value) for key, value in sample_groups.items()},
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "sample_metadata": str(OUTDIR / "sample_metadata.tsv"),
        "coldata": str(OUTDIR / "coldata.tsv"),
        "contrasts": str(OUTDIR / "contrasts.tsv"),
        "condition_summary": str(OUTDIR / "condition_summary.tsv"),
        "design_issues": str(OUTDIR / "design_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "metadata_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in prepared_rows:
    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(row['replicate'])}</td>"
        f"<td>{html.escape(row['batch'])}</td>"
        f"<td>{html.escape(row['library_layout'])}</td>"
        f"<td>{html.escape(row['library_type'])}</td>"
        f"<td>{html.escape(row['assay'])}</td>"
        "</tr>"
    )

contrast_table_rows = []
for row in standardized_contrasts:
    contrast_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['contrast_name'])}</td>"
        f"<td>{html.escape(row['variable'])}</td>"
        f"<td>{html.escape(row['numerator'])}</td>"
        f"<td>{html.escape(row['denominator'])}</td>"
        "</tr>"
    )

if not contrast_table_rows:
    contrast_table_rows.append("<tr><td colspan=\"4\">No contrasts available.</td></tr>")

issue_table_rows = []
for issue in issues:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['section'])}</td>"
        f"<td>{html.escape(issue['item'])}</td>"
        f"<td>{html.escape(issue['message'])}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"4\">No design issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq sample metadata</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq sample metadata</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(prepared_rows)}</code></li>
    <li>Conditions: <code>{len(condition_counts)}</code></li>
    <li>Contrasts: <code>{len(standardized_contrasts)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Samples</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Replicate</th>
        <th>Batch</th>
        <th>Library layout</th>
        <th>Library type</th>
        <th>Assay</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_table_rows)}
    </tbody>
  </table>

  <h2>Contrasts</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Variable</th>
        <th>Numerator</th>
        <th>Denominator</th>
      </tr>
    </thead>
    <tbody>
      {''.join(contrast_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Section</th>
        <th>Item</th>
        <th>Message</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="sample_metadata.tsv">sample_metadata.tsv</a></li>
    <li><a href="coldata.tsv">coldata.tsv</a></li>
    <li><a href="contrasts.tsv">contrasts.tsv</a></li>
    <li><a href="condition_summary.tsv">condition_summary.tsv</a></li>
    <li><a href="design_issues.csv">design_issues.csv</a></li>
    <li><a href="metadata_summary.json">metadata_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("Prepared BS-seq sample metadata.")
print(f"Status: {status}")
print(f"Samples: {len(prepared_rows)}")
print(f"Conditions: {len(condition_counts)}")
print(f"Contrasts: {len(standardized_contrasts)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Sample metadata preparation failed. See {OUTDIR / 'design_issues.csv'}")