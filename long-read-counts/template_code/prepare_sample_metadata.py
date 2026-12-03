#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

COLDATA_OUT = OUTDIR / "coldata.tsv"
SAMPLE_METADATA_OUT = OUTDIR / "sample_metadata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
CONTRAST_SAMPLE_SUMMARY_OUT = OUTDIR / "contrast_sample_summary.tsv"
METADATA_GROUP_SUMMARY_OUT = OUTDIR / "metadata_group_summary.tsv"
PREPARED_PATHS_OUT = OUTDIR / "prepared_paths.tsv"
METADATA_ISSUES_OUT = OUTDIR / "metadata_issues.csv"
SUMMARY_JSON = OUTDIR / "metadata_summary.json"
REPORT_HTML = OUTDIR / "report.html"


def get_input_value(inputs, key, default=None):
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
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def clean_row(row, fieldnames):
    return {field: row.get(field, "") for field in fieldnames}


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def read_table(path, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            raise SystemExit(f"Required table does not exist: {path}")
        return [], []

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def add_issue(issues, level, source, row, message):
    issues.append({
        "level": level,
        "source": source,
        "row": row,
        "message": message,
    })


inputs = read_input_json()

metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

metadata_fields, metadata_rows = read_table(metadata_path, required=True)
contrast_fields, contrast_rows = read_table(contrasts_path, required=True)

issues = []

if not metadata_rows:
    raise SystemExit("Sample metadata contains no rows.")

sample_col = "sample" if "sample" in metadata_fields else metadata_fields[0]

condition_col = None
for candidate in ["condition", "sample_type", "group", "treatment"]:
    if candidate in metadata_fields:
        condition_col = candidate
        break

if condition_col is None:
    raise SystemExit(
        "Sample metadata must contain one of these columns: condition, sample_type, group, treatment"
    )

output_fields = ["sample"]

for field in metadata_fields:
    if field == sample_col:
        continue
    if field not in output_fields:
        output_fields.append(field)

if "condition" not in output_fields:
    output_fields.append("condition")

clean_rows = []
seen_samples = set()

for row_number, row in enumerate(metadata_rows, start=2):
    sample = row.get(sample_col, "").strip()
    condition = row.get(condition_col, "").strip()

    if not sample:
        add_issue(issues, "ERROR", "sample_metadata", row_number, "Missing sample ID")
        continue

    if sample in seen_samples:
        add_issue(issues, "ERROR", "sample_metadata", row_number, f"Duplicate sample ID: {sample}")
        continue

    if not condition:
        add_issue(issues, "ERROR", sample, row_number, "Missing condition/group value")

    clean_row_out = {"sample": sample}

    for field in output_fields:
        if field == "sample":
            continue
        if field == "condition":
            clean_row_out[field] = condition
        else:
            clean_row_out[field] = row.get(field, "").strip()

    clean_rows.append(clean_row_out)
    seen_samples.add(sample)

if not clean_rows:
    raise SystemExit("No valid sample metadata rows could be prepared.")

metadata_values = {
    field: {row.get(field, "").strip() for row in clean_rows if row.get(field, "").strip()}
    for field in output_fields
}

required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_cols = required_contrast_cols - set(contrast_fields)

if missing_contrast_cols:
    raise SystemExit(
        "Contrast table missing required columns: "
        + ", ".join(sorted(missing_contrast_cols))
    )

clean_contrasts = []
contrast_summary_rows = []
seen_contrasts = set()

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = row.get("contrast_name", "").strip()
    variable = row.get("variable", "").strip()
    numerator = row.get("numerator", "").strip()
    denominator = row.get("denominator", "").strip()

    if not contrast_name:
        add_issue(issues, "ERROR", "contrasts", row_number, "Missing contrast_name")
        continue

    if contrast_name in seen_contrasts:
        add_issue(issues, "ERROR", "contrasts", row_number, f"Duplicate contrast_name: {contrast_name}")
        continue

    if not variable:
        add_issue(issues, "ERROR", contrast_name, row_number, "Missing contrast variable")
        continue

    if variable not in output_fields:
        add_issue(
            issues,
            "ERROR",
            contrast_name,
            row_number,
            f"Contrast variable is not present in prepared metadata: {variable}",
        )
        continue

    if numerator not in metadata_values.get(variable, set()):
        add_issue(
            issues,
            "ERROR",
            contrast_name,
            row_number,
            f"Numerator value not found in metadata column {variable}: {numerator}",
        )

    if denominator not in metadata_values.get(variable, set()):
        add_issue(
            issues,
            "ERROR",
            contrast_name,
            row_number,
            f"Denominator value not found in metadata column {variable}: {denominator}",
        )

    numerator_samples = [
        sample_row["sample"]
        for sample_row in clean_rows
        if sample_row.get(variable, "") == numerator
    ]

    denominator_samples = [
        sample_row["sample"]
        for sample_row in clean_rows
        if sample_row.get(variable, "") == denominator
    ]

    if len(numerator_samples) < 2:
        add_issue(
            issues,
            "WARNING",
            contrast_name,
            row_number,
            f"Numerator group has fewer than two samples: {numerator}",
        )

    if len(denominator_samples) < 2:
        add_issue(
            issues,
            "WARNING",
            contrast_name,
            row_number,
            f"Denominator group has fewer than two samples: {denominator}",
        )

    clean_contrasts.append({
        "contrast_name": contrast_name,
        "variable": variable,
        "numerator": numerator,
        "denominator": denominator,
    })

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

    seen_contrasts.add(contrast_name)

if not clean_contrasts:
    add_issue(issues, "ERROR", "contrasts", "", "No usable contrasts were prepared")

group_summary_rows = []

for field in output_fields:
    if field == "sample":
        continue

    counts = {}
    for row in clean_rows:
        value = row.get(field, "")
        if value:
            counts[value] = counts.get(value, 0) + 1

    for value, count in sorted(counts.items()):
        group_summary_rows.append({
            "column": field,
            "value": value,
            "sample_count": count,
        })

write_tsv(COLDATA_OUT, clean_rows, output_fields)
write_tsv(SAMPLE_METADATA_OUT, clean_rows, output_fields)
write_tsv(CONTRASTS_OUT, clean_contrasts, ["contrast_name", "variable", "numerator", "denominator"])
write_tsv(
    CONTRAST_SAMPLE_SUMMARY_OUT,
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
write_tsv(
    METADATA_GROUP_SUMMARY_OUT,
    group_summary_rows,
    ["column", "value", "sample_count"],
)

with PREPARED_PATHS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["COLDATA", str(COLDATA_OUT)])
    writer.writerow(["SAMPLE_METADATA", str(SAMPLE_METADATA_OUT)])
    writer.writerow(["CONTRASTS", str(CONTRASTS_OUT)])
    writer.writerow(["CONTRAST_SAMPLE_SUMMARY", str(CONTRAST_SAMPLE_SUMMARY_OUT)])
    writer.writerow(["METADATA_GROUP_SUMMARY", str(METADATA_GROUP_SUMMARY_OUT)])

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "row": "",
        "message": "No metadata preparation issues found",
    })

write_csv(METADATA_ISSUES_OUT, issues, ["level", "source", "row", "message"])

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

summary = {
    "status": status,
    "input_sample_metadata": str(metadata_path),
    "input_contrasts": str(contrasts_path),
    "sample_count": len(clean_rows),
    "contrast_count": len(clean_contrasts),
    "metadata_columns": output_fields,
    "conditions": sorted(metadata_values.get("condition", set())),
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "coldata": str(COLDATA_OUT),
        "sample_metadata": str(SAMPLE_METADATA_OUT),
        "contrasts": str(CONTRASTS_OUT),
        "contrast_sample_summary": str(CONTRAST_SAMPLE_SUMMARY_OUT),
        "metadata_group_summary": str(METADATA_GROUP_SUMMARY_OUT),
        "prepared_paths": str(PREPARED_PATHS_OUT),
        "metadata_issues": str(METADATA_ISSUES_OUT),
        "summary": str(SUMMARY_JSON),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_rows_html = []
for row in clean_rows:
    sample_rows_html.append(
        "<tr>"
        f"<td>{html.escape(row.get('sample', ''))}</td>"
        f"<td>{html.escape(row.get('condition', ''))}</td>"
        f"<td>{html.escape(row.get('replicate', ''))}</td>"
        f"<td>{html.escape(row.get('batch', ''))}</td>"
        "</tr>"
    )

issue_rows_html = []
for issue in issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(issue['level']))}</td>"
        f"<td>{html.escape(str(issue['source']))}</td>"
        f"<td>{html.escape(str(issue['row']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read isoform sample metadata</title>
</head>
<body>
  <h1>Long-read isoform sample metadata</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Samples</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr>
      <th>Sample</th>
      <th>Condition</th>
      <th>Replicate</th>
      <th>Batch</th>
    </tr>
    {''.join(sample_rows_html)}
  </table>

  <h2>Issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr><th>Level</th><th>Source</th><th>Row</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="coldata.tsv">coldata.tsv</a></li>
    <li><a href="sample_metadata.tsv">sample_metadata.tsv</a></li>
    <li><a href="contrasts.tsv">contrasts.tsv</a></li>
    <li><a href="contrast_sample_summary.tsv">contrast_sample_summary.tsv</a></li>
    <li><a href="metadata_group_summary.tsv">metadata_group_summary.tsv</a></li>
    <li><a href="prepared_paths.tsv">prepared_paths.tsv</a></li>
    <li><a href="metadata_issues.csv">metadata_issues.csv</a></li>
    <li><a href="metadata_summary.json">metadata_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Prepared long-read isoform sample metadata.")
print(f"Status: {status}")
print(f"Samples: {len(clean_rows)}")
print(f"Contrasts: {len(clean_contrasts)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Sample metadata preparation failed. See prepare_sample_metadata/metadata_issues.csv"
    )