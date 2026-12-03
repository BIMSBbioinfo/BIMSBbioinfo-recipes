#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("validate_methylation_count_data")

TABLE_DIR = Path("build_methylation_count_and_percentage_tables")
METHYLATED_MATRIX = TABLE_DIR / "methylated_counts_matrix.tsv"
UNMETHYLATED_MATRIX = TABLE_DIR / "unmethylated_counts_matrix.tsv"
TOTAL_MATRIX = TABLE_DIR / "total_coverage_matrix.tsv"
PERCENT_MATRIX = TABLE_DIR / "percent_methylation_matrix.tsv"
CYTOSINE_ANNOTATION = TABLE_DIR / "cytosine_annotation.tsv"
LONG_TABLE = TABLE_DIR / "methylation_long_table.tsv"
SAMPLE_SUMMARY = TABLE_DIR / "sample_methylation_summary.tsv"
CONTEXT_SUMMARY = TABLE_DIR / "context_methylation_summary.tsv"
COLDATA = TABLE_DIR / "coldata.tsv"
CONTRASTS = TABLE_DIR / "contrasts.tsv"

MIN_VALID_SAMPLES_PER_CYTOSINE = 2
MIN_TOTAL_COVERAGE_FOR_TEST = 5

OUTDIR.mkdir(parents=True, exist_ok=True)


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


def add_issue(issues, severity, section, item, message):
    issues.append({
        "severity": severity,
        "section": section,
        "item": item,
        "message": message,
    })


def parse_float(value):
    value = str(value).strip()
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_intlike(value):
    numeric = parse_float(value)
    if numeric is None:
        return None
    rounded = round(numeric)
    if abs(numeric - rounded) > 1e-8:
        return None
    return int(rounded)


def load_matrix(path, value_type, issues):
    if not path.exists():
        add_issue(issues, "ERROR", "matrix", str(path), "Matrix file does not exist")
        return [], [], {}

    rows, fields = read_tsv(path)

    if not fields or fields[0] != "cytosine_id":
        add_issue(issues, "ERROR", "matrix", str(path), "First column must be cytosine_id")
        return rows, fields, {}

    sample_columns = fields[1:]
    if not sample_columns:
        add_issue(issues, "ERROR", "matrix", str(path), "Matrix has no sample columns")

    data = {}
    seen = set()

    for row_index, row in enumerate(rows, start=2):
        cytosine_id = row.get("cytosine_id", "").strip()

        if not cytosine_id:
            add_issue(issues, "ERROR", "matrix", str(path), f"Row {row_index} has empty cytosine_id")
            continue

        if cytosine_id in seen:
            add_issue(issues, "ERROR", "matrix", str(path), f"Duplicate cytosine_id: {cytosine_id}")
            continue

        seen.add(cytosine_id)
        data[cytosine_id] = {}

        for sample in sample_columns:
            raw_value = row.get(sample, "").strip()

            if raw_value == "":
                data[cytosine_id][sample] = None
                continue

            if value_type == "integer":
                value = parse_intlike(raw_value)
                if value is None:
                    add_issue(
                        issues,
                        "ERROR",
                        "matrix",
                        str(path),
                        f"Non-integer value for {sample}, {cytosine_id}: {raw_value}",
                    )
                    continue
            else:
                value = parse_float(raw_value)
                if value is None:
                    add_issue(
                        issues,
                        "ERROR",
                        "matrix",
                        str(path),
                        f"Non-numeric value for {sample}, {cytosine_id}: {raw_value}",
                    )
                    continue

            if value < 0:
                add_issue(
                    issues,
                    "ERROR",
                    "matrix",
                    str(path),
                    f"Negative value for {sample}, {cytosine_id}: {raw_value}",
                )

            data[cytosine_id][sample] = value

    return rows, fields, data


issues = []

for path in [
    METHYLATED_MATRIX,
    UNMETHYLATED_MATRIX,
    TOTAL_MATRIX,
    PERCENT_MATRIX,
    CYTOSINE_ANNOTATION,
    LONG_TABLE,
    SAMPLE_SUMMARY,
    CONTEXT_SUMMARY,
    COLDATA,
    CONTRASTS,
]:
    if not path.exists():
        add_issue(issues, "ERROR", "input_file", str(path), "Required input file is missing")

methylated_rows, methylated_fields, methylated = load_matrix(
    METHYLATED_MATRIX,
    "integer",
    issues,
)

unmethylated_rows, unmethylated_fields, unmethylated = load_matrix(
    UNMETHYLATED_MATRIX,
    "integer",
    issues,
)

total_rows, total_fields, total_coverage = load_matrix(
    TOTAL_MATRIX,
    "integer",
    issues,
)

percent_rows, percent_fields, percent_methylation = load_matrix(
    PERCENT_MATRIX,
    "numeric",
    issues,
)

sample_columns = methylated_fields[1:] if methylated_fields else []
cytosine_order = [row["cytosine_id"] for row in methylated_rows if row.get("cytosine_id")]

for name, fields in [
    ("unmethylated_counts_matrix", unmethylated_fields),
    ("total_coverage_matrix", total_fields),
    ("percent_methylation_matrix", percent_fields),
]:
    if fields and fields != methylated_fields:
        add_issue(
            issues,
            "ERROR",
            "matrix",
            name,
            "Sample columns do not match methylated_counts_matrix.tsv",
        )

for name, rows in [
    ("unmethylated_counts_matrix", unmethylated_rows),
    ("total_coverage_matrix", total_rows),
    ("percent_methylation_matrix", percent_rows),
]:
    ids = [row.get("cytosine_id", "") for row in rows]
    if ids != cytosine_order:
        add_issue(
            issues,
            "ERROR",
            "matrix",
            name,
            "Cytosine row order does not match methylated_counts_matrix.tsv",
        )

cytosine_annotation_rows = []
cytosine_annotation_fields = []
if CYTOSINE_ANNOTATION.exists():
    cytosine_annotation_rows, cytosine_annotation_fields = read_tsv(CYTOSINE_ANNOTATION)
    required = {"cytosine_id", "contig", "start", "end", "context"}
    missing = required - set(cytosine_annotation_fields)
    if missing:
        add_issue(
            issues,
            "ERROR",
            "cytosine_annotation",
            str(CYTOSINE_ANNOTATION),
            "Missing columns: " + ", ".join(sorted(missing)),
        )

annotation_ids = {row.get("cytosine_id", "") for row in cytosine_annotation_rows}
missing_annotation = [cytosine_id for cytosine_id in cytosine_order if cytosine_id not in annotation_ids]
if missing_annotation:
    add_issue(
        issues,
        "ERROR",
        "cytosine_annotation",
        "cytosine_id",
        f"{len(missing_annotation)} cytosines are missing from cytosine_annotation.tsv",
    )

coldata_rows = []
coldata_fields = []
metadata_samples = []
conditions = {}

if COLDATA.exists():
    coldata_rows, coldata_fields = read_tsv(COLDATA)

    if "sample" not in coldata_fields:
        add_issue(issues, "ERROR", "metadata", str(COLDATA), "Missing sample column")

    if "condition" not in coldata_fields:
        add_issue(issues, "ERROR", "metadata", str(COLDATA), "Missing condition column")

    for row in coldata_rows:
        sample = row.get("sample", "").strip()
        condition = row.get("condition", "").strip()

        if not sample:
            add_issue(issues, "ERROR", "metadata", str(COLDATA), "Empty sample ID in coldata")
            continue

        metadata_samples.append(sample)
        conditions[sample] = condition

    if len(metadata_samples) != len(set(metadata_samples)):
        add_issue(issues, "ERROR", "metadata", str(COLDATA), "Duplicate samples in coldata.tsv")

    matrix_sample_set = set(sample_columns)
    metadata_sample_set = set(metadata_samples)

    missing_from_matrix = sorted(metadata_sample_set - matrix_sample_set)
    extra_in_matrix = sorted(matrix_sample_set - metadata_sample_set)

    if missing_from_matrix:
        add_issue(
            issues,
            "ERROR",
            "metadata",
            str(COLDATA),
            "Metadata samples missing from matrices: " + ", ".join(missing_from_matrix),
        )

    if extra_in_matrix:
        add_issue(
            issues,
            "ERROR",
            "metadata",
            str(COLDATA),
            "Matrix samples missing from metadata: " + ", ".join(extra_in_matrix),
        )

contrast_rows = []
contrast_fields = []

if CONTRASTS.exists():
    contrast_rows, contrast_fields = read_tsv(CONTRASTS)
    required = {"contrast_name", "variable", "numerator", "denominator"}
    missing = required - set(contrast_fields)

    if missing:
        add_issue(
            issues,
            "ERROR",
            "contrasts",
            str(CONTRASTS),
            "Missing columns: " + ", ".join(sorted(missing)),
        )

    for row in contrast_rows:
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()

        if not contrast_name:
            add_issue(issues, "ERROR", "contrasts", str(CONTRASTS), "Contrast row has no contrast_name")

        if variable not in coldata_fields:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                f"Contrast variable '{variable}' is not present in coldata.tsv",
            )
            continue

        values = {row.get(variable, "").strip() for row in coldata_rows}

        if numerator not in values:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                f"Numerator '{numerator}' is not present in metadata column '{variable}'",
            )

        if denominator not in values:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                f"Denominator '{denominator}' is not present in metadata column '{variable}'",
            )

        if numerator and denominator and numerator == denominator:
            add_issue(
                issues,
                "ERROR",
                "contrasts",
                contrast_name,
                "Numerator and denominator are identical",
            )

validation_rows = []
valid_cytosine_ids = []

for cytosine_id in cytosine_order:
    valid_samples = 0
    samples_5x = 0
    samples_10x = 0
    total_methylated = 0
    total_unmethylated = 0
    total_depth = 0
    internal_errors = 0

    for sample in sample_columns:
        m = methylated.get(cytosine_id, {}).get(sample)
        u = unmethylated.get(cytosine_id, {}).get(sample)
        t = total_coverage.get(cytosine_id, {}).get(sample)
        p = percent_methylation.get(cytosine_id, {}).get(sample)

        if m is None and u is None and t is None and p is None:
            continue

        if m is None or u is None or t is None:
            add_issue(
                issues,
                "ERROR",
                "matrix_consistency",
                cytosine_id,
                f"Missing count value for sample {sample}",
            )
            internal_errors += 1
            continue

        if m + u != t:
            add_issue(
                issues,
                "ERROR",
                "matrix_consistency",
                cytosine_id,
                f"Methylated + unmethylated != total for sample {sample}",
            )
            internal_errors += 1

        if t > 0:
            expected_percent = (m / t) * 100.0
            if p is not None and abs(p - expected_percent) > 0.01:
                add_issue(
                    issues,
                    "ERROR",
                    "matrix_consistency",
                    cytosine_id,
                    f"Percent methylation inconsistent for sample {sample}",
                )
                internal_errors += 1

            valid_samples += 1
            total_methylated += m
            total_unmethylated += u
            total_depth += t

            if t >= 5:
                samples_5x += 1
            if t >= 10:
                samples_10x += 1

    valid_for_testing = (
        internal_errors == 0
        and valid_samples >= MIN_VALID_SAMPLES_PER_CYTOSINE
        and samples_5x >= MIN_VALID_SAMPLES_PER_CYTOSINE
    )

    if valid_for_testing:
        valid_cytosine_ids.append(cytosine_id)

    validation_rows.append({
        "cytosine_id": cytosine_id,
        "valid_samples": valid_samples,
        "samples_5x": samples_5x,
        "samples_10x": samples_10x,
        "total_methylated_count": total_methylated,
        "total_unmethylated_count": total_unmethylated,
        "total_coverage": total_depth,
        "mean_coverage": round(total_depth / valid_samples, 6) if valid_samples else "",
        "pooled_methylation_percentage": round((total_methylated / total_depth) * 100.0, 6) if total_depth else "",
        "valid_for_testing": "yes" if valid_for_testing else "no",
    })

valid_set = set(valid_cytosine_ids)

validated_methylated_rows = [
    row for row in methylated_rows
    if row.get("cytosine_id") in valid_set
]

validated_unmethylated_rows = [
    row for row in unmethylated_rows
    if row.get("cytosine_id") in valid_set
]

validated_total_rows = [
    row for row in total_rows
    if row.get("cytosine_id") in valid_set
]

validated_percent_rows = [
    row for row in percent_rows
    if row.get("cytosine_id") in valid_set
]

validated_annotation_rows = [
    row for row in cytosine_annotation_rows
    if row.get("cytosine_id") in valid_set
]

write_tsv(
    OUTDIR / "validated_methylated_counts_matrix.tsv",
    validated_methylated_rows,
    methylated_fields,
)

write_tsv(
    OUTDIR / "validated_unmethylated_counts_matrix.tsv",
    validated_unmethylated_rows,
    unmethylated_fields,
)

write_tsv(
    OUTDIR / "validated_total_coverage_matrix.tsv",
    validated_total_rows,
    total_fields,
)

write_tsv(
    OUTDIR / "validated_percent_methylation_matrix.tsv",
    validated_percent_rows,
    percent_fields,
)

write_tsv(
    OUTDIR / "validated_cytosine_annotation.tsv",
    validated_annotation_rows,
    cytosine_annotation_fields,
)

if coldata_rows:
    write_tsv(OUTDIR / "coldata.tsv", coldata_rows, coldata_fields)

if contrast_rows:
    write_tsv(OUTDIR / "contrasts.tsv", contrast_rows, contrast_fields)

if LONG_TABLE.exists():
    long_rows, long_fields = read_tsv(LONG_TABLE)
    validated_long_rows = [
        row for row in long_rows
        if row.get("cytosine_id") in valid_set
    ]
    write_tsv(OUTDIR / "validated_methylation_long_table.tsv", validated_long_rows, long_fields)

if SAMPLE_SUMMARY.exists():
    sample_summary_rows, sample_summary_fields = read_tsv(SAMPLE_SUMMARY)
    write_tsv(OUTDIR / "sample_methylation_summary.tsv", sample_summary_rows, sample_summary_fields)

if CONTEXT_SUMMARY.exists():
    context_summary_rows, context_summary_fields = read_tsv(CONTEXT_SUMMARY)
    write_tsv(OUTDIR / "context_methylation_summary.tsv", context_summary_rows, context_summary_fields)

write_tsv(
    OUTDIR / "cytosine_validation_summary.tsv",
    validation_rows,
    [
        "cytosine_id",
        "valid_samples",
        "samples_5x",
        "samples_10x",
        "total_methylated_count",
        "total_unmethylated_count",
        "total_coverage",
        "mean_coverage",
        "pooled_methylation_percentage",
        "valid_for_testing",
    ],
)

write_csv(
    OUTDIR / "validation_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
)

sample_validation_rows = []
for sample in sample_columns:
    covered = 0
    covered_5x = 0
    covered_10x = 0
    total_depth = 0
    methylated_depth = 0

    for cytosine_id in cytosine_order:
        t = total_coverage.get(cytosine_id, {}).get(sample)
        m = methylated.get(cytosine_id, {}).get(sample)

        if t is None:
            continue

        covered += 1
        total_depth += t
        methylated_depth += m or 0

        if t >= 5:
            covered_5x += 1
        if t >= 10:
            covered_10x += 1

    sample_validation_rows.append({
        "sample": sample,
        "condition": conditions.get(sample, ""),
        "covered_cytosines": covered,
        "covered_cytosines_5x": covered_5x,
        "covered_cytosines_10x": covered_10x,
        "mean_coverage": round(total_depth / covered, 6) if covered else "",
        "global_methylation_percentage": round((methylated_depth / total_depth) * 100.0, 6) if total_depth else "",
    })

write_tsv(
    OUTDIR / "sample_validation_summary.tsv",
    sample_validation_rows,
    [
        "sample",
        "condition",
        "covered_cytosines",
        "covered_cytosines_5x",
        "covered_cytosines_10x",
        "mean_coverage",
        "global_methylation_percentage",
    ],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

summary = {
    "status": status,
    "sample_count": len(sample_columns),
    "cytosine_count": len(cytosine_order),
    "valid_cytosine_count": len(valid_cytosine_ids),
    "min_valid_samples_per_cytosine": MIN_VALID_SAMPLES_PER_CYTOSINE,
    "min_total_coverage_for_test": MIN_TOTAL_COVERAGE_FOR_TEST,
    "contrast_count": len(contrast_rows),
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "validated_methylated_counts_matrix": str(OUTDIR / "validated_methylated_counts_matrix.tsv"),
        "validated_unmethylated_counts_matrix": str(OUTDIR / "validated_unmethylated_counts_matrix.tsv"),
        "validated_total_coverage_matrix": str(OUTDIR / "validated_total_coverage_matrix.tsv"),
        "validated_percent_methylation_matrix": str(OUTDIR / "validated_percent_methylation_matrix.tsv"),
        "validated_cytosine_annotation": str(OUTDIR / "validated_cytosine_annotation.tsv"),
        "cytosine_validation_summary": str(OUTDIR / "cytosine_validation_summary.tsv"),
        "sample_validation_summary": str(OUTDIR / "sample_validation_summary.tsv"),
        "validation_issues": str(OUTDIR / "validation_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "validated_methylation_data_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in sample_validation_rows:
    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines_5x']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines_10x']))}</td>"
        f"<td>{html.escape(str(row['mean_coverage']))}</td>"
        f"<td>{html.escape(str(row['global_methylation_percentage']))}</td>"
        "</tr>"
    )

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
    issue_table_rows.append("<tr><td colspan=\"4\">No methylation count validation issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq methylation count validation</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq methylation count validation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(sample_columns)}</code></li>
    <li>Cytosines: <code>{len(cytosine_order)}</code></li>
    <li>Valid cytosines for downstream testing: <code>{len(valid_cytosine_ids)}</code></li>
    <li>Contrasts: <code>{len(contrast_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Sample coverage summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Covered cytosines</th>
        <th>Covered cytosines 5x</th>
        <th>Covered cytosines 10x</th>
        <th>Mean coverage</th>
        <th>Global methylation (%)</th>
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
    <li><a href="validated_methylated_counts_matrix.tsv">validated_methylated_counts_matrix.tsv</a></li>
    <li><a href="validated_unmethylated_counts_matrix.tsv">validated_unmethylated_counts_matrix.tsv</a></li>
    <li><a href="validated_total_coverage_matrix.tsv">validated_total_coverage_matrix.tsv</a></li>
    <li><a href="validated_percent_methylation_matrix.tsv">validated_percent_methylation_matrix.tsv</a></li>
    <li><a href="validated_cytosine_annotation.tsv">validated_cytosine_annotation.tsv</a></li>
    <li><a href="validated_methylation_long_table.tsv">validated_methylation_long_table.tsv</a></li>
    <li><a href="cytosine_validation_summary.tsv">cytosine_validation_summary.tsv</a></li>
    <li><a href="sample_validation_summary.tsv">sample_validation_summary.tsv</a></li>
    <li><a href="validation_issues.csv">validation_issues.csv</a></li>
    <li><a href="validated_methylation_data_manifest.json">validated_methylation_data_manifest.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq methylation count data validation complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_columns)}")
print(f"Cytosines: {len(cytosine_order)}")
print(f"Valid cytosines for testing: {len(valid_cytosine_ids)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"BS-seq methylation count validation failed. See {OUTDIR / 'validation_issues.csv'}"
    )