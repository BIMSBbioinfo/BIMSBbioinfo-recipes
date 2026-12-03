#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
from pathlib import Path


OUTDIR = Path("validate_ripseq_count_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

DEFAULT_RAW_COUNTS = Path("collate_rip_count_matrix/raw_counts.tsv")
DEFAULT_RIP_COUNTS = Path("collate_rip_count_matrix/rip_counts.tsv")
DEFAULT_SAMPLE_METADATA = Path("collate_rip_count_matrix/sample_metadata.tsv")
DEFAULT_COLDATA = Path("collate_rip_count_matrix/coldata.tsv")
DEFAULT_CONTRASTS = Path("collate_rip_count_matrix/contrasts.tsv")

FALLBACK_SAMPLE_METADATA = Path("prepare_sample_metadata/sample_metadata.tsv")
FALLBACK_COLDATA = Path("prepare_sample_metadata/coldata.tsv")
FALLBACK_CONTRASTS = Path("prepare_sample_metadata/contrasts.tsv")

COUNT_METADATA_COLUMNS = {
    "feature_id",
    "gene_id",
    "gene_name",
    "symbol",
    "description",
    "gene_biotype",
    "gene_length",
}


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
        return {}

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def sniff_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def add_issue(issues, severity, source, row, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "row": row,
        "issue": issue,
    })


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_table(path, label, issues, required=True):
    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, "", f"File does not exist: {path}")
        return [], []

    delimiter = sniff_delimiter(path)

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                add_issue(issues, "ERROR", label, "", "Table has no header")
                return [], []

            rows = [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]

            return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "ERROR", label, "", f"Could not read table: {exc}")
        return [], []


def choose_existing(*paths):
    for path in paths:
        if path is not None and Path(path).exists():
            return Path(path)

    for path in paths:
        if path is not None:
            return Path(path)

    return Path("")


def parse_count_value(value, feature_id, sample, row_number, issues):
    try:
        numeric = float(value)
    except ValueError:
        add_issue(
            issues,
            "ERROR",
            "COUNT_MATRIX",
            row_number,
            f"Non-numeric count for feature {feature_id}, sample {sample}: {value}",
        )
        return None

    if numeric < 0:
        add_issue(
            issues,
            "ERROR",
            "COUNT_MATRIX",
            row_number,
            f"Negative count for feature {feature_id}, sample {sample}: {value}",
        )
        return None

    rounded = int(round(numeric))

    if abs(numeric - rounded) > 1e-8:
        add_issue(
            issues,
            "ERROR",
            "COUNT_MATRIX",
            row_number,
            f"Non-integer count for feature {feature_id}, sample {sample}: {value}",
        )
        return None

    return rounded


def sample_count_by_group(metadata_rows, variable, group_value, subset_variable="", subset_value=""):
    rows = metadata_rows

    if subset_variable:
        rows = [
            row for row in rows
            if row.get(subset_variable, "") == subset_value
        ]

    return sum(1 for row in rows if row.get(variable, "") == group_value)


def build_legacy_issue_rows(report_issues):
    legacy_rows = []

    for issue in report_issues:
        message = issue["issue"]

        if str(issue.get("row", "")):
            message = f"row {issue['row']}: {message}"

        legacy_rows.append({
            "severity": issue["severity"],
            "input": issue["source"],
            "issue": message,
        })

    return legacy_rows


inputs = read_input_json()
issues = []

input_count_matrix = Path(get_input_value(inputs, "COUNT_MATRIX", "input/rip_counts.tsv"))
input_sample_metadata = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
input_coldata = Path(get_input_value(inputs, "COLDATA", str(input_sample_metadata)))
input_contrasts = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

raw_counts_path = choose_existing(DEFAULT_RAW_COUNTS, input_count_matrix)
rip_counts_path = DEFAULT_RIP_COUNTS
sample_metadata_path = choose_existing(DEFAULT_SAMPLE_METADATA, FALLBACK_SAMPLE_METADATA, input_sample_metadata)
coldata_path = choose_existing(DEFAULT_COLDATA, FALLBACK_COLDATA, input_coldata, sample_metadata_path)
contrasts_path = choose_existing(DEFAULT_CONTRASTS, FALLBACK_CONTRASTS, input_contrasts)

count_fields, count_rows = read_table(raw_counts_path, "COUNT_MATRIX", issues)
metadata_fields, metadata_rows = read_table(sample_metadata_path, "SAMPLE_METADATA", issues)
coldata_fields, coldata_rows = read_table(coldata_path, "COLDATA", issues)
contrast_fields, contrast_rows = read_table(contrasts_path, "CONTRASTS", issues)

if count_fields:
    feature_col = None

    for candidate in ["feature_id", "gene_id"]:
        if candidate in count_fields:
            feature_col = candidate
            break

    if feature_col is None:
        feature_col = count_fields[0]
        add_issue(
            issues,
            "WARNING",
            "COUNT_MATRIX",
            "",
            f"No feature_id/gene_id column found; using first column as feature identifier: {feature_col}",
        )

    count_sample_cols = [
        field for field in count_fields
        if field != feature_col and field.lower() not in COUNT_METADATA_COLUMNS
    ]

    if not count_sample_cols:
        add_issue(
            issues,
            "ERROR",
            "COUNT_MATRIX",
            "",
            "Count matrix has no sample count columns",
        )

    seen_features = set()
    all_zero_features = 0
    total_features = 0
    total_counts_by_sample = {sample: 0 for sample in count_sample_cols}
    detected_features_by_sample = {sample: 0 for sample in count_sample_cols}

    for row_index, row in enumerate(count_rows, start=2):
        feature_id = row.get(feature_col, "").strip()

        if not feature_id:
            add_issue(issues, "ERROR", "COUNT_MATRIX", row_index, "Missing feature ID")
            continue

        if feature_id in seen_features:
            add_issue(
                issues,
                "ERROR",
                "COUNT_MATRIX",
                row_index,
                f"Duplicate feature ID: {feature_id}",
            )

        seen_features.add(feature_id)

        values = []

        for sample in count_sample_cols:
            value = parse_count_value(
                row.get(sample, "").strip(),
                feature_id,
                sample,
                row_index,
                issues,
            )

            if value is None:
                continue

            values.append(value)
            total_counts_by_sample[sample] += value

            if value > 0:
                detected_features_by_sample[sample] += 1

        if values and sum(values) == 0:
            all_zero_features += 1

        total_features += 1
else:
    feature_col = ""
    count_sample_cols = []
    total_features = 0
    all_zero_features = 0
    total_counts_by_sample = {}
    detected_features_by_sample = {}

if metadata_fields:
    for required_col in ["sample", "condition", "assay"]:
        if required_col not in metadata_fields:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_METADATA",
                "",
                f"Sample metadata must contain a {required_col} column",
            )

    metadata_samples = []
    seen_samples = set()

    for row_index, row in enumerate(metadata_rows, start=2):
        sample = row.get("sample", "").strip()

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", row_index, "Missing sample ID")
            continue

        if sample in seen_samples:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_METADATA",
                row_index,
                f"Duplicate sample ID: {sample}",
            )

        seen_samples.add(sample)
        metadata_samples.append(sample)

    assay_values = {
        row.get("assay", "").strip()
        for row in metadata_rows
        if row.get("assay", "").strip()
    }

    condition_values = {
        row.get("condition", "").strip()
        for row in metadata_rows
        if row.get("condition", "").strip()
    }

    if "assay" in metadata_fields:
        if "RIP" not in assay_values:
            add_issue(issues, "WARNING", "SAMPLE_METADATA", "", "No assay value named RIP was found")
        if "INPUT" not in assay_values:
            add_issue(issues, "WARNING", "SAMPLE_METADATA", "", "No assay value named INPUT was found")

    if not condition_values:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", "", "No condition values found in sample metadata")
else:
    metadata_samples = []
    assay_values = set()
    condition_values = set()

if count_sample_cols and metadata_samples:
    missing_from_counts = [
        sample for sample in metadata_samples
        if sample not in count_sample_cols
    ]

    extra_in_counts = [
        sample for sample in count_sample_cols
        if sample not in metadata_samples
    ]

    if missing_from_counts:
        add_issue(
            issues,
            "ERROR",
            "COUNT_METADATA_MATCH",
            "",
            "Samples in metadata missing from count matrix: " + ", ".join(missing_from_counts),
        )

    if extra_in_counts:
        add_issue(
            issues,
            "WARNING",
            "COUNT_METADATA_MATCH",
            "",
            "Samples in count matrix not present in metadata: " + ", ".join(extra_in_counts),
        )
else:
    missing_from_counts = []
    extra_in_counts = []

if contrast_fields:
    required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
    missing_contrast_cols = required_contrast_cols - set(contrast_fields)

    if missing_contrast_cols:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            "",
            "Contrast table missing required columns: " + ", ".join(sorted(missing_contrast_cols)),
        )

    contrast_names = set()

    for row_index, row in enumerate(contrast_rows, start=2):
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()
        subset_variable = row.get("subset_variable", "").strip()
        subset_value = row.get("subset_value", "").strip()

        if not contrast_name:
            add_issue(issues, "ERROR", "CONTRASTS", row_index, "Missing contrast_name")
            continue

        if contrast_name in contrast_names:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_index,
                f"Duplicate contrast_name: {contrast_name}",
            )

        contrast_names.add(contrast_name)

        if variable and metadata_fields and variable not in metadata_fields:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_index,
                f"Contrast variable is not present in sample metadata: {variable}",
            )
            continue

        if subset_variable and metadata_fields and subset_variable not in metadata_fields:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_index,
                f"subset_variable is not present in sample metadata: {subset_variable}",
            )
            continue

        if metadata_rows and variable:
            numerator_n = sample_count_by_group(
                metadata_rows,
                variable,
                numerator,
                subset_variable,
                subset_value,
            )

            denominator_n = sample_count_by_group(
                metadata_rows,
                variable,
                denominator,
                subset_variable,
                subset_value,
            )

            if numerator_n == 0:
                add_issue(
                    issues,
                    "ERROR",
                    "CONTRASTS",
                    row_index,
                    f"Numerator group has no samples after subsetting: {numerator}",
                )

            if denominator_n == 0:
                add_issue(
                    issues,
                    "ERROR",
                    "CONTRASTS",
                    row_index,
                    f"Denominator group has no samples after subsetting: {denominator}",
                )

            if numerator_n == 1:
                add_issue(
                    issues,
                    "WARNING",
                    "CONTRASTS",
                    row_index,
                    f"Numerator group has only one sample after subsetting: {numerator}",
                )

            if denominator_n == 1:
                add_issue(
                    issues,
                    "WARNING",
                    "CONTRASTS",
                    row_index,
                    f"Denominator group has only one sample after subsetting: {denominator}",
                )
else:
    add_issue(issues, "ERROR", "CONTRASTS", "", "Contrast table is empty or unreadable")

sample_qc_rows = []

for sample in count_sample_cols:
    total_counts = total_counts_by_sample.get(sample, 0)
    detected = detected_features_by_sample.get(sample, 0)
    zero_count_genes = max(0, total_features - detected)
    zero_count_fraction = zero_count_genes / total_features if total_features else 0

    sample_qc_rows.append({
        "sample": sample,
        "total_counts": total_counts,
        "zero_count_genes": zero_count_genes,
        "zero_count_fraction": round(zero_count_fraction, 4),
    })

write_csv(
    OUTDIR / "sample_count_summary.csv",
    sample_qc_rows,
    ["sample", "total_counts", "zero_count_genes", "zero_count_fraction"],
)

contrast_summary_rows = []

if contrast_rows and metadata_rows:
    for row in contrast_rows:
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()
        subset_variable = row.get("subset_variable", "").strip()
        subset_value = row.get("subset_value", "").strip()

        if not contrast_name or not variable:
            continue

        rows_subset = metadata_rows

        if subset_variable:
            rows_subset = [
                metadata_row for metadata_row in rows_subset
                if metadata_row.get(subset_variable, "") == subset_value
            ]

        numerator_samples = [
            metadata_row["sample"] for metadata_row in rows_subset
            if metadata_row.get(variable, "") == numerator
        ]

        denominator_samples = [
            metadata_row["sample"] for metadata_row in rows_subset
            if metadata_row.get(variable, "") == denominator
        ]

        contrast_summary_rows.append({
            "contrast_name": contrast_name,
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
            "subset_variable": subset_variable,
            "subset_value": subset_value,
            "numerator_sample_count": len(numerator_samples),
            "denominator_sample_count": len(denominator_samples),
            "numerator_samples": ",".join(numerator_samples),
            "denominator_samples": ",".join(denominator_samples),
        })

write_tsv(
    OUTDIR / "contrast_summary.tsv",
    contrast_summary_rows,
    [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "subset_variable",
        "subset_value",
        "numerator_sample_count",
        "denominator_sample_count",
        "numerator_samples",
        "denominator_samples",
    ],
)

gene_metadata_rows = []

if rip_counts_path.exists():
    rip_fields, rip_rows = read_table(rip_counts_path, "RIP_COUNTS", issues, required=False)

    if rip_rows:
        feature_col_for_gene_meta = "feature_id" if "feature_id" in rip_fields else (
            "gene_id" if "gene_id" in rip_fields else rip_fields[0]
        )

        for row in rip_rows:
            feature_id = row.get(feature_col_for_gene_meta, "").strip()
            if not feature_id:
                continue

            gene_metadata_rows.append({
                "feature_id": feature_id,
                "gene_id": row.get("gene_id", feature_id).strip() or feature_id,
                "gene_name": row.get("gene_name", "").strip(),
            })

if not gene_metadata_rows and count_rows:
    for row in count_rows:
        feature_id = row.get(feature_col, "").strip()
        if feature_id:
            gene_metadata_rows.append({
                "feature_id": feature_id,
                "gene_id": feature_id,
                "gene_name": row.get("gene_name", "").strip(),
            })

write_tsv(
    OUTDIR / "gene_metadata.tsv",
    gene_metadata_rows,
    ["feature_id", "gene_id", "gene_name"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

if not issues:
    report_issues = [{
        "severity": "PASS",
        "source": "ALL",
        "row": "",
        "issue": "No validation issues found",
    }]
else:
    report_issues = issues

write_csv(
    OUTDIR / "validation_issues.csv",
    build_legacy_issue_rows(report_issues),
    ["severity", "input", "issue"],
)

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

if error_count == 0:
    shutil.copyfile(raw_counts_path, OUTDIR / "raw_counts.tsv")

    if rip_counts_path.exists():
        shutil.copyfile(rip_counts_path, OUTDIR / "rip_counts.tsv")

    shutil.copyfile(sample_metadata_path, OUTDIR / "sample_metadata.tsv")
    shutil.copyfile(coldata_path, OUTDIR / "coldata.tsv")
    shutil.copyfile(contrasts_path, OUTDIR / "contrasts.tsv")

    with (OUTDIR / "validated_paths.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["name", "path"])
        writer.writerow(["RAW_COUNTS", str(OUTDIR / "raw_counts.tsv")])
        writer.writerow(["RIP_COUNTS", str(OUTDIR / "rip_counts.tsv") if rip_counts_path.exists() else ""])
        writer.writerow(["SAMPLE_METADATA", str(OUTDIR / "sample_metadata.tsv")])
        writer.writerow(["COLDATA", str(OUTDIR / "coldata.tsv")])
        writer.writerow(["CONTRASTS", str(OUTDIR / "contrasts.tsv")])
        writer.writerow(["GENE_METADATA", str(OUTDIR / "gene_metadata.tsv")])

summary = {
    "status": status,
    "raw_counts": str(raw_counts_path),
    "rip_counts": str(rip_counts_path) if rip_counts_path.exists() else "",
    "sample_metadata": str(sample_metadata_path),
    "coldata": str(coldata_path),
    "contrasts": str(contrasts_path),
    "feature_count": total_features,
    "all_zero_features": all_zero_features,
    "sample_count_in_counts": len(count_sample_cols),
    "sample_count_in_metadata": len(metadata_samples),
    "contrast_count": len(contrast_rows),
    "metadata_assays": sorted(assay_values),
    "metadata_conditions": sorted(condition_values),
    "samples_missing_from_counts": missing_from_counts,
    "extra_count_samples_not_in_metadata": extra_in_counts,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "validation_issues": str(OUTDIR / "validation_issues.csv"),
        "sample_count_summary": str(OUTDIR / "sample_count_summary.csv"),
        "input_summary": str(OUTDIR / "input_summary.json"),
        "contrast_summary": str(OUTDIR / "contrast_summary.tsv"),
        "gene_metadata": str(OUTDIR / "gene_metadata.tsv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows_html = []

for issue in report_issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['source'])}</td>"
        f"<td>{html.escape(str(issue['row']))}</td>"
        f"<td>{html.escape(issue['issue'])}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq count input validation</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>RIP-seq count input validation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Inputs</h2>
  <ul>
    <li>Raw counts: <code>{html.escape(str(raw_counts_path))}</code></li>
    <li>Sample metadata: <code>{html.escape(str(sample_metadata_path))}</code></li>
    <li>Coldata: <code>{html.escape(str(coldata_path))}</code></li>
    <li>Contrasts: <code>{html.escape(str(contrasts_path))}</code></li>
  </ul>

  <h2>Summary</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Features</td><td>{total_features}</td></tr>
    <tr><td>All-zero features</td><td>{all_zero_features}</td></tr>
    <tr><td>Count samples</td><td>{len(count_sample_cols)}</td></tr>
    <tr><td>Metadata samples</td><td>{len(metadata_samples)}</td></tr>
    <tr><td>Contrasts</td><td>{len(contrast_rows)}</td></tr>
    <tr><td>Errors</td><td>{error_count}</td></tr>
    <tr><td>Warnings</td><td>{warning_count}</td></tr>
  </table>

  <h2>Issues</h2>
  <table>
    <tr><th>Severity</th><th>Source</th><th>Row</th><th>Issue</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="validation_issues.csv">validation_issues.csv</a></li>
    <li><a href="sample_count_summary.csv">sample_count_summary.csv</a></li>
    <li><a href="input_summary.json">input_summary.json</a></li>
    <li><a href="contrast_summary.tsv">contrast_summary.tsv</a></li>
    <li><a href="gene_metadata.tsv">gene_metadata.tsv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html_report, encoding="utf-8")

print("Validated RIP-seq count inputs.")
print(f"Status: {status}")
print(f"Features: {total_features}")
print(f"Samples: {len(count_sample_cols)}")
print(f"Contrasts: {len(contrast_rows)}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "RIP-seq count input validation failed. "
        "See validate_ripseq_count_inputs/validation_issues.csv"
    )