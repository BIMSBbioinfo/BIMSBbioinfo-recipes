#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("validate_isoform_count_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATION_ISSUES = OUTDIR / "validation_issues.csv"
VALIDATED_PATHS = OUTDIR / "validated_paths.tsv"
COUNT_MATRIX_SUMMARY = OUTDIR / "count_matrix_summary.tsv"
SAMPLE_SUMMARY = OUTDIR / "sample_summary.tsv"
CONTRAST_SUMMARY = OUTDIR / "contrast_summary.tsv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
REPORT_HTML = OUTDIR / "report.html"

ANNOTATION_COUNT_COLUMNS = {
    "gene_id",
    "gene_name",
    "gene_symbol",
    "transcript_id",
    "feature_id",
    "length",
    "transcript_length",
    "seqname",
    "chrom",
    "chromosome",
    "strand",
    "start",
    "end",
    "transcript_start",
    "transcript_end",
    "biotype",
    "transcript_biotype",
    "gene_biotype",
    "description",
}


def get_input_value(inputs, keys, default=None):
    for key in keys:
        if key not in inputs:
            continue
        value = inputs.get(key)
        if isinstance(value, dict):
            for nested_key in ("value", "path", "input", "default"):
                if nested_key in value:
                    return value[nested_key]
        elif value not in (None, ""):
            return value
    return default


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def write_csv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def detect_delimiter(path):
    with Path(path).open("r", encoding="utf-8-sig", newline="") as fh:
        header = fh.readline()
    return "\t" if "\t" in header else ","


def read_table(path, label, issues, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, str(path), "File does not exist")
        return [], []

    delimiter = detect_delimiter(path)

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                add_issue(issues, "ERROR", label, str(path), "Table has no header")
                return [], []

            rows = [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]

        return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "ERROR", label, str(path), f"Could not read table: {exc}")
        return [], []


def check_file(path, label, issues, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, str(path), "File does not exist")
        return False

    if not path.is_file():
        add_issue(issues, "ERROR", label, str(path), "Path is not a file")
        return False

    if path.stat().st_size == 0:
        add_issue(issues, "ERROR", label, str(path), "File is empty")
        return False

    return True


def parse_count(value):
    numeric = float(value)
    if numeric < 0:
        raise ValueError("negative")
    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise ValueError("non_integer")
    return rounded


inputs = read_input_json()
issues = []

count_matrix_path = Path(get_input_value(
    inputs,
    ["ISOFORM_COUNTS", "COUNT_TABLE", "COUNTS", "INPUT_1"],
    "input/counts/isoform_counts.tsv",
))

sample_metadata_path = Path(get_input_value(
    inputs,
    ["SAMPLE_METADATA", "SAMPLE_SHEET", "INPUT_2"],
    "input/sample_metadata.tsv",
))

contrasts_path = Path(get_input_value(
    inputs,
    ["CONTRASTS", "CONTRAST_TABLE", "INPUT_3"],
    "input/contrasts.tsv",
))

genome_fasta = Path(get_input_value(inputs, ["GENOME_FASTA"], "input/reference/genome.fa"))
annotation_gtf = Path(get_input_value(inputs, ["ANNOTATION_GTF", "GTF"], "input/reference/annotation.gtf"))
transcript_fasta = Path(get_input_value(inputs, ["TRANSCRIPT_FASTA"], "input/reference/transcripts.fa"))
isoform_annotation = Path(get_input_value(inputs, ["ISOFORM_ANNOTATION"], "input/reference/isoform_annotation.tsv"))
gene_sets = Path(get_input_value(inputs, ["GENE_SETS"], "input/reference/gene_sets.gmt"))

for label, path, required in [
    ("ISOFORM_COUNTS", count_matrix_path, True),
    ("SAMPLE_METADATA", sample_metadata_path, True),
    ("CONTRASTS", contrasts_path, True),
    ("GENOME_FASTA", genome_fasta, True),
    ("ANNOTATION_GTF", annotation_gtf, True),
    ("TRANSCRIPT_FASTA", transcript_fasta, True),
    ("ISOFORM_ANNOTATION", isoform_annotation, True),
    ("GENE_SETS", gene_sets, False),
]:
    check_file(path, label, issues, required=required)

metadata_fields, metadata_rows = read_table(sample_metadata_path, "SAMPLE_METADATA", issues, required=True)
count_fields, count_rows = read_table(count_matrix_path, "ISOFORM_COUNTS", issues, required=True)
contrast_fields, contrast_rows = read_table(contrasts_path, "CONTRASTS", issues, required=True)

sample_col = ""
metadata_samples = []

if metadata_fields:
    sample_col = "sample" if "sample" in metadata_fields else metadata_fields[0]

if metadata_rows:
    seen = set()
    for row_number, row in enumerate(metadata_rows, start=2):
        sample = row.get(sample_col, "").strip()

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, "Missing sample ID")
            continue

        if sample in seen:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, f"Duplicate sample ID: {sample}")

        seen.add(sample)
        metadata_samples.append(sample)

count_samples = []
ignored_annotation_columns = []
ignored_unknown_columns = []
feature_count = 0
nonzero_feature_count = 0
total_count_sum = 0
duplicate_isoforms = set()
seen_isoforms = set()

if count_fields:
    if len(count_fields) < 2:
        add_issue(
            issues,
            "ERROR",
            "ISOFORM_COUNTS",
            str(count_matrix_path),
            "Count matrix must contain isoform_id plus sample columns",
        )

    first_col = count_fields[0]

    if first_col not in {"isoform_id", "transcript_id", "feature_id"}:
        add_issue(
            issues,
            "WARNING",
            "ISOFORM_COUNTS",
            first_col,
            "First column is not named isoform_id/transcript_id/feature_id; it will be treated as isoform ID",
        )

    candidate_columns = count_fields[1:]

    if metadata_samples:
        metadata_sample_set = set(metadata_samples)
        count_samples = [col for col in candidate_columns if col in metadata_sample_set]

        ignored_annotation_columns = [
            col for col in candidate_columns
            if col not in metadata_sample_set and col in ANNOTATION_COUNT_COLUMNS
        ]

        ignored_unknown_columns = [
            col for col in candidate_columns
            if col not in metadata_sample_set and col not in ANNOTATION_COUNT_COLUMNS
        ]
    else:
        count_samples = [
            col for col in candidate_columns
            if col not in ANNOTATION_COUNT_COLUMNS
        ]

        ignored_annotation_columns = [
            col for col in candidate_columns
            if col in ANNOTATION_COUNT_COLUMNS
        ]

    if ignored_unknown_columns:
        add_issue(
            issues,
            "WARNING",
            "ISOFORM_COUNTS",
            "ignored_columns",
            "Count matrix has columns not present in metadata and not recognized as annotation columns; ignored: "
            + ", ".join(ignored_unknown_columns),
        )

    if ignored_annotation_columns:
        add_issue(
            issues,
            "INFO",
            "ISOFORM_COUNTS",
            "annotation_columns",
            "Ignored annotation columns in count matrix: " + ", ".join(ignored_annotation_columns),
        )

    if not count_samples:
        add_issue(
            issues,
            "ERROR",
            "ISOFORM_COUNTS",
            str(count_matrix_path),
            "No sample count columns could be identified",
        )

    for row_number, row in enumerate(count_rows, start=2):
        isoform_id = row.get(first_col, "").strip()

        if not isoform_id:
            add_issue(issues, "ERROR", "ISOFORM_COUNTS", row_number, "Missing isoform ID")
            continue

        if isoform_id in seen_isoforms:
            duplicate_isoforms.add(isoform_id)

        seen_isoforms.add(isoform_id)
        feature_count += 1
        row_sum = 0

        for sample in count_samples:
            raw_value = row.get(sample, "").strip()

            if raw_value == "":
                add_issue(
                    issues,
                    "ERROR",
                    "ISOFORM_COUNTS",
                    row_number,
                    f"Missing count value for sample {sample}",
                )
                continue

            try:
                count = parse_count(raw_value)
                row_sum += count
            except ValueError as exc:
                reason = str(exc)
                if reason == "negative":
                    add_issue(
                        issues,
                        "ERROR",
                        "ISOFORM_COUNTS",
                        row_number,
                        f"Negative count for sample {sample}: {raw_value}",
                    )
                elif reason == "non_integer":
                    add_issue(
                        issues,
                        "ERROR",
                        "ISOFORM_COUNTS",
                        row_number,
                        f"Non-integer count for sample {sample}: {raw_value}",
                    )
                else:
                    add_issue(
                        issues,
                        "ERROR",
                        "ISOFORM_COUNTS",
                        row_number,
                        f"Invalid count for sample {sample}: {raw_value}",
                    )

        if row_sum > 0:
            nonzero_feature_count += 1

        total_count_sum += row_sum

if duplicate_isoforms:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_COUNTS",
        "isoform_id",
        "Duplicate isoform IDs: " + ", ".join(sorted(duplicate_isoforms)[:20]),
    )

if metadata_samples and count_samples:
    missing_in_counts = sorted(set(metadata_samples) - set(count_samples))
    extra_count_samples = sorted(set(count_samples) - set(metadata_samples))

    if missing_in_counts:
        add_issue(
            issues,
            "ERROR",
            "SAMPLE_MATCHING",
            "metadata_vs_counts",
            "Samples in metadata missing from count matrix: " + ", ".join(missing_in_counts),
        )

    if extra_count_samples:
        add_issue(
            issues,
            "WARNING",
            "SAMPLE_MATCHING",
            "counts_vs_metadata",
            "Count matrix has sample columns not present in metadata: " + ", ".join(extra_count_samples),
        )

required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}

if contrast_fields:
    missing_contrast_cols = required_contrast_cols - set(contrast_fields)
    if missing_contrast_cols:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            str(contrasts_path),
            "Missing required columns: " + ", ".join(sorted(missing_contrast_cols)),
        )

metadata_values = {}

if metadata_fields and metadata_rows:
    for field in metadata_fields:
        metadata_values[field] = {
            row.get(field, "").strip()
            for row in metadata_rows
            if row.get(field, "").strip()
        }

contrast_summary_rows = []

if contrast_rows and required_contrast_cols <= set(contrast_fields):
    seen_contrasts = set()

    for row_number, row in enumerate(contrast_rows, start=2):
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()

        if not contrast_name:
            add_issue(issues, "ERROR", "CONTRASTS", row_number, "Missing contrast_name")
            continue

        if contrast_name in seen_contrasts:
            add_issue(issues, "ERROR", "CONTRASTS", row_number, f"Duplicate contrast_name: {contrast_name}")

        seen_contrasts.add(contrast_name)

        if variable not in metadata_values:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Contrast variable not found in sample metadata: {variable}",
            )
            continue

        if numerator not in metadata_values.get(variable, set()):
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Numerator value not found in metadata: {numerator}",
            )

        if denominator not in metadata_values.get(variable, set()):
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Denominator value not found in metadata: {denominator}",
            )

        numerator_samples = [
            metadata_row.get(sample_col, "").strip()
            for metadata_row in metadata_rows
            if metadata_row.get(variable, "").strip() == numerator
        ]

        denominator_samples = [
            metadata_row.get(sample_col, "").strip()
            for metadata_row in metadata_rows
            if metadata_row.get(variable, "").strip() == denominator
        ]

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

sample_summary_rows = []

for sample in metadata_samples:
    sample_summary_rows.append({
        "sample": sample,
        "in_count_matrix": sample in count_samples,
    })

for sample in count_samples:
    if sample not in metadata_samples:
        sample_summary_rows.append({
            "sample": sample,
            "in_count_matrix": True,
        })

count_matrix_summary_rows = [
    {"metric": "count_matrix_path", "value": str(count_matrix_path)},
    {"metric": "identifier_column", "value": count_fields[0] if count_fields else ""},
    {"metric": "sample_count", "value": len(count_samples)},
    {"metric": "metadata_sample_count", "value": len(metadata_samples)},
    {"metric": "isoform_count", "value": feature_count},
    {"metric": "nonzero_isoform_count", "value": nonzero_feature_count},
    {"metric": "total_count_sum", "value": total_count_sum},
    {"metric": "ignored_annotation_columns", "value": ",".join(ignored_annotation_columns)},
    {"metric": "ignored_unknown_columns", "value": ",".join(ignored_unknown_columns)},
]

validated_path_rows = [
    {"name": "ISOFORM_COUNTS", "path": str(count_matrix_path)},
    {"name": "SAMPLE_METADATA", "path": str(sample_metadata_path)},
    {"name": "CONTRASTS", "path": str(contrasts_path)},
    {"name": "GENOME_FASTA", "path": str(genome_fasta)},
    {"name": "ANNOTATION_GTF", "path": str(annotation_gtf)},
    {"name": "TRANSCRIPT_FASTA", "path": str(transcript_fasta)},
    {"name": "ISOFORM_ANNOTATION", "path": str(isoform_annotation)},
]

if gene_sets.exists():
    validated_path_rows.append({"name": "GENE_SETS", "path": str(gene_sets)})

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "item": "",
        "message": "No input validation issues found",
    })

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count:
    status = "FAIL"
elif warning_count:
    status = "WARNING"

write_csv(VALIDATION_ISSUES, issues, ["level", "source", "item", "message"])
write_tsv(VALIDATED_PATHS, validated_path_rows, ["name", "path"])
write_tsv(COUNT_MATRIX_SUMMARY, count_matrix_summary_rows, ["metric", "value"])
write_tsv(SAMPLE_SUMMARY, sample_summary_rows, ["sample", "in_count_matrix"])
write_tsv(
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

summary = {
    "status": status,
    "error_count": error_count,
    "warning_count": warning_count,
    "isoform_count": feature_count,
    "nonzero_isoform_count": nonzero_feature_count,
    "sample_count": len(count_samples),
    "metadata_sample_count": len(metadata_samples),
    "contrast_count": len(contrast_summary_rows),
    "ignored_annotation_columns": ignored_annotation_columns,
    "ignored_unknown_columns": ignored_unknown_columns,
    "inputs": {
        "isoform_counts": str(count_matrix_path),
        "sample_metadata": str(sample_metadata_path),
        "contrasts": str(contrasts_path),
        "genome_fasta": str(genome_fasta),
        "annotation_gtf": str(annotation_gtf),
        "transcript_fasta": str(transcript_fasta),
        "isoform_annotation": str(isoform_annotation),
        "gene_sets": str(gene_sets) if gene_sets.exists() else "",
    },
    "outputs": {
        "validation_issues": str(VALIDATION_ISSUES),
        "validated_paths": str(VALIDATED_PATHS),
        "count_matrix_summary": str(COUNT_MATRIX_SUMMARY),
        "sample_summary": str(SAMPLE_SUMMARY),
        "contrast_summary": str(CONTRAST_SUMMARY),
        "input_summary": str(INPUT_SUMMARY),
        "report": str(REPORT_HTML),
    },
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows_html = []
for issue in issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(issue['level']))}</td>"
        f"<td>{html.escape(str(issue['source']))}</td>"
        f"<td>{html.escape(str(issue['item']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Isoform count input validation</title>
</head>
<body>
  <h1>Isoform count input validation</h1>
  <ul>
    <li>Status: <code>{html.escape(status)}</code></li>
    <li>Isoforms: <code>{feature_count}</code></li>
    <li>Nonzero isoforms: <code>{nonzero_feature_count}</code></li>
    <li>Count matrix samples: <code>{len(count_samples)}</code></li>
    <li>Metadata samples: <code>{len(metadata_samples)}</code></li>
    <li>Contrasts: <code>{len(contrast_summary_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="validation_issues.csv">validation_issues.csv</a></li>
    <li><a href="validated_paths.tsv">validated_paths.tsv</a></li>
    <li><a href="count_matrix_summary.tsv">count_matrix_summary.tsv</a></li>
    <li><a href="sample_summary.tsv">sample_summary.tsv</a></li>
    <li><a href="contrast_summary.tsv">contrast_summary.tsv</a></li>
    <li><a href="input_summary.json">input_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Validated isoform count workflow inputs.")
print(f"Status: {status}")
print(f"Isoforms: {feature_count}")
print(f"Samples in count matrix: {len(count_samples)}")
print(f"Samples in metadata: {len(metadata_samples)}")
print(f"Contrasts: {len(contrast_summary_rows)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Isoform count input validation failed. "
        "See validate_isoform_count_inputs/validation_issues.csv"
    )