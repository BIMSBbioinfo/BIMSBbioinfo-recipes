#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("validate_isoform_count_data")
OUTDIR.mkdir(parents=True, exist_ok=True)

CANONICAL_COUNTS = OUTDIR / "isoform_counts.tsv"
COLDATA_OUT = OUTDIR / "coldata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
ISOFORM_METADATA_OUT = OUTDIR / "isoform_metadata.tsv"
VALIDATION_REPORT = OUTDIR / "validation_report.csv"
SAMPLE_SUMMARY = OUTDIR / "sample_summary.tsv"
ISOFORM_SUMMARY = OUTDIR / "isoform_summary.tsv"
CONTRAST_SUMMARY = OUTDIR / "contrast_summary.tsv"
OUTPUT_PATHS = OUTDIR / "output_paths.tsv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
REPORT_HTML = OUTDIR / "report.html"

ANNOTATION_COLUMNS = {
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


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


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


def read_path_table(path):
    path = Path(path)
    values = {}

    if not path.exists():
        return values

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return values

        key_col = None
        value_col = None

        for candidate in ["name", "key", "setting", "variable"]:
            if candidate in reader.fieldnames:
                key_col = candidate
                break

        for candidate in ["path", "value", "file"]:
            if candidate in reader.fieldnames:
                value_col = candidate
                break

        if key_col is None or value_col is None:
            return values

        for row in reader:
            key = (row.get(key_col) or "").strip()
            value = (row.get(value_col) or "").strip()
            if key and value:
                values[key] = value

    return values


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


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def parse_count(value):
    numeric = float(value)
    if numeric < 0:
        raise ValueError("negative")
    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise ValueError("non_integer")
    return rounded


def first_existing(paths):
    for path in paths:
        if path and Path(path).exists():
            return Path(path)
    return Path(paths[-1]) if paths else Path("")


def resolve_inputs():
    input_json = read_json("input.json")

    fastq_output_paths = read_path_table("build_isoform_count_matrix/output_paths.tsv")
    count_input_paths = read_path_table("validate_isoform_count_inputs/validated_paths.tsv")
    prepared_paths = read_path_table("prepare_sample_metadata/prepared_paths.tsv")
    transcript_annotation_paths = read_path_table("check_transcript_gene_annotation/annotation_paths.tsv")
    genome_annotation_paths = read_path_table("check_genome_and_transcript_annotation/annotation_paths.tsv")

    count_path = first_existing([
        fastq_output_paths.get("ISOFORM_COUNTS"),
        "build_isoform_count_matrix/isoform_counts.tsv",
        count_input_paths.get("ISOFORM_COUNTS"),
        get_input_value(input_json, ["ISOFORM_COUNTS", "COUNT_TABLE", "COUNTS", "INPUT_1"]),
        "input/counts/isoform_counts.tsv",
    ])

    coldata_path = first_existing([
        fastq_output_paths.get("COLDATA"),
        "build_isoform_count_matrix/coldata.tsv",
        prepared_paths.get("COLDATA"),
        "prepare_sample_metadata/coldata.tsv",
        get_input_value(input_json, ["SAMPLE_METADATA", "SAMPLE_SHEET", "INPUT_2"]),
        "input/sample_metadata.tsv",
    ])

    contrasts_path = first_existing([
        fastq_output_paths.get("CONTRASTS"),
        "build_isoform_count_matrix/contrasts.tsv",
        prepared_paths.get("CONTRASTS"),
        "prepare_sample_metadata/contrasts.tsv",
        count_input_paths.get("CONTRASTS"),
        get_input_value(input_json, ["CONTRASTS", "CONTRAST_TABLE", "INPUT_3"]),
        "input/contrasts.tsv",
    ])

    isoform_metadata_path = first_existing([
        fastq_output_paths.get("ISOFORM_METADATA"),
        "build_isoform_count_matrix/isoform_metadata.tsv",
        transcript_annotation_paths.get("ISOFORM_ANNOTATION_CHECKED"),
        "check_transcript_gene_annotation/isoform_annotation_checked.tsv",
        genome_annotation_paths.get("ISOFORM_ANNOTATION_CHECKED"),
        genome_annotation_paths.get("ISOFORM_SUMMARY"),
        "check_genome_and_transcript_annotation/isoform_annotation_summary.tsv",
        count_input_paths.get("ISOFORM_ANNOTATION"),
        get_input_value(input_json, ["ISOFORM_ANNOTATION"]),
        "input/reference/isoform_annotation.tsv",
    ])

    source_mode = "fastq_derived" if Path("build_isoform_count_matrix/isoform_counts.tsv").exists() else "count_table_input"

    return {
        "source_mode": source_mode,
        "count_path": count_path,
        "coldata_path": coldata_path,
        "contrasts_path": contrasts_path,
        "isoform_metadata_path": isoform_metadata_path,
    }


def build_isoform_annotation_map(fields, rows):
    annotation = {}

    if not fields:
        return annotation

    id_col = None
    for candidate in ["isoform_id", "transcript_id", "feature_id"]:
        if candidate in fields:
            id_col = candidate
            break

    if id_col is None:
        return annotation

    for row in rows:
        isoform_id = row.get(id_col, "").strip()
        if not isoform_id:
            continue

        annotation[isoform_id] = {
            "isoform_id": isoform_id,
            "gene_id": row.get("gene_id", ""),
            "gene_name": row.get("gene_name", row.get("gene_symbol", "")),
            "transcript_length": row.get("transcript_length", row.get("length", "")),
            "seqname": row.get("seqname", row.get("chrom", row.get("chromosome", ""))),
            "strand": row.get("strand", ""),
        }

    return annotation


issues = []
paths = resolve_inputs()

count_path = paths["count_path"]
coldata_path = paths["coldata_path"]
contrasts_path = paths["contrasts_path"]
isoform_metadata_path = paths["isoform_metadata_path"]

count_fields, count_rows = read_table(count_path, "ISOFORM_COUNTS", issues, required=True)
coldata_fields, coldata_rows = read_table(coldata_path, "COLDATA", issues, required=True)
contrast_fields, contrast_rows = read_table(contrasts_path, "CONTRASTS", issues, required=True)
isoform_metadata_fields, isoform_metadata_rows = read_table(isoform_metadata_path, "ISOFORM_METADATA", issues, required=True)

if not coldata_rows:
    add_issue(issues, "ERROR", "COLDATA", str(coldata_path), "No sample metadata rows found")

if not count_rows:
    add_issue(issues, "ERROR", "ISOFORM_COUNTS", str(count_path), "No count rows found")

if "sample" not in coldata_fields:
    add_issue(issues, "ERROR", "COLDATA", str(coldata_path), "coldata must contain a sample column")

sample_order = []
seen_samples = set()

if "sample" in coldata_fields:
    for row_number, row in enumerate(coldata_rows, start=2):
        sample = row.get("sample", "").strip()

        if not sample:
            add_issue(issues, "ERROR", "COLDATA", row_number, "Missing sample ID")
            continue

        if sample in seen_samples:
            add_issue(issues, "ERROR", "COLDATA", row_number, f"Duplicate sample ID: {sample}")

        sample_order.append(sample)
        seen_samples.add(sample)

isoform_annotation = build_isoform_annotation_map(isoform_metadata_fields, isoform_metadata_rows)

canonical_rows = []
isoform_metadata_out_rows = []
seen_isoforms = set()
duplicate_isoforms = set()
all_zero_isoforms = 0
nonzero_isoforms = 0
total_count_sum = 0

if count_fields:
    isoform_col = count_fields[0]

    if isoform_col not in {"isoform_id", "transcript_id", "feature_id"}:
        add_issue(
            issues,
            "WARNING",
            "ISOFORM_COUNTS",
            isoform_col,
            "First column is not named isoform_id/transcript_id/feature_id; it will be treated as isoform ID",
        )

    missing_samples = [sample for sample in sample_order if sample not in count_fields]
    if missing_samples:
        add_issue(
            issues,
            "ERROR",
            "SAMPLE_MATCHING",
            "counts_vs_coldata",
            "Samples in coldata missing from count matrix: " + ", ".join(missing_samples),
        )

    ignored_columns = [
        col for col in count_fields[1:]
        if col not in sample_order and col in ANNOTATION_COLUMNS
    ]

    unexpected_columns = [
        col for col in count_fields[1:]
        if col not in sample_order and col not in ANNOTATION_COLUMNS
    ]

    if unexpected_columns:
        add_issue(
            issues,
            "WARNING",
            "ISOFORM_COUNTS",
            "extra_columns",
            "Extra non-sample columns ignored: " + ", ".join(unexpected_columns),
        )

    for row_number, row in enumerate(count_rows, start=2):
        isoform_id = row.get(isoform_col, "").strip()

        if not isoform_id:
            add_issue(issues, "ERROR", "ISOFORM_COUNTS", row_number, "Missing isoform ID")
            continue

        if isoform_id in seen_isoforms:
            duplicate_isoforms.add(isoform_id)
            continue

        seen_isoforms.add(isoform_id)

        annotation = isoform_annotation.get(isoform_id, {})

        gene_id = row.get("gene_id", annotation.get("gene_id", ""))
        gene_name = row.get("gene_name", annotation.get("gene_name", ""))
        transcript_length = row.get(
            "transcript_length",
            row.get("length", annotation.get("transcript_length", "")),
        )

        canonical_row = {
            "isoform_id": isoform_id,
            "gene_id": gene_id,
            "gene_name": gene_name,
            "transcript_length": transcript_length,
        }

        row_sum = 0

        for sample in sample_order:
            raw_value = row.get(sample, "").strip()

            if raw_value == "":
                add_issue(
                    issues,
                    "ERROR",
                    "ISOFORM_COUNTS",
                    row_number,
                    f"Missing count for sample {sample}",
                )
                canonical_row[sample] = ""
                continue

            try:
                count = parse_count(raw_value)
                canonical_row[sample] = count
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
                canonical_row[sample] = ""

        if isoform_id not in isoform_annotation:
            add_issue(
                issues,
                "WARNING",
                "ISOFORM_ANNOTATION",
                isoform_id,
                "Isoform is present in count matrix but missing from isoform annotation",
            )

        if row_sum == 0:
            all_zero_isoforms += 1
        else:
            nonzero_isoforms += 1

        total_count_sum += row_sum
        canonical_rows.append(canonical_row)

        isoform_metadata_out_rows.append({
            "isoform_id": isoform_id,
            "gene_id": gene_id,
            "gene_name": gene_name,
            "transcript_length": transcript_length,
            "seqname": annotation.get("seqname", ""),
            "strand": annotation.get("strand", ""),
        })

if duplicate_isoforms:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_COUNTS",
        "isoform_id",
        "Duplicate isoform IDs: " + ", ".join(sorted(duplicate_isoforms)[:20]),
    )

required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
clean_contrasts = []
contrast_summary_rows = []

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

for field in coldata_fields:
    metadata_values[field] = {
        row.get(field, "").strip()
        for row in coldata_rows
        if row.get(field, "").strip()
    }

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

        if variable not in coldata_fields:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Contrast variable not found in coldata: {variable}",
            )
            continue

        if numerator not in metadata_values.get(variable, set()):
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Numerator value not found in coldata column {variable}: {numerator}",
            )

        if denominator not in metadata_values.get(variable, set()):
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                row_number,
                f"Denominator value not found in coldata column {variable}: {denominator}",
            )

        numerator_samples = [
            sample_row["sample"]
            for sample_row in coldata_rows
            if sample_row.get(variable, "") == numerator
        ]

        denominator_samples = [
            sample_row["sample"]
            for sample_row in coldata_rows
            if sample_row.get(variable, "") == denominator
        ]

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

sample_summary_rows = []

for sample in sample_order:
    sample_total = 0
    detected_isoforms = 0

    for row in canonical_rows:
        value = row.get(sample, 0)
        if value == "":
            continue
        value = int(value)
        sample_total += value
        if value > 0:
            detected_isoforms += 1

    sample_summary_rows.append({
        "sample": sample,
        "total_counts": sample_total,
        "detected_isoforms": detected_isoforms,
    })

isoform_summary_rows = [
    {"metric": "isoform_count", "value": len(canonical_rows)},
    {"metric": "nonzero_isoforms", "value": nonzero_isoforms},
    {"metric": "zero_count_isoforms", "value": all_zero_isoforms},
    {"metric": "sample_count", "value": len(sample_order)},
    {"metric": "total_count_sum", "value": total_count_sum},
]

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "item": "",
        "message": "No isoform count data validation issues found",
    })

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count:
    status = "FAIL"
elif warning_count:
    status = "WARNING"

count_fields_out = ["isoform_id", "gene_id", "gene_name", "transcript_length"] + sample_order

write_tsv(CANONICAL_COUNTS, canonical_rows, count_fields_out)
write_tsv(COLDATA_OUT, coldata_rows, coldata_fields)
write_tsv(CONTRASTS_OUT, clean_contrasts, ["contrast_name", "variable", "numerator", "denominator"])
write_tsv(
    ISOFORM_METADATA_OUT,
    isoform_metadata_out_rows,
    ["isoform_id", "gene_id", "gene_name", "transcript_length", "seqname", "strand"],
)
write_csv(VALIDATION_REPORT, issues, ["level", "source", "item", "message"])
write_tsv(SAMPLE_SUMMARY, sample_summary_rows, ["sample", "total_counts", "detected_isoforms"])
write_tsv(ISOFORM_SUMMARY, isoform_summary_rows, ["metric", "value"])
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

output_path_rows = [
    {"name": "ISOFORM_COUNTS", "path": str(CANONICAL_COUNTS)},
    {"name": "COLDATA", "path": str(COLDATA_OUT)},
    {"name": "CONTRASTS", "path": str(CONTRASTS_OUT)},
    {"name": "ISOFORM_METADATA", "path": str(ISOFORM_METADATA_OUT)},
    {"name": "VALIDATION_REPORT", "path": str(VALIDATION_REPORT)},
    {"name": "SAMPLE_SUMMARY", "path": str(SAMPLE_SUMMARY)},
    {"name": "ISOFORM_SUMMARY", "path": str(ISOFORM_SUMMARY)},
    {"name": "CONTRAST_SUMMARY", "path": str(CONTRAST_SUMMARY)},
]

write_tsv(OUTPUT_PATHS, output_path_rows, ["name", "path"])

summary = {
    "status": status,
    "source_mode": paths["source_mode"],
    "input_counts": str(count_path),
    "input_coldata": str(coldata_path),
    "input_contrasts": str(contrasts_path),
    "input_isoform_metadata": str(isoform_metadata_path),
    "sample_count": len(sample_order),
    "isoform_count": len(canonical_rows),
    "nonzero_isoforms": nonzero_isoforms,
    "zero_count_isoforms": all_zero_isoforms,
    "total_count_sum": total_count_sum,
    "contrast_count": len(clean_contrasts),
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "isoform_counts": str(CANONICAL_COUNTS),
        "coldata": str(COLDATA_OUT),
        "contrasts": str(CONTRASTS_OUT),
        "isoform_metadata": str(ISOFORM_METADATA_OUT),
        "validation_report": str(VALIDATION_REPORT),
        "sample_summary": str(SAMPLE_SUMMARY),
        "isoform_summary": str(ISOFORM_SUMMARY),
        "contrast_summary": str(CONTRAST_SUMMARY),
        "output_paths": str(OUTPUT_PATHS),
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
  <title>Isoform count data validation</title>
</head>
<body>
  <h1>Isoform count data validation</h1>
  <ul>
    <li>Status: <code>{html.escape(status)}</code></li>
    <li>Source mode: <code>{html.escape(paths["source_mode"])}</code></li>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Isoforms: <code>{len(canonical_rows)}</code></li>
    <li>Nonzero isoforms: <code>{nonzero_isoforms}</code></li>
    <li>Total count sum: <code>{total_count_sum}</code></li>
    <li>Contrasts: <code>{len(clean_contrasts)}</code></li>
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
    <li><a href="isoform_counts.tsv">isoform_counts.tsv</a></li>
    <li><a href="coldata.tsv">coldata.tsv</a></li>
    <li><a href="contrasts.tsv">contrasts.tsv</a></li>
    <li><a href="isoform_metadata.tsv">isoform_metadata.tsv</a></li>
    <li><a href="validation_report.csv">validation_report.csv</a></li>
    <li><a href="sample_summary.tsv">sample_summary.tsv</a></li>
    <li><a href="isoform_summary.tsv">isoform_summary.tsv</a></li>
    <li><a href="contrast_summary.tsv">contrast_summary.tsv</a></li>
    <li><a href="output_paths.tsv">output_paths.tsv</a></li>
    <li><a href="input_summary.json">input_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Validated isoform count data.")
print(f"Status: {status}")
print(f"Source mode: {paths['source_mode']}")
print(f"Samples: {len(sample_order)}")
print(f"Isoforms: {len(canonical_rows)}")
print(f"Contrasts: {len(clean_contrasts)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Isoform count data validation failed. "
        "See validate_isoform_count_data/validation_report.csv"
    )