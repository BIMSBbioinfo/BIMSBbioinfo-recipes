#!/usr/bin/env python3
# language: python

import csv
import html
import json
import shutil
from datetime import datetime
from pathlib import Path


OUTDIR = Path("standardize_isoform_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_COUNTS = Path("validate_isoform_count_data/isoform_counts.tsv")
INPUT_COLDATA = Path("validate_isoform_count_data/coldata.tsv")
INPUT_CONTRASTS = Path("validate_isoform_count_data/contrasts.tsv")
INPUT_ISOFORM_METADATA = Path("validate_isoform_count_data/isoform_metadata.tsv")

STANDARDIZED_COUNTS = OUTDIR / "standardized_isoform_counts.tsv"
DESEQ2_COUNTS = OUTDIR / "deseq2_isoform_count_matrix.tsv"
ISOFORM_METADATA_OUT = OUTDIR / "isoform_metadata.tsv"
COLDATA_OUT = OUTDIR / "coldata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
DROPPED_ISOFORMS = OUTDIR / "dropped_isoforms.tsv"
SAMPLE_SUMMARY = OUTDIR / "sample_count_summary.tsv"
STANDARDIZATION_REPORT = OUTDIR / "standardization_report.csv"
SUMMARY_TSV = OUTDIR / "count_matrix_summary.tsv"
SUMMARY_JSON = OUTDIR / "count_matrix_summary.json"
OUTPUT_PATHS = OUTDIR / "output_paths.tsv"
REPORT_HTML = OUTDIR / "report.html"

ANNOTATION_COLUMNS = {
    "isoform_id",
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


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def read_tsv(path, label, issues, required=True):
    path = Path(path)

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, str(path), "File does not exist")
        return [], []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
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


def parse_count(value):
    numeric = float(value)
    if numeric < 0:
        raise ValueError("negative")
    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise ValueError("non_integer")
    return rounded


def copy_if_exists(source, destination):
    source = Path(source)
    destination = Path(destination)
    if source.exists():
        shutil.copyfile(source, destination)
        return str(destination)
    return ""


issues = []

count_fields, count_rows = read_tsv(INPUT_COUNTS, "ISOFORM_COUNTS", issues, required=True)
coldata_fields, coldata_rows = read_tsv(INPUT_COLDATA, "COLDATA", issues, required=True)
contrast_fields, contrast_rows = read_tsv(INPUT_CONTRASTS, "CONTRASTS", issues, required=True)
metadata_fields, metadata_rows = read_tsv(INPUT_ISOFORM_METADATA, "ISOFORM_METADATA", issues, required=False)

if "sample" not in coldata_fields:
    add_issue(issues, "ERROR", "COLDATA", str(INPUT_COLDATA), "coldata.tsv must contain a sample column")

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
            continue

        sample_order.append(sample)
        seen_samples.add(sample)

if not sample_order:
    add_issue(issues, "ERROR", "COLDATA", str(INPUT_COLDATA), "No samples found in coldata")

if not count_fields:
    add_issue(issues, "ERROR", "ISOFORM_COUNTS", str(INPUT_COUNTS), "No count matrix fields found")

isoform_col = ""
if count_fields:
    for candidate in ["isoform_id", "transcript_id", "feature_id"]:
        if candidate in count_fields:
            isoform_col = candidate
            break

    if not isoform_col:
        isoform_col = count_fields[0]
        add_issue(
            issues,
            "WARNING",
            "ISOFORM_COUNTS",
            isoform_col,
            "No isoform_id/transcript_id/feature_id column found; first column will be treated as isoform ID",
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

extra_count_columns = [
    field for field in count_fields
    if field not in sample_order and field not in ANNOTATION_COLUMNS
]

if extra_count_columns:
    add_issue(
        issues,
        "WARNING",
        "ISOFORM_COUNTS",
        "extra_columns",
        "Extra non-sample columns ignored: " + ", ".join(extra_count_columns),
    )

metadata_by_isoform = {}

for row in metadata_rows:
    metadata_isoform = (
        row.get("isoform_id")
        or row.get("transcript_id")
        or row.get("feature_id")
        or ""
    ).strip()

    if metadata_isoform:
        metadata_by_isoform[metadata_isoform] = row

standardized_rows = []
deseq2_rows = []
metadata_out_rows = []
dropped_rows = []

seen_isoforms = set()
duplicate_isoforms = set()

sample_totals = {sample: 0 for sample in sample_order}
detected_by_sample = {sample: 0 for sample in sample_order}

input_isoform_count = 0
kept_isoform_count = 0
dropped_all_zero_count = 0
total_count_sum = 0

for row_number, row in enumerate(count_rows, start=2):
    isoform_id = row.get(isoform_col, "").strip()

    if not isoform_id:
        add_issue(issues, "ERROR", "ISOFORM_COUNTS", row_number, "Missing isoform ID")
        continue

    if isoform_id in seen_isoforms:
        duplicate_isoforms.add(isoform_id)
        continue

    seen_isoforms.add(isoform_id)
    input_isoform_count += 1

    counts = {}
    row_sum = 0
    row_has_error = False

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
            row_has_error = True
            continue

        try:
            count = parse_count(raw_value)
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
            row_has_error = True
            continue

        counts[sample] = count
        row_sum += count

    if row_has_error:
        continue

    metadata = metadata_by_isoform.get(isoform_id, {})

    gene_id = row.get("gene_id", metadata.get("gene_id", ""))
    gene_name = row.get("gene_name", metadata.get("gene_name", metadata.get("gene_symbol", "")))
    transcript_length = row.get(
        "transcript_length",
        row.get("length", metadata.get("transcript_length", metadata.get("length", ""))),
    )

    if row_sum == 0:
        dropped_all_zero_count += 1
        dropped_rows.append({
            "isoform_id": isoform_id,
            "gene_id": gene_id,
            "gene_name": gene_name,
            "reason": "all_zero_counts",
        })
        continue

    standardized_row = {
        "isoform_id": isoform_id,
        "gene_id": gene_id,
        "gene_name": gene_name,
        "transcript_length": transcript_length,
    }

    deseq2_row = {
        "isoform_id": isoform_id,
    }

    for sample in sample_order:
        count = counts[sample]
        standardized_row[sample] = count
        deseq2_row[sample] = count
        sample_totals[sample] += count
        total_count_sum += count

        if count > 0:
            detected_by_sample[sample] += 1

    standardized_rows.append(standardized_row)
    deseq2_rows.append(deseq2_row)

    metadata_out_rows.append({
        "isoform_id": isoform_id,
        "gene_id": gene_id,
        "gene_name": gene_name,
        "transcript_length": transcript_length,
        "seqname": metadata.get("seqname", row.get("seqname", "")),
        "strand": metadata.get("strand", row.get("strand", "")),
    })

    kept_isoform_count += 1

if duplicate_isoforms:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_COUNTS",
        "isoform_id",
        "Duplicate isoform IDs: " + ", ".join(sorted(duplicate_isoforms)[:20]),
    )

if kept_isoform_count == 0:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_COUNTS",
        str(INPUT_COUNTS),
        "No non-zero isoforms remain after standardization",
    )

sample_summary_rows = []

for sample in sample_order:
    sample_summary_rows.append({
        "sample": sample,
        "total_counts": sample_totals[sample],
        "detected_isoforms": detected_by_sample[sample],
    })

summary_rows = [
    {"metric": "input_isoform_count", "value": input_isoform_count},
    {"metric": "kept_isoform_count", "value": kept_isoform_count},
    {"metric": "dropped_all_zero_isoforms", "value": dropped_all_zero_count},
    {"metric": "sample_count", "value": len(sample_order)},
    {"metric": "total_count_sum", "value": total_count_sum},
]

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "item": "",
        "message": "No standardization issues found",
    })

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count:
    status = "FAIL"
elif warning_count:
    status = "WARNING"

standardized_fields = ["isoform_id", "gene_id", "gene_name", "transcript_length"] + sample_order
deseq2_fields = ["isoform_id"] + sample_order
metadata_out_fields = ["isoform_id", "gene_id", "gene_name", "transcript_length", "seqname", "strand"]

write_tsv(STANDARDIZED_COUNTS, standardized_rows, standardized_fields)
write_tsv(DESEQ2_COUNTS, deseq2_rows, deseq2_fields)
write_tsv(ISOFORM_METADATA_OUT, metadata_out_rows, metadata_out_fields)
write_tsv(DROPPED_ISOFORMS, dropped_rows, ["isoform_id", "gene_id", "gene_name", "reason"])
write_tsv(SAMPLE_SUMMARY, sample_summary_rows, ["sample", "total_counts", "detected_isoforms"])
write_csv(STANDARDIZATION_REPORT, issues, ["level", "source", "item", "message"])
write_tsv(SUMMARY_TSV, summary_rows, ["metric", "value"])

coldata_out = copy_if_exists(INPUT_COLDATA, COLDATA_OUT)
contrasts_out = copy_if_exists(INPUT_CONTRASTS, CONTRASTS_OUT)

output_path_rows = [
    {"name": "STANDARDIZED_ISOFORM_COUNTS", "path": str(STANDARDIZED_COUNTS)},
    {"name": "DESEQ2_ISOFORM_COUNTS", "path": str(DESEQ2_COUNTS)},
    {"name": "ISOFORM_METADATA", "path": str(ISOFORM_METADATA_OUT)},
    {"name": "COLDATA", "path": coldata_out},
    {"name": "CONTRASTS", "path": contrasts_out},
    {"name": "DROPPED_ISOFORMS", "path": str(DROPPED_ISOFORMS)},
    {"name": "SAMPLE_SUMMARY", "path": str(SAMPLE_SUMMARY)},
    {"name": "STANDARDIZATION_REPORT", "path": str(STANDARDIZATION_REPORT)},
    {"name": "COUNT_MATRIX_SUMMARY", "path": str(SUMMARY_TSV)},
]

write_tsv(OUTPUT_PATHS, output_path_rows, ["name", "path"])

summary = {
    "status": status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "input_counts": str(INPUT_COUNTS),
    "input_coldata": str(INPUT_COLDATA),
    "input_contrasts": str(INPUT_CONTRASTS),
    "input_isoform_metadata": str(INPUT_ISOFORM_METADATA),
    "input_isoform_count": input_isoform_count,
    "kept_isoform_count": kept_isoform_count,
    "dropped_all_zero_isoforms": dropped_all_zero_count,
    "sample_count": len(sample_order),
    "sample_order": sample_order,
    "total_count_sum": total_count_sum,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "standardized_isoform_counts": str(STANDARDIZED_COUNTS),
        "deseq2_isoform_count_matrix": str(DESEQ2_COUNTS),
        "isoform_metadata": str(ISOFORM_METADATA_OUT),
        "coldata": coldata_out,
        "contrasts": contrasts_out,
        "dropped_isoforms": str(DROPPED_ISOFORMS),
        "sample_summary": str(SAMPLE_SUMMARY),
        "standardization_report": str(STANDARDIZATION_REPORT),
        "count_matrix_summary": str(SUMMARY_TSV),
        "output_paths": str(OUTPUT_PATHS),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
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

sample_rows_html = []
for row in sample_summary_rows:
    sample_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['total_counts']))}</td>"
        f"<td>{html.escape(str(row['detected_isoforms']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Standardized isoform count matrix</title>
</head>
<body>
  <h1>Standardized isoform count matrix</h1>
  <ul>
    <li>Status: <code>{html.escape(status)}</code></li>
    <li>Input isoforms: <code>{input_isoform_count}</code></li>
    <li>Kept isoforms: <code>{kept_isoform_count}</code></li>
    <li>Dropped all-zero isoforms: <code>{dropped_all_zero_count}</code></li>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Total count sum: <code>{total_count_sum}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Per-sample count summary</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr>
      <th>Sample</th>
      <th>Total counts</th>
      <th>Detected isoforms</th>
    </tr>
    {''.join(sample_rows_html)}
  </table>

  <h2>Issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="standardized_isoform_counts.tsv">standardized_isoform_counts.tsv</a></li>
    <li><a href="deseq2_isoform_count_matrix.tsv">deseq2_isoform_count_matrix.tsv</a></li>
    <li><a href="isoform_metadata.tsv">isoform_metadata.tsv</a></li>
    <li><a href="coldata.tsv">coldata.tsv</a></li>
    <li><a href="contrasts.tsv">contrasts.tsv</a></li>
    <li><a href="dropped_isoforms.tsv">dropped_isoforms.tsv</a></li>
    <li><a href="sample_count_summary.tsv">sample_count_summary.tsv</a></li>
    <li><a href="standardization_report.csv">standardization_report.csv</a></li>
    <li><a href="count_matrix_summary.tsv">count_matrix_summary.tsv</a></li>
    <li><a href="count_matrix_summary.json">count_matrix_summary.json</a></li>
    <li><a href="output_paths.tsv">output_paths.tsv</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Standardized isoform count matrix.")
print(f"Status: {status}")
print(f"Input isoforms: {input_isoform_count}")
print(f"Kept isoforms: {kept_isoform_count}")
print(f"Dropped all-zero isoforms: {dropped_all_zero_count}")
print(f"Samples: {len(sample_order)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Isoform count matrix standardization failed. "
        "See standardize_isoform_count_matrix/standardization_report.csv"
    )