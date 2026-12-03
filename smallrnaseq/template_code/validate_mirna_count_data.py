#!/usr/bin/env python3

import csv
import json
from pathlib import Path


OUTDIR = Path("validate_mirna_count_data")
OUTDIR.mkdir(parents=True, exist_ok=True)

REPORT_OUT = OUTDIR / "validation_report.csv"
SUMMARY_OUT = OUTDIR / "input_summary.json"
MATRIX_STATS_OUT = OUTDIR / "count_matrix_stats.tsv"


COUNTS_PATH = Path("collate_mirna_count_matrix/raw_counts.tsv")
COLDATA_PATH = Path("collate_mirna_count_matrix/coldata.tsv")
CONTRASTS_PATH = Path("collate_mirna_count_matrix/contrasts.tsv")


def add_issue(issues, severity, item, message):
    issues.append({
        "severity": severity,
        "item": item,
        "message": message,
    })


def read_coldata(path, issues):
    rows = []

    if not path.exists():
        add_issue(issues, "error", str(path), "coldata file does not exist")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            add_issue(issues, "error", str(path), "coldata has no header")
            return rows

        if "sample" not in reader.fieldnames:
            add_issue(issues, "error", str(path), "coldata lacks sample column")
            return rows

        for row_number, row in enumerate(reader, start=2):
            sample = (row.get("sample") or "").strip()

            if not sample:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "empty sample at row " + str(row_number),
                )
                continue

            clean = {}
            for field in reader.fieldnames:
                clean[field] = (row.get(field) or "").strip()

            rows.append(clean)

    samples = [row["sample"] for row in rows]

    duplicates = sorted({
        sample
        for sample in samples
        if samples.count(sample) > 1
    })

    if duplicates:
        add_issue(
            issues,
            "error",
            str(path),
            "duplicate samples: " + ", ".join(duplicates),
        )

    return rows


def parse_count(raw, row_number, sample, feature_id, issues):
    value = str(raw or "").strip()

    try:
        numeric = float(value)
    except ValueError:
        add_issue(
            issues,
            "error",
            "count matrix",
            "non-numeric count at row "
            + str(row_number)
            + ", feature "
            + feature_id
            + ", sample "
            + sample
            + ": "
            + value,
        )
        return 0

    count = int(round(numeric))

    if abs(numeric - count) > 1e-8:
        add_issue(
            issues,
            "error",
            "count matrix",
            "non-integer count at row "
            + str(row_number)
            + ", feature "
            + feature_id
            + ", sample "
            + sample
            + ": "
            + value,
        )

    if count < 0:
        add_issue(
            issues,
            "error",
            "count matrix",
            "negative count at row "
            + str(row_number)
            + ", feature "
            + feature_id
            + ", sample "
            + sample,
        )

    return count


def read_count_matrix(path, issues):
    if not path.exists():
        add_issue(issues, "error", str(path), "count matrix does not exist")
        return [], [], {}

    feature_ids = []
    samples = []
    counts = {}

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)

        if not header:
            add_issue(issues, "error", str(path), "count matrix has no header")
            return [], [], {}

        if len(header) < 2:
            add_issue(
                issues,
                "error",
                str(path),
                "count matrix needs feature_id plus sample columns",
            )
            return [], [], {}

        feature_col = header[0].strip()
        samples = [value.strip() for value in header[1:]]

        if feature_col not in ("feature_id", "GeneID", "miRNA", "mirna_id"):
            add_issue(
                issues,
                "warning",
                str(path),
                "first column is not named feature_id",
            )

        if any(not sample for sample in samples):
            add_issue(
                issues,
                "error",
                str(path),
                "count matrix has empty sample column names",
            )

        duplicated_samples = sorted({
            sample
            for sample in samples
            if samples.count(sample) > 1
        })

        if duplicated_samples:
            add_issue(
                issues,
                "error",
                str(path),
                "duplicate sample columns: "
                + ", ".join(duplicated_samples),
            )

        seen_features = set()

        for row_number, row in enumerate(reader, start=2):
            if not row or not any(cell.strip() for cell in row):
                continue

            if len(row) != len(header):
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "row "
                    + str(row_number)
                    + " has "
                    + str(len(row))
                    + " columns but header has "
                    + str(len(header)),
                )
                continue

            feature_id = row[0].strip()

            if not feature_id:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "missing feature ID at row " + str(row_number),
                )
                continue

            if feature_id in seen_features:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "duplicate feature ID: " + feature_id,
                )
                continue

            seen_features.add(feature_id)
            feature_ids.append(feature_id)
            counts[feature_id] = {}

            for sample, raw in zip(samples, row[1:]):
                counts[feature_id][sample] = parse_count(
                    raw,
                    row_number,
                    sample,
                    feature_id,
                    issues,
                )

    if not feature_ids:
        add_issue(issues, "error", str(path), "count matrix has no features")

    return feature_ids, samples, counts


def read_contrasts(path, coldata_rows, issues):
    rows = []

    if not path.exists():
        add_issue(issues, "error", str(path), "contrast table does not exist")
        return rows

    coldata_fields = set()
    values_by_field = {}

    if coldata_rows:
        for field in coldata_rows[0].keys():
            coldata_fields.add(field)
            values_by_field[field] = sorted({
                row.get(field, "")
                for row in coldata_rows
                if row.get(field, "")
            })

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            add_issue(issues, "error", str(path), "contrast table has no header")
            return rows

        required = {"contrast_name", "variable", "numerator", "denominator"}
        missing = required - set(reader.fieldnames)

        if missing:
            add_issue(
                issues,
                "error",
                str(path),
                "contrast table missing columns: "
                + ", ".join(sorted(missing)),
            )
            return rows

        for row_number, row in enumerate(reader, start=2):
            contrast_name = (row.get("contrast_name") or "").strip()
            variable = (row.get("variable") or "").strip()
            numerator = (row.get("numerator") or "").strip()
            denominator = (row.get("denominator") or "").strip()

            if not contrast_name:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "empty contrast_name at row " + str(row_number),
                )

            if not variable:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "empty variable at row " + str(row_number),
                )

            if not numerator or not denominator:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "missing numerator or denominator at row "
                    + str(row_number),
                )

            if variable and variable not in coldata_fields:
                add_issue(
                    issues,
                    "error",
                    str(path),
                    "contrast variable not present in metadata: "
                    + variable,
                )

            if variable in values_by_field:
                available = values_by_field[variable]

                if numerator and numerator not in available:
                    add_issue(
                        issues,
                        "error",
                        str(path),
                        "numerator "
                        + numerator
                        + " not found in "
                        + variable,
                    )

                if denominator and denominator not in available:
                    add_issue(
                        issues,
                        "error",
                        str(path),
                        "denominator "
                        + denominator
                        + " not found in "
                        + variable,
                    )

            rows.append({
                "contrast_name": contrast_name,
                "variable": variable,
                "numerator": numerator,
                "denominator": denominator,
            })

    if not rows:
        add_issue(issues, "error", str(path), "contrast table has no rows")

    return rows


issues = []

coldata_rows = read_coldata(COLDATA_PATH, issues)
feature_ids, count_samples, counts = read_count_matrix(COUNTS_PATH, issues)
contrast_rows = read_contrasts(CONTRASTS_PATH, coldata_rows, issues)

metadata_samples = [row["sample"] for row in coldata_rows]

missing_in_counts = [
    sample
    for sample in metadata_samples
    if sample not in count_samples
]

extra_in_counts = [
    sample
    for sample in count_samples
    if sample not in metadata_samples
]

if missing_in_counts:
    add_issue(
        issues,
        "error",
        "sample matching",
        "metadata samples missing from count matrix: "
        + ", ".join(missing_in_counts),
    )

if extra_in_counts:
    add_issue(
        issues,
        "warning",
        "sample matching",
        "count matrix has samples not present in metadata: "
        + ", ".join(extra_in_counts),
    )

total_counts = 0
nonzero_features = 0

for feature_id in feature_ids:
    feature_total = 0

    for sample in count_samples:
        feature_total += counts.get(feature_id, {}).get(sample, 0)

    total_counts += feature_total

    if feature_total > 0:
        nonzero_features += 1

if feature_ids and nonzero_features == 0:
    add_issue(
        issues,
        "error",
        "count matrix",
        "all miRNA features have zero counts",
    )

with REPORT_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = ["severity", "item", "message"]
    writer = csv.DictWriter(fh, fieldnames=fieldnames)
    writer.writeheader()

    if issues:
        writer.writerows(issues)
    else:
        writer.writerow({
            "severity": "info",
            "item": "all",
            "message": "No issues found",
        })

with MATRIX_STATS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["metric", "value"])
    writer.writerow(["feature_count", len(feature_ids)])
    writer.writerow(["sample_count", len(count_samples)])
    writer.writerow(["metadata_sample_count", len(metadata_samples)])
    writer.writerow(["contrast_count", len(contrast_rows)])
    writer.writerow(["total_counts", total_counts])
    writer.writerow(["nonzero_feature_count", nonzero_features])

error_count = sum(1 for issue in issues if issue["severity"] == "error")
warning_count = sum(1 for issue in issues if issue["severity"] == "warning")

summary = {
    "counts_path": str(COUNTS_PATH),
    "coldata_path": str(COLDATA_PATH),
    "contrasts_path": str(CONTRASTS_PATH),
    "feature_count": len(feature_ids),
    "sample_count": len(count_samples),
    "metadata_sample_count": len(metadata_samples),
    "contrast_count": len(contrast_rows),
    "total_counts": total_counts,
    "nonzero_feature_count": nonzero_features,
    "error_count": error_count,
    "warning_count": warning_count,
    "status": "passed" if error_count == 0 else "failed",
    "outputs": {
        "validation_report": str(REPORT_OUT),
        "count_matrix_stats": str(MATRIX_STATS_OUT),
    },
}

with SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

if error_count > 0:
    raise SystemExit(
        "miRNA count validation failed with "
        + str(error_count)
        + " error(s). See "
        + str(REPORT_OUT)
    )

print("Validated miRNA count data.")
print(f"Features: {len(feature_ids)}")
print(f"Samples: {len(count_samples)}")
print(f"Contrasts: {len(contrast_rows)}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")