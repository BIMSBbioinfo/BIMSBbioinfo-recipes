#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

FASTQ_PATH_COLUMNS = {
    "fastq", "fastq_1", "fastq_2", "fastq1", "fastq2",
    "fastq_r1", "fastq_r2", "r1", "r2",
    "read1", "read2", "read_1", "read_2",
    "read1_fastq", "read2_fastq", "r1_fastq", "r2_fastq",
    "fq1", "fq2", "fq_r1", "fq_r2",
    "file", "filepath", "path"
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
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def sniff_delimiter(path):
    return "," if path.suffix.lower() == ".csv" else "\t"


def read_table(path):
    delimiter = sniff_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            raise SystemExit(f"Input table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def find_column(fields, candidates):
    lower_to_original = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate.lower() in lower_to_original:
            return lower_to_original[candidate.lower()]
    return None


def canonical_assay(value):
    text = value.strip()
    low = text.lower()

    if low in {"rip", "ip", "pulldown", "pull_down"}:
        return "RIP"
    if low in {"input", "total", "whole_cell_input"}:
        return "INPUT"

    return text


def output_field_name(field, sample_col, condition_col, assay_col):
    if field == sample_col:
        return "sample"
    if field == condition_col:
        return "condition"
    if field == assay_col:
        return "assay"
    return field


inputs = read_input_json()

sample_sheet_value = get_input_value(inputs, "SAMPLE_SHEET", None)
if sample_sheet_value is None:
    sample_sheet_value = get_input_value(inputs, "SAMPLE_METADATA", "input/sample_sheet.csv")

sample_sheet_path = Path(sample_sheet_value)
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

if not sample_sheet_path.exists():
    raise SystemExit(f"Sample sheet does not exist: {sample_sheet_path}")

if not contrasts_path.exists():
    raise SystemExit(f"Contrast file does not exist: {contrasts_path}")

metadata_fields, metadata_rows = read_table(sample_sheet_path)

if not metadata_rows:
    raise SystemExit("Sample sheet contains no sample rows.")

sample_col = find_column(metadata_fields, ["sample", "sample_id", "name"])
condition_col = find_column(metadata_fields, ["condition", "sample_type", "group", "treatment"])
assay_col = find_column(metadata_fields, ["assay", "fraction", "sample_class", "rip_fraction"])

missing = []
if sample_col is None:
    missing.append("sample")
if condition_col is None:
    missing.append("condition")
if assay_col is None:
    missing.append("assay")

if missing:
    raise SystemExit(
        "Sample sheet is missing required metadata column(s): "
        + ", ".join(missing)
        + ". Accepted aliases include sample/sample_id/name, "
        + "condition/sample_type/group/treatment, and assay/fraction."
    )

output_fields = []
for field in metadata_fields:
    if field.lower() in FASTQ_PATH_COLUMNS:
        continue

    out_field = output_field_name(field, sample_col, condition_col, assay_col)

    if out_field not in output_fields:
        output_fields.append(out_field)

for required in ["sample", "condition", "assay"]:
    if required not in output_fields:
        output_fields.insert(0, required)

output_fields = ["sample"] + [field for field in output_fields if field != "sample"]

seen_samples = set()
clean_rows = []

for row_number, row in enumerate(metadata_rows, start=2):
    sample = row.get(sample_col, "").strip()
    condition = row.get(condition_col, "").strip()
    assay = canonical_assay(row.get(assay_col, ""))

    if not sample:
        raise SystemExit(f"Missing sample ID at sample sheet row {row_number}")

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample ID in sample sheet: {sample}")

    if not condition:
        raise SystemExit(f"Sample {sample} has empty condition at row {row_number}")

    if not assay:
        raise SystemExit(f"Sample {sample} has empty assay at row {row_number}")

    clean_row = {}

    for field in metadata_fields:
        if field.lower() in FASTQ_PATH_COLUMNS:
            continue

        out_field = output_field_name(field, sample_col, condition_col, assay_col)
        value = row.get(field, "").strip()

        if out_field == "sample":
            value = sample
        elif out_field == "condition":
            value = condition
        elif out_field == "assay":
            value = assay

        clean_row[out_field] = value

    for field in output_fields:
        clean_row.setdefault(field, "")

    clean_rows.append(clean_row)
    seen_samples.add(sample)

assays = {row["assay"] for row in clean_rows}
if "RIP" not in assays:
    raise SystemExit("Prepared metadata contains no RIP samples.")
if "INPUT" not in assays:
    raise SystemExit("Prepared metadata contains no INPUT samples.")

coldata_path = OUTDIR / "coldata.tsv"
sample_metadata_path = OUTDIR / "sample_metadata.tsv"

write_tsv(coldata_path, clean_rows, output_fields)
write_tsv(sample_metadata_path, clean_rows, output_fields)

contrast_fields, contrast_rows = read_table(contrasts_path)

required_contrast_fields = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_fields = required_contrast_fields - set(contrast_fields)

if missing_contrast_fields:
    raise SystemExit(
        "Contrast table missing required columns: "
        + ", ".join(sorted(missing_contrast_fields))
    )

for optional_field in ["subset_variable", "subset_value"]:
    if optional_field not in contrast_fields:
        contrast_fields.append(optional_field)

metadata_values = {
    field: {row.get(field, "").strip() for row in clean_rows if row.get(field, "").strip()}
    for field in output_fields
}

contrast_names = set()
clean_contrasts = []
contrast_summary_rows = []

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = row.get("contrast_name", "").strip()
    variable = row.get("variable", "").strip()
    numerator = row.get("numerator", "").strip()
    denominator = row.get("denominator", "").strip()
    subset_variable = row.get("subset_variable", "").strip()
    subset_value = row.get("subset_value", "").strip()

    if not contrast_name:
        raise SystemExit(f"Missing contrast_name at contrasts row {row_number}")

    if contrast_name in contrast_names:
        raise SystemExit(f"Duplicate contrast_name in contrasts table: {contrast_name}")

    if variable not in output_fields:
        raise SystemExit(f"Contrast variable '{variable}' is not present in prepared metadata.")

    if variable == "assay":
        numerator = canonical_assay(numerator)
        denominator = canonical_assay(denominator)

    if subset_variable == "assay":
        subset_value = canonical_assay(subset_value)

    if subset_variable and subset_variable not in output_fields:
        raise SystemExit(f"subset_variable '{subset_variable}' is not present in prepared metadata.")

    contrast_rows_subset = clean_rows
    if subset_variable:
        contrast_rows_subset = [
            sample_row for sample_row in clean_rows
            if sample_row.get(subset_variable, "") == subset_value
        ]

        if not contrast_rows_subset:
            raise SystemExit(
                f"Contrast {contrast_name} has no samples after subsetting "
                f"{subset_variable}={subset_value}."
            )

    numerator_samples = [
        sample_row["sample"] for sample_row in contrast_rows_subset
        if sample_row.get(variable, "") == numerator
    ]

    denominator_samples = [
        sample_row["sample"] for sample_row in contrast_rows_subset
        if sample_row.get(variable, "") == denominator
    ]

    if len(numerator_samples) < 2:
        raise SystemExit(
            f"Contrast {contrast_name} has fewer than 2 numerator samples after subsetting."
        )

    if len(denominator_samples) < 2:
        raise SystemExit(
            f"Contrast {contrast_name} has fewer than 2 denominator samples after subsetting."
        )

    clean_contrast = {field: row.get(field, "").strip() for field in contrast_fields}
    clean_contrast["contrast_name"] = contrast_name
    clean_contrast["variable"] = variable
    clean_contrast["numerator"] = numerator
    clean_contrast["denominator"] = denominator
    clean_contrast["subset_variable"] = subset_variable
    clean_contrast["subset_value"] = subset_value

    clean_contrasts.append(clean_contrast)
    contrast_names.add(contrast_name)

    contrast_summary_rows.append({
        "contrast_name": contrast_name,
        "variable": variable,
        "numerator": numerator,
        "denominator": denominator,
        "subset_variable": subset_variable,
        "subset_value": subset_value,
        "numerator_samples": ",".join(numerator_samples),
        "denominator_samples": ",".join(denominator_samples),
    })

if not clean_contrasts:
    raise SystemExit("Contrast table contains no contrasts.")

prepared_contrasts_path = OUTDIR / "contrasts.tsv"
write_tsv(prepared_contrasts_path, clean_contrasts, contrast_fields)

contrast_summary_path = OUTDIR / "contrast_sample_summary.tsv"
write_tsv(
    contrast_summary_path,
    contrast_summary_rows,
    [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "subset_variable",
        "subset_value",
        "numerator_samples",
        "denominator_samples",
    ],
)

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

group_summary_path = OUTDIR / "metadata_group_summary.tsv"
write_tsv(
    group_summary_path,
    group_summary_rows,
    ["column", "value", "sample_count"],
)

summary = {
    "status": "PASS",
    "input_sample_sheet": str(sample_sheet_path),
    "input_contrasts": str(contrasts_path),
    "sample_count": len(clean_rows),
    "contrast_count": len(clean_contrasts),
    "columns": output_fields,
    "samples": [row["sample"] for row in clean_rows],
    "assays": sorted(assays),
    "outputs": {
        "coldata": str(coldata_path),
        "sample_metadata": str(sample_metadata_path),
        "contrasts": str(prepared_contrasts_path),
        "contrast_sample_summary": str(contrast_summary_path),
        "metadata_group_summary": str(group_summary_path),
        "metadata_summary": str(OUTDIR / "metadata_summary.json"),
    },
}

with (OUTDIR / "metadata_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Prepared RIP-seq sample metadata.")
print(f"Samples: {summary['sample_count']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Outputs written to: {OUTDIR}")