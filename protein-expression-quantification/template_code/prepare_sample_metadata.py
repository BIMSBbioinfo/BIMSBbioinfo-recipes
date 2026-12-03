#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)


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
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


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


inputs = read_input_json()

metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

if not metadata_path.exists():
    raise SystemExit(f"Sample metadata file does not exist: {metadata_path}")

if not contrasts_path.exists():
    raise SystemExit(f"Contrast file does not exist: {contrasts_path}")

metadata_fields, metadata_rows = read_table(metadata_path)

if "sample" not in metadata_fields:
    raise SystemExit("Sample metadata must contain a 'sample' column.")

if not metadata_rows:
    raise SystemExit("Sample metadata contains no sample rows.")

seen_samples = set()
clean_rows = []

for row_number, row in enumerate(metadata_rows, start=2):
    sample = row.get("sample", "").strip()

    if not sample:
        raise SystemExit(f"Missing sample ID at metadata row {row_number}")

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample ID in metadata: {sample}")

    clean_row = {field: row.get(field, "").strip() for field in metadata_fields}
    clean_row["sample"] = sample

    clean_rows.append(clean_row)
    seen_samples.add(sample)

output_fields = ["sample"] + [field for field in metadata_fields if field != "sample"]

coldata_path = OUTDIR / "coldata.tsv"
write_tsv(coldata_path, clean_rows, output_fields)

sample_metadata_path = OUTDIR / "sample_metadata.tsv"
shutil.copyfile(coldata_path, sample_metadata_path)

contrast_fields, contrast_rows = read_table(contrasts_path)

required_contrast_fields = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_fields = required_contrast_fields - set(contrast_fields)

if missing_contrast_fields:
    raise SystemExit(
        "Contrast table missing required columns: "
        + ", ".join(sorted(missing_contrast_fields))
    )

metadata_values = {
    field: {row.get(field, "").strip() for row in clean_rows if row.get(field, "").strip()}
    for field in output_fields
}

contrast_names = set()
clean_contrasts = []

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = row.get("contrast_name", "").strip()
    variable = row.get("variable", "").strip()
    numerator = row.get("numerator", "").strip()
    denominator = row.get("denominator", "").strip()

    if not contrast_name:
        raise SystemExit(f"Missing contrast_name at contrasts row {row_number}")

    if contrast_name in contrast_names:
        raise SystemExit(f"Duplicate contrast_name in contrasts table: {contrast_name}")

    if variable not in output_fields:
        raise SystemExit(f"Contrast variable '{variable}' is not present in prepared metadata.")

    if numerator not in metadata_values.get(variable, set()):
        raise SystemExit(f"Numerator group '{numerator}' not found in metadata column '{variable}'.")

    if denominator not in metadata_values.get(variable, set()):
        raise SystemExit(f"Denominator group '{denominator}' not found in metadata column '{variable}'.")

    clean_contrasts.append({field: row.get(field, "").strip() for field in contrast_fields})
    contrast_names.add(contrast_name)

prepared_contrasts_path = OUTDIR / "contrasts.tsv"
write_tsv(prepared_contrasts_path, clean_contrasts, contrast_fields)

summary = {
    "input_metadata": str(metadata_path),
    "input_contrasts": str(contrasts_path),
    "sample_count": len(clean_rows),
    "contrast_count": len(clean_contrasts),
    "columns": output_fields,
    "samples": [row["sample"] for row in clean_rows],
    "outputs": {
        "coldata": str(coldata_path),
        "sample_metadata": str(sample_metadata_path),
        "contrasts": str(prepared_contrasts_path),
        "metadata_summary": str(OUTDIR / "metadata_summary.json"),
    },
}

with (OUTDIR / "metadata_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Prepared protein expression sample metadata.")
print(f"Samples: {summary['sample_count']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Outputs written to: {OUTDIR}")