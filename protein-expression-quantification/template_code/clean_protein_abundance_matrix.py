#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("clean_protein_abundance_matrix")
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

abundance_path = Path(get_input_value(inputs, "ABUNDANCE_MATRIX", "input/protein_abundance.tsv"))
coldata_path = Path("prepare_sample_metadata/coldata.tsv")

if not abundance_path.exists():
    raise SystemExit(f"Protein abundance matrix does not exist: {abundance_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {coldata_path}")

abundance_header, abundance_rows = read_table(abundance_path)
coldata_header, coldata_rows = read_table(coldata_path)

if "sample" not in coldata_header:
    raise SystemExit("prepare_sample_metadata/coldata.tsv must contain a 'sample' column")

sample_order = [row["sample"].strip() for row in coldata_rows if row.get("sample", "").strip()]

if not sample_order:
    raise SystemExit("Prepared sample metadata contains no samples")

identifier_candidates = ["protein_id", "protein_group", "Protein", "PG.ProteinGroups", "gene_name"]
identifier_column = None

for candidate in identifier_candidates:
    if candidate in abundance_header:
        identifier_column = candidate
        break

if identifier_column is None:
    raise SystemExit(
        "No protein identifier column found. Expected one of: "
        + ", ".join(identifier_candidates)
    )

missing_samples = [sample for sample in sample_order if sample not in abundance_header]
if missing_samples:
    raise SystemExit(
        "Samples from prepared metadata missing in abundance matrix: "
        + ", ".join(missing_samples)
    )

preferred_annotation_columns = [
    "protein_id",
    "protein_group",
    "PG.ProteinGroups",
    "Protein",
    "gene_name",
    "Gene",
    "protein_name",
    "description",
    "peptide_count",
    "unique_peptide_count",
    "coverage_percent",
]

annotation_columns = [
    column for column in preferred_annotation_columns
    if column in abundance_header and column not in sample_order
]

if identifier_column not in annotation_columns:
    annotation_columns.insert(0, identifier_column)

annotation_columns = list(dict.fromkeys(annotation_columns))

clean_rows = []
missingness_rows = []
seen_identifiers = set()
dropped_duplicate = 0
dropped_all_missing = 0
dropped_high_missing = 0
max_missing_fraction = 0.5

for row_number, row in enumerate(abundance_rows, start=2):
    protein_identifier = row.get(identifier_column, "").strip()

    if not protein_identifier:
        raise SystemExit(f"Missing protein identifier at abundance row {row_number}")

    if protein_identifier in seen_identifiers:
        dropped_duplicate += 1
        continue

    seen_identifiers.add(protein_identifier)

    values = {}
    missing_count = 0
    numeric_count = 0
    zero_count = 0

    for sample in sample_order:
        raw_value = row.get(sample, "").strip()

        if raw_value == "" or raw_value.upper() in {"NA", "NAN", "NULL"}:
            values[sample] = ""
            missing_count += 1
            continue

        try:
            numeric = float(raw_value)
        except ValueError:
            raise SystemExit(
                f"Non-numeric abundance value at row {row_number}, sample {sample}: {raw_value}"
            )

        if numeric < 0:
            raise SystemExit(
                f"Negative abundance value at row {row_number}, sample {sample}: {raw_value}"
            )

        if numeric == 0:
            zero_count += 1

        numeric_count += 1
        values[sample] = f"{numeric:.6g}"

    missing_fraction = missing_count / len(sample_order)

    missingness_rows.append({
        "protein_id": protein_identifier,
        "numeric_values": numeric_count,
        "missing_values": missing_count,
        "missing_fraction": round(missing_fraction, 4),
        "zero_values": zero_count,
    })

    if numeric_count == 0:
        dropped_all_missing += 1
        continue

    if missing_fraction > max_missing_fraction:
        dropped_high_missing += 1
        continue

    clean_row = {}

    for column in annotation_columns:
        clean_row[column] = row.get(column, "").strip()

    if "protein_id" not in clean_row:
        clean_row["protein_id"] = protein_identifier

    if "gene_name" not in clean_row:
        clean_row["gene_name"] = row.get("Gene", "").strip()

    for sample in sample_order:
        clean_row[sample] = values[sample]

    clean_rows.append(clean_row)

if not clean_rows:
    raise SystemExit("No protein rows remain after cleaning")

output_annotation_columns = []
for column in ["protein_id", "protein_group", "PG.ProteinGroups", "Protein", "gene_name", "Gene", "protein_name", "description", "peptide_count", "unique_peptide_count", "coverage_percent"]:
    if column in clean_rows[0] and column not in output_annotation_columns:
        output_annotation_columns.append(column)

if "protein_id" not in output_annotation_columns:
    output_annotation_columns.insert(0, "protein_id")

if "gene_name" in clean_rows[0] and "gene_name" not in output_annotation_columns:
    output_annotation_columns.append("gene_name")

output_fields = output_annotation_columns + sample_order

clean_matrix_path = OUTDIR / "clean_protein_abundance.tsv"
write_tsv(clean_matrix_path, clean_rows, output_fields)

missingness_path = OUTDIR / "protein_missingness.tsv"
write_tsv(
    missingness_path,
    missingness_rows,
    ["protein_id", "numeric_values", "missing_values", "missing_fraction", "zero_values"],
)

sample_missingness_rows = []
for sample in sample_order:
    missing_count = sum(
        1
        for row in clean_rows
        if row.get(sample, "").strip() == ""
    )
    sample_missingness_rows.append({
        "sample": sample,
        "protein_rows_after_filtering": len(clean_rows),
        "missing_values": missing_count,
        "missing_fraction": round(missing_count / len(clean_rows), 4),
    })

sample_missingness_path = OUTDIR / "sample_missingness.tsv"
write_tsv(
    sample_missingness_path,
    sample_missingness_rows,
    ["sample", "protein_rows_after_filtering", "missing_values", "missing_fraction"],
)

summary = {
    "input_abundance_matrix": str(abundance_path),
    "input_coldata": str(coldata_path),
    "identifier_column": identifier_column,
    "input_protein_rows": len(abundance_rows),
    "output_protein_rows": len(clean_rows),
    "sample_count": len(sample_order),
    "max_missing_fraction": max_missing_fraction,
    "dropped_duplicate_proteins": dropped_duplicate,
    "dropped_all_missing_proteins": dropped_all_missing,
    "dropped_high_missing_proteins": dropped_high_missing,
    "sample_order": sample_order,
    "outputs": {
        "clean_protein_abundance": str(clean_matrix_path),
        "protein_missingness": str(missingness_path),
        "sample_missingness": str(sample_missingness_path),
        "cleaning_summary": str(OUTDIR / "cleaning_summary.json"),
    },
}

with (OUTDIR / "cleaning_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Cleaned protein abundance matrix.")
print(f"Input proteins: {summary['input_protein_rows']}")
print(f"Output proteins: {summary['output_protein_rows']}")
print(f"Samples: {summary['sample_count']}")
print(f"Outputs written to: {OUTDIR}")