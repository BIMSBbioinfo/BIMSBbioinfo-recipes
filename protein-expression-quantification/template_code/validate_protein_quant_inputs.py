#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("validate_protein_quant_inputs")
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


def read_table(path, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required input file does not exist: {path}")
        return [], []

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

    return reader.fieldnames, rows


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


inputs = read_input_json()

abundance_path = Path(get_input_value(inputs, "ABUNDANCE_MATRIX", "input/protein_abundance.tsv"))
metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))
annotation_path = Path(get_input_value(inputs, "PROTEIN_ANNOTATION", "input/reference/protein_annotation.tsv"))
protein_sets_path = Path(get_input_value(inputs, "PROTEIN_SETS", "input/reference/protein_sets.gmt"))

issues = []

for label, path, required in [
    ("ABUNDANCE_MATRIX", abundance_path, True),
    ("SAMPLE_METADATA", metadata_path, True),
    ("CONTRASTS", contrasts_path, True),
    ("PROTEIN_ANNOTATION", annotation_path, False),
    ("PROTEIN_SETS", protein_sets_path, False),
]:
    if not path.exists():
        severity = "ERROR" if required else "WARNING"
        issues.append({
            "severity": severity,
            "input": label,
            "issue": f"File does not exist: {path}"
        })

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(OUTDIR / "validation_issues.csv", issues, ["severity", "input", "issue"])
    raise SystemExit("Required input files are missing. See validate_protein_quant_inputs/validation_issues.csv")

abundance_header, abundance_rows = read_table(abundance_path, required=True)
metadata_header, metadata_rows = read_table(metadata_path, required=True)
contrasts_header, contrast_rows = read_table(contrasts_path, required=True)

if not abundance_rows:
    issues.append({
        "severity": "ERROR",
        "input": "ABUNDANCE_MATRIX",
        "issue": "Abundance matrix contains no protein rows"
    })

if not metadata_rows:
    issues.append({
        "severity": "ERROR",
        "input": "SAMPLE_METADATA",
        "issue": "Sample metadata contains no sample rows"
    })

if not contrast_rows:
    issues.append({
        "severity": "ERROR",
        "input": "CONTRASTS",
        "issue": "Contrast table contains no contrasts"
    })

identifier_candidates = ["protein_id", "protein_group", "Protein", "PG.ProteinGroups", "gene_name"]
identifier_column = None
for candidate in identifier_candidates:
    if candidate in abundance_header:
        identifier_column = candidate
        break

if identifier_column is None:
    issues.append({
        "severity": "ERROR",
        "input": "ABUNDANCE_MATRIX",
        "issue": "No protein identifier column found. Expected one of: " + ", ".join(identifier_candidates)
    })

metadata_required = {"sample"}
missing_metadata_cols = metadata_required - set(metadata_header)
if missing_metadata_cols:
    issues.append({
        "severity": "ERROR",
        "input": "SAMPLE_METADATA",
        "issue": "Missing required metadata columns: " + ", ".join(sorted(missing_metadata_cols))
    })

contrast_required = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_cols = contrast_required - set(contrasts_header)
if missing_contrast_cols:
    issues.append({
        "severity": "ERROR",
        "input": "CONTRASTS",
        "issue": "Missing required contrast columns: " + ", ".join(sorted(missing_contrast_cols))
    })

metadata_samples = []
sample_seen = set()

if "sample" in metadata_header:
    for row_number, row in enumerate(metadata_rows, start=2):
        sample = row.get("sample", "").strip()

        if not sample:
            issues.append({
                "severity": "ERROR",
                "input": "SAMPLE_METADATA",
                "issue": f"Missing sample name at row {row_number}"
            })
            continue

        if sample in sample_seen:
            issues.append({
                "severity": "ERROR",
                "input": "SAMPLE_METADATA",
                "issue": f"Duplicate sample name in metadata: {sample}"
            })
        else:
            sample_seen.add(sample)
            metadata_samples.append(sample)

metadata_sample_set = set(metadata_samples)

non_quant_columns = {
    "protein_id",
    "protein_group",
    "Protein",
    "PG.ProteinGroups",
    "gene_name",
    "Gene",
    "protein_name",
    "description",
    "peptide_count",
    "unique_peptide_count",
    "coverage_percent",
    "sequence_coverage",
    "molecular_weight",
    "q_value",
    "score",
}

abundance_sample_columns = [
    column for column in abundance_header
    if column in metadata_sample_set
]

if metadata_samples:
    missing_from_abundance = [sample for sample in metadata_samples if sample not in abundance_header]
    if missing_from_abundance:
        issues.append({
            "severity": "ERROR",
            "input": "ABUNDANCE_MATRIX",
            "issue": "Metadata samples missing from abundance matrix: " + ", ".join(missing_from_abundance)
        })

if not abundance_sample_columns and metadata_samples:
    issues.append({
        "severity": "ERROR",
        "input": "ABUNDANCE_MATRIX",
        "issue": "No abundance sample columns match sample_metadata.tsv"
    })

extra_abundance_columns = [
    column for column in abundance_header
    if column not in non_quant_columns and column not in metadata_sample_set
]

if extra_abundance_columns:
    issues.append({
        "severity": "WARNING",
        "input": "ABUNDANCE_MATRIX",
        "issue": "Columns not recognized as metadata or sample abundance columns: " + ", ".join(extra_abundance_columns)
    })

protein_seen = set()
missing_values_by_sample = {sample: 0 for sample in abundance_sample_columns}
numeric_values_by_sample = {sample: 0 for sample in abundance_sample_columns}
zero_values_by_sample = {sample: 0 for sample in abundance_sample_columns}
negative_values_by_sample = {sample: 0 for sample in abundance_sample_columns}

for row_number, row in enumerate(abundance_rows, start=2):
    if identifier_column:
        protein_id = row.get(identifier_column, "").strip()

        if not protein_id:
            issues.append({
                "severity": "ERROR",
                "input": "ABUNDANCE_MATRIX",
                "issue": f"Missing protein identifier at row {row_number}"
            })
        elif protein_id in protein_seen:
            issues.append({
                "severity": "ERROR",
                "input": "ABUNDANCE_MATRIX",
                "issue": f"Duplicate protein identifier: {protein_id}"
            })
        else:
            protein_seen.add(protein_id)

    for sample in abundance_sample_columns:
        raw_value = row.get(sample, "").strip()

        if raw_value == "" or raw_value.upper() in {"NA", "NAN", "NULL"}:
            missing_values_by_sample[sample] += 1
            continue

        try:
            numeric = float(raw_value)
        except ValueError:
            issues.append({
                "severity": "ERROR",
                "input": "ABUNDANCE_MATRIX",
                "issue": f"Non-numeric abundance for sample {sample}, row {row_number}: {raw_value}"
            })
            continue

        numeric_values_by_sample[sample] += 1

        if numeric < 0:
            negative_values_by_sample[sample] += 1
            issues.append({
                "severity": "ERROR",
                "input": "ABUNDANCE_MATRIX",
                "issue": f"Negative abundance for sample {sample}, row {row_number}: {raw_value}"
            })

        if numeric == 0:
            zero_values_by_sample[sample] += 1

if contrast_required.issubset(set(contrasts_header)) and metadata_rows:
    metadata_values = {
        column: {row.get(column, "").strip() for row in metadata_rows if row.get(column, "").strip()}
        for column in metadata_header
    }

    contrast_names = set()

    for row_number, row in enumerate(contrast_rows, start=2):
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()

        if not contrast_name:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Missing contrast_name at row {row_number}"
            })
        elif contrast_name in contrast_names:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Duplicate contrast_name: {contrast_name}"
            })
        else:
            contrast_names.add(contrast_name)

        if not variable or variable not in metadata_header:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Contrast variable not found in sample metadata at row {row_number}: {variable}"
            })
            continue

        values = metadata_values.get(variable, set())

        if numerator not in values:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Numerator group '{numerator}' not found in metadata column '{variable}'"
            })

        if denominator not in values:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Denominator group '{denominator}' not found in metadata column '{variable}'"
            })

        numerator_n = sum(1 for row in metadata_rows if row.get(variable, "").strip() == numerator)
        denominator_n = sum(1 for row in metadata_rows if row.get(variable, "").strip() == denominator)

        if numerator_n < 2:
            issues.append({
                "severity": "WARNING",
                "input": "CONTRASTS",
                "issue": f"Contrast {contrast_name} has fewer than 2 numerator samples"
            })

        if denominator_n < 2:
            issues.append({
                "severity": "WARNING",
                "input": "CONTRASTS",
                "issue": f"Contrast {contrast_name} has fewer than 2 denominator samples"
            })

annotation_rows = []
if annotation_path.exists():
    annotation_header, annotation_rows = read_table(annotation_path, required=False)

    if annotation_rows:
        if "protein_id" not in annotation_header and "gene_name" not in annotation_header:
            issues.append({
                "severity": "WARNING",
                "input": "PROTEIN_ANNOTATION",
                "issue": "Annotation table should contain protein_id or gene_name for joining"
            })

if protein_sets_path.exists():
    malformed_sets = 0
    set_count = 0

    with protein_sets_path.open("r", encoding="utf-8") as fh:
        for line_number, line in enumerate(fh, start=1):
            line = line.rstrip("\n")
            if not line.strip():
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                malformed_sets += 1
            else:
                set_count += 1

    if malformed_sets:
        issues.append({
            "severity": "WARNING",
            "input": "PROTEIN_SETS",
            "issue": f"{malformed_sets} GMT line(s) have fewer than 3 columns"
        })

    if set_count == 0:
        issues.append({
            "severity": "WARNING",
            "input": "PROTEIN_SETS",
            "issue": "No valid protein sets found"
        })

missingness_rows = []
for sample in abundance_sample_columns:
    total = len(abundance_rows)
    missing = missing_values_by_sample[sample]
    numeric = numeric_values_by_sample[sample]
    missing_fraction = missing / total if total else 0

    missingness_rows.append({
        "sample": sample,
        "protein_rows": total,
        "numeric_values": numeric,
        "missing_values": missing,
        "missing_fraction": round(missing_fraction, 4),
        "zero_values": zero_values_by_sample[sample],
        "negative_values": negative_values_by_sample[sample],
    })

    if missing_fraction > 0.5:
        issues.append({
            "severity": "WARNING",
            "input": "ABUNDANCE_MATRIX",
            "issue": f"Sample {sample} has more than 50% missing abundance values"
        })

write_csv(
    OUTDIR / "missingness_by_sample.csv",
    missingness_rows,
    [
        "sample",
        "protein_rows",
        "numeric_values",
        "missing_values",
        "missing_fraction",
        "zero_values",
        "negative_values",
    ],
)

if not issues:
    issues.append({
        "severity": "PASS",
        "input": "ALL",
        "issue": "No validation issues found"
    })

write_csv(OUTDIR / "validation_issues.csv", issues, ["severity", "input", "issue"])

summary = {
    "status": "FAIL" if any(issue["severity"] == "ERROR" for issue in issues) else "PASS",
    "abundance_matrix": str(abundance_path),
    "sample_metadata": str(metadata_path),
    "contrasts": str(contrasts_path),
    "protein_annotation": str(annotation_path) if annotation_path.exists() else None,
    "protein_sets": str(protein_sets_path) if protein_sets_path.exists() else None,
    "identifier_column": identifier_column,
    "protein_rows": len(abundance_rows),
    "metadata_samples": len(metadata_samples),
    "matched_abundance_samples": len(abundance_sample_columns),
    "contrast_count": len(contrast_rows),
    "issue_count": len([issue for issue in issues if issue["severity"] != "PASS"]),
    "error_count": len([issue for issue in issues if issue["severity"] == "ERROR"]),
    "warning_count": len([issue for issue in issues if issue["severity"] == "WARNING"]),
    "outputs": {
        "validation_issues": str(OUTDIR / "validation_issues.csv"),
        "missingness_by_sample": str(OUTDIR / "missingness_by_sample.csv"),
        "input_summary": str(OUTDIR / "input_summary.json"),
    },
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Protein quantification input validation complete.")
print(f"Status: {summary['status']}")
print(f"Protein rows: {summary['protein_rows']}")
print(f"Matched samples: {summary['matched_abundance_samples']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Outputs written to: {OUTDIR}")

if summary["status"] == "FAIL":
    raise SystemExit("Protein quantification input validation failed. See validate_protein_quant_inputs/validation_issues.csv")