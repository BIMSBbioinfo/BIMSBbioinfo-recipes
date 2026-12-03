#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("validate_ripseq_count_inputs")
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

    return list(reader.fieldnames), rows


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


inputs = read_input_json()

count_matrix_path = Path(get_input_value(inputs, "COUNT_MATRIX", "input/rip_counts.tsv"))
metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))
gene_annotation_path = Path(get_input_value(inputs, "GENE_ANNOTATION", "input/reference/gene_annotation.tsv"))
gene_sets_path = Path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))

issues = []

for label, path, required in [
    ("COUNT_MATRIX", count_matrix_path, True),
    ("SAMPLE_METADATA", metadata_path, True),
    ("CONTRASTS", contrasts_path, True),
    ("GENE_ANNOTATION", gene_annotation_path, False),
    ("GENE_SETS", gene_sets_path, False),
]:
    if not path.exists():
        severity = "ERROR" if required else "WARNING"
        issues.append({
            "severity": severity,
            "input": label,
            "issue": f"File does not exist: {path}",
        })

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(OUTDIR / "validation_issues.csv", issues, ["severity", "input", "issue"])
    raise SystemExit("Required RIP-seq input files are missing. See validate_ripseq_count_inputs/validation_issues.csv")

count_header, count_rows = read_table(count_matrix_path, required=True)
metadata_header, metadata_rows = read_table(metadata_path, required=True)
contrast_header, contrast_rows = read_table(contrasts_path, required=True)

if not count_rows:
    issues.append({
        "severity": "ERROR",
        "input": "COUNT_MATRIX",
        "issue": "Count matrix contains no gene rows",
    })

if not metadata_rows:
    issues.append({
        "severity": "ERROR",
        "input": "SAMPLE_METADATA",
        "issue": "Sample metadata contains no sample rows",
    })

if not contrast_rows:
    issues.append({
        "severity": "ERROR",
        "input": "CONTRASTS",
        "issue": "Contrast table contains no contrasts",
    })

identifier_candidates = ["gene_id", "feature_id", "gene_name"]
identifier_column = None

for candidate in identifier_candidates:
    if candidate in count_header:
        identifier_column = candidate
        break

if identifier_column is None:
    issues.append({
        "severity": "ERROR",
        "input": "COUNT_MATRIX",
        "issue": "No gene identifier column found. Expected one of: " + ", ".join(identifier_candidates),
    })

if "sample" not in metadata_header:
    issues.append({
        "severity": "ERROR",
        "input": "SAMPLE_METADATA",
        "issue": "Sample metadata must contain a 'sample' column",
    })

for required_column in ["condition", "assay"]:
    if required_column not in metadata_header:
        issues.append({
            "severity": "ERROR",
            "input": "SAMPLE_METADATA",
            "issue": f"RIP-seq metadata should contain a '{required_column}' column",
        })

required_contrast_columns = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_columns = required_contrast_columns - set(contrast_header)
if missing_contrast_columns:
    issues.append({
        "severity": "ERROR",
        "input": "CONTRASTS",
        "issue": "Missing required contrast columns: " + ", ".join(sorted(missing_contrast_columns)),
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
                "issue": f"Missing sample name at row {row_number}",
            })
            continue

        if sample in sample_seen:
            issues.append({
                "severity": "ERROR",
                "input": "SAMPLE_METADATA",
                "issue": f"Duplicate sample name in metadata: {sample}",
            })
        else:
            metadata_samples.append(sample)
            sample_seen.add(sample)

metadata_sample_set = set(metadata_samples)

non_sample_columns = {
    "gene_id",
    "feature_id",
    "gene_name",
    "Gene",
    "gene_biotype",
    "gene_length",
    "description",
}

count_sample_columns = [
    column for column in count_header
    if column in metadata_sample_set
]

if metadata_samples:
    missing_from_counts = [sample for sample in metadata_samples if sample not in count_header]
    if missing_from_counts:
        issues.append({
            "severity": "ERROR",
            "input": "COUNT_MATRIX",
            "issue": "Metadata samples missing from count matrix: " + ", ".join(missing_from_counts),
        })

if not count_sample_columns and metadata_samples:
    issues.append({
        "severity": "ERROR",
        "input": "COUNT_MATRIX",
        "issue": "No count matrix sample columns match sample_metadata.tsv",
    })

extra_count_columns = [
    column for column in count_header
    if column not in non_sample_columns and column not in metadata_sample_set
]

if extra_count_columns:
    issues.append({
        "severity": "WARNING",
        "input": "COUNT_MATRIX",
        "issue": "Columns not recognized as gene annotation or sample count columns: " + ", ".join(extra_count_columns),
    })

gene_seen = set()
sample_total_counts = {sample: 0 for sample in count_sample_columns}
sample_zero_genes = {sample: 0 for sample in count_sample_columns}
nonzero_gene_count = 0

for row_number, row in enumerate(count_rows, start=2):
    if identifier_column:
        gene_id = row.get(identifier_column, "").strip()

        if not gene_id:
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Missing gene identifier at row {row_number}",
            })
        elif gene_id in gene_seen:
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Duplicate gene identifier: {gene_id}",
            })
        else:
            gene_seen.add(gene_id)

    row_sum = 0

    for sample in count_sample_columns:
        raw_value = row.get(sample, "").strip()

        if raw_value == "":
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Missing count value at row {row_number}, sample {sample}",
            })
            continue

        try:
            numeric = float(raw_value)
        except ValueError:
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Non-numeric count at row {row_number}, sample {sample}: {raw_value}",
            })
            continue

        if numeric < 0:
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Negative count at row {row_number}, sample {sample}: {raw_value}",
            })

        rounded = int(round(numeric))
        if abs(numeric - rounded) > 1e-8:
            issues.append({
                "severity": "ERROR",
                "input": "COUNT_MATRIX",
                "issue": f"Non-integer count at row {row_number}, sample {sample}: {raw_value}",
            })

        sample_total_counts[sample] += max(rounded, 0)
        row_sum += max(rounded, 0)

        if rounded == 0:
            sample_zero_genes[sample] += 1

    if row_sum > 0:
        nonzero_gene_count += 1

if count_rows and nonzero_gene_count == 0:
    issues.append({
        "severity": "ERROR",
        "input": "COUNT_MATRIX",
        "issue": "All genes have zero counts",
    })

if {"condition", "assay"}.issubset(set(metadata_header)):
    assay_values = {row.get("assay", "").strip() for row in metadata_rows}
    condition_values = {row.get("condition", "").strip() for row in metadata_rows}

    if "RIP" not in assay_values:
        issues.append({
            "severity": "WARNING",
            "input": "SAMPLE_METADATA",
            "issue": "No samples with assay='RIP' were found",
        })

    if "INPUT" not in assay_values:
        issues.append({
            "severity": "WARNING",
            "input": "SAMPLE_METADATA",
            "issue": "No samples with assay='INPUT' were found",
        })

    if len(condition_values) < 1:
        issues.append({
            "severity": "ERROR",
            "input": "SAMPLE_METADATA",
            "issue": "No condition values found",
        })

if required_contrast_columns.issubset(set(contrast_header)) and metadata_rows:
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
        subset_variable = row.get("subset_variable", "").strip()
        subset_value = row.get("subset_value", "").strip()

        if not contrast_name:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Missing contrast_name at row {row_number}",
            })
        elif contrast_name in contrast_names:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Duplicate contrast_name: {contrast_name}",
            })
        else:
            contrast_names.add(contrast_name)

        if variable not in metadata_header:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Contrast variable not found in sample metadata at row {row_number}: {variable}",
            })
            continue

        values = metadata_values.get(variable, set())

        if numerator not in values:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Numerator group '{numerator}' not found in metadata column '{variable}'",
            })

        if denominator not in values:
            issues.append({
                "severity": "ERROR",
                "input": "CONTRASTS",
                "issue": f"Denominator group '{denominator}' not found in metadata column '{variable}'",
            })

        contrast_samples = metadata_rows

        if subset_variable:
            if subset_variable not in metadata_header:
                issues.append({
                    "severity": "ERROR",
                    "input": "CONTRASTS",
                    "issue": f"subset_variable not found in metadata at row {row_number}: {subset_variable}",
                })
                continue

            contrast_samples = [
                sample_row for sample_row in metadata_rows
                if sample_row.get(subset_variable, "").strip() == subset_value
            ]

            if not contrast_samples:
                issues.append({
                    "severity": "ERROR",
                    "input": "CONTRASTS",
                    "issue": f"No samples found for subset {subset_variable}={subset_value} in contrast {contrast_name}",
                })
                continue

        numerator_n = sum(1 for sample_row in contrast_samples if sample_row.get(variable, "").strip() == numerator)
        denominator_n = sum(1 for sample_row in contrast_samples if sample_row.get(variable, "").strip() == denominator)

        if numerator_n < 2:
            issues.append({
                "severity": "WARNING",
                "input": "CONTRASTS",
                "issue": f"Contrast {contrast_name} has fewer than 2 numerator samples after subsetting",
            })

        if denominator_n < 2:
            issues.append({
                "severity": "WARNING",
                "input": "CONTRASTS",
                "issue": f"Contrast {contrast_name} has fewer than 2 denominator samples after subsetting",
            })

if gene_annotation_path.exists():
    annotation_header, annotation_rows = read_table(gene_annotation_path, required=False)

    if annotation_rows and "gene_id" not in annotation_header and "gene_name" not in annotation_header:
        issues.append({
            "severity": "WARNING",
            "input": "GENE_ANNOTATION",
            "issue": "Gene annotation should contain gene_id or gene_name for joining",
        })

if gene_sets_path.exists():
    valid_sets = 0
    malformed_sets = 0

    with gene_sets_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                malformed_sets += 1
            else:
                valid_sets += 1

    if malformed_sets:
        issues.append({
            "severity": "WARNING",
            "input": "GENE_SETS",
            "issue": f"{malformed_sets} GMT line(s) have fewer than 3 columns",
        })

    if valid_sets == 0:
        issues.append({
            "severity": "WARNING",
            "input": "GENE_SETS",
            "issue": "No valid gene sets found",
        })

sample_summary_rows = []

for sample in count_sample_columns:
    total = sample_total_counts[sample]
    zero_genes = sample_zero_genes[sample]
    sample_summary_rows.append({
        "sample": sample,
        "total_counts": total,
        "zero_count_genes": zero_genes,
        "zero_count_fraction": round(zero_genes / len(count_rows), 4) if count_rows else 0,
    })

    if total == 0:
        issues.append({
            "severity": "ERROR",
            "input": "COUNT_MATRIX",
            "issue": f"Sample {sample} has zero total counts",
        })

write_csv(
    OUTDIR / "sample_count_summary.csv",
    sample_summary_rows,
    ["sample", "total_counts", "zero_count_genes", "zero_count_fraction"],
)

if not issues:
    issues.append({
        "severity": "PASS",
        "input": "ALL",
        "issue": "No validation issues found",
    })

write_csv(OUTDIR / "validation_issues.csv", issues, ["severity", "input", "issue"])

summary = {
    "status": "FAIL" if any(issue["severity"] == "ERROR" for issue in issues) else "PASS",
    "count_matrix": str(count_matrix_path),
    "sample_metadata": str(metadata_path),
    "contrasts": str(contrasts_path),
    "gene_annotation": str(gene_annotation_path) if gene_annotation_path.exists() else None,
    "gene_sets": str(gene_sets_path) if gene_sets_path.exists() else None,
    "identifier_column": identifier_column,
    "gene_rows": len(count_rows),
    "nonzero_gene_rows": nonzero_gene_count,
    "metadata_samples": len(metadata_samples),
    "matched_count_samples": len(count_sample_columns),
    "contrast_count": len(contrast_rows),
    "issue_count": len([issue for issue in issues if issue["severity"] != "PASS"]),
    "error_count": len([issue for issue in issues if issue["severity"] == "ERROR"]),
    "warning_count": len([issue for issue in issues if issue["severity"] == "WARNING"]),
    "outputs": {
        "validation_issues": str(OUTDIR / "validation_issues.csv"),
        "sample_count_summary": str(OUTDIR / "sample_count_summary.csv"),
        "input_summary": str(OUTDIR / "input_summary.json"),
    },
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("RIP-seq count input validation complete.")
print(f"Status: {summary['status']}")
print(f"Genes: {summary['gene_rows']}")
print(f"Matched samples: {summary['matched_count_samples']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Outputs written to: {OUTDIR}")

if summary["status"] == "FAIL":
    raise SystemExit("RIP-seq count input validation failed. See validate_ripseq_count_inputs/validation_issues.csv")