#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("validate_rpf_count_data")
COUNT_DIR = Path("build_rpf_count_matrix")
METADATA_DIR = Path("prepare_sample_metadata")

OUTDIR.mkdir(parents=True, exist_ok=True)

RPF_COUNTS = COUNT_DIR / "riboseq_rpf_counts.tsv"
RNASEQ_COUNTS = COUNT_DIR / "rnaseq_gene_counts.tsv"
GENE_METADATA = COUNT_DIR / "gene_metadata.tsv"

RIBO_COLDATA = COUNT_DIR / "riboseq_coldata.tsv"
RNASEQ_COLDATA = COUNT_DIR / "rnaseq_coldata.tsv"
ALL_COLDATA = COUNT_DIR / "coldata.tsv"
CONTRASTS = COUNT_DIR / "contrasts.tsv"
MATCHED_SAMPLES = COUNT_DIR / "matched_riboseq_rnaseq_samples.tsv"

VALIDATION_REPORT = OUTDIR / "validation_report.csv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
VALIDATED_OUTPUT_PATHS = OUTDIR / "validated_output_paths.tsv"


def fallback_path(primary, fallback):
    if primary.exists():
        return primary
    return fallback


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return rows

        for row in reader:
            if any((value or "").strip() for value in row.values()):
                rows.append({key: (value or "").strip() for key, value in row.items()})

    return rows


def read_matrix(path, matrix_name, required=True):
    issues = []
    rows = []
    sample_columns = []
    gene_ids = set()
    duplicate_gene_ids = set()
    total_count = 0

    if not path.exists():
        if required:
            issues.append({
                "severity": "ERROR",
                "scope": matrix_name,
                "item": str(path),
                "issue": "Required count matrix does not exist"
            })
        return rows, sample_columns, total_count, issues

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            issues.append({
                "severity": "ERROR",
                "scope": matrix_name,
                "item": str(path),
                "issue": "Count matrix has no header"
            })
            return rows, sample_columns, total_count, issues

        if "gene_id" not in reader.fieldnames:
            issues.append({
                "severity": "ERROR",
                "scope": matrix_name,
                "item": str(path),
                "issue": "Count matrix must contain a gene_id column"
            })
            return rows, sample_columns, total_count, issues

        sample_columns = [
            column for column in reader.fieldnames
            if column not in ("gene_id", "gene_name")
        ]

        if not sample_columns:
            issues.append({
                "severity": "ERROR",
                "scope": matrix_name,
                "item": str(path),
                "issue": "Count matrix has no sample columns"
            })

        for row_number, row in enumerate(reader, start=2):
            if not any((value or "").strip() for value in row.values()):
                continue

            gene_id = (row.get("gene_id") or "").strip()

            if not gene_id:
                issues.append({
                    "severity": "ERROR",
                    "scope": matrix_name,
                    "item": f"row {row_number}",
                    "issue": "Missing gene_id"
                })
                continue

            if gene_id in gene_ids:
                duplicate_gene_ids.add(gene_id)
            gene_ids.add(gene_id)

            clean_row = {
                "gene_id": gene_id,
                "gene_name": (row.get("gene_name") or "").strip()
            }

            row_sum = 0

            for sample in sample_columns:
                raw_value = (row.get(sample) or "").strip()

                if raw_value == "":
                    issues.append({
                        "severity": "ERROR",
                        "scope": matrix_name,
                        "item": f"{gene_id}:{sample}",
                        "issue": "Missing count value"
                    })
                    continue

                try:
                    numeric = float(raw_value)
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "scope": matrix_name,
                        "item": f"{gene_id}:{sample}",
                        "issue": f"Non-numeric count value: {raw_value}"
                    })
                    continue

                rounded = int(round(numeric))

                if numeric < 0:
                    issues.append({
                        "severity": "ERROR",
                        "scope": matrix_name,
                        "item": f"{gene_id}:{sample}",
                        "issue": f"Negative count value: {raw_value}"
                    })

                if abs(numeric - rounded) > 1e-8:
                    issues.append({
                        "severity": "ERROR",
                        "scope": matrix_name,
                        "item": f"{gene_id}:{sample}",
                        "issue": f"Non-integer count value: {raw_value}"
                    })

                clean_row[sample] = rounded
                row_sum += rounded

            clean_row["row_sum"] = row_sum
            total_count += row_sum
            rows.append(clean_row)

    for gene_id in sorted(duplicate_gene_ids):
        issues.append({
            "severity": "ERROR",
            "scope": matrix_name,
            "item": gene_id,
            "issue": "Duplicate gene_id"
        })

    if not rows:
        issues.append({
            "severity": "ERROR",
            "scope": matrix_name,
            "item": str(path),
            "issue": "Count matrix contains no gene rows"
        })

    if rows and total_count == 0:
        issues.append({
            "severity": "ERROR",
            "scope": matrix_name,
            "item": str(path),
            "issue": "All count values are zero"
        })

    return rows, sample_columns, total_count, issues


def sample_order_from_coldata(path, assay_name, required=True):
    issues = []
    rows = read_tsv(path, required=required)
    samples = []

    for row_number, row in enumerate(rows, start=2):
        sample = row.get("sample", "").strip()

        if not sample:
            issues.append({
                "severity": "ERROR",
                "scope": assay_name,
                "item": f"row {row_number}",
                "issue": "Missing sample value in coldata"
            })
            continue

        samples.append(sample)

    duplicates = sorted({sample for sample in samples if samples.count(sample) > 1})
    for sample in duplicates:
        issues.append({
            "severity": "ERROR",
            "scope": assay_name,
            "item": sample,
            "issue": "Duplicate sample in coldata"
        })

    if required and not samples:
        issues.append({
            "severity": "ERROR",
            "scope": assay_name,
            "item": str(path),
            "issue": "No samples found in coldata"
        })

    return rows, samples, issues


def validate_sample_match(matrix_samples, metadata_samples, matrix_name):
    issues = []

    missing_in_matrix = [sample for sample in metadata_samples if sample not in matrix_samples]
    extra_in_matrix = [sample for sample in matrix_samples if sample not in metadata_samples]

    for sample in missing_in_matrix:
        issues.append({
            "severity": "ERROR",
            "scope": matrix_name,
            "item": sample,
            "issue": "Sample is present in metadata but missing from count matrix"
        })

    for sample in extra_in_matrix:
        issues.append({
            "severity": "WARN",
            "scope": matrix_name,
            "item": sample,
            "issue": "Sample is present in count matrix but absent from metadata"
        })

    if not missing_in_matrix and matrix_samples != metadata_samples:
        issues.append({
            "severity": "WARN",
            "scope": matrix_name,
            "item": "sample_order",
            "issue": "Count matrix sample order differs from metadata sample order"
        })

    return issues


def validate_contrasts(path, ribo_coldata_rows):
    issues = []
    contrasts = read_tsv(path, required=True)

    if not contrasts:
        issues.append({
            "severity": "ERROR",
            "scope": "contrasts",
            "item": str(path),
            "issue": "No contrasts found"
        })
        return contrasts, issues

    metadata_columns = set()
    values_by_column = {}

    for row in ribo_coldata_rows:
        metadata_columns.update(row.keys())

    for column in metadata_columns:
        values_by_column[column] = sorted({
            row.get(column, "").strip()
            for row in ribo_coldata_rows
            if row.get(column, "").strip()
        })

    for row_number, contrast in enumerate(contrasts, start=2):
        contrast_name = contrast.get("contrast_name", "").strip()
        variable = contrast.get("variable", "condition").strip() or "condition"
        numerator = contrast.get("numerator", "").strip()
        denominator = contrast.get("denominator", "").strip()

        if not contrast_name:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": f"row {row_number}",
                "issue": "Missing contrast_name"
            })

        if variable not in metadata_columns:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": contrast_name or f"row {row_number}",
                "issue": f"Contrast variable is not present in Ribo-seq metadata: {variable}"
            })
            continue

        allowed_values = values_by_column.get(variable, [])

        if not numerator:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": contrast_name or f"row {row_number}",
                "issue": "Missing numerator"
            })
        elif numerator not in allowed_values:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": contrast_name or f"row {row_number}",
                "issue": f"Numerator value not found in Ribo-seq metadata: {numerator}"
            })

        if not denominator:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": contrast_name or f"row {row_number}",
                "issue": "Missing denominator"
            })
        elif denominator not in allowed_values:
            issues.append({
                "severity": "ERROR",
                "scope": "contrasts",
                "item": contrast_name or f"row {row_number}",
                "issue": f"Denominator value not found in Ribo-seq metadata: {denominator}"
            })

    return contrasts, issues


def validate_matched_samples(path, ribo_samples, rnaseq_samples):
    rows = read_tsv(path, required=False)
    issues = []

    if not rows:
        return rows, issues

    for row_number, row in enumerate(rows, start=2):
        ribo_sample = row.get("ribo_sample", "").strip()
        rnaseq_sample = row.get("rnaseq_sample", "").strip()
        status = row.get("match_status", "").strip()

        if status == "matched":
            if ribo_sample not in ribo_samples:
                issues.append({
                    "severity": "ERROR",
                    "scope": "matched_samples",
                    "item": f"row {row_number}",
                    "issue": f"Matched Ribo-seq sample is absent from RPF matrix: {ribo_sample}"
                })

            if rnaseq_sample not in rnaseq_samples:
                issues.append({
                    "severity": "ERROR",
                    "scope": "matched_samples",
                    "item": f"row {row_number}",
                    "issue": f"Matched RNA-seq sample is absent from RNA-seq matrix: {rnaseq_sample}"
                })

    return rows, issues


def write_report(path, issues):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["severity", "scope", "item", "issue"]
        )
        writer.writeheader()

        if issues:
            writer.writerows(issues)
        else:
            writer.writerow({
                "severity": "PASS",
                "scope": "all",
                "item": "",
                "issue": "No validation issues found"
            })


def copy_if_exists(src, dst_name):
    if src.exists():
        destination = OUTDIR / dst_name
        shutil.copyfile(src, destination)
        return str(destination)
    return ""


RIBO_COLDATA = fallback_path(RIBO_COLDATA, METADATA_DIR / "riboseq_coldata.tsv")
RNASEQ_COLDATA = fallback_path(RNASEQ_COLDATA, METADATA_DIR / "rnaseq_coldata.tsv")
ALL_COLDATA = fallback_path(ALL_COLDATA, METADATA_DIR / "coldata.tsv")
CONTRASTS = fallback_path(CONTRASTS, METADATA_DIR / "contrasts.tsv")
MATCHED_SAMPLES = fallback_path(MATCHED_SAMPLES, METADATA_DIR / "matched_riboseq_rnaseq_samples.tsv")

issues = []

ribo_rows, ribo_samples, ribo_metadata_issues = sample_order_from_coldata(
    RIBO_COLDATA,
    "riboseq_coldata",
    required=True
)
issues.extend(ribo_metadata_issues)

rnaseq_coldata_rows, rnaseq_samples, rnaseq_metadata_issues = sample_order_from_coldata(
    RNASEQ_COLDATA,
    "rnaseq_coldata",
    required=False
)
issues.extend(rnaseq_metadata_issues)

rpf_rows, rpf_matrix_samples, rpf_total_count, rpf_issues = read_matrix(
    RPF_COUNTS,
    "riboseq_rpf_counts",
    required=True
)
issues.extend(rpf_issues)

rnaseq_rows, rnaseq_matrix_samples, rnaseq_total_count, rnaseq_issues = read_matrix(
    RNASEQ_COUNTS,
    "rnaseq_gene_counts",
    required=False
)
issues.extend(rnaseq_issues)

issues.extend(validate_sample_match(rpf_matrix_samples, ribo_samples, "riboseq_rpf_counts"))

if rnaseq_rows or rnaseq_samples:
    issues.extend(validate_sample_match(rnaseq_matrix_samples, rnaseq_samples, "rnaseq_gene_counts"))

contrasts, contrast_issues = validate_contrasts(CONTRASTS, ribo_rows)
issues.extend(contrast_issues)

matched_rows, matched_issues = validate_matched_samples(
    MATCHED_SAMPLES,
    ribo_samples,
    rnaseq_samples
)
issues.extend(matched_issues)

rpf_gene_ids = {row["gene_id"] for row in rpf_rows}
rnaseq_gene_ids = {row["gene_id"] for row in rnaseq_rows}

if rnaseq_rows:
    shared_genes = sorted(rpf_gene_ids & rnaseq_gene_ids)
    rpf_only_genes = sorted(rpf_gene_ids - rnaseq_gene_ids)
    rnaseq_only_genes = sorted(rnaseq_gene_ids - rpf_gene_ids)

    if not shared_genes:
        issues.append({
            "severity": "ERROR",
            "scope": "translation_efficiency",
            "item": "gene_overlap",
            "issue": "Ribo-seq and RNA-seq matrices have no shared gene IDs"
        })
else:
    shared_genes = []
    rpf_only_genes = sorted(rpf_gene_ids)
    rnaseq_only_genes = []

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARN")

write_report(VALIDATION_REPORT, issues)

copied_paths = {
    "riboseq_rpf_counts": copy_if_exists(RPF_COUNTS, "riboseq_rpf_counts.tsv"),
    "rnaseq_gene_counts": copy_if_exists(RNASEQ_COUNTS, "rnaseq_gene_counts.tsv"),
    "gene_metadata": copy_if_exists(GENE_METADATA, "gene_metadata.tsv"),
    "riboseq_coldata": copy_if_exists(RIBO_COLDATA, "riboseq_coldata.tsv"),
    "rnaseq_coldata": copy_if_exists(RNASEQ_COLDATA, "rnaseq_coldata.tsv"),
    "coldata": copy_if_exists(ALL_COLDATA, "coldata.tsv"),
    "contrasts": copy_if_exists(CONTRASTS, "contrasts.tsv"),
    "matched_samples": copy_if_exists(MATCHED_SAMPLES, "matched_riboseq_rnaseq_samples.tsv")
}

output_path_rows = [
    {"name": "RIBOSEQ_RPF_COUNTS", "path": copied_paths["riboseq_rpf_counts"]},
    {"name": "RNASEQ_GENE_COUNTS", "path": copied_paths["rnaseq_gene_counts"]},
    {"name": "GENE_METADATA", "path": copied_paths["gene_metadata"]},
    {"name": "RIBOSEQ_COLDATA", "path": copied_paths["riboseq_coldata"]},
    {"name": "RNASEQ_COLDATA", "path": copied_paths["rnaseq_coldata"]},
    {"name": "COLDATA", "path": copied_paths["coldata"]},
    {"name": "CONTRASTS", "path": copied_paths["contrasts"]},
    {"name": "MATCHED_SAMPLES", "path": copied_paths["matched_samples"]},
    {"name": "VALIDATION_REPORT", "path": str(VALIDATION_REPORT)}
]

with VALIDATED_OUTPUT_PATHS.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["name", "path"], delimiter="\t")
    writer.writeheader()
    writer.writerows(output_path_rows)

summary = {
    "status": "PASS" if error_count == 0 else "ERROR",
    "error_count": error_count,
    "warning_count": warning_count,
    "riboseq_sample_count": len(ribo_samples),
    "rnaseq_sample_count": len(rnaseq_samples),
    "riboseq_matrix_sample_count": len(rpf_matrix_samples),
    "rnaseq_matrix_sample_count": len(rnaseq_matrix_samples),
    "riboseq_gene_count": len(rpf_gene_ids),
    "rnaseq_gene_count": len(rnaseq_gene_ids),
    "shared_riboseq_rnaseq_gene_count": len(shared_genes),
    "riboseq_only_gene_count": len(rpf_only_genes),
    "rnaseq_only_gene_count": len(rnaseq_only_genes),
    "riboseq_total_count": rpf_total_count,
    "rnaseq_total_count": rnaseq_total_count,
    "contrast_count": len(contrasts),
    "matched_pair_count": sum(1 for row in matched_rows if row.get("match_status") == "matched"),
    "translation_efficiency_possible": bool(rnaseq_rows and shared_genes),
    "outputs": {
        "validation_report": str(VALIDATION_REPORT),
        "validated_output_paths": str(VALIDATED_OUTPUT_PATHS),
        "riboseq_rpf_counts": copied_paths["riboseq_rpf_counts"],
        "rnaseq_gene_counts": copied_paths["rnaseq_gene_counts"],
        "riboseq_coldata": copied_paths["riboseq_coldata"],
        "rnaseq_coldata": copied_paths["rnaseq_coldata"],
        "contrasts": copied_paths["contrasts"],
        "matched_samples": copied_paths["matched_samples"]
    }
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("RPF count-data validation complete.")
print(f"Status: {summary['status']}")
print(f"Ribo-seq samples: {summary['riboseq_sample_count']}")
print(f"Ribo-seq genes: {summary['riboseq_gene_count']}")
print(f"RNA-seq genes: {summary['rnaseq_gene_count']}")
print(f"Translation-efficiency possible: {summary['translation_efficiency_possible']}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"RPF count-data validation found {error_count} error(s). See {VALIDATION_REPORT}")