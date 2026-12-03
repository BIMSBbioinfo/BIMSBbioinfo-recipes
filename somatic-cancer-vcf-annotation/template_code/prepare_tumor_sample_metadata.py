#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prepare_tumor_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

PREPARED_METADATA = OUTDIR / "prepared_sample_metadata.tsv"
TUMOR_METADATA = OUTDIR / "tumor_sample_metadata.tsv"
NORMAL_METADATA = OUTDIR / "normal_sample_metadata.tsv"
PAIRING_TABLE = OUTDIR / "tumor_normal_pairs.tsv"
CASE_SUMMARY = OUTDIR / "case_summary.tsv"
DESIGN_SUMMARY = OUTDIR / "design_summary.tsv"
ISSUES_CSV = OUTDIR / "metadata_issues.csv"
SUMMARY_JSON = OUTDIR / "metadata_summary.json"

DEFAULT_SAMPLE_METADATA = "input/sample_metadata.tsv"

issues = []


def add_issue(severity, item, message, row=""):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def resolve_sample_metadata_path():
    resolved_inputs = Path("validate_somatic_vcf_inputs/resolved_inputs.json")
    if resolved_inputs.exists():
        with resolved_inputs.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        return Path(get_input_value(data, "SAMPLE_METADATA", DEFAULT_SAMPLE_METADATA))

    input_json = Path("input.json")
    if input_json.exists():
        with input_json.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        return Path(get_input_value(data, "SAMPLE_METADATA", DEFAULT_SAMPLE_METADATA))

    return Path(DEFAULT_SAMPLE_METADATA)


def detect_delimiter(path):
    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if line.strip() and not line.lstrip().startswith("#"):
                if "\t" in line:
                    return "\t"
                if "," in line:
                    return ","
                return "\t"
    return "\t"


def read_table(path):
    if not path.exists():
        raise SystemExit(f"Sample metadata file does not exist: {path}")

    delimiter = detect_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="", errors="replace") as fh:
        reader = csv.DictReader(
            (line for line in fh if line.strip() and not line.lstrip().startswith("#")),
            delimiter=delimiter,
        )

        if reader.fieldnames is None:
            raise SystemExit(f"Sample metadata has no header: {path}")

        rows = []
        for row in reader:
            clean = {
                key.strip(): (value or "").strip()
                for key, value in row.items()
                if key is not None
            }
            if any(value for value in clean.values()):
                rows.append(clean)

    return rows, [field.strip() for field in reader.fieldnames]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: "" if row.get(field) is None else row.get(field, "")
                for field in fieldnames
            })


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def normalize_role(value):
    role = (value or "").strip().lower()
    if role in {"tumor", "tumour", "t", "case", "cancer"}:
        return "tumor"
    if role in {"normal", "n", "control", "matched_normal"}:
        return "normal"
    return role


def parse_optional_float(value, label, sample, row_number):
    value = (value or "").strip()
    if value == "":
        return ""

    try:
        parsed = float(value)
    except ValueError:
        add_issue(
            "ERROR",
            "SAMPLE_METADATA",
            f"Sample {sample} has non-numeric {label}: {value}",
            row=row_number,
        )
        return value

    if label == "purity" and not (0.0 <= parsed <= 1.0):
        add_issue(
            "ERROR",
            "SAMPLE_METADATA",
            f"Sample {sample} has purity outside 0-1 range: {value}",
            row=row_number,
        )

    if label == "ploidy" and parsed <= 0:
        add_issue(
            "ERROR",
            "SAMPLE_METADATA",
            f"Sample {sample} has non-positive ploidy: {value}",
            row=row_number,
        )

    return str(parsed)


def main():
    sample_metadata_path = resolve_sample_metadata_path()

    rows, header = read_table(sample_metadata_path)

    required = {"sample", "patient_id", "role", "tumor_type"}
    missing = sorted(required - set(header))
    if missing:
        raise SystemExit(
            "Sample metadata missing required column(s): " + ", ".join(missing)
        )

    sample_by_id = {}
    patient_to_samples = {}
    prepared_rows = []

    for row_number, row in enumerate(rows, start=2):
        sample = row.get("sample", "").strip()
        patient_id = row.get("patient_id", "").strip()
        role = normalize_role(row.get("role", ""))
        tumor_type = row.get("tumor_type", "").strip()
        specimen = row.get("specimen", "").strip()
        tissue = row.get("tissue", "").strip()
        matched_normal = row.get("matched_normal", "").strip()
        batch = row.get("batch", "").strip()

        if not sample:
            add_issue("ERROR", "SAMPLE_METADATA", "Missing sample ID", row=row_number)
            continue

        if sample in sample_by_id:
            add_issue("ERROR", "SAMPLE_METADATA", f"Duplicate sample ID: {sample}", row=row_number)

        if not patient_id:
            add_issue("ERROR", "SAMPLE_METADATA", f"Sample {sample} is missing patient_id", row=row_number)

        if role not in {"tumor", "normal"}:
            add_issue(
                "ERROR",
                "SAMPLE_METADATA",
                f"Sample {sample} has invalid role '{row.get('role', '')}'. Expected tumor or normal.",
                row=row_number,
            )

        if role == "tumor" and not tumor_type:
            add_issue(
                "ERROR",
                "SAMPLE_METADATA",
                f"Tumor sample {sample} is missing tumor_type",
                row=row_number,
            )

        purity = parse_optional_float(row.get("purity", ""), "purity", sample, row_number)
        ploidy = parse_optional_float(row.get("ploidy", ""), "ploidy", sample, row_number)

        clean_row = {
            "sample": sample,
            "patient_id": patient_id,
            "role": role,
            "tumor_type": tumor_type,
            "specimen": specimen,
            "tissue": tissue,
            "purity": purity,
            "ploidy": ploidy,
            "matched_normal": matched_normal,
            "batch": batch,
        }

        sample_by_id[sample] = clean_row
        patient_to_samples.setdefault(patient_id, []).append(sample)
        prepared_rows.append(clean_row)

    tumor_rows = [row for row in prepared_rows if row["role"] == "tumor"]
    normal_rows = [row for row in prepared_rows if row["role"] == "normal"]

    if not tumor_rows:
        add_issue("ERROR", "SAMPLE_METADATA", "No tumor samples found")

    if not normal_rows:
        add_issue(
            "WARNING",
            "SAMPLE_METADATA",
            "No normal samples found; workflow will behave as tumor-only where possible",
        )

    pairing_rows = []

    for tumor in tumor_rows:
        tumor_sample = tumor["sample"]
        patient_id = tumor["patient_id"]
        matched_normal = tumor["matched_normal"]
        pairing_status = ""

        if matched_normal:
            normal = sample_by_id.get(matched_normal)

            if normal is None:
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} references missing matched_normal {matched_normal}",
                )
                pairing_status = "missing_normal"
            elif normal["role"] != "normal":
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} matched_normal {matched_normal} is not marked as normal",
                )
                pairing_status = "invalid_normal_role"
            elif normal["patient_id"] != patient_id:
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} and matched normal {matched_normal} have different patient_id values",
                )
                pairing_status = "patient_mismatch"
            else:
                pairing_status = "matched"
        else:
            candidate_normals = [
                sample
                for sample in patient_to_samples.get(patient_id, [])
                if sample_by_id.get(sample, {}).get("role") == "normal"
            ]

            if len(candidate_normals) == 1:
                matched_normal = candidate_normals[0]
                tumor["matched_normal"] = matched_normal
                pairing_status = "inferred_from_patient"
                add_issue(
                    "WARNING",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} had no matched_normal value; inferred {matched_normal}",
                )
            elif len(candidate_normals) > 1:
                pairing_status = "ambiguous_patient_normals"
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} has multiple possible normal samples for patient {patient_id}",
                )
            else:
                pairing_status = "tumor_only"
                add_issue(
                    "WARNING",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} has no matched normal sample",
                )

        pairing_rows.append({
            "patient_id": patient_id,
            "tumor_sample": tumor_sample,
            "normal_sample": matched_normal,
            "pairing_status": pairing_status,
            "tumor_type": tumor["tumor_type"],
            "specimen": tumor["specimen"],
            "tissue": tumor["tissue"],
            "purity": tumor["purity"],
            "ploidy": tumor["ploidy"],
            "batch": tumor["batch"],
        })

    patient_ids = sorted({
        row["patient_id"]
        for row in prepared_rows
        if row["patient_id"]
    })

    case_rows = []

    for patient_id in patient_ids:
        patient_samples = [
            row for row in prepared_rows
            if row["patient_id"] == patient_id
        ]

        patient_tumors = [row["sample"] for row in patient_samples if row["role"] == "tumor"]
        patient_normals = [row["sample"] for row in patient_samples if row["role"] == "normal"]
        tumor_types = sorted({
            row["tumor_type"]
            for row in patient_samples
            if row["role"] == "tumor" and row["tumor_type"]
        })

        paired_tumors = [
            pair["tumor_sample"]
            for pair in pairing_rows
            if pair["patient_id"] == patient_id and pair["pairing_status"] in {"matched", "inferred_from_patient"}
        ]

        tumor_only = [
            pair["tumor_sample"]
            for pair in pairing_rows
            if pair["patient_id"] == patient_id and pair["pairing_status"] == "tumor_only"
        ]

        case_rows.append({
            "patient_id": patient_id,
            "tumor_samples": ",".join(patient_tumors),
            "normal_samples": ",".join(patient_normals),
            "tumor_types": ",".join(tumor_types),
            "tumor_sample_count": len(patient_tumors),
            "normal_sample_count": len(patient_normals),
            "paired_tumor_count": len(paired_tumors),
            "tumor_only_count": len(tumor_only),
        })

    prepared_fields = [
        "sample",
        "patient_id",
        "role",
        "tumor_type",
        "specimen",
        "tissue",
        "purity",
        "ploidy",
        "matched_normal",
        "batch",
    ]

    pairing_fields = [
        "patient_id",
        "tumor_sample",
        "normal_sample",
        "pairing_status",
        "tumor_type",
        "specimen",
        "tissue",
        "purity",
        "ploidy",
        "batch",
    ]

    case_fields = [
        "patient_id",
        "tumor_samples",
        "normal_samples",
        "tumor_types",
        "tumor_sample_count",
        "normal_sample_count",
        "paired_tumor_count",
        "tumor_only_count",
    ]

    write_tsv(PREPARED_METADATA, prepared_rows, prepared_fields)
    write_tsv(TUMOR_METADATA, tumor_rows, prepared_fields)
    write_tsv(NORMAL_METADATA, normal_rows, prepared_fields)
    write_tsv(PAIRING_TABLE, pairing_rows, pairing_fields)
    write_tsv(CASE_SUMMARY, case_rows, case_fields)

    error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
    warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
    status = "PASS" if error_count == 0 else "FAIL"

    design_rows = [
        {"metric": "status", "value": status},
        {"metric": "input_sample_metadata", "value": str(sample_metadata_path)},
        {"metric": "sample_count", "value": len(prepared_rows)},
        {"metric": "patient_count", "value": len(case_rows)},
        {"metric": "tumor_sample_count", "value": len(tumor_rows)},
        {"metric": "normal_sample_count", "value": len(normal_rows)},
        {"metric": "matched_tumor_count", "value": sum(1 for row in pairing_rows if row["pairing_status"] in {"matched", "inferred_from_patient"})},
        {"metric": "tumor_only_count", "value": sum(1 for row in pairing_rows if row["pairing_status"] == "tumor_only")},
        {"metric": "errors", "value": error_count},
        {"metric": "warnings", "value": warning_count},
    ]

    write_tsv(DESIGN_SUMMARY, design_rows, ["metric", "value"])
    write_csv(ISSUES_CSV, issues, ["severity", "item", "row", "message"])

    summary = {
        "status": status,
        "input_sample_metadata": str(sample_metadata_path),
        "sample_count": len(prepared_rows),
        "patient_count": len(case_rows),
        "tumor_sample_count": len(tumor_rows),
        "normal_sample_count": len(normal_rows),
        "matched_tumor_count": sum(
            1 for row in pairing_rows
            if row["pairing_status"] in {"matched", "inferred_from_patient"}
        ),
        "tumor_only_count": sum(
            1 for row in pairing_rows
            if row["pairing_status"] == "tumor_only"
        ),
        "errors": error_count,
        "warnings": warning_count,
        "outputs": {
            "prepared_sample_metadata": str(PREPARED_METADATA),
            "tumor_sample_metadata": str(TUMOR_METADATA),
            "normal_sample_metadata": str(NORMAL_METADATA),
            "tumor_normal_pairs": str(PAIRING_TABLE),
            "case_summary": str(CASE_SUMMARY),
            "design_summary": str(DESIGN_SUMMARY),
            "metadata_issues": str(ISSUES_CSV),
        },
    }

    with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print("Prepared tumor sample metadata.")
    print(f"Status: {status}")
    print(f"Samples: {len(prepared_rows)}")
    print(f"Patients: {len(case_rows)}")
    print(f"Tumor samples: {len(tumor_rows)}")
    print(f"Normal samples: {len(normal_rows)}")
    print(f"Outputs written to: {OUTDIR}")

    if error_count > 0:
        raise SystemExit(f"Tumor sample metadata preparation failed. See {ISSUES_CSV}")


if __name__ == "__main__":
    main()