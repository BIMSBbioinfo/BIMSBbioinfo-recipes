#!/usr/bin/env python3
# language: python

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("prepare_sample_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATED_SAMPLE_SUMMARY = Path("validate_structural_vcf_inputs/sv_sample_summary.tsv")

PREPARED_METADATA = OUTDIR / "prepared_sample_metadata.tsv"
SAMPLE_METADATA_COPY = OUTDIR / "sample_metadata.tsv"
AFFECTED_METADATA = OUTDIR / "affected_sample_metadata.tsv"
UNAFFECTED_METADATA = OUTDIR / "unaffected_sample_metadata.tsv"
SAMPLE_GROUP_SUMMARY = OUTDIR / "sample_group_summary.tsv"
PATIENT_SUMMARY = OUTDIR / "patient_summary.tsv"
METADATA_ISSUES = OUTDIR / "metadata_issues.csv"
METADATA_SUMMARY = OUTDIR / "metadata_summary.json"


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_inputs():
    if not INPUT_JSON.exists():
        raise SystemExit("input.json was not found.")

    with INPUT_JSON.open("r", encoding="utf-8-sig") as fh:
        data = json.load(fh)

    return Path(get_input_value(data, "SAMPLE_METADATA", "input/sample_metadata.tsv"))


def read_tsv(path):
    if not path.exists():
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return rows, fieldnames


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_issues(issues):
    with METADATA_ISSUES.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["severity", "item", "row", "message"]
        )
        writer.writeheader()
        writer.writerows(issues)


def add_issue(issues, severity, item, row, message):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def first_present(row, names, default=""):
    lower = {key.lower(): key for key in row.keys()}
    for name in names:
        key = lower.get(name.lower())
        if key is not None and row.get(key, "").strip():
            return row[key].strip()
    return default


def normalize_sample_type(value):
    value = (value or "").strip().lower()

    affected_terms = {"affected", "case", "patient", "tumor", "disease", "diseased"}
    unaffected_terms = {"unaffected", "control", "normal", "reference", "healthy"}

    if value in affected_terms:
        return "affected"
    if value in unaffected_terms:
        return "unaffected"
    if "tumor" in value:
        return "affected"
    if "normal" in value or "control" in value:
        return "unaffected"
    if value:
        return value

    return "not_reported"


def infer_analysis_group(sample_type, phenotype, tissue):
    text = " ".join([sample_type, phenotype, tissue]).lower()

    if "tumor" in text or "cancer" in text or "leukemia" in text:
        return "disease_or_tumor"
    if "affected" in text or "developmental" in text:
        return "affected"
    if "normal" in text or "control" in text or "unaffected" in text or "reference" in text:
        return "control_or_unaffected"

    return "not_reported"


def load_vcf_sample_summary():
    rows, _ = read_tsv(VALIDATED_SAMPLE_SUMMARY)
    return {
        row.get("sample", "").strip(): row
        for row in rows
        if row.get("sample", "").strip()
    }


metadata_path = read_inputs()
issues = []

if not metadata_path.exists():
    raise SystemExit(f"Sample metadata file does not exist: {metadata_path}")

rows, fieldnames = read_tsv(metadata_path)

if not rows:
    raise SystemExit("Sample metadata contains no sample rows.")

if "sample_id" not in fieldnames:
    raise SystemExit("Sample metadata must contain a 'sample_id' column.")

vcf_sample_summary = load_vcf_sample_summary()

prepared_rows = []
seen_samples = set()

for row_number, row in enumerate(rows, start=2):
    sample_id = first_present(row, ["sample_id", "sample", "sample_name"])

    if not sample_id:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, "Missing sample_id")
        continue

    if sample_id in seen_samples:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, f"Duplicate sample_id: {sample_id}")
        continue

    seen_samples.add(sample_id)

    patient_id = first_present(row, ["patient_id", "case_id", "subject_id"], sample_id)
    raw_sample_type = first_present(row, ["sample_type", "group", "condition"], "not_reported")
    sample_type = normalize_sample_type(raw_sample_type)
    phenotype = first_present(row, ["phenotype", "diagnosis", "condition"], "not_reported")
    tissue = first_present(row, ["tissue", "source", "material"], "not_reported")
    platform = first_present(row, ["platform", "assay", "technology"], "not_reported")
    notes = first_present(row, ["notes", "description", "comment"], "")

    analysis_group = infer_analysis_group(sample_type, phenotype, tissue)

    vcf_status = "not_checked"
    called_genotypes = ""
    alt_genotypes = ""
    mean_depth = ""
    total_support_sum = ""

    if vcf_sample_summary:
        if sample_id in vcf_sample_summary:
            vcf_status = "present_in_vcf"
            vcf_row = vcf_sample_summary[sample_id]
            called_genotypes = vcf_row.get("called_genotypes", "")
            alt_genotypes = vcf_row.get("alt_genotypes", "")
            mean_depth = vcf_row.get("mean_depth", "")
            total_support_sum = vcf_row.get("total_support_sum", "")
        else:
            vcf_status = "missing_from_vcf"
            add_issue(
                issues,
                "WARNING",
                "SAMPLE_METADATA",
                row_number,
                f"Sample is not present in validated VCF sample summary: {sample_id}"
            )

    prepared_rows.append({
        "sample_id": sample_id,
        "sample": sample_id,
        "patient_id": patient_id,
        "sample_type": sample_type,
        "raw_sample_type": raw_sample_type,
        "analysis_group": analysis_group,
        "phenotype": phenotype,
        "tissue": tissue,
        "platform": platform,
        "notes": notes,
        "vcf_status": vcf_status,
        "called_genotypes": called_genotypes,
        "alt_genotypes": alt_genotypes,
        "mean_depth": mean_depth,
        "total_support_sum": total_support_sum,
    })

if vcf_sample_summary:
    metadata_samples = {row["sample_id"] for row in prepared_rows}
    for sample_id in sorted(set(vcf_sample_summary) - metadata_samples):
        add_issue(
            issues,
            "WARNING",
            "VCF_SAMPLE_SUMMARY",
            "",
            f"VCF sample is not present in metadata: {sample_id}"
        )

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

if error_count > 0:
    write_issues(issues)
    raise SystemExit(f"Sample metadata preparation failed. See {METADATA_ISSUES}")

output_fields = [
    "sample_id",
    "sample",
    "patient_id",
    "sample_type",
    "raw_sample_type",
    "analysis_group",
    "phenotype",
    "tissue",
    "platform",
    "notes",
    "vcf_status",
    "called_genotypes",
    "alt_genotypes",
    "mean_depth",
    "total_support_sum",
]

write_tsv(PREPARED_METADATA, prepared_rows, output_fields)
write_tsv(SAMPLE_METADATA_COPY, prepared_rows, output_fields)

affected_rows = [
    row for row in prepared_rows
    if row["sample_type"] == "affected" or row["analysis_group"] in {"affected", "disease_or_tumor"}
]

unaffected_rows = [
    row for row in prepared_rows
    if row["sample_type"] == "unaffected" or row["analysis_group"] == "control_or_unaffected"
]

write_tsv(AFFECTED_METADATA, affected_rows, output_fields)
write_tsv(UNAFFECTED_METADATA, unaffected_rows, output_fields)

group_counts = Counter(row["analysis_group"] for row in prepared_rows)
sample_type_counts = Counter(row["sample_type"] for row in prepared_rows)
tissue_counts = Counter(row["tissue"] for row in prepared_rows)
platform_counts = Counter(row["platform"] for row in prepared_rows)

group_rows = []
for key, value in sorted(group_counts.items()):
    group_rows.append({
        "summary_type": "analysis_group",
        "label": key,
        "sample_count": value,
    })

for key, value in sorted(sample_type_counts.items()):
    group_rows.append({
        "summary_type": "sample_type",
        "label": key,
        "sample_count": value,
    })

for key, value in sorted(tissue_counts.items()):
    group_rows.append({
        "summary_type": "tissue",
        "label": key,
        "sample_count": value,
    })

for key, value in sorted(platform_counts.items()):
    group_rows.append({
        "summary_type": "platform",
        "label": key,
        "sample_count": value,
    })

write_tsv(SAMPLE_GROUP_SUMMARY, group_rows, ["summary_type", "label", "sample_count"])

by_patient = defaultdict(list)
for row in prepared_rows:
    by_patient[row["patient_id"]].append(row)

patient_rows = []
for patient_id, patient_samples in sorted(by_patient.items()):
    patient_rows.append({
        "patient_id": patient_id,
        "sample_count": len(patient_samples),
        "samples": ";".join(row["sample_id"] for row in patient_samples),
        "sample_types": ";".join(sorted({row["sample_type"] for row in patient_samples})),
        "analysis_groups": ";".join(sorted({row["analysis_group"] for row in patient_samples})),
        "phenotypes": ";".join(sorted({row["phenotype"] for row in patient_samples})),
    })

write_tsv(
    PATIENT_SUMMARY,
    patient_rows,
    ["patient_id", "sample_count", "samples", "sample_types", "analysis_groups", "phenotypes"],
)

write_issues(issues)

status = "PASS" if warning_count == 0 else "WARNING"

summary = {
    "status": status,
    "input_metadata": str(metadata_path),
    "sample_count": len(prepared_rows),
    "patient_count": len(patient_rows),
    "affected_or_disease_samples": len(affected_rows),
    "unaffected_or_control_samples": len(unaffected_rows),
    "sample_types": dict(sample_type_counts),
    "analysis_groups": dict(group_counts),
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "prepared_sample_metadata": str(PREPARED_METADATA),
        "sample_metadata": str(SAMPLE_METADATA_COPY),
        "affected_sample_metadata": str(AFFECTED_METADATA),
        "unaffected_sample_metadata": str(UNAFFECTED_METADATA),
        "sample_group_summary": str(SAMPLE_GROUP_SUMMARY),
        "patient_summary": str(PATIENT_SUMMARY),
        "metadata_issues": str(METADATA_ISSUES),
    },
}

with METADATA_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Prepared structural VCF sample metadata.")
print(f"Status: {status}")
print(f"Samples: {len(prepared_rows)}")
print(f"Patients: {len(patient_rows)}")
print(f"Outputs written to: {OUTDIR}")