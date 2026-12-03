#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prepare_sample_design")
OUTDIR.mkdir(parents=True, exist_ok=True)


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def parse_sample_list(value):
    value = clean_text(value)
    if not value:
        return []

    samples = []
    for chunk in value.replace(";", ",").split(","):
        chunk = chunk.strip()
        if chunk:
            samples.append(chunk)
    return samples


def read_tsv(path, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = [
            dict(row)
            for row in reader
            if any(clean_text(value) for value in row.values())
        ]

    if required and not fieldnames:
        raise SystemExit(f"Table has no header: {path}")

    if required and not rows:
        raise SystemExit(f"Table has no rows: {path}")

    return fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


sample_manifest_path = Path("validate_crispr_fastq_inputs/sample_manifest.tsv")
contrast_manifest_path = Path("validate_crispr_fastq_inputs/contrast_manifest.tsv")
fastq_manifest_path = Path("validate_crispr_fastq_inputs/fastq_manifest.tsv")

sample_fields, sample_rows = read_tsv(sample_manifest_path, required=True)
contrast_fields, contrast_rows = read_tsv(contrast_manifest_path, required=True)
fastq_fields, fastq_rows = read_tsv(fastq_manifest_path, required=True)

if "sample" not in sample_fields:
    raise SystemExit("sample_manifest.tsv must contain a 'sample' column")

required_contrast_cols = {
    "contrast_name",
    "treatment_samples",
    "control_samples",
    "treatment_label",
    "control_label",
    "mageck_method"
}
missing_contrast_cols = required_contrast_cols - set(contrast_fields)
if missing_contrast_cols:
    raise SystemExit(
        "contrast_manifest.tsv missing columns: "
        + ", ".join(sorted(missing_contrast_cols))
    )

if "sample" not in fastq_fields:
    raise SystemExit("fastq_manifest.tsv must contain a 'sample' column")

# ------------------------------------------------------------------
# Prepare clean sample metadata
# ------------------------------------------------------------------
seen_samples = set()
sample_order = []
samples = {}

for row_number, row in enumerate(sample_rows, start=2):
    sample = clean_text(row.get("sample"))

    if not sample:
        raise SystemExit(f"Missing sample name in sample manifest row {row_number}")

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample in sample manifest: {sample}")

    clean_row = {field: clean_text(row.get(field)) for field in sample_fields}
    clean_row["sample"] = sample

    samples[sample] = clean_row
    sample_order.append(sample)
    seen_samples.add(sample)

fastq_samples = set()
for row in fastq_rows:
    sample = clean_text(row.get("sample"))
    if sample:
        fastq_samples.add(sample)

missing_fastq = sorted(set(sample_order) - fastq_samples)
if missing_fastq:
    raise SystemExit(
        "Samples present in sample metadata but missing from FASTQ manifest: "
        + ", ".join(missing_fastq)
    )

extra_fastq = sorted(fastq_samples - set(sample_order))
if extra_fastq:
    raise SystemExit(
        "Samples present in FASTQ manifest but missing from sample metadata: "
        + ", ".join(extra_fastq)
    )

metadata_fields = ["sample"] + [
    field
    for field in sample_fields
    if field != "sample"
]

coldata_rows = []
for sample in sample_order:
    row = {"sample": sample}
    for field in metadata_fields:
        if field == "sample":
            continue
        row[field] = samples[sample].get(field, "")
    coldata_rows.append(row)

write_tsv(
    OUTDIR / "coldata.tsv",
    coldata_rows,
    metadata_fields
)

# The older count-table workflow sometimes looks for sample_metadata.tsv.
write_tsv(
    OUTDIR / "sample_metadata.tsv",
    coldata_rows,
    metadata_fields
)

# ------------------------------------------------------------------
# Prepare contrast design
# ------------------------------------------------------------------
contrast_design_rows = []
contrast_membership = {
    sample: []
    for sample in sample_order
}

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = clean_text(row.get("contrast_name"))

    if not contrast_name:
        raise SystemExit(f"Missing contrast_name in contrast manifest row {row_number}")

    treatment_samples = parse_sample_list(row.get("treatment_samples"))
    control_samples = parse_sample_list(row.get("control_samples"))

    if not treatment_samples:
        raise SystemExit(f"Contrast {contrast_name} has no treatment samples")

    if not control_samples:
        raise SystemExit(f"Contrast {contrast_name} has no control samples")

    unknown_treatment = sorted(set(treatment_samples) - set(sample_order))
    unknown_control = sorted(set(control_samples) - set(sample_order))

    if unknown_treatment:
        raise SystemExit(
            f"Contrast {contrast_name} treatment samples missing from sample metadata: "
            + ", ".join(unknown_treatment)
        )

    if unknown_control:
        raise SystemExit(
            f"Contrast {contrast_name} control samples missing from sample metadata: "
            + ", ".join(unknown_control)
        )

    overlap = sorted(set(treatment_samples) & set(control_samples))
    if overlap:
        raise SystemExit(
            f"Contrast {contrast_name} has samples in both treatment and control: "
            + ", ".join(overlap)
        )

    treatment_label = clean_text(row.get("treatment_label")) or "treatment"
    control_label = clean_text(row.get("control_label")) or "control"
    mageck_method = clean_text(row.get("mageck_method")) or "test"

    for sample in treatment_samples:
        contrast_membership[sample].append(f"{contrast_name}:treatment")

    for sample in control_samples:
        contrast_membership[sample].append(f"{contrast_name}:control")

    contrast_design_rows.append({
        "contrast_name": contrast_name,
        "treatment_label": treatment_label,
        "control_label": control_label,
        "treatment_samples": ",".join(treatment_samples),
        "control_samples": ",".join(control_samples),
        "treatment_sample_count": len(treatment_samples),
        "control_sample_count": len(control_samples),
        "mageck_method": mageck_method
    })

write_tsv(
    OUTDIR / "contrast_design.tsv",
    contrast_design_rows,
    [
        "contrast_name",
        "treatment_label",
        "control_label",
        "treatment_samples",
        "control_samples",
        "treatment_sample_count",
        "control_sample_count",
        "mageck_method"
    ]
)

# ------------------------------------------------------------------
# MAGeCK sample labels and sample group table
# ------------------------------------------------------------------
mageck_label_rows = []
for row in contrast_design_rows:
    mageck_label_rows.append({
        "contrast_name": row["contrast_name"],
        "treatment_label": row["treatment_label"],
        "control_label": row["control_label"],
        "treatment_samples": row["treatment_samples"],
        "control_samples": row["control_samples"],
        "mageck_treatment_argument": row["treatment_samples"],
        "mageck_control_argument": row["control_samples"]
    })

write_tsv(
    OUTDIR / "mageck_sample_labels.tsv",
    mageck_label_rows,
    [
        "contrast_name",
        "treatment_label",
        "control_label",
        "treatment_samples",
        "control_samples",
        "mageck_treatment_argument",
        "mageck_control_argument"
    ]
)

sample_group_fields = [
    "sample",
    "condition",
    "treatment",
    "timepoint",
    "replicate",
    "batch",
    "contrast_roles"
]

sample_group_rows = []
for sample in sample_order:
    metadata = samples[sample]
    sample_group_rows.append({
        "sample": sample,
        "condition": metadata.get("condition", ""),
        "treatment": metadata.get("treatment", ""),
        "timepoint": metadata.get("timepoint", ""),
        "replicate": metadata.get("replicate", ""),
        "batch": metadata.get("batch", ""),
        "contrast_roles": ";".join(contrast_membership[sample])
    })

write_tsv(
    OUTDIR / "sample_groups.tsv",
    sample_group_rows,
    sample_group_fields
)

# ------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------
condition_counts = {}
treatment_counts = {}
batch_counts = {}

for row in coldata_rows:
    condition = clean_text(row.get("condition")) or "unspecified"
    treatment = clean_text(row.get("treatment")) or "unspecified"
    batch = clean_text(row.get("batch")) or "unspecified"

    condition_counts[condition] = condition_counts.get(condition, 0) + 1
    treatment_counts[treatment] = treatment_counts.get(treatment, 0) + 1
    batch_counts[batch] = batch_counts.get(batch, 0) + 1

summary = {
    "sample_count": len(sample_order),
    "samples": sample_order,
    "metadata_columns": metadata_fields,
    "contrast_count": len(contrast_design_rows),
    "contrasts": [
        row["contrast_name"]
        for row in contrast_design_rows
    ],
    "condition_counts": condition_counts,
    "treatment_counts": treatment_counts,
    "batch_counts": batch_counts,
    "outputs": {
        "coldata": str(OUTDIR / "coldata.tsv"),
        "sample_metadata": str(OUTDIR / "sample_metadata.tsv"),
        "contrast_design": str(OUTDIR / "contrast_design.tsv"),
        "mageck_sample_labels": str(OUTDIR / "mageck_sample_labels.tsv"),
        "sample_groups": str(OUTDIR / "sample_groups.tsv")
    }
}

with (OUTDIR / "sample_design_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Prepared sample design for {len(sample_order)} sample(s).")
print(f"Prepared {len(contrast_design_rows)} contrast(s).")
print(f"Outputs written to: {OUTDIR}")