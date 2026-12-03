#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("prepare_sample_design")
OUTDIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default):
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


def guess_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def read_table(path):
    delimiter = guess_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]
    return reader.fieldnames, rows


def split_sample_list(value):
    value = (value or "").replace(";", ",")
    return [item.strip() for item in value.split(",") if item.strip()]


inputs = read_input_json()

sample_metadata_path = Path(
    get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv")
)
contrasts_path = Path(
    get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv")
)

default_method = str(get_input_value(inputs, "MAGeCK_METHOD", "test")).strip() or "test"
normalization = str(get_input_value(inputs, "NORMALIZATION", "median")).strip() or "median"
fdr_threshold = str(get_input_value(inputs, "FDR_THRESHOLD", "0.05")).strip() or "0.05"

if not sample_metadata_path.exists():
    raise SystemExit(f"Sample metadata file does not exist: {sample_metadata_path}")

if not contrasts_path.exists():
    raise SystemExit(f"Contrast file does not exist: {contrasts_path}")

metadata_fields, metadata_rows = read_table(sample_metadata_path)
contrast_fields, contrast_rows = read_table(contrasts_path)

if not metadata_rows:
    raise SystemExit("Sample metadata contains no rows.")

if not contrast_rows:
    raise SystemExit("Contrast table contains no rows.")

sample_col = "sample"
if sample_col not in metadata_fields:
    if "name" in metadata_fields:
        sample_col = "name"
    else:
        raise SystemExit("Sample metadata must contain a 'sample' column.")

seen_samples = set()
clean_metadata = []
sample_lookup = {}

for row_number, row in enumerate(metadata_rows, start=2):
    sample = row.get(sample_col, "").strip()

    if not sample:
        raise SystemExit(f"Missing sample name in metadata row {row_number}")

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample in metadata: {sample}")

    clean_row = {"sample": sample}
    for field in metadata_fields:
        if field == sample_col:
            continue
        clean_row[field] = row.get(field, "")

    clean_metadata.append(clean_row)
    sample_lookup[sample] = clean_row
    seen_samples.add(sample)

required_contrast_cols = {"contrast_name", "treatment_samples", "control_samples"}
missing_contrast_cols = required_contrast_cols - set(contrast_fields)

if missing_contrast_cols:
    raise SystemExit(
        "Contrast table missing columns: "
        + ", ".join(sorted(missing_contrast_cols))
    )

clean_contrasts = []
group_rows = []

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = row.get("contrast_name", "").strip()
    treatment_samples = split_sample_list(row.get("treatment_samples", ""))
    control_samples = split_sample_list(row.get("control_samples", ""))

    if not contrast_name:
        raise SystemExit(f"Missing contrast_name in contrast row {row_number}")

    if not treatment_samples:
        raise SystemExit(f"Contrast {contrast_name} has no treatment samples")

    if not control_samples:
        raise SystemExit(f"Contrast {contrast_name} has no control samples")

    all_contrast_samples = treatment_samples + control_samples
    missing_samples = [
        sample for sample in all_contrast_samples
        if sample not in sample_lookup
    ]

    if missing_samples:
        raise SystemExit(
            f"Contrast {contrast_name} uses samples not present in metadata: "
            + ", ".join(missing_samples)
        )

    overlap = sorted(set(treatment_samples) & set(control_samples))
    if overlap:
        raise SystemExit(
            f"Contrast {contrast_name} has samples listed as both treatment and control: "
            + ", ".join(overlap)
        )

    treatment_label = row.get("treatment_label", "").strip() or "treatment"
    control_label = row.get("control_label", "").strip() or "control"
    method = row.get("mageck_method", "").strip() or default_method

    clean_contrasts.append({
        "contrast_name": contrast_name,
        "treatment_label": treatment_label,
        "control_label": control_label,
        "treatment_samples": ",".join(treatment_samples),
        "control_samples": ",".join(control_samples),
        "mageck_method": method,
        "normalization": normalization,
        "fdr_threshold": fdr_threshold
    })

    for sample in treatment_samples:
        meta = sample_lookup[sample]
        group_rows.append({
            "contrast_name": contrast_name,
            "sample": sample,
            "role": "treatment",
            "group_label": treatment_label,
            "condition": meta.get("condition", ""),
            "treatment": meta.get("treatment", ""),
            "timepoint": meta.get("timepoint", ""),
            "replicate": meta.get("replicate", ""),
            "batch": meta.get("batch", "")
        })

    for sample in control_samples:
        meta = sample_lookup[sample]
        group_rows.append({
            "contrast_name": contrast_name,
            "sample": sample,
            "role": "control",
            "group_label": control_label,
            "condition": meta.get("condition", ""),
            "treatment": meta.get("treatment", ""),
            "timepoint": meta.get("timepoint", ""),
            "replicate": meta.get("replicate", ""),
            "batch": meta.get("batch", "")
        })


coldata_fields = sorted(
    set().union(*(row.keys() for row in clean_metadata))
)
coldata_fields = ["sample"] + [field for field in coldata_fields if field != "sample"]

with (OUTDIR / "coldata.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=coldata_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(clean_metadata)

contrast_fields_out = [
    "contrast_name",
    "treatment_label",
    "control_label",
    "treatment_samples",
    "control_samples",
    "mageck_method",
    "normalization",
    "fdr_threshold"
]

with (OUTDIR / "contrast_design.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=contrast_fields_out, delimiter="\t")
    writer.writeheader()
    writer.writerows(clean_contrasts)

group_fields = [
    "contrast_name",
    "sample",
    "role",
    "group_label",
    "condition",
    "treatment",
    "timepoint",
    "replicate",
    "batch"
]

with (OUTDIR / "sample_groups.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=group_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(group_rows)

with (OUTDIR / "mageck_sample_labels.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow([
        "contrast_name",
        "treatment_samples",
        "control_samples",
        "treatment_label",
        "control_label",
        "mageck_method",
        "normalization"
    ])

    for row in clean_contrasts:
        writer.writerow([
            row["contrast_name"],
            row["treatment_samples"],
            row["control_samples"],
            row["treatment_label"],
            row["control_label"],
            row["mageck_method"],
            row["normalization"]
        ])

summary = {
    "input_sample_metadata": str(sample_metadata_path),
    "input_contrasts": str(contrasts_path),
    "sample_count": len(clean_metadata),
    "contrast_count": len(clean_contrasts),
    "default_mageck_method": default_method,
    "normalization": normalization,
    "fdr_threshold": fdr_threshold,
    "outputs": {
        "coldata": str(OUTDIR / "coldata.tsv"),
        "contrast_design": str(OUTDIR / "contrast_design.tsv"),
        "sample_groups": str(OUTDIR / "sample_groups.tsv"),
        "mageck_sample_labels": str(OUTDIR / "mageck_sample_labels.tsv")
    }
}

with (OUTDIR / "sample_design_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Prepared sample design for {len(clean_metadata)} sample(s).")
print(f"Prepared {len(clean_contrasts)} contrast(s).")
print(f"Outputs written to: {OUTDIR}")