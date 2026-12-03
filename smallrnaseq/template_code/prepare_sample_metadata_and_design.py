#!/usr/bin/env python3

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata_and_design")
OUTDIR.mkdir(parents=True, exist_ok=True)

COLDATA_PATH = OUTDIR / "coldata.tsv"
SAMPLE_METADATA_PATH = OUTDIR / "sample_metadata.tsv"
FASTQ_MANIFEST_PATH = OUTDIR / "sample_fastq_manifest.tsv"
CONTRASTS_OUT_PATH = OUTDIR / "contrasts.tsv"
CONTRAST_SUMMARY_PATH = OUTDIR / "contrast_summary.tsv"
SUMMARY_PATH = OUTDIR / "sample_design_summary.json"


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def read_input_json():
    input_json = Path("input.json")

    if not input_json.exists():
        raise SystemExit("input.json was not found.")

    with input_json.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def detect_delimiter(path):
    suffix = path.suffix.lower()

    if suffix in (".tsv", ".txt"):
        return "\t"

    return ","


def first_existing_column(fieldnames, candidates):
    for candidate in candidates:
        if candidate in fieldnames:
            return candidate
    return None


def normalize_bool(value):
    value = str(value or "").strip().lower()

    if value in ("yes", "true", "1", "paired", "pe"):
        return "yes"

    if value in ("no", "false", "0", "single", "se", ""):
        return "no"

    return value


def resolve_path(raw_path, reads_dir):
    raw_path = str(raw_path or "").strip()

    if not raw_path:
        return ""

    path = Path(raw_path)

    if path.exists():
        return str(path)

    candidate = Path(reads_dir) / path.name

    if candidate.exists():
        return str(candidate)

    return raw_path


def read_sample_sheet(sample_sheet, reads_dir):
    delimiter = detect_delimiter(sample_sheet)
    rows = []

    with sample_sheet.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)

        if reader.fieldnames is None:
            raise SystemExit("Sample sheet has no header.")

        fieldnames = list(reader.fieldnames)

        sample_col = first_existing_column(
            fieldnames,
            ["sample", "name", "sample_id", "library_id"],
        )

        condition_col = first_existing_column(
            fieldnames,
            ["condition", "sample_type", "group", "treatment"],
        )

        batch_col = first_existing_column(
            fieldnames,
            ["batch", "batch_id", "run", "lane"],
        )

        fastq1_col = first_existing_column(
            fieldnames,
            ["fastq_1", "read1", "fastq_path", "fastq", "file"],
        )

        fastq2_col = first_existing_column(
            fieldnames,
            ["fastq_2", "read2"],
        )

        paired_col = first_existing_column(
            fieldnames,
            ["paired_end", "paired", "layout"],
        )

        if sample_col is None:
            raise SystemExit(
                "Sample sheet needs a sample/name/sample_id column."
            )

        if condition_col is None:
            raise SystemExit(
                "Sample sheet needs a condition/sample_type/group column."
            )

        if fastq1_col is None:
            raise SystemExit("Sample sheet needs a FASTQ path column.")

        for line_number, row in enumerate(reader, start=2):
            if not any((value or "").strip() for value in row.values()):
                continue

            sample = (row.get(sample_col) or "").strip()
            condition = (row.get(condition_col) or "").strip()
            batch = ""
            fastq_1 = (row.get(fastq1_col) or "").strip()
            fastq_2 = ""
            paired_end = "no"

            if batch_col is not None:
                batch = (row.get(batch_col) or "").strip()

            if fastq2_col is not None:
                fastq_2 = (row.get(fastq2_col) or "").strip()

            if paired_col is not None:
                paired_end = normalize_bool(row.get(paired_col))

            if fastq_2:
                paired_end = "yes"

            if not sample:
                raise SystemExit(
                    "Missing sample name at sample sheet row "
                    + str(line_number)
                )

            if not condition:
                raise SystemExit(
                    "Missing condition for sample "
                    + sample
                )

            if not fastq_1:
                raise SystemExit(
                    "Missing FASTQ path for sample "
                    + sample
                )

            rows.append({
                "sample": sample,
                "condition": condition,
                "batch": batch,
                "fastq_1": resolve_path(fastq_1, reads_dir),
                "fastq_2": resolve_path(fastq_2, reads_dir),
                "paired_end": paired_end,
            })

    if not rows:
        raise SystemExit("Sample sheet contains no sample rows.")

    seen = set()
    duplicates = []

    for row in rows:
        sample = row["sample"]

        if sample in seen:
            duplicates.append(sample)

        seen.add(sample)

    if duplicates:
        raise SystemExit(
            "Duplicate sample IDs: "
            + ", ".join(sorted(set(duplicates)))
        )

    return rows


def read_contrasts(contrasts_path, metadata_rows):
    if not contrasts_path.exists():
        raise SystemExit(
            "Contrast table does not exist: "
            + str(contrasts_path)
        )

    conditions_by_column = {
        "condition": sorted(set(row["condition"] for row in metadata_rows)),
        "batch": sorted(set(row["batch"] for row in metadata_rows if row["batch"])),
    }

    contrast_rows = []

    with contrasts_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Contrast table has no header.")

        fieldnames = list(reader.fieldnames)

        name_col = first_existing_column(
            fieldnames,
            ["contrast_name", "name", "contrast"],
        )

        variable_col = first_existing_column(
            fieldnames,
            ["variable", "factor", "column"],
        )

        numerator_col = first_existing_column(
            fieldnames,
            ["numerator", "case", "treatment", "treated"],
        )

        denominator_col = first_existing_column(
            fieldnames,
            ["denominator", "control", "reference"],
        )

        if numerator_col is None or denominator_col is None:
            raise SystemExit(
                "Contrast table needs numerator/case and denominator/control."
            )

        for index, row in enumerate(reader, start=1):
            if not any((value or "").strip() for value in row.values()):
                continue

            variable = "condition"
            if variable_col is not None:
                variable = (row.get(variable_col) or "condition").strip()

            numerator = (row.get(numerator_col) or "").strip()
            denominator = (row.get(denominator_col) or "").strip()

            if name_col is not None:
                contrast_name = (row.get(name_col) or "").strip()
            else:
                contrast_name = ""

            if not contrast_name:
                contrast_name = numerator + "_vs_" + denominator

            if not variable:
                variable = "condition"

            if not numerator or not denominator:
                raise SystemExit(
                    "Contrast row "
                    + str(index)
                    + " has missing groups."
                )

            if variable not in conditions_by_column:
                raise SystemExit(
                    "Contrast variable is not available: "
                    + variable
                )

            available = conditions_by_column[variable]

            if numerator not in available:
                raise SystemExit(
                    "Contrast numerator not found in "
                    + variable
                    + ": "
                    + numerator
                )

            if denominator not in available:
                raise SystemExit(
                    "Contrast denominator not found in "
                    + variable
                    + ": "
                    + denominator
                )

            contrast_rows.append({
                "contrast_name": contrast_name,
                "variable": variable,
                "numerator": numerator,
                "denominator": denominator,
            })

    if not contrast_rows:
        raise SystemExit("Contrast table contains no contrasts.")

    return contrast_rows


inputs = read_input_json()

sample_sheet = Path(
    get_input_value(
        inputs,
        "SAMPLE_SHEET",
        "input/sample_sheet.csv",
    )
)

reads_dir = Path(
    get_input_value(
        inputs,
        "READS_DIR",
        "input/reads",
    )
)

contrasts_path = Path(
    get_input_value(
        inputs,
        "CONTRASTS",
        "input/contrasts.tsv",
    )
)

if not sample_sheet.exists():
    raise SystemExit(
        "Sample sheet does not exist: "
        + str(sample_sheet)
    )

metadata_rows = read_sample_sheet(sample_sheet, reads_dir)
contrast_rows = read_contrasts(contrasts_path, metadata_rows)

with COLDATA_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = ["sample", "condition", "batch"]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()

    for row in metadata_rows:
        writer.writerow({
            "sample": row["sample"],
            "condition": row["condition"],
            "batch": row["batch"],
        })

shutil.copyfile(COLDATA_PATH, SAMPLE_METADATA_PATH)

with FASTQ_MANIFEST_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "sample",
        "condition",
        "batch",
        "fastq_1",
        "fastq_2",
        "paired_end",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(metadata_rows)

with CONTRASTS_OUT_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(contrast_rows)

with CONTRAST_SUMMARY_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "numerator_samples",
        "denominator_samples",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()

    for contrast in contrast_rows:
        variable = contrast["variable"]
        numerator = contrast["numerator"]
        denominator = contrast["denominator"]

        numerator_samples = []
        denominator_samples = []

        for row in metadata_rows:
            value = row.get(variable, "")

            if value == numerator:
                numerator_samples.append(row["sample"])

            if value == denominator:
                denominator_samples.append(row["sample"])

        writer.writerow({
            "contrast_name": contrast["contrast_name"],
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
            "numerator_samples": ",".join(numerator_samples),
            "denominator_samples": ",".join(denominator_samples),
        })

conditions = sorted(set(row["condition"] for row in metadata_rows))
batches = sorted(set(row["batch"] for row in metadata_rows if row["batch"]))

summary = {
    "input_sample_sheet": str(sample_sheet),
    "input_contrasts": str(contrasts_path),
    "sample_count": len(metadata_rows),
    "conditions": conditions,
    "batches": batches,
    "has_batch": len(batches) > 0,
    "paired_end_samples": [
        row["sample"]
        for row in metadata_rows
        if row["paired_end"] == "yes"
    ],
    "single_end_samples": [
        row["sample"]
        for row in metadata_rows
        if row["paired_end"] != "yes"
    ],
    "contrast_count": len(contrast_rows),
    "contrasts": contrast_rows,
    "outputs": {
        "coldata": str(COLDATA_PATH),
        "sample_metadata": str(SAMPLE_METADATA_PATH),
        "sample_fastq_manifest": str(FASTQ_MANIFEST_PATH),
        "contrasts": str(CONTRASTS_OUT_PATH),
        "contrast_summary": str(CONTRAST_SUMMARY_PATH),
    },
}

with SUMMARY_PATH.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Prepared sample metadata and contrast design.")
print(f"Samples: {len(metadata_rows)}")
print(f"Conditions: {', '.join(conditions)}")
print(f"Contrasts: {len(contrast_rows)}")
print(f"Outputs written to: {OUTDIR}")