#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


print("RUNNING_VALIDATE_CRISPR_SCREEN_INPUTS_AS_PYTHON")

OUTDIR = Path("validate_crispr_screen_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

messages = []


def add_message(level, item, message):
    messages.append({
        "level": level,
        "item": item,
        "message": message
    })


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
        add_message("ERROR", "input.json", "input.json was not found")
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def guess_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def read_table(path, label):
    if not path.exists():
        add_message("ERROR", label, "File does not exist: " + str(path))
        return [], []

    delimiter = guess_delimiter(path)

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                add_message("ERROR", label, "Table has no header: " + str(path))
                return [], []

            rows = []
            for row in reader:
                clean = {
                    key: (value or "").strip()
                    for key, value in row.items()
                    if key is not None
                }
                if any(value for value in clean.values()):
                    rows.append(clean)

            return list(reader.fieldnames), rows

    except Exception as exc:
        add_message("ERROR", label, "Could not read table: " + str(exc))
        return [], []


def first_existing_field(fields, candidates):
    for candidate in candidates:
        if candidate in fields:
            return candidate

    lower_map = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]

    return None


def split_sample_list(value):
    value = (value or "").replace(";", ",")
    return [item.strip() for item in value.split(",") if item.strip()]


def read_plain_list(path, label):
    if not path.exists():
        add_message("WARNING", label, "Optional file not found: " + str(path))
        return []

    values = []
    with path.open("r", encoding="utf-8-sig") as fh:
        for line in fh:
            value = line.strip()
            if value and not value.startswith("#"):
                values.append(value)

    return values


def write_report():
    report_path = OUTDIR / "validation_report.csv"
    with report_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["level", "item", "message"]
        )
        writer.writeheader()

        if messages:
            writer.writerows(messages)
        else:
            writer.writerow({
                "level": "OK",
                "item": "all",
                "message": "No validation issues found"
            })


inputs = read_input_json()

count_table_path = Path(
    get_input_value(inputs, "COUNT_TABLE", "input/counts/sgRNA_counts.tsv")
)
library_table_path = Path(
    get_input_value(inputs, "LIBRARY_TABLE", "input/library/sgRNA_library.tsv")
)
sample_metadata_path = Path(
    get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv")
)
contrasts_path = Path(
    get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv")
)
negative_controls_path = Path(
    get_input_value(inputs, "NEGATIVE_CONTROLS", "input/library/negative_control_sgrnas.txt")
)
positive_controls_path = Path(
    get_input_value(inputs, "POSITIVE_CONTROLS", "input/library/positive_control_essential_genes.txt")
)
gene_sets_path = Path(
    get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt")
)
expected_hits_path = Path(
    get_input_value(inputs, "EXPECTED_HITS", "input/reference/expected_hits.tsv")
)

mageck_method = str(get_input_value(inputs, "MAGeCK_METHOD", "test")).strip()
normalization = str(get_input_value(inputs, "NORMALIZATION", "median")).strip()
fdr_threshold = str(get_input_value(inputs, "FDR_THRESHOLD", "0.05")).strip()

count_fields, count_rows = read_table(count_table_path, "COUNT_TABLE")
library_fields, library_rows = read_table(library_table_path, "LIBRARY_TABLE")
metadata_fields, metadata_rows = read_table(sample_metadata_path, "SAMPLE_METADATA")
contrast_fields, contrast_rows = read_table(contrasts_path, "CONTRASTS")

guide_col = first_existing_field(count_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
gene_col = first_existing_field(count_fields, ["Gene", "gene", "gene_id", "target_gene"])

sample_columns = []
count_guides = set()
count_genes = set()

if count_rows:
    if guide_col is None:
        add_message("ERROR", "COUNT_TABLE", "Missing sgRNA column")

    if gene_col is None:
        add_message("ERROR", "COUNT_TABLE", "Missing Gene column")

    if guide_col is not None and gene_col is not None:
        sample_columns = [
            field for field in count_fields
            if field not in (guide_col, gene_col)
        ]

        if not sample_columns:
            add_message("ERROR", "COUNT_TABLE", "No sample count columns found")

        seen_guides = set()

        for row_number, row in enumerate(count_rows, start=2):
            guide = row.get(guide_col, "").strip()
            gene = row.get(gene_col, "").strip()

            if not guide:
                add_message("ERROR", "COUNT_TABLE", "Missing sgRNA at row " + str(row_number))
                continue

            if guide in seen_guides:
                add_message("ERROR", "COUNT_TABLE", "Duplicate sgRNA: " + guide)

            seen_guides.add(guide)
            count_guides.add(guide)

            if gene:
                count_genes.add(gene)

            for sample in sample_columns:
                raw_value = row.get(sample, "").strip()

                try:
                    numeric = float(raw_value)
                except ValueError:
                    add_message(
                        "ERROR",
                        "COUNT_TABLE",
                        "Non-numeric count for " + guide + ", sample " + sample
                    )
                    continue

                if numeric < 0:
                    add_message(
                        "ERROR",
                        "COUNT_TABLE",
                        "Negative count for " + guide + ", sample " + sample
                    )

                rounded = int(round(numeric))
                if abs(numeric - rounded) > 1e-8:
                    add_message(
                        "ERROR",
                        "COUNT_TABLE",
                        "Non-integer count for " + guide + ", sample " + sample
                    )
else:
    add_message("ERROR", "COUNT_TABLE", "Count table contains no rows")

library_guide_col = first_existing_field(library_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
library_gene_col = first_existing_field(library_fields, ["Gene", "gene", "gene_id", "target_gene"])

library_guides = set()
library_genes = set()
gene_to_guides = {}

if library_rows:
    if library_guide_col is None:
        add_message("ERROR", "LIBRARY_TABLE", "Missing sgRNA column")

    if library_gene_col is None:
        add_message("ERROR", "LIBRARY_TABLE", "Missing Gene column")

    if library_guide_col is not None and library_gene_col is not None:
        for row in library_rows:
            guide = row.get(library_guide_col, "").strip()
            gene = row.get(library_gene_col, "").strip()

            if guide:
                library_guides.add(guide)

            if gene:
                library_genes.add(gene)

            if guide and gene:
                gene_to_guides.setdefault(gene, set()).add(guide)

        missing_from_library = sorted(count_guides - library_guides)
        missing_from_counts = sorted(library_guides - count_guides)

        if missing_from_library:
            add_message(
                "WARNING",
                "LIBRARY_TABLE",
                "sgRNAs in count table but not library: "
                + ", ".join(missing_from_library[:20])
            )

        if missing_from_counts:
            add_message(
                "WARNING",
                "LIBRARY_TABLE",
                "sgRNAs in library but not count table: "
                + ", ".join(missing_from_counts[:20])
            )
else:
    add_message("ERROR", "LIBRARY_TABLE", "Library table contains no rows")

metadata_sample_col = first_existing_field(metadata_fields, ["sample", "name"])
metadata_samples = set()

if metadata_rows:
    if metadata_sample_col is None:
        add_message("ERROR", "SAMPLE_METADATA", "Missing sample column")
    else:
        for row in metadata_rows:
            sample = row.get(metadata_sample_col, "").strip()
            if sample:
                metadata_samples.add(sample)

        missing_in_counts = sorted(metadata_samples - set(sample_columns))
        missing_in_metadata = sorted(set(sample_columns) - metadata_samples)

        if missing_in_counts:
            add_message(
                "ERROR",
                "SAMPLE_METADATA",
                "Samples in metadata missing from count table: "
                + ", ".join(missing_in_counts)
            )

        if missing_in_metadata:
            add_message(
                "WARNING",
                "SAMPLE_METADATA",
                "Samples in count table missing from metadata: "
                + ", ".join(missing_in_metadata)
            )
else:
    add_message("ERROR", "SAMPLE_METADATA", "Sample metadata contains no rows")

required_contrast_cols = {"contrast_name", "treatment_samples", "control_samples"}
contrast_ok = required_contrast_cols.issubset(set(contrast_fields))

if not contrast_ok:
    add_message(
        "ERROR",
        "CONTRASTS",
        "Expected columns: contrast_name, treatment_samples, control_samples"
    )

clean_contrasts = []

if contrast_ok:
    for row_number, row in enumerate(contrast_rows, start=2):
        contrast_name = row.get("contrast_name", "").strip()
        treatment_samples = split_sample_list(row.get("treatment_samples", ""))
        control_samples = split_sample_list(row.get("control_samples", ""))

        if not contrast_name:
            add_message("ERROR", "CONTRASTS", "Missing contrast_name at row " + str(row_number))
            continue

        if not treatment_samples:
            add_message("ERROR", "CONTRASTS", "No treatment samples for " + contrast_name)

        if not control_samples:
            add_message("ERROR", "CONTRASTS", "No control samples for " + contrast_name)

        all_samples = treatment_samples + control_samples
        missing = [sample for sample in all_samples if sample not in sample_columns]

        if missing:
            add_message(
                "ERROR",
                "CONTRASTS",
                "Contrast " + contrast_name + " uses samples not in count table: "
                + ", ".join(missing)
            )

        overlap = sorted(set(treatment_samples) & set(control_samples))
        if overlap:
            add_message(
                "ERROR",
                "CONTRASTS",
                "Contrast " + contrast_name + " has samples in both groups: "
                + ", ".join(overlap)
            )

        clean_contrasts.append({
            "contrast_name": contrast_name,
            "treatment_samples": ",".join(treatment_samples),
            "control_samples": ",".join(control_samples),
            "treatment_label": row.get("treatment_label", "treatment").strip() or "treatment",
            "control_label": row.get("control_label", "control").strip() or "control",
            "mageck_method": row.get("mageck_method", mageck_method).strip() or mageck_method
        })

if mageck_method != "test":
    add_message("ERROR", "MAGeCK_METHOD", "Only MAGeCK_METHOD=test is supported in this recipe")

if normalization not in {"median", "total", "none", "control"}:
    add_message(
        "WARNING",
        "NORMALIZATION",
        "Unusual normalization method: " + normalization
    )

try:
    fdr_value = float(fdr_threshold)
    if fdr_value <= 0 or fdr_value > 1:
        add_message("ERROR", "FDR_THRESHOLD", "FDR_THRESHOLD must be greater than 0 and <= 1")
except ValueError:
    add_message("ERROR", "FDR_THRESHOLD", "FDR_THRESHOLD must be numeric")

negative_controls = read_plain_list(negative_controls_path, "NEGATIVE_CONTROLS")
if negative_controls:
    missing_controls = sorted(set(negative_controls) - count_guides)
    if missing_controls:
        add_message(
            "WARNING",
            "NEGATIVE_CONTROLS",
            "Negative-control sgRNAs not found in count table: "
            + ", ".join(missing_controls[:20])
        )

positive_controls = read_plain_list(positive_controls_path, "POSITIVE_CONTROLS")
if positive_controls:
    missing_positive = sorted(set(positive_controls) - count_genes)
    if missing_positive:
        add_message(
            "WARNING",
            "POSITIVE_CONTROLS",
            "Positive-control genes not found in count table: "
            + ", ".join(missing_positive[:20])
        )

if not gene_sets_path.exists():
    add_message("WARNING", "GENE_SETS", "Optional file not found: " + str(gene_sets_path))

if not expected_hits_path.exists():
    add_message("WARNING", "EXPECTED_HITS", "Optional file not found: " + str(expected_hits_path))

with (OUTDIR / "sample_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["sample"])
    for sample in sample_columns:
        writer.writerow([sample])

with (OUTDIR / "contrast_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "contrast_name",
        "treatment_samples",
        "control_samples",
        "treatment_label",
        "control_label",
        "mageck_method"
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(clean_contrasts)

with (OUTDIR / "guide_library_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["gene", "guide_count"])
    for gene in sorted(gene_to_guides):
        writer.writerow([gene, len(gene_to_guides[gene])])

error_count = sum(1 for item in messages if item["level"] == "ERROR")
warning_count = sum(1 for item in messages if item["level"] == "WARNING")

summary = {
    "count_table": str(count_table_path),
    "library_table": str(library_table_path),
    "sample_metadata": str(sample_metadata_path),
    "contrasts": str(contrasts_path),
    "sample_count": len(sample_columns),
    "sgrna_count": len(count_guides),
    "gene_count": len(count_genes),
    "library_sgrna_count": len(library_guides),
    "library_gene_count": len(library_genes),
    "contrast_count": len(clean_contrasts),
    "negative_control_sgrna_count": len(negative_controls),
    "positive_control_gene_count": len(positive_controls),
    "mageck_method": mageck_method,
    "normalization": normalization,
    "fdr_threshold": fdr_threshold,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "validation_report": str(OUTDIR / "validation_report.csv"),
        "sample_manifest": str(OUTDIR / "sample_manifest.tsv"),
        "contrast_manifest": str(OUTDIR / "contrast_manifest.tsv"),
        "guide_library_summary": str(OUTDIR / "guide_library_summary.tsv")
    }
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_report()

print("Validation complete.")
print("Errors:", error_count)
print("Warnings:", warning_count)
print("Outputs written to:", OUTDIR)

if error_count > 0:
    raise SystemExit("Validation failed. See validate_crispr_screen_inputs/validation_report.csv")