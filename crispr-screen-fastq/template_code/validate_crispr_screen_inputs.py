#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path


OUTDIR = Path("validate_crispr_screen_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def parse_float(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return float(value)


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
        raise SystemExit(f"Table has no data rows: {path}")

    return fieldnames, rows


def read_lines(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return [
            line.strip()
            for line in fh
            if line.strip() and not line.startswith("#")
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, item, field, message):
    issues.append({
        "severity": severity,
        "item": item,
        "field": field,
        "message": message
    })


inputs = {}
if Path("input.json").exists():
    with Path("input.json").open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

count_path = Path("standardize_sgrna_count_matrix/sgRNA_counts.tsv")
sample_metadata_path = Path("prepare_sample_design/coldata.tsv")
contrast_path = Path("prepare_sample_design/contrast_design.tsv")
library_path = Path("prepare_mageck_count_library/mageck_count_library_with_header.tsv")

if not count_path.exists():
    count_path = Path(clean_text(get_input_value(inputs, "COUNT_TABLE", "input/counts/sgRNA_counts.tsv")))

if not sample_metadata_path.exists():
    sample_metadata_path = Path("standardize_sgrna_count_matrix/sample_metadata.tsv")

if not contrast_path.exists():
    contrast_path = Path("standardize_sgrna_count_matrix/contrasts.tsv")

if not library_path.exists():
    library_path = Path(clean_text(get_input_value(inputs, "LIBRARY_TABLE", "input/library/sgRNA_library.tsv")))

negative_controls_path = Path(
    clean_text(get_input_value(
        inputs,
        "NEGATIVE_CONTROLS",
        "input/library/negative_control_sgrnas.txt"
    ))
)

positive_controls_path = Path(
    clean_text(get_input_value(
        inputs,
        "POSITIVE_CONTROLS",
        "input/library/positive_control_essential_genes.txt"
    ))
)

gene_sets_path = Path(
    clean_text(get_input_value(
        inputs,
        "GENE_SETS",
        "input/reference/gene_sets.gmt"
    ))
)

expected_hits_path = Path(
    clean_text(get_input_value(
        inputs,
        "EXPECTED_HITS",
        "input/reference/expected_hits.tsv"
    ))
)

normalization = clean_text(get_input_value(inputs, "NORMALIZATION", "median")).lower()
mageck_method = clean_text(get_input_value(inputs, "MAGeCK_METHOD", "test")).lower()

try:
    fdr_threshold = parse_float(get_input_value(inputs, "FDR_THRESHOLD", 0.05), 0.05)
except Exception:
    fdr_threshold = None

issues = []

if normalization not in {"median", "total", "control", "none"}:
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "NORMALIZATION",
        "NORMALIZATION must be one of: median, total, control, none"
    )

if mageck_method != "test":
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "MAGeCK_METHOD",
        "This workflow currently expects MAGeCK_METHOD=test"
    )

if fdr_threshold is None or not (0 < fdr_threshold <= 1):
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "FDR_THRESHOLD",
        "FDR_THRESHOLD must be numeric, > 0, and <= 1"
    )

# ------------------------------------------------------------------
# Count table
# ------------------------------------------------------------------
count_fields, count_rows = read_tsv(count_path, required=True)

guide_col = None
for candidate in ["sgRNA", "sgrna", "guide", "guide_id"]:
    if candidate in count_fields:
        guide_col = candidate
        break

gene_col = None
for candidate in ["Gene", "gene", "gene_id", "target_gene"]:
    if candidate in count_fields:
        gene_col = candidate
        break

if guide_col is None:
    add_issue(issues, "ERROR", "COUNT_TABLE", "sgRNA", "Missing sgRNA/guide column")

if gene_col is None:
    add_issue(issues, "ERROR", "COUNT_TABLE", "Gene", "Missing Gene/target gene column")

count_sample_columns = [
    field
    for field in count_fields
    if field not in {guide_col, gene_col}
]

if not count_sample_columns:
    add_issue(issues, "ERROR", "COUNT_TABLE", "samples", "No sample count columns found")

seen_guides = set()
duplicate_guides = set()
count_guides = set()
count_genes = set()
all_zero_guides = 0
total_counts_by_sample = {
    sample: 0
    for sample in count_sample_columns
}
nonzero_guides_by_sample = {
    sample: 0
    for sample in count_sample_columns
}

if guide_col and gene_col:
    for row_number, row in enumerate(count_rows, start=2):
        guide = clean_text(row.get(guide_col))
        gene = clean_text(row.get(gene_col))

        if not guide:
            add_issue(
                issues,
                "ERROR",
                "COUNT_TABLE",
                guide_col,
                f"Missing sgRNA ID at row {row_number}"
            )
            continue

        if guide in seen_guides:
            duplicate_guides.add(guide)

        seen_guides.add(guide)
        count_guides.add(guide)

        if not gene:
            add_issue(
                issues,
                "ERROR",
                "COUNT_TABLE",
                gene_col,
                f"Missing Gene for sgRNA {guide}"
            )
        else:
            count_genes.add(gene)

        row_total = 0

        for sample in count_sample_columns:
            raw_value = clean_text(row.get(sample))

            try:
                numeric = float(raw_value)
            except Exception:
                add_issue(
                    issues,
                    "ERROR",
                    "COUNT_TABLE",
                    sample,
                    f"Non-numeric count for sgRNA {guide}: {raw_value}"
                )
                continue

            rounded = int(round(numeric))

            if abs(numeric - rounded) > 1e-8:
                add_issue(
                    issues,
                    "ERROR",
                    "COUNT_TABLE",
                    sample,
                    f"Non-integer count for sgRNA {guide}: {raw_value}"
                )

            if rounded < 0:
                add_issue(
                    issues,
                    "ERROR",
                    "COUNT_TABLE",
                    sample,
                    f"Negative count for sgRNA {guide}: {rounded}"
                )
                continue

            row_total += rounded
            total_counts_by_sample[sample] += rounded

            if rounded > 0:
                nonzero_guides_by_sample[sample] += 1

        if row_total == 0:
            all_zero_guides += 1

if duplicate_guides:
    add_issue(
        issues,
        "ERROR",
        "COUNT_TABLE",
        guide_col or "sgRNA",
        "Duplicate sgRNA IDs: " + ", ".join(sorted(duplicate_guides)[:30])
    )

if all_zero_guides > 0:
    add_issue(
        issues,
        "WARNING",
        "COUNT_TABLE",
        "counts",
        f"{all_zero_guides} sgRNAs have zero counts across all samples"
    )

# ------------------------------------------------------------------
# Sample metadata
# ------------------------------------------------------------------
metadata_fields, metadata_rows = read_tsv(sample_metadata_path, required=True)

if "sample" not in metadata_fields:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_METADATA",
        "sample",
        "Missing sample column"
    )

metadata_samples = []
metadata_by_sample = {}
duplicate_metadata_samples = set()

if "sample" in metadata_fields:
    for row_number, row in enumerate(metadata_rows, start=2):
        sample = clean_text(row.get("sample"))

        if not sample:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_METADATA",
                "sample",
                f"Missing sample name at row {row_number}"
            )
            continue

        if sample in metadata_by_sample:
            duplicate_metadata_samples.add(sample)

        metadata_by_sample[sample] = {
            field: clean_text(row.get(field))
            for field in metadata_fields
        }
        metadata_by_sample[sample]["sample"] = sample
        metadata_samples.append(sample)

if duplicate_metadata_samples:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_METADATA",
        "sample",
        "Duplicate samples: " + ", ".join(sorted(duplicate_metadata_samples))
    )

missing_metadata = sorted(set(count_sample_columns) - set(metadata_samples))
missing_counts = sorted(set(metadata_samples) - set(count_sample_columns))

if missing_metadata:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_METADATA",
        "sample",
        "Count-table samples missing from metadata: " + ", ".join(missing_metadata)
    )

if missing_counts:
    add_issue(
        issues,
        "ERROR",
        "COUNT_TABLE",
        "samples",
        "Metadata samples missing from count table: " + ", ".join(missing_counts)
    )

# ------------------------------------------------------------------
# Library
# ------------------------------------------------------------------
library_fields, library_rows = read_tsv(library_path, required=True)

library_guide_col = None
for candidate in ["sgRNA", "sgrna", "guide", "guide_id"]:
    if candidate in library_fields:
        library_guide_col = candidate
        break

library_gene_col = None
for candidate in ["Gene", "gene", "gene_id", "target_gene"]:
    if candidate in library_fields:
        library_gene_col = candidate
        break

library_sequence_col = None
for candidate in ["sequence", "seq", "guide_sequence", "sgRNA_sequence"]:
    if candidate in library_fields:
        library_sequence_col = candidate
        break

library_category_col = None
for candidate in ["category", "type", "class"]:
    if candidate in library_fields:
        library_category_col = candidate
        break

if library_guide_col is None:
    add_issue(issues, "ERROR", "LIBRARY_TABLE", "sgRNA", "Missing guide ID column")

if library_gene_col is None:
    add_issue(issues, "ERROR", "LIBRARY_TABLE", "Gene", "Missing target gene column")

library_guides = set()
library_genes = set()
library_categories = {}

if library_guide_col and library_gene_col:
    for row_number, row in enumerate(library_rows, start=2):
        guide = clean_text(row.get(library_guide_col))
        gene = clean_text(row.get(library_gene_col))
        category = clean_text(row.get(library_category_col)) if library_category_col else "unspecified"

        if not guide:
            add_issue(
                issues,
                "ERROR",
                "LIBRARY_TABLE",
                library_guide_col,
                f"Missing guide ID at row {row_number}"
            )
            continue

        if not gene:
            add_issue(
                issues,
                "ERROR",
                "LIBRARY_TABLE",
                library_gene_col,
                f"Missing gene for guide {guide}"
            )

        library_guides.add(guide)
        library_genes.add(gene)
        library_categories[category or "unspecified"] = library_categories.get(category or "unspecified", 0) + 1

missing_from_library = sorted(count_guides - library_guides)
unused_library_guides = sorted(library_guides - count_guides)

if missing_from_library:
    add_issue(
        issues,
        "ERROR",
        "LIBRARY_TABLE",
        "sgRNA",
        "Count-table sgRNAs missing from library: " + ", ".join(missing_from_library[:30])
    )

if unused_library_guides:
    add_issue(
        issues,
        "WARNING",
        "LIBRARY_TABLE",
        "sgRNA",
        f"{len(unused_library_guides)} library guides are not present in the count table"
    )

# ------------------------------------------------------------------
# Contrasts
# ------------------------------------------------------------------
contrast_fields, contrast_rows = read_tsv(contrast_path, required=True)

required_contrast_cols = {
    "contrast_name",
    "treatment_samples",
    "control_samples"
}
missing_contrast_cols = required_contrast_cols - set(contrast_fields)

if missing_contrast_cols:
    add_issue(
        issues,
        "ERROR",
        "CONTRASTS",
        "columns",
        "Missing columns: " + ", ".join(sorted(missing_contrast_cols))
    )

contrast_manifest_rows = []

if not missing_contrast_cols:
    seen_contrasts = set()

    for row_number, row in enumerate(contrast_rows, start=2):
        contrast_name = clean_text(row.get("contrast_name"))

        if not contrast_name:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                "contrast_name",
                f"Missing contrast name at row {row_number}"
            )
            continue

        if contrast_name in seen_contrasts:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                "contrast_name",
                f"Duplicate contrast name: {contrast_name}"
            )

        seen_contrasts.add(contrast_name)

        treatment_samples = parse_sample_list(row.get("treatment_samples"))
        control_samples = parse_sample_list(row.get("control_samples"))

        if not treatment_samples:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "No treatment samples"
            )

        if not control_samples:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "No control samples"
            )

        unknown_treatment = sorted(set(treatment_samples) - set(metadata_samples))
        unknown_control = sorted(set(control_samples) - set(metadata_samples))
        overlap = sorted(set(treatment_samples) & set(control_samples))

        if unknown_treatment:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "Treatment samples missing from metadata: " + ", ".join(unknown_treatment)
            )

        if unknown_control:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "Control samples missing from metadata: " + ", ".join(unknown_control)
            )

        if overlap:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "Samples present in both treatment and control: " + ", ".join(overlap)
            )

        contrast_manifest_rows.append({
            "contrast_name": contrast_name,
            "treatment_samples": ",".join(treatment_samples),
            "control_samples": ",".join(control_samples),
            "treatment_label": clean_text(row.get("treatment_label")) or "treatment",
            "control_label": clean_text(row.get("control_label")) or "control",
            "mageck_method": clean_text(row.get("mageck_method")) or mageck_method
        })

# ------------------------------------------------------------------
# Optional controls/reference files
# ------------------------------------------------------------------
negative_controls = set(read_lines(negative_controls_path))
positive_control_genes = set(read_lines(positive_controls_path))

missing_negative_controls = sorted(negative_controls - library_guides)
if missing_negative_controls:
    add_issue(
        issues,
        "ERROR",
        "NEGATIVE_CONTROLS",
        "sgRNA",
        "Negative-control sgRNAs missing from library: "
        + ", ".join(missing_negative_controls[:30])
    )

missing_positive_controls = sorted(positive_control_genes - library_genes)
if missing_positive_controls:
    add_issue(
        issues,
        "WARNING",
        "POSITIVE_CONTROLS",
        "Gene",
        "Positive-control genes missing from library: "
        + ", ".join(missing_positive_controls[:30])
    )

gene_set_count = 0
if gene_sets_path.exists():
    with gene_sets_path.open("r", encoding="utf-8", errors="replace") as fh:
        gene_set_count = sum(1 for line in fh if line.strip())
else:
    add_issue(
        issues,
        "WARNING",
        "GENE_SETS",
        "path",
        f"Optional gene set file not found: {gene_sets_path}"
    )

expected_hit_count = 0
if expected_hits_path.exists():
    expected_fields, expected_rows = read_tsv(expected_hits_path, required=False)
    expected_hit_count = len(expected_rows)
else:
    add_issue(
        issues,
        "WARNING",
        "EXPECTED_HITS",
        "path",
        f"Optional expected-hit file not found: {expected_hits_path}"
    )

# ------------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------------
validation_report_path = OUTDIR / "validation_report.csv"
with validation_report_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["severity", "item", "field", "message"]
    )
    writer.writeheader()

    if issues:
        writer.writerows(issues)
    else:
        writer.writerow({
            "severity": "INFO",
            "item": "workflow_inputs",
            "field": "all",
            "message": "All validations passed"
        })

sample_manifest_rows = []
for sample in metadata_samples:
    row = {
        "sample": sample
    }

    for field in metadata_fields:
        if field == "sample":
            continue
        row[field] = metadata_by_sample[sample].get(field, "")

    row["total_counts"] = total_counts_by_sample.get(sample, 0)
    row["nonzero_sgrnas"] = nonzero_guides_by_sample.get(sample, 0)

    sample_manifest_rows.append(row)

sample_manifest_fields = ["sample"] + [
    field for field in metadata_fields if field != "sample"
] + [
    "total_counts",
    "nonzero_sgrnas"
]

write_tsv(
    OUTDIR / "sample_manifest.tsv",
    sample_manifest_rows,
    sample_manifest_fields
)

write_tsv(
    OUTDIR / "contrast_manifest.tsv",
    contrast_manifest_rows,
    [
        "contrast_name",
        "treatment_samples",
        "control_samples",
        "treatment_label",
        "control_label",
        "mageck_method"
    ]
)

guide_library_summary_rows = []
for category, count in sorted(library_categories.items()):
    guide_library_summary_rows.append({
        "category": category,
        "sgRNA_count": count
    })

write_tsv(
    OUTDIR / "guide_library_summary.tsv",
    guide_library_summary_rows,
    ["category", "sgRNA_count"]
)

sample_depth_rows = []
for sample in count_sample_columns:
    sample_depth_rows.append({
        "sample": sample,
        "total_counts": total_counts_by_sample.get(sample, 0),
        "nonzero_sgrnas": nonzero_guides_by_sample.get(sample, 0),
        "sgrna_count": len(count_rows),
        "nonzero_sgrna_percent": round(
            nonzero_guides_by_sample.get(sample, 0) / len(count_rows) * 100.0,
            4
        ) if count_rows else 0
    })

write_tsv(
    OUTDIR / "sample_depth_summary.tsv",
    sample_depth_rows,
    ["sample", "total_counts", "nonzero_sgrnas", "sgrna_count", "nonzero_sgrna_percent"]
)

summary = {
    "inputs": {
        "count_table": str(count_path),
        "sample_metadata": str(sample_metadata_path),
        "contrasts": str(contrast_path),
        "library_table": str(library_path),
        "negative_controls": str(negative_controls_path),
        "positive_controls": str(positive_controls_path),
        "gene_sets": str(gene_sets_path),
        "expected_hits": str(expected_hits_path)
    },
    "parameters": {
        "MAGeCK_METHOD": mageck_method,
        "NORMALIZATION": normalization,
        "FDR_THRESHOLD": fdr_threshold
    },
    "sample_count": len(metadata_samples),
    "count_sample_count": len(count_sample_columns),
    "sgrna_count": len(count_guides),
    "gene_count": len(count_genes),
    "library_sgrna_count": len(library_guides),
    "library_gene_count": len(library_genes),
    "contrast_count": len(contrast_manifest_rows),
    "negative_control_sgrna_count": len(negative_controls),
    "positive_control_gene_count": len(positive_control_genes),
    "gene_set_count": gene_set_count,
    "expected_hit_count": expected_hit_count,
    "all_zero_sgrnas": all_zero_guides,
    "error_count": sum(1 for issue in issues if issue["severity"] == "ERROR"),
    "warning_count": sum(1 for issue in issues if issue["severity"] == "WARNING"),
    "outputs": {
        "validation_report": str(validation_report_path),
        "sample_manifest": str(OUTDIR / "sample_manifest.tsv"),
        "contrast_manifest": str(OUTDIR / "contrast_manifest.tsv"),
        "guide_library_summary": str(OUTDIR / "guide_library_summary.tsv"),
        "sample_depth_summary": str(OUTDIR / "sample_depth_summary.tsv")
    }
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Validation report written to: {validation_report_path}")
print(f"Samples: {summary['sample_count']}")
print(f"sgRNAs: {summary['sgrna_count']}")
print(f"Genes: {summary['gene_count']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Warnings: {summary['warning_count']}")
print(f"Errors: {summary['error_count']}")
print(f"Outputs written to: {OUTDIR}")

if summary["error_count"] > 0:
    raise SystemExit(
        f"CRISPR screen input validation failed with {summary['error_count']} error(s). "
        f"See {validation_report_path}"
    )