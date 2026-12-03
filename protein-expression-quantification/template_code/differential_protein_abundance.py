#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path
from statistics import mean


OUTDIR = Path("differential_protein_abundance")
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


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Input table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sanitize_name(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    name = "".join(cleaned).strip("_")
    return name or "contrast"


def variance(values):
    if len(values) < 2:
        return 0.0
    mu = mean(values)
    return sum((value - mu) ** 2 for value in values) / (len(values) - 1)


def normal_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def welch_ttest_pvalue(group_a, group_b):
    group_a = [float(value) for value in group_a]
    group_b = [float(value) for value in group_b]

    if len(group_a) < 2 or len(group_b) < 2:
        return 1.0

    mean_a = mean(group_a)
    mean_b = mean(group_b)
    var_a = variance(group_a)
    var_b = variance(group_b)

    standard_error = math.sqrt((var_a / len(group_a)) + (var_b / len(group_b)))

    if standard_error == 0:
        return 1.0

    t_stat = (mean_a - mean_b) / standard_error

    # Normal approximation is adequate for this lightweight ROLV node.
    p_value = 2.0 * (1.0 - normal_cdf(abs(t_stat)))
    return max(min(p_value, 1.0), 0.0)


def benjamini_hochberg(pvalues):
    indexed = [
        (index, pvalue)
        for index, pvalue in enumerate(pvalues)
        if pvalue is not None and math.isfinite(pvalue)
    ]

    adjusted = [None] * len(pvalues)

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    previous = 1.0

    for rank_index in range(m - 1, -1, -1):
        original_index, pvalue = indexed[rank_index]
        rank = rank_index + 1
        value = min(previous, pvalue * m / rank)
        adjusted[original_index] = min(value, 1.0)
        previous = value

    return adjusted


inputs = read_input_json()

fdr_threshold = float(get_input_value(inputs, "FDR_THRESHOLD", 0.05))
log2fc_threshold = float(get_input_value(inputs, "LOG2FC_THRESHOLD", 1.0))

normalized_path = Path("normalize_protein_abundances/normalized_protein_abundance.tsv")
coldata_path = Path("prepare_sample_metadata/coldata.tsv")
contrasts_path = Path("prepare_sample_metadata/contrasts.tsv")

if not normalized_path.exists():
    raise SystemExit(f"Normalized abundance table does not exist: {normalized_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {coldata_path}")

if not contrasts_path.exists():
    raise SystemExit(f"Prepared contrasts table does not exist: {contrasts_path}")

normalized_header, normalized_rows = read_tsv(normalized_path)
coldata_header, coldata_rows = read_tsv(coldata_path)
contrast_header, contrast_rows = read_tsv(contrasts_path)

if "sample" not in coldata_header:
    raise SystemExit("prepare_sample_metadata/coldata.tsv must contain a 'sample' column")

required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_cols = required_contrast_cols - set(contrast_header)
if missing_contrast_cols:
    raise SystemExit(
        "Contrast table missing columns: "
        + ", ".join(sorted(missing_contrast_cols))
    )

sample_order = [row["sample"] for row in coldata_rows if row.get("sample", "").strip()]

missing_samples = [sample for sample in sample_order if sample not in normalized_header]
if missing_samples:
    raise SystemExit(
        "Samples from metadata missing from normalized abundance table: "
        + ", ".join(missing_samples)
    )

metadata_by_sample = {row["sample"]: row for row in coldata_rows}

annotation_columns = [column for column in normalized_header if column not in sample_order]

if "protein_id" not in annotation_columns:
    raise SystemExit("Normalized abundance table must contain protein_id column")

contrast_summary_rows = []

for contrast in contrast_rows:
    contrast_name = contrast.get("contrast_name", "").strip()
    variable = contrast.get("variable", "").strip()
    numerator = contrast.get("numerator", "").strip()
    denominator = contrast.get("denominator", "").strip()

    if not contrast_name:
        raise SystemExit("Contrast table contains a row with empty contrast_name")

    if variable not in coldata_header:
        raise SystemExit(f"Contrast variable not found in metadata: {variable}")

    numerator_samples = [
        sample for sample in sample_order
        if metadata_by_sample[sample].get(variable, "") == numerator
    ]

    denominator_samples = [
        sample for sample in sample_order
        if metadata_by_sample[sample].get(variable, "") == denominator
    ]

    if len(numerator_samples) < 2:
        raise SystemExit(f"Contrast {contrast_name} has fewer than 2 numerator samples")

    if len(denominator_samples) < 2:
        raise SystemExit(f"Contrast {contrast_name} has fewer than 2 denominator samples")

    results = []

    for row in normalized_rows:
        numerator_values = [float(row[sample]) for sample in numerator_samples]
        denominator_values = [float(row[sample]) for sample in denominator_samples]

        numerator_mean = mean(numerator_values)
        denominator_mean = mean(denominator_values)
        log2_fold_change = numerator_mean - denominator_mean
        p_value = welch_ttest_pvalue(numerator_values, denominator_values)

        result_row = {
            "protein_id": row.get("protein_id", ""),
            "protein_group": row.get("protein_group", ""),
            "gene_name": row.get("gene_name", ""),
            "protein_name": row.get("protein_name", ""),
            "numerator_mean_log2": f"{numerator_mean:.6f}",
            "denominator_mean_log2": f"{denominator_mean:.6f}",
            "log2_fold_change": f"{log2_fold_change:.6f}",
            "p_value": f"{p_value:.8g}",
        }

        results.append(result_row)

    adjusted_values = benjamini_hochberg([float(row["p_value"]) for row in results])

    for row, padj in zip(results, adjusted_values):
        log2fc = float(row["log2_fold_change"])
        row["adjusted_p_value"] = f"{padj:.8g}" if padj is not None else ""

        significant = (
            padj is not None
            and padj <= fdr_threshold
            and abs(log2fc) >= log2fc_threshold
        )

        row["significant"] = "yes" if significant else "no"

        if significant and log2fc > 0:
            row["direction"] = "up"
        elif significant and log2fc < 0:
            row["direction"] = "down"
        else:
            row["direction"] = "not_significant"

    results.sort(
        key=lambda row: (
            float(row["adjusted_p_value"]) if row["adjusted_p_value"] else 1.0,
            float(row["p_value"]),
            -abs(float(row["log2_fold_change"])),
        )
    )

    contrast_dir = OUTDIR / sanitize_name(contrast_name)
    contrast_dir.mkdir(parents=True, exist_ok=True)

    results_path = contrast_dir / "differential_protein_abundance.tsv"
    result_fields = [
        "protein_id",
        "protein_group",
        "gene_name",
        "protein_name",
        "numerator_mean_log2",
        "denominator_mean_log2",
        "log2_fold_change",
        "p_value",
        "adjusted_p_value",
        "significant",
        "direction",
    ]

    write_tsv(results_path, results, result_fields)

    significant_rows = [row for row in results if row["significant"] == "yes"]
    significant_path = contrast_dir / "significant_proteins.tsv"
    write_tsv(significant_path, significant_rows, result_fields)

    up_count = sum(1 for row in significant_rows if row["direction"] == "up")
    down_count = sum(1 for row in significant_rows if row["direction"] == "down")

    contrast_summary_rows.append({
        "contrast_name": contrast_name,
        "variable": variable,
        "numerator": numerator,
        "denominator": denominator,
        "numerator_samples": ",".join(numerator_samples),
        "denominator_samples": ",".join(denominator_samples),
        "tested_proteins": len(results),
        "significant_proteins": len(significant_rows),
        "upregulated_proteins": up_count,
        "downregulated_proteins": down_count,
        "results": str(results_path),
        "significant_results": str(significant_path),
    })

write_tsv(
    OUTDIR / "contrast_summary.tsv",
    contrast_summary_rows,
    [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "numerator_samples",
        "denominator_samples",
        "tested_proteins",
        "significant_proteins",
        "upregulated_proteins",
        "downregulated_proteins",
        "results",
        "significant_results",
    ],
)

summary = {
    "normalized_abundance": str(normalized_path),
    "coldata": str(coldata_path),
    "contrasts": str(contrasts_path),
    "contrast_count": len(contrast_summary_rows),
    "fdr_threshold": fdr_threshold,
    "log2fc_threshold": log2fc_threshold,
    "total_significant_proteins": sum(int(row["significant_proteins"]) for row in contrast_summary_rows),
    "outputs": {
        "contrast_summary": str(OUTDIR / "contrast_summary.tsv"),
        "differential_protein_abundance_summary": str(OUTDIR / "differential_protein_abundance_summary.json"),
    },
}

with (OUTDIR / "differential_protein_abundance_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Differential protein abundance analysis complete.")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Total significant proteins: {summary['total_significant_proteins']}")
print(f"Outputs written to: {OUTDIR}")