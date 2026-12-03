#!/usr/bin/env python3
# language: python

import csv
import json
import math
import statistics
from pathlib import Path


OUTDIR = Path("normalize_rip_counts")
OUTDIR.mkdir(parents=True, exist_ok=True)

COUNTS_PATH = Path("standardize_rip_count_matrix/standardized_counts.tsv")
COLDATA_PATH = Path("standardize_rip_count_matrix/coldata.tsv")
FALLBACK_COLDATA_PATH = Path("prepare_sample_metadata/coldata.tsv")

NORMALIZED_COUNTS_OUT = OUTDIR / "normalized_counts.tsv"
LOG2_NORMALIZED_COUNTS_OUT = OUTDIR / "log2_normalized_counts.tsv"
SIZE_FACTORS_OUT = OUTDIR / "size_factors.tsv"
SUMMARY_OUT = OUTDIR / "normalization_summary.json"
ISSUES_OUT = OUTDIR / "normalization_issues.csv"


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def choose_existing(primary, fallback):
    if primary.exists():
        return primary
    if fallback.exists():
        return fallback
    return primary


def write_issues(rows):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["level", "item", "message"])
        writer.writeheader()
        if rows:
            writer.writerows(rows)
        else:
            writer.writerow({
                "level": "PASS",
                "item": "normalize_rip_counts",
                "message": "No issues found"
            })


def fail(message, item="normalize_rip_counts"):
    write_issues([{
        "level": "ERROR",
        "item": item,
        "message": message
    }])
    raise SystemExit(message)


def read_input_json():
    input_json = Path("input.json")
    if not input_json.exists():
        return {}

    with input_json.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv_rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            fail(f"File has no header: {path}", str(path))
        return list(reader), list(reader.fieldnames)


def parse_nonnegative_count(raw_value, sample, gene_id):
    value_text = str(raw_value).strip()

    if value_text == "":
        fail(f"Missing count for sample {sample}, gene {gene_id}", gene_id)

    try:
        value = float(value_text)
    except ValueError:
        fail(f"Non-numeric count for sample {sample}, gene {gene_id}: {value_text}", gene_id)

    if not math.isfinite(value):
        fail(f"Non-finite count for sample {sample}, gene {gene_id}: {value_text}", gene_id)

    if value < 0:
        fail(f"Negative count for sample {sample}, gene {gene_id}: {value_text}", gene_id)

    rounded = int(round(value))
    if abs(value - rounded) > 1e-8:
        fail(f"Non-integer count for sample {sample}, gene {gene_id}: {value_text}", gene_id)

    return rounded


def geometric_mean(values):
    if not values or any(value <= 0 for value in values):
        return None

    return math.exp(sum(math.log(value) for value in values) / len(values))


def geometric_mean_positive(values):
    positive = [value for value in values if value > 0]

    if len(positive) < 2:
        return None

    return math.exp(sum(math.log(value) for value in positive) / len(positive))


def normalize_size_factors(size_factors):
    positive = [value for value in size_factors.values() if value > 0 and math.isfinite(value)]
    if len(positive) != len(size_factors):
        fail("Could not compute positive finite size factors for all samples")

    scale = math.exp(sum(math.log(value) for value in positive) / len(positive))

    if scale <= 0 or not math.isfinite(scale):
        fail("Invalid size-factor scaling value")

    return {
        sample: value / scale
        for sample, value in size_factors.items()
    }


def format_number(value):
    if abs(value - round(value)) < 1e-10:
        return str(int(round(value)))
    return f"{value:.6f}"


def calculate_median_ratio_size_factors(genes, sample_order, use_poscounts):
    ratios_by_sample = {sample: [] for sample in sample_order}
    usable_gene_count = 0

    for gene in genes:
        counts = gene["counts"]

        if use_poscounts:
            gm = geometric_mean_positive(counts)
        else:
            gm = geometric_mean(counts)

        if gm is None or gm <= 0 or not math.isfinite(gm):
            continue

        usable_gene_count += 1

        for sample, count in zip(sample_order, counts):
            if count > 0:
                ratios_by_sample[sample].append(count / gm)

    raw_size_factors = {}

    for sample in sample_order:
        ratios = [
            value for value in ratios_by_sample[sample]
            if value > 0 and math.isfinite(value)
        ]

        if not ratios:
            fail(f"No usable ratios available to estimate size factor for sample {sample}", sample)

        raw_size_factors[sample] = statistics.median(ratios)

    return normalize_size_factors(raw_size_factors), usable_gene_count


def calculate_library_size_factors(genes, sample_order):
    totals = {sample: 0 for sample in sample_order}

    for gene in genes:
        for sample, count in zip(sample_order, gene["counts"]):
            totals[sample] += count

    if any(total <= 0 for total in totals.values()):
        empty = [sample for sample, total in totals.items() if total <= 0]
        fail("Cannot perform library-size normalization; zero-count samples: " + ", ".join(empty))

    return normalize_size_factors(totals), len(genes)


inputs = read_input_json()
normalization = str(get_input_value(inputs, "NORMALIZATION", "median_ratio")).strip().lower()

if normalization in ("median-ratio", "median ratio", "deseq2"):
    normalization = "median_ratio"

if normalization in ("poscounts", "median_ratio_poscounts", "median-ratio-poscounts"):
    normalization = "median_ratio_poscounts"

if normalization not in ("median_ratio", "median_ratio_poscounts", "library_size"):
    fail(
        "Unsupported NORMALIZATION value. Use one of: median_ratio, median_ratio_poscounts, library_size",
        "NORMALIZATION"
    )

coldata_path = choose_existing(COLDATA_PATH, FALLBACK_COLDATA_PATH)

if not COUNTS_PATH.exists():
    fail(f"Standardized count matrix does not exist: {COUNTS_PATH}", str(COUNTS_PATH))

if not coldata_path.exists():
    fail(f"Prepared sample metadata does not exist: {coldata_path}", str(coldata_path))

coldata_rows, coldata_fields = read_tsv_rows(coldata_path)

if "sample" not in coldata_fields:
    fail("Prepared sample metadata must contain a sample column", str(coldata_path))

sample_order = []
sample_metadata = {}

for row in coldata_rows:
    sample = (row.get("sample") or "").strip()
    if not sample:
        continue

    if sample in sample_metadata:
        fail(f"Duplicate sample in prepared metadata: {sample}", sample)

    sample_order.append(sample)
    sample_metadata[sample] = {key: (row.get(key) or "").strip() for key in coldata_fields}

if not sample_order:
    fail("Prepared sample metadata contains no samples", str(coldata_path))

with COUNTS_PATH.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    if reader.fieldnames is None:
        fail("Standardized count matrix has no header", str(COUNTS_PATH))

    fields = list(reader.fieldnames)

    if "gene_id" not in fields:
        fail("Standardized count matrix must contain a gene_id column", str(COUNTS_PATH))

    gene_name_available = "gene_name" in fields

    missing_samples = [sample for sample in sample_order if sample not in fields]
    if missing_samples:
        fail(
            "Samples from prepared metadata missing in standardized count matrix: "
            + ", ".join(missing_samples),
            str(COUNTS_PATH)
        )

    genes = []
    seen_genes = set()

    for row in reader:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        if gene_id in seen_genes:
            fail(f"Duplicate gene_id in standardized count matrix: {gene_id}", gene_id)

        seen_genes.add(gene_id)

        gene_name = (row.get("gene_name") or "").strip() if gene_name_available else ""

        counts = [
            parse_nonnegative_count(row.get(sample, ""), sample, gene_id)
            for sample in sample_order
        ]

        genes.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "counts": counts
        })

if not genes:
    fail("Standardized count matrix contains no genes", str(COUNTS_PATH))

warnings = []

if normalization == "median_ratio":
    size_factors, usable_gene_count = calculate_median_ratio_size_factors(
        genes,
        sample_order,
        use_poscounts=False
    )

    if usable_gene_count < max(5, int(len(genes) * 0.1)):
        warnings.append({
            "level": "WARNING",
            "item": "median_ratio",
            "message": (
                "Few genes had positive counts in every sample. "
                "Recomputed size factors with median_ratio_poscounts."
            )
        })

        normalization_used = "median_ratio_poscounts"
        size_factors, usable_gene_count = calculate_median_ratio_size_factors(
            genes,
            sample_order,
            use_poscounts=True
        )
    else:
        normalization_used = "median_ratio"

elif normalization == "median_ratio_poscounts":
    normalization_used = "median_ratio_poscounts"
    size_factors, usable_gene_count = calculate_median_ratio_size_factors(
        genes,
        sample_order,
        use_poscounts=True
    )

else:
    normalization_used = "library_size"
    size_factors, usable_gene_count = calculate_library_size_factors(genes, sample_order)

raw_totals = {sample: 0 for sample in sample_order}

for gene in genes:
    for sample, count in zip(sample_order, gene["counts"]):
        raw_totals[sample] += count

with NORMALIZED_COUNTS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["gene_id", "gene_name"] + sample_order)

    for gene in genes:
        normalized_values = [
            gene["counts"][i] / size_factors[sample]
            for i, sample in enumerate(sample_order)
        ]

        writer.writerow(
            [gene["gene_id"], gene["gene_name"]]
            + [format_number(value) for value in normalized_values]
        )

with LOG2_NORMALIZED_COUNTS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["gene_id", "gene_name"] + sample_order)

    for gene in genes:
        log_values = [
            math.log2((gene["counts"][i] / size_factors[sample]) + 1.0)
            for i, sample in enumerate(sample_order)
        ]

        writer.writerow(
            [gene["gene_id"], gene["gene_name"]]
            + [format_number(value) for value in log_values]
        )

with SIZE_FACTORS_OUT.open("w", encoding="utf-8", newline="") as fh:
    fields = [
        "sample",
        "condition",
        "assay",
        "raw_total_counts",
        "size_factor",
        "normalized_total_counts"
    ]

    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
    writer.writeheader()

    for sample in sample_order:
        metadata = sample_metadata.get(sample, {})
        raw_total = raw_totals[sample]
        size_factor = size_factors[sample]

        writer.writerow({
            "sample": sample,
            "condition": metadata.get("condition", ""),
            "assay": metadata.get("assay", ""),
            "raw_total_counts": raw_total,
            "size_factor": format_number(size_factor),
            "normalized_total_counts": format_number(raw_total / size_factor)
        })

summary = {
    "input_standardized_counts": str(COUNTS_PATH),
    "input_coldata": str(coldata_path),
    "normalization_requested": normalization,
    "normalization_used": normalization_used,
    "output_normalized_counts": str(NORMALIZED_COUNTS_OUT),
    "output_log2_normalized_counts": str(LOG2_NORMALIZED_COUNTS_OUT),
    "output_size_factors": str(SIZE_FACTORS_OUT),
    "sample_count": len(sample_order),
    "gene_count": len(genes),
    "usable_genes_for_size_factors": usable_gene_count,
    "sample_order": sample_order,
    "raw_total_counts": raw_totals,
    "size_factors": size_factors
}

with SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues(warnings)

print("Normalized RIP-seq counts.")
print(f"Normalization requested: {normalization}")
print(f"Normalization used: {normalization_used}")
print(f"Genes: {len(genes)}")
print(f"Samples: {len(sample_order)}")
print(f"Outputs written to: {OUTDIR}")