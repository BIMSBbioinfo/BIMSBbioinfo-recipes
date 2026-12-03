#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("normalize_protein_abundances")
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


def percentile(values, p):
    if not values:
        return None

    values = sorted(values)
    k = (len(values) - 1) * p
    lower = math.floor(k)
    upper = math.ceil(k)

    if lower == upper:
        return values[int(k)]

    return values[lower] * (upper - k) + values[upper] * (k - lower)


def median(values):
    return percentile(values, 0.5)


def quantile_normalize(matrix_by_sample, sample_order):
    sorted_values_by_sample = {
        sample: sorted(matrix_by_sample[sample])
        for sample in sample_order
    }

    n = len(next(iter(sorted_values_by_sample.values())))
    rank_means = []

    for rank_index in range(n):
        rank_values = [
            sorted_values_by_sample[sample][rank_index]
            for sample in sample_order
        ]
        rank_means.append(sum(rank_values) / len(rank_values))

    normalized = {sample: [None] * n for sample in sample_order}

    for sample in sample_order:
        indexed_values = list(enumerate(matrix_by_sample[sample]))
        indexed_values.sort(key=lambda item: item[1])

        i = 0
        while i < n:
            j = i
            while j + 1 < n and indexed_values[j + 1][1] == indexed_values[i][1]:
                j += 1

            assigned = sum(rank_means[i:j + 1]) / (j - i + 1)

            for k in range(i, j + 1):
                original_index = indexed_values[k][0]
                normalized[sample][original_index] = assigned

            i = j + 1

    return normalized


inputs = read_input_json()

normalization_method = str(get_input_value(inputs, "NORMALIZATION_METHOD", "quantile")).strip().lower()
imputation_method = str(get_input_value(inputs, "IMPUTATION_METHOD", "left_shift")).strip().lower()

clean_matrix_path = Path("clean_protein_abundance_matrix/clean_protein_abundance.tsv")
coldata_path = Path("prepare_sample_metadata/coldata.tsv")

if not clean_matrix_path.exists():
    raise SystemExit(f"Clean protein abundance matrix does not exist: {clean_matrix_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {coldata_path}")

clean_header, clean_rows = read_tsv(clean_matrix_path)
coldata_header, coldata_rows = read_tsv(coldata_path)

if "sample" not in coldata_header:
    raise SystemExit("prepare_sample_metadata/coldata.tsv must contain a 'sample' column")

sample_order = [row["sample"] for row in coldata_rows if row.get("sample", "").strip()]

if not sample_order:
    raise SystemExit("Prepared sample metadata contains no samples")

missing_samples = [sample for sample in sample_order if sample not in clean_header]
if missing_samples:
    raise SystemExit(
        "Samples from metadata missing in cleaned abundance matrix: "
        + ", ".join(missing_samples)
    )

annotation_columns = [column for column in clean_header if column not in sample_order]

if "protein_id" not in annotation_columns:
    raise SystemExit("Cleaned abundance matrix must contain a protein_id column")

log2_values_by_sample = {sample: [] for sample in sample_order}
missing_flags_by_sample = {sample: [] for sample in sample_order}

for row_number, row in enumerate(clean_rows, start=2):
    for sample in sample_order:
        raw_value = row.get(sample, "").strip()

        if raw_value == "":
            log2_values_by_sample[sample].append(None)
            missing_flags_by_sample[sample].append(True)
            continue

        try:
            numeric = float(raw_value)
        except ValueError:
            raise SystemExit(
                f"Non-numeric abundance in cleaned matrix at row {row_number}, sample {sample}: {raw_value}"
            )

        if numeric < 0:
            raise SystemExit(
                f"Negative abundance in cleaned matrix at row {row_number}, sample {sample}: {raw_value}"
            )

        log2_values_by_sample[sample].append(math.log2(numeric + 1.0))
        missing_flags_by_sample[sample].append(False)

imputed_values_by_sample = {}
imputation_rows = []

for sample in sample_order:
    values = log2_values_by_sample[sample]
    observed = [value for value in values if value is not None]

    if not observed:
        raise SystemExit(f"Sample {sample} has no observed abundance values after cleaning")

    observed_median = median(observed)
    observed_sd = math.sqrt(
        sum((value - observed_median) ** 2 for value in observed) / max(len(observed) - 1, 1)
    )

    low_quantile = percentile(observed, 0.01)
    if low_quantile is None:
        low_quantile = min(observed)

    if imputation_method == "left_shift":
        imputed_value = low_quantile - max(observed_sd * 0.3, 0.1)
    elif imputation_method in {"minimum", "min"}:
        imputed_value = min(observed)
    elif imputation_method in {"zero", "none"}:
        imputed_value = 0.0
    else:
        raise SystemExit(
            "Unsupported IMPUTATION_METHOD. Use one of: left_shift, minimum, zero"
        )

    imputed = [
        imputed_value if value is None else value
        for value in values
    ]

    imputed_values_by_sample[sample] = imputed

    imputation_rows.append({
        "sample": sample,
        "observed_values": len(observed),
        "missing_values_imputed": len(values) - len(observed),
        "imputation_method": imputation_method,
        "imputed_log2_value": f"{imputed_value:.6f}",
    })

if normalization_method == "quantile":
    normalized_values_by_sample = quantile_normalize(imputed_values_by_sample, sample_order)
elif normalization_method == "median":
    sample_medians = {
        sample: median(imputed_values_by_sample[sample])
        for sample in sample_order
    }
    global_median = median(list(sample_medians.values()))
    normalized_values_by_sample = {}

    for sample in sample_order:
        shift = global_median - sample_medians[sample]
        normalized_values_by_sample[sample] = [
            value + shift
            for value in imputed_values_by_sample[sample]
        ]
elif normalization_method in {"none", "log2_only"}:
    normalized_values_by_sample = imputed_values_by_sample
else:
    raise SystemExit(
        "Unsupported NORMALIZATION_METHOD. Use one of: quantile, median, log2_only"
    )

normalized_rows = []
log2_imputed_rows = []

for index, row in enumerate(clean_rows):
    normalized_row = {column: row.get(column, "") for column in annotation_columns}
    imputed_row = {column: row.get(column, "") for column in annotation_columns}

    for sample in sample_order:
        normalized_row[sample] = f"{normalized_values_by_sample[sample][index]:.6f}"
        imputed_row[sample] = f"{imputed_values_by_sample[sample][index]:.6f}"

    normalized_rows.append(normalized_row)
    log2_imputed_rows.append(imputed_row)

output_fields = annotation_columns + sample_order

normalized_path = OUTDIR / "normalized_protein_abundance.tsv"
write_tsv(normalized_path, normalized_rows, output_fields)

log2_imputed_path = OUTDIR / "log2_imputed_protein_abundance.tsv"
write_tsv(log2_imputed_path, log2_imputed_rows, output_fields)

imputation_path = OUTDIR / "imputation_summary.tsv"
write_tsv(
    imputation_path,
    imputation_rows,
    ["sample", "observed_values", "missing_values_imputed", "imputation_method", "imputed_log2_value"],
)

sample_summary_rows = []
for sample in sample_order:
    before = imputed_values_by_sample[sample]
    after = normalized_values_by_sample[sample]

    sample_summary_rows.append({
        "sample": sample,
        "normalization_method": normalization_method,
        "log2_median_before_normalization": f"{median(before):.6f}",
        "log2_median_after_normalization": f"{median(after):.6f}",
        "log2_min_after_normalization": f"{min(after):.6f}",
        "log2_max_after_normalization": f"{max(after):.6f}",
    })

sample_summary_path = OUTDIR / "normalization_by_sample.tsv"
write_tsv(
    sample_summary_path,
    sample_summary_rows,
    [
        "sample",
        "normalization_method",
        "log2_median_before_normalization",
        "log2_median_after_normalization",
        "log2_min_after_normalization",
        "log2_max_after_normalization",
    ],
)

summary = {
    "input_clean_matrix": str(clean_matrix_path),
    "input_coldata": str(coldata_path),
    "protein_count": len(clean_rows),
    "sample_count": len(sample_order),
    "normalization_method": normalization_method,
    "imputation_method": imputation_method,
    "outputs": {
        "normalized_protein_abundance": str(normalized_path),
        "log2_imputed_protein_abundance": str(log2_imputed_path),
        "imputation_summary": str(imputation_path),
        "normalization_by_sample": str(sample_summary_path),
        "normalization_summary": str(OUTDIR / "normalization_summary.json"),
    },
}

with (OUTDIR / "normalization_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Normalized protein abundances.")
print(f"Proteins: {summary['protein_count']}")
print(f"Samples: {summary['sample_count']}")
print(f"Normalization method: {normalization_method}")
print(f"Imputation method: {imputation_method}")
print(f"Outputs written to: {OUTDIR}")