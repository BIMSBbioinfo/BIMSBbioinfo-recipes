#!/usr/bin/env python3

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("standardize_mirna_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

COUNTS_IN = Path("collate_mirna_count_matrix/raw_counts.tsv")
COLDATA_IN = Path("collate_mirna_count_matrix/coldata.tsv")
CONTRASTS_IN = Path("collate_mirna_count_matrix/contrasts.tsv")

STD_MIRNA_COUNTS = OUTDIR / "standardized_mirna_counts.tsv"
STD_COUNTS_ALIAS = OUTDIR / "standardized_counts.tsv"
COLDATA_OUT = OUTDIR / "coldata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
SUMMARY_OUT = OUTDIR / "count_matrix_summary.json"
PATHS_OUT = OUTDIR / "output_paths.tsv"


def read_metadata_samples(path):
    if not path.exists():
        raise SystemExit("Prepared coldata not found: " + str(path))

    samples = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("coldata.tsv has no header.")

        if "sample" not in reader.fieldnames:
            raise SystemExit("coldata.tsv must contain a sample column.")

        for row in reader:
            sample = (row.get("sample") or "").strip()

            if sample:
                samples.append(sample)

    if not samples:
        raise SystemExit("coldata.tsv contains no samples.")

    if len(samples) != len(set(samples)):
        raise SystemExit("Duplicate sample IDs in coldata.tsv.")

    return samples


def parse_count(raw, sample, feature_id, row_number):
    value = str(raw or "").strip()

    try:
        numeric = float(value)
    except ValueError:
        raise SystemExit(
            "Non-numeric count for "
            + feature_id
            + ", sample "
            + sample
            + ", row "
            + str(row_number)
            + ": "
            + value
        )

    count = int(round(numeric))

    if abs(numeric - count) > 1e-8:
        raise SystemExit(
            "Non-integer count for "
            + feature_id
            + ", sample "
            + sample
            + ", row "
            + str(row_number)
            + ": "
            + value
        )

    if count < 0:
        raise SystemExit(
            "Negative count for "
            + feature_id
            + ", sample "
            + sample
            + ", row "
            + str(row_number)
        )

    return count


if not COUNTS_IN.exists():
    raise SystemExit("Raw miRNA count matrix not found: " + str(COUNTS_IN))

if not CONTRASTS_IN.exists():
    raise SystemExit("Contrasts file not found: " + str(CONTRASTS_IN))

sample_order = read_metadata_samples(COLDATA_IN)

output_rows = []
seen_features = set()
dropped_all_zero = 0
extra_count_samples = []

with COUNTS_IN.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.reader(fh, delimiter="\t")
    header = next(reader, None)

    if not header or len(header) < 2:
        raise SystemExit(
            "Count matrix must contain feature_id plus sample columns."
        )

    count_samples = [value.strip() for value in header[1:]]

    missing = [
        sample
        for sample in sample_order
        if sample not in count_samples
    ]

    if missing:
        raise SystemExit(
            "Samples from metadata missing in count matrix: "
            + ", ".join(missing)
        )

    extra_count_samples = [
        sample
        for sample in count_samples
        if sample not in sample_order
    ]

    sample_indexes = [
        count_samples.index(sample) + 1
        for sample in sample_order
    ]

    for row_number, row in enumerate(reader, start=2):
        if not row or not any(cell.strip() for cell in row):
            continue

        if len(row) != len(header):
            raise SystemExit(
                "Count matrix row "
                + str(row_number)
                + " has "
                + str(len(row))
                + " columns; expected "
                + str(len(header))
            )

        feature_id = row[0].strip()

        if not feature_id:
            raise SystemExit(
                "Missing miRNA feature ID at row "
                + str(row_number)
            )

        if feature_id in seen_features:
            raise SystemExit(
                "Duplicate miRNA feature ID: "
                + feature_id
            )

        values = []

        for sample, idx in zip(sample_order, sample_indexes):
            values.append(
                parse_count(
                    row[idx],
                    sample,
                    feature_id,
                    row_number,
                )
            )

        seen_features.add(feature_id)

        if sum(values) == 0:
            dropped_all_zero += 1
            continue

        output_rows.append([feature_id] + values)

if not output_rows:
    raise SystemExit(
        "No non-zero miRNA features remain after standardization."
    )

with STD_MIRNA_COUNTS.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["feature_id"] + sample_order)
    writer.writerows(output_rows)

shutil.copyfile(STD_MIRNA_COUNTS, STD_COUNTS_ALIAS)
shutil.copyfile(COLDATA_IN, COLDATA_OUT)
shutil.copyfile(CONTRASTS_IN, CONTRASTS_OUT)

total_counts = 0

for row in output_rows:
    total_counts += sum(row[1:])

summary = {
    "input_counts": str(COUNTS_IN),
    "input_coldata": str(COLDATA_IN),
    "input_contrasts": str(CONTRASTS_IN),
    "sample_count": len(sample_order),
    "feature_count": len(output_rows),
    "dropped_all_zero_features": dropped_all_zero,
    "total_counts": total_counts,
    "sample_order": sample_order,
    "count_samples_not_in_metadata": extra_count_samples,
    "outputs": {
        "standardized_mirna_counts": str(STD_MIRNA_COUNTS),
        "standardized_counts": str(STD_COUNTS_ALIAS),
        "coldata": str(COLDATA_OUT),
        "contrasts": str(CONTRASTS_OUT),
    },
}

with SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with PATHS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["STANDARDIZED_MIRNA_COUNTS", str(STD_MIRNA_COUNTS)])
    writer.writerow(["STANDARDIZED_COUNTS", str(STD_COUNTS_ALIAS)])
    writer.writerow(["COLDATA", str(COLDATA_OUT)])
    writer.writerow(["CONTRASTS", str(CONTRASTS_OUT)])

print("Standardized miRNA count matrix.")
print(f"Samples: {len(sample_order)}")
print(f"miRNA features: {len(output_rows)}")
print(f"Dropped all-zero features: {dropped_all_zero}")
print(f"Outputs written to: {OUTDIR}")