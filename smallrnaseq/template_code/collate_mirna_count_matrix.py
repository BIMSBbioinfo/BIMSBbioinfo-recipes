#!/usr/bin/env python3

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("collate_mirna_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

COUNT_MANIFEST = Path("quantify_known_mirnas/count_files_manifest.tsv")
COLDATA_IN = Path("prepare_sample_metadata_and_design/coldata.tsv")
METADATA_IN = Path("prepare_sample_metadata_and_design/sample_metadata.tsv")
CONTRASTS_IN = Path("prepare_sample_metadata_and_design/contrasts.tsv")

RAW_COUNTS = OUTDIR / "raw_mirna_counts.tsv"
RAW_COUNTS_ALIAS = OUTDIR / "raw_counts.tsv"
COLDATA_OUT = OUTDIR / "coldata.tsv"
METADATA_OUT = OUTDIR / "sample_metadata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
SUMMARY_OUT = OUTDIR / "collate_mirna_count_matrix_summary.json"
PATHS_OUT = OUTDIR / "output_paths.tsv"


def read_samples(path):
    if not path.exists():
        raise SystemExit("Metadata not found: " + str(path))

    samples = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Metadata has no header.")

        if "sample" not in reader.fieldnames:
            raise SystemExit("Metadata must contain sample column.")

        for row in reader:
            sample = (row.get("sample") or "").strip()

            if sample:
                samples.append(sample)

    if not samples:
        raise SystemExit("No samples found in metadata.")

    if len(samples) != len(set(samples)):
        raise SystemExit("Duplicate sample IDs in metadata.")

    return samples


def read_manifest(path):
    if not path.exists():
        raise SystemExit("Count manifest not found: " + str(path))

    manifest = {}

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Count manifest has no header.")

        if "sample" not in reader.fieldnames:
            raise SystemExit("Count manifest needs sample column.")

        if "count_file" not in reader.fieldnames:
            raise SystemExit("Count manifest needs count_file column.")

        for row in reader:
            sample = (row.get("sample") or "").strip()
            count_file = (row.get("count_file") or "").strip()

            if sample and count_file:
                manifest[sample] = Path(count_file)

    if not manifest:
        raise SystemExit("Count manifest contains no samples.")

    return manifest


def parse_count(value, sample, feature_id, path):
    raw = str(value or "").strip()

    try:
        numeric = float(raw)
    except ValueError:
        raise SystemExit(
            "Non-numeric count for "
            + feature_id
            + ", sample "
            + sample
            + ": "
            + raw
        )

    count = int(round(numeric))

    if abs(numeric - count) > 1e-8:
        raise SystemExit(
            "Non-integer count for "
            + feature_id
            + ", sample "
            + sample
            + ": "
            + raw
        )

    if count < 0:
        raise SystemExit(
            "Negative count for "
            + feature_id
            + ", sample "
            + sample
            + ": "
            + raw
        )

    return count


def read_count_file(sample, path):
    if not path.exists():
        raise SystemExit(
            "Count file missing for "
            + sample
            + ": "
            + str(path)
        )

    counts = {}

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Count file has no header: " + str(path))

        if "feature_id" not in reader.fieldnames:
            raise SystemExit("Count file needs feature_id: " + str(path))

        if "count" not in reader.fieldnames:
            raise SystemExit("Count file needs count: " + str(path))

        for row in reader:
            feature_id = (row.get("feature_id") or "").strip()

            if not feature_id:
                continue

            if feature_id in counts:
                raise SystemExit(
                    "Duplicate feature_id "
                    + feature_id
                    + " in "
                    + str(path)
                )

            counts[feature_id] = parse_count(
                row.get("count"),
                sample,
                feature_id,
                path,
            )

    if not counts:
        raise SystemExit("No counts found in: " + str(path))

    return counts


sample_order = read_samples(COLDATA_IN)
manifest = read_manifest(COUNT_MANIFEST)

missing = []

for sample in sample_order:
    if sample not in manifest:
        missing.append(sample)

if missing:
    raise SystemExit(
        "Missing count files for samples: "
        + ", ".join(missing)
    )

counts_by_sample = {}
features = set()

for sample in sample_order:
    sample_counts = read_count_file(sample, manifest[sample])
    counts_by_sample[sample] = sample_counts

    for feature_id in sample_counts:
        features.add(feature_id)

if not features:
    raise SystemExit("No miRNA features found.")

feature_order = sorted(features)

with RAW_COUNTS.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["feature_id"] + sample_order)

    for feature_id in feature_order:
        output_row = [feature_id]

        for sample in sample_order:
            value = counts_by_sample[sample].get(feature_id, 0)
            output_row.append(value)

        writer.writerow(output_row)

shutil.copyfile(RAW_COUNTS, RAW_COUNTS_ALIAS)
shutil.copyfile(COLDATA_IN, COLDATA_OUT)

if METADATA_IN.exists():
    shutil.copyfile(METADATA_IN, METADATA_OUT)
else:
    shutil.copyfile(COLDATA_IN, METADATA_OUT)

if not CONTRASTS_IN.exists():
    raise SystemExit("Contrasts file not found: " + str(CONTRASTS_IN))

shutil.copyfile(CONTRASTS_IN, CONTRASTS_OUT)

total_counts = 0
nonzero_features = 0

for feature_id in feature_order:
    feature_total = 0

    for sample in sample_order:
        feature_total += counts_by_sample[sample].get(feature_id, 0)

    total_counts += feature_total

    if feature_total > 0:
        nonzero_features += 1

summary = {
    "sample_count": len(sample_order),
    "feature_count": len(feature_order),
    "nonzero_feature_count": nonzero_features,
    "total_counts": total_counts,
    "sample_order": sample_order,
    "outputs": {
        "raw_mirna_counts": str(RAW_COUNTS),
        "raw_counts": str(RAW_COUNTS_ALIAS),
        "coldata": str(COLDATA_OUT),
        "sample_metadata": str(METADATA_OUT),
        "contrasts": str(CONTRASTS_OUT),
    },
}

with SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with PATHS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["RAW_COUNTS", str(RAW_COUNTS_ALIAS)])
    writer.writerow(["RAW_MIRNA_COUNTS", str(RAW_COUNTS)])
    writer.writerow(["COLDATA", str(COLDATA_OUT)])
    writer.writerow(["SAMPLE_METADATA", str(METADATA_OUT)])
    writer.writerow(["CONTRASTS", str(CONTRASTS_OUT)])

print("Collated miRNA count matrix.")
print(f"Samples: {len(sample_order)}")
print(f"miRNA features: {len(feature_order)}")
print(f"Total counts: {total_counts}")
print(f"Outputs written to: {OUTDIR}")