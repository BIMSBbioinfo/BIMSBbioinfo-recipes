#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("collate_rip_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

COUNT_MANIFEST = Path("count_aligned_reads/count_files_manifest.tsv")
FEATURES_PATH = Path("count_aligned_reads/counted_features.tsv")
METADATA_PATH = Path("prepare_sample_metadata/sample_metadata.tsv")
COLDATA_PATH = Path("prepare_sample_metadata/coldata.tsv")
CONTRASTS_PATH = Path("prepare_sample_metadata/contrasts.tsv")


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def read_csv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")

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


def parse_count_value(value, sample, feature_id, count_file):
    try:
        numeric = float(value)
    except ValueError:
        raise SystemExit(
            f"Invalid count for feature {feature_id}, sample {sample}, "
            f"file {count_file}: {value}"
        )

    if numeric < 0:
        raise SystemExit(
            f"Negative count for feature {feature_id}, sample {sample}, "
            f"file {count_file}: {value}"
        )

    rounded = int(round(numeric))

    if abs(numeric - rounded) > 1e-8:
        raise SystemExit(
            f"Non-integer count for feature {feature_id}, sample {sample}, "
            f"file {count_file}: {value}"
        )

    return rounded


if not COUNT_MANIFEST.exists():
    raise SystemExit(f"Count files manifest not found: {COUNT_MANIFEST}")

if not METADATA_PATH.exists():
    raise SystemExit(f"Prepared sample metadata not found: {METADATA_PATH}")

if not COLDATA_PATH.exists():
    raise SystemExit(f"Prepared coldata not found: {COLDATA_PATH}")

if not CONTRASTS_PATH.exists():
    raise SystemExit(f"Prepared contrasts file not found: {CONTRASTS_PATH}")

metadata_fields, metadata_rows = read_tsv(METADATA_PATH)

if "sample" not in metadata_fields:
    raise SystemExit("Prepared sample metadata must contain a 'sample' column.")

sample_order = []
seen_samples = set()

for row in metadata_rows:
    sample = row.get("sample", "").strip()
    if not sample:
        continue

    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample in prepared metadata: {sample}")

    sample_order.append(sample)
    seen_samples.add(sample)

if not sample_order:
    raise SystemExit("Prepared sample metadata contains no samples.")

manifest_fields, manifest_rows = read_tsv(COUNT_MANIFEST)

required_manifest_cols = {"sample", "count_file"}
missing_manifest_cols = required_manifest_cols - set(manifest_fields)

if missing_manifest_cols:
    raise SystemExit(
        "Count files manifest missing columns: "
        + ", ".join(sorted(missing_manifest_cols))
    )

count_files_by_sample = {}

for row in manifest_rows:
    sample = row.get("sample", "").strip()
    count_file = Path(row.get("count_file", "").strip())

    if not sample:
        raise SystemExit("Count files manifest contains an empty sample name.")

    if sample in count_files_by_sample:
        raise SystemExit(f"Duplicate sample in count files manifest: {sample}")

    if not count_file.exists():
        alt = COUNT_MANIFEST.parent / count_file
        if alt.exists():
            count_file = alt
        else:
            raise SystemExit(f"Count file for sample {sample} does not exist: {count_file}")

    count_files_by_sample[sample] = count_file

missing_counts = [sample for sample in sample_order if sample not in count_files_by_sample]
if missing_counts:
    raise SystemExit(
        "Missing count files for sample(s) in prepared metadata: "
        + ", ".join(missing_counts)
    )

extra_counts = sorted(set(count_files_by_sample) - set(sample_order))

gene_name_by_feature = {}

if FEATURES_PATH.exists():
    feature_fields, feature_rows = read_tsv(FEATURES_PATH)

    feature_col = "feature_id" if "feature_id" in feature_fields else (
        "gene_id" if "gene_id" in feature_fields else None
    )

    if feature_col:
        for row in feature_rows:
            feature_id = row.get(feature_col, "").strip()
            gene_name = row.get("gene_name", "").strip()
            if feature_id and gene_name:
                gene_name_by_feature[feature_id] = gene_name

counts_by_feature = {}
features_seen_by_sample = {}

for sample in sample_order:
    count_file = count_files_by_sample[sample]
    count_fields, count_rows = read_csv(count_file)

    required_count_cols = {"feature_id", "count"}
    missing_count_cols = required_count_cols - set(count_fields)

    if missing_count_cols:
        raise SystemExit(
            f"Count file {count_file} missing columns: "
            + ", ".join(sorted(missing_count_cols))
        )

    seen_features = set()

    for row in count_rows:
        feature_id = row.get("feature_id", "").strip()
        if not feature_id:
            continue

        if feature_id in seen_features:
            raise SystemExit(f"Duplicate feature_id {feature_id} in count file {count_file}")

        seen_features.add(feature_id)

        count = parse_count_value(
            row.get("count", "").strip(),
            sample,
            feature_id,
            count_file,
        )

        gene_name = row.get("gene_name", "").strip()
        if gene_name and feature_id not in gene_name_by_feature:
            gene_name_by_feature[feature_id] = gene_name

        if feature_id not in counts_by_feature:
            counts_by_feature[feature_id] = {}

        counts_by_feature[feature_id][sample] = count

    features_seen_by_sample[sample] = seen_features

if not counts_by_feature:
    raise SystemExit("No counts were found in per-sample count files.")

all_features = sorted(counts_by_feature)

missing_feature_entries = []

for feature_id in all_features:
    sample_counts = counts_by_feature[feature_id]
    missing_samples = [sample for sample in sample_order if sample not in sample_counts]

    if missing_samples:
        missing_feature_entries.append({
            "feature_id": feature_id,
            "missing_samples": ",".join(missing_samples),
        })

if missing_feature_entries:
    missing_path = OUTDIR / "missing_feature_counts.tsv"
    write_tsv(
        missing_path,
        missing_feature_entries,
        ["feature_id", "missing_samples"],
    )
    raise SystemExit(
        "Some features are missing from one or more sample count files. "
        f"See {missing_path}"
    )

raw_counts_path = OUTDIR / "rip_counts.tsv"

count_matrix_rows = []
for feature_id in all_features:
    row = {
        "feature_id": feature_id,
        "gene_id": feature_id,
        "gene_name": gene_name_by_feature.get(feature_id, ""),
    }

    for sample in sample_order:
        row[sample] = counts_by_feature[feature_id][sample]

    count_matrix_rows.append(row)

count_matrix_fields = ["feature_id", "gene_id", "gene_name"] + sample_order
write_tsv(raw_counts_path, count_matrix_rows, count_matrix_fields)

deseq_counts_path = OUTDIR / "raw_counts.tsv"
deseq_rows = []

for feature_id in all_features:
    row = {"feature_id": feature_id}
    for sample in sample_order:
        row[sample] = counts_by_feature[feature_id][sample]
    deseq_rows.append(row)

write_tsv(deseq_counts_path, deseq_rows, ["feature_id"] + sample_order)

copied_metadata = OUTDIR / "sample_metadata.tsv"
copied_coldata = OUTDIR / "coldata.tsv"
copied_contrasts = OUTDIR / "contrasts.tsv"

shutil.copyfile(METADATA_PATH, copied_metadata)
shutil.copyfile(COLDATA_PATH, copied_coldata)
shutil.copyfile(CONTRASTS_PATH, copied_contrasts)

sample_total_rows = []
for sample in sample_order:
    total_counts = sum(counts_by_feature[feature_id][sample] for feature_id in all_features)
    detected_features = sum(1 for feature_id in all_features if counts_by_feature[feature_id][sample] > 0)

    sample_total_rows.append({
        "sample": sample,
        "total_counts": total_counts,
        "detected_features": detected_features,
    })

sample_totals_path = OUTDIR / "sample_count_totals.tsv"
write_tsv(
    sample_totals_path,
    sample_total_rows,
    ["sample", "total_counts", "detected_features"],
)

summary = {
    "status": "PASS",
    "sample_count": len(sample_order),
    "feature_count": len(all_features),
    "extra_count_samples_not_in_metadata": extra_counts,
    "raw_counts": str(raw_counts_path),
    "deseq_ready_counts": str(deseq_counts_path),
    "sample_metadata": str(copied_metadata),
    "coldata": str(copied_coldata),
    "contrasts": str(copied_contrasts),
    "sample_order": sample_order,
    "outputs": {
        "rip_counts": str(raw_counts_path),
        "raw_counts": str(deseq_counts_path),
        "sample_metadata": str(copied_metadata),
        "coldata": str(copied_coldata),
        "contrasts": str(copied_contrasts),
        "sample_count_totals": str(sample_totals_path),
        "output_paths": str(OUTDIR / "output_paths.tsv"),
        "summary": str(OUTDIR / "collate_rip_count_matrix_summary.json"),
    },
}

with (OUTDIR / "collate_rip_count_matrix_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with (OUTDIR / "output_paths.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["RIP_COUNTS", str(raw_counts_path)])
    writer.writerow(["RAW_COUNTS", str(deseq_counts_path)])
    writer.writerow(["SAMPLE_METADATA", str(copied_metadata)])
    writer.writerow(["COLDATA", str(copied_coldata)])
    writer.writerow(["CONTRASTS", str(copied_contrasts)])

print("Collated RIP-seq count matrix.")
print(f"Samples: {len(sample_order)}")
print(f"Features: {len(all_features)}")
print(f"Outputs written to: {OUTDIR}")