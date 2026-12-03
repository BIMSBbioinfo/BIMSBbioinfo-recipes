#!/usr/bin/env python3

import csv
import json
from collections import Counter
from pathlib import Path


OUTDIR = Path("quantify_known_mirnas")
PER_SAMPLE_DIR = OUTDIR / "per_sample_counts"

OUTDIR.mkdir(parents=True, exist_ok=True)
PER_SAMPLE_DIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "known_mirna_quantification_summary.tsv"
MANIFEST_OUT = OUTDIR / "count_files_manifest.tsv"
MATRIX_OUT = OUTDIR / "known_mirna_counts.tsv"
JSON_OUT = OUTDIR / "quantify_known_mirnas_summary.json"


def load_mirna_features():
    saf_path = Path("prepare_mirna_reference") / "mature_mirna_features.saf"

    if not saf_path.exists():
        raise SystemExit("miRNA SAF not found: " + str(saf_path))

    features = []

    with saf_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("miRNA SAF has no header.")

        if "GeneID" not in reader.fieldnames:
            raise SystemExit("miRNA SAF must contain GeneID column.")

        for row in reader:
            gene_id = (row.get("GeneID") or "").strip()

            if gene_id:
                features.append(gene_id)

    if not features:
        raise SystemExit("miRNA SAF contains no features.")

    duplicates = sorted({
        feature
        for feature in features
        if features.count(feature) > 1
    })

    if duplicates:
        raise SystemExit(
            "Duplicate miRNA IDs in SAF: "
            + ", ".join(duplicates)
        )

    return features


def load_alignment_manifest():
    path = (
        Path("align_reads_to_mirna_reference")
        / "mirna_alignment_manifest.tsv"
    )

    if not path.exists():
        raise SystemExit("Alignment manifest not found: " + str(path))

    rows = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Alignment manifest has no header.")

        required = {"sample", "alignment_file"}
        missing = required - set(reader.fieldnames)

        if missing:
            raise SystemExit(
                "Alignment manifest missing columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:
            sample = (row.get("sample") or "").strip()
            alignment_file = (row.get("alignment_file") or "").strip()

            if not sample or not alignment_file:
                continue

            rows.append({
                "sample": sample,
                "condition": (row.get("condition") or "").strip(),
                "batch": (row.get("batch") or "").strip(),
                "alignment_file": alignment_file,
                "unmapped_fastq": (row.get("unmapped_fastq") or "").strip(),
            })

    if not rows:
        raise SystemExit("Alignment manifest contains no sample rows.")

    return rows


def parse_sam_counts(sam_path, expected_features):
    sam_path = Path(sam_path)

    if not sam_path.exists():
        raise SystemExit("SAM file does not exist: " + str(sam_path))

    expected_set = set(expected_features)
    counts = Counter()
    mapped_records = 0
    unmapped_records = 0
    unknown_references = Counter()

    with sam_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("@"):
                continue

            parts = line.rstrip("\n\r").split("\t")

            if len(parts) < 11:
                continue

            try:
                flag = int(parts[1])
            except ValueError:
                continue

            reference = parts[2]

            if flag & 4:
                unmapped_records += 1
                continue

            if reference == "*":
                unmapped_records += 1
                continue

            mapped_records += 1

            if reference in expected_set:
                counts[reference] += 1
            else:
                unknown_references[reference] += 1

    return {
        "counts": counts,
        "mapped_records": mapped_records,
        "unmapped_records": unmapped_records,
        "unknown_references": unknown_references,
    }


features = load_mirna_features()
alignment_rows = load_alignment_manifest()

summary_rows = []
manifest_rows = []
all_sample_counts = {}

for row in alignment_rows:
    sample = row["sample"]
    sam_path = Path(row["alignment_file"])

    result = parse_sam_counts(sam_path, features)
    counts = result["counts"]

    sample_counts = {
        feature: int(counts.get(feature, 0))
        for feature in features
    }

    all_sample_counts[sample] = sample_counts

    out_counts = PER_SAMPLE_DIR / (sample + ".known_mirna_counts.tsv")

    with out_counts.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["feature_id", "count"])

        for feature in features:
            writer.writerow([feature, sample_counts[feature]])

    assigned_reads = sum(sample_counts.values())

    summary_rows.append({
        "sample": sample,
        "alignment_file": str(sam_path),
        "feature_count": len(features),
        "mapped_records": result["mapped_records"],
        "assigned_reads": assigned_reads,
        "unmapped_records_in_sam": result["unmapped_records"],
        "unknown_reference_count": len(result["unknown_references"]),
        "count_file": str(out_counts),
    })

    manifest_rows.append({
        "sample": sample,
        "condition": row.get("condition", ""),
        "batch": row.get("batch", ""),
        "count_file": str(out_counts),
    })

with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "sample",
        "alignment_file",
        "feature_count",
        "mapped_records",
        "assigned_reads",
        "unmapped_records_in_sam",
        "unknown_reference_count",
        "count_file",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

with MANIFEST_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = ["sample", "condition", "batch", "count_file"]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

sample_order = [row["sample"] for row in alignment_rows]

with MATRIX_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["feature_id"] + sample_order)

    for feature in features:
        writer.writerow(
            [feature]
            + [
                all_sample_counts[sample][feature]
                for sample in sample_order
            ]
        )

total_assigned = sum(row["assigned_reads"] for row in summary_rows)

summary_json = {
    "sample_count": len(sample_order),
    "feature_count": len(features),
    "total_assigned_reads": total_assigned,
    "outputs": {
        "per_sample_counts_dir": str(PER_SAMPLE_DIR),
        "count_files_manifest": str(MANIFEST_OUT),
        "known_mirna_counts": str(MATRIX_OUT),
        "summary": str(SUMMARY_OUT),
    },
}

with JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

print("Quantified known miRNAs.")
print(f"Samples: {len(sample_order)}")
print(f"miRNA features: {len(features)}")
print(f"Assigned reads: {total_assigned}")
print(f"Outputs written to: {OUTDIR}")