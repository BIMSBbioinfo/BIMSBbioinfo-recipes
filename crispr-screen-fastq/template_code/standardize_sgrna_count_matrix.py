#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
from pathlib import Path


OUTDIR = Path("standardize_sgrna_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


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


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


count_path = Path("run_mageck_count/sgRNA_counts.tsv")
coldata_path = Path("prepare_sample_design/coldata.tsv")
library_path = Path("prepare_mageck_count_library/mageck_count_library_with_header.tsv")
contrasts_path = Path("validate_crispr_fastq_inputs/contrast_manifest.tsv")

if not count_path.exists():
    raise SystemExit(f"MAGeCK count table not found: {count_path}")

if not coldata_path.exists():
    raise SystemExit(f"Prepared sample design not found: {coldata_path}")

count_fields, count_rows = read_tsv(count_path, required=True)
coldata_fields, coldata_rows = read_tsv(coldata_path, required=True)

if "sample" not in coldata_fields:
    raise SystemExit("prepare_sample_design/coldata.tsv must contain a 'sample' column")

sample_order = [
    clean_text(row.get("sample"))
    for row in coldata_rows
    if clean_text(row.get("sample"))
]

if not sample_order:
    raise SystemExit("Prepared sample design contains no samples.")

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
    raise SystemExit("Count table must contain an sgRNA/guide ID column")

if gene_col is None:
    raise SystemExit("Count table must contain a Gene/target gene column")

missing_samples = [
    sample
    for sample in sample_order
    if sample not in count_fields
]

if missing_samples:
    raise SystemExit(
        "Samples from prepared design missing in count table: "
        + ", ".join(missing_samples)
    )

extra_count_samples = [
    field
    for field in count_fields
    if field not in {guide_col, gene_col} and field not in sample_order
]

library_guides = {}
if library_path.exists():
    library_fields, library_rows = read_tsv(library_path, required=True)

    if "sgRNA" in library_fields:
        for row in library_rows:
            guide = clean_text(row.get("sgRNA"))
            if guide:
                library_guides[guide] = row

standard_rows = []
seen_guides = set()
duplicate_guides = []
dropped_all_zero = 0
missing_from_library = []

for row_number, row in enumerate(count_rows, start=2):
    guide = clean_text(row.get(guide_col))
    gene = clean_text(row.get(gene_col))

    if not guide:
        raise SystemExit(f"Missing sgRNA ID at count table row {row_number}")

    if not gene:
        raise SystemExit(f"Missing Gene for sgRNA {guide}")

    if guide in seen_guides:
        duplicate_guides.append(guide)

    seen_guides.add(guide)

    if library_guides and guide not in library_guides:
        missing_from_library.append(guide)

    out_row = {
        "sgRNA": guide,
        "Gene": gene
    }

    total_count = 0

    for sample in sample_order:
        raw_value = clean_text(row.get(sample))

        try:
            numeric = float(raw_value)
        except Exception:
            raise SystemExit(
                f"Non-numeric count for sgRNA {guide}, sample {sample}: {raw_value}"
            )

        rounded = int(round(numeric))

        if abs(numeric - rounded) > 1e-8:
            raise SystemExit(
                f"Non-integer count for sgRNA {guide}, sample {sample}: {raw_value}"
            )

        if rounded < 0:
            raise SystemExit(
                f"Negative count for sgRNA {guide}, sample {sample}: {rounded}"
            )

        out_row[sample] = rounded
        total_count += rounded

    if total_count == 0:
        dropped_all_zero += 1
        continue

    standard_rows.append(out_row)

if duplicate_guides:
    raise SystemExit(
        "Duplicate sgRNA IDs in count table: "
        + ", ".join(sorted(set(duplicate_guides))[:30])
    )

if not standard_rows:
    raise SystemExit("No non-zero sgRNAs remain after standardization.")

standard_count_path = OUTDIR / "sgRNA_counts.tsv"
write_tsv(
    standard_count_path,
    standard_rows,
    ["sgRNA", "Gene"] + sample_order
)

# Downstream count-table nodes can read this name if they expect the old input path.
legacy_count_path = OUTDIR / "standardized_sgrna_counts.tsv"
shutil.copyfile(standard_count_path, legacy_count_path)

if coldata_path.exists():
    shutil.copyfile(coldata_path, OUTDIR / "sample_metadata.tsv")
    shutil.copyfile(coldata_path, OUTDIR / "coldata.tsv")

if contrasts_path.exists():
    shutil.copyfile(contrasts_path, OUTDIR / "contrasts.tsv")

sample_depth_rows = []
for sample in sample_order:
    total = sum(int(row[sample]) for row in standard_rows)
    nonzero = sum(1 for row in standard_rows if int(row[sample]) > 0)
    sample_depth_rows.append({
        "sample": sample,
        "total_counts": total,
        "nonzero_sgrnas": nonzero,
        "sgrna_count": len(standard_rows),
        "nonzero_sgrna_percent": round(nonzero / len(standard_rows) * 100.0, 4)
    })

write_tsv(
    OUTDIR / "sample_depth_summary.tsv",
    sample_depth_rows,
    [
        "sample",
        "total_counts",
        "nonzero_sgrnas",
        "sgrna_count",
        "nonzero_sgrna_percent"
    ]
)

gene_coverage = {}
for row in standard_rows:
    gene = row["Gene"]
    gene_coverage[gene] = gene_coverage.get(gene, 0) + 1

gene_rows = [
    {
        "Gene": gene,
        "sgRNA_count": count
    }
    for gene, count in sorted(gene_coverage.items())
]

write_tsv(
    OUTDIR / "gene_coverage_summary.tsv",
    gene_rows,
    ["Gene", "sgRNA_count"]
)

summary = {
    "input_count_table": str(count_path),
    "output_count_table": str(standard_count_path),
    "legacy_output_count_table": str(legacy_count_path),
    "sample_count": len(sample_order),
    "samples": sample_order,
    "sgrna_count": len(standard_rows),
    "gene_count": len(gene_coverage),
    "dropped_all_zero_sgrnas": dropped_all_zero,
    "extra_count_samples_not_in_design": extra_count_samples,
    "library_checked": bool(library_guides),
    "sgrnas_missing_from_library_count": len(set(missing_from_library)),
    "outputs": {
        "sgRNA_counts": str(standard_count_path),
        "standardized_sgrna_counts": str(legacy_count_path),
        "sample_metadata": str(OUTDIR / "sample_metadata.tsv"),
        "contrasts": str(OUTDIR / "contrasts.tsv"),
        "sample_depth_summary": str(OUTDIR / "sample_depth_summary.tsv"),
        "gene_coverage_summary": str(OUTDIR / "gene_coverage_summary.tsv")
    }
}

with (OUTDIR / "standardize_sgrna_count_matrix_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with (OUTDIR / "output_paths.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["COUNT_TABLE", str(standard_count_path)])
    writer.writerow(["SAMPLE_METADATA", str(OUTDIR / "sample_metadata.tsv")])
    writer.writerow(["CONTRASTS", str(OUTDIR / "contrasts.tsv")])

print(f"Standardized sgRNA count matrix written to: {standard_count_path}")
print(f"Samples: {len(sample_order)}")
print(f"sgRNAs: {len(standard_rows)}")
print(f"Genes: {len(gene_coverage)}")
print(f"Outputs written to: {OUTDIR}")