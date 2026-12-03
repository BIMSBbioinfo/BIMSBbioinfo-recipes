#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("standardize_rip_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

COUNTS_OUT = OUTDIR / "standardized_counts.tsv"
GENE_METADATA_OUT = OUTDIR / "gene_metadata.tsv"
SUMMARY_OUT = OUTDIR / "count_matrix_summary.json"
ISSUES_OUT = OUTDIR / "standardization_issues.csv"

COLDATA_PATH = Path("prepare_sample_metadata/coldata.tsv")


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def write_issues(rows):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["level", "item", "message"])
        writer.writeheader()
        if rows:
            writer.writerows(rows)
        else:
            writer.writerow({
                "level": "PASS",
                "item": "standardize_rip_count_matrix",
                "message": "No issues found"
            })


def fail(message, item="standardize_rip_count_matrix"):
    write_issues([{
        "level": "ERROR",
        "item": item,
        "message": message
    }])
    raise SystemExit(message)


def read_tsv_rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            fail(f"File has no header: {path}", str(path))
        return list(reader), list(reader.fieldnames)


def read_input_json():
    input_json = Path("input.json")
    if not input_json.exists():
        fail("input.json was not found")

    with input_json.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def parse_count_value(raw_value, sample, gene_id, row_number):
    value_text = str(raw_value).strip()

    if value_text == "":
        fail(
            f"Missing count for sample {sample}, gene {gene_id}, row {row_number}",
            gene_id
        )

    try:
        numeric = float(value_text)
    except ValueError:
        fail(
            f"Non-numeric count for sample {sample}, gene {gene_id}, row {row_number}: {value_text}",
            gene_id
        )

    if not math.isfinite(numeric):
        fail(
            f"Non-finite count for sample {sample}, gene {gene_id}, row {row_number}: {value_text}",
            gene_id
        )

    if numeric < 0:
        fail(
            f"Negative count for sample {sample}, gene {gene_id}, row {row_number}: {value_text}",
            gene_id
        )

    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        fail(
            f"Non-integer count for sample {sample}, gene {gene_id}, row {row_number}: {value_text}",
            gene_id
        )

    return rounded


def read_gene_annotation(annotation_path):
    if not annotation_path.exists():
        return {}, [], False

    rows, fields = read_tsv_rows(annotation_path)

    if "gene_id" not in fields:
        fail("Gene annotation file must contain a gene_id column", str(annotation_path))

    annotation = {}
    duplicate_ids = []

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        clean_row = {key: (row.get(key) or "").strip() for key in fields}

        if gene_id in annotation:
            duplicate_ids.append(gene_id)
            continue

        annotation[gene_id] = clean_row

    if duplicate_ids:
        fail(
            "Duplicate gene_id values in gene annotation: " + ", ".join(sorted(set(duplicate_ids))[:20]),
            str(annotation_path)
        )

    annotation_fields = [field for field in fields if field not in ("gene_id", "gene_name")]

    return annotation, annotation_fields, True


inputs = read_input_json()

counts_path = Path(get_input_value(inputs, "COUNT_MATRIX", "input/rip_counts.tsv"))
annotation_path = Path(get_input_value(inputs, "GENE_ANNOTATION", "input/reference/gene_annotation.tsv"))

if not counts_path.exists():
    fail(f"RIP-seq count matrix does not exist: {counts_path}", str(counts_path))

if not COLDATA_PATH.exists():
    fail(f"Prepared sample metadata does not exist: {COLDATA_PATH}", str(COLDATA_PATH))

coldata_rows, coldata_fields = read_tsv_rows(COLDATA_PATH)

if "sample" not in coldata_fields:
    fail("Prepared sample metadata must contain a sample column", str(COLDATA_PATH))

sample_order = []
seen_samples = set()

for row in coldata_rows:
    sample = (row.get("sample") or "").strip()
    if not sample:
        continue

    if sample in seen_samples:
        fail(f"Duplicate sample in prepared metadata: {sample}", sample)

    sample_order.append(sample)
    seen_samples.add(sample)

if not sample_order:
    fail("Prepared sample metadata contains no samples", str(COLDATA_PATH))

gene_annotation, annotation_fields, annotation_available = read_gene_annotation(annotation_path)

with counts_path.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.reader(fh, delimiter="\t")
    header = next(reader, None)

    if not header:
        fail("RIP-seq count matrix is empty", str(counts_path))

    header = [col.strip() for col in header]

    if len(header) < 2:
        fail("RIP-seq count matrix must contain a gene_id column and sample columns", str(counts_path))

    duplicate_header_cols = sorted({
        col for col in header
        if col and header.count(col) > 1
    })

    if duplicate_header_cols:
        fail(
            "Count matrix has duplicate column names: " + ", ".join(duplicate_header_cols),
            str(counts_path)
        )

    gene_id_col = "gene_id" if "gene_id" in header else header[0]
    gene_name_col = "gene_name" if "gene_name" in header else None

    missing_samples = [sample for sample in sample_order if sample not in header]
    if missing_samples:
        fail(
            "Samples from prepared metadata missing in count matrix: " + ", ".join(missing_samples),
            str(counts_path)
        )

    ignored_columns = [
        col for col in header
        if col not in sample_order and col not in (gene_id_col, gene_name_col)
    ]

    retained_rows = []
    seen_genes = set()
    dropped_all_zero = 0
    input_gene_count = 0

    for row_number, row in enumerate(reader, start=2):
        if not row or all(cell.strip() == "" for cell in row):
            continue

        if len(row) != len(header):
            fail(
                f"Count matrix row {row_number} has {len(row)} columns but header has {len(header)}",
                str(counts_path)
            )

        row_map = dict(zip(header, row))

        gene_id = (row_map.get(gene_id_col) or "").strip()
        if not gene_id:
            fail(f"Missing gene ID at row {row_number}", str(counts_path))

        if gene_id in seen_genes:
            fail(f"Duplicate gene ID in count matrix: {gene_id}", gene_id)

        seen_genes.add(gene_id)
        input_gene_count += 1

        gene_name = ""
        if gene_name_col:
            gene_name = (row_map.get(gene_name_col) or "").strip()

        if not gene_name and gene_id in gene_annotation:
            gene_name = (gene_annotation[gene_id].get("gene_name") or "").strip()

        counts = [
            parse_count_value(row_map[sample], sample, gene_id, row_number)
            for sample in sample_order
        ]

        if sum(counts) == 0:
            dropped_all_zero += 1
            continue

        retained_rows.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "counts": counts
        })

if not retained_rows:
    fail("No non-zero genes remain after standardization", str(counts_path))

with COUNTS_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["gene_id", "gene_name"] + sample_order)

    for row in retained_rows:
        writer.writerow([row["gene_id"], row["gene_name"]] + row["counts"])

metadata_fields = ["gene_id", "gene_name"] + annotation_fields

with GENE_METADATA_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=metadata_fields, delimiter="\t")
    writer.writeheader()

    for row in retained_rows:
        gene_id = row["gene_id"]
        annotation = gene_annotation.get(gene_id, {})

        out_row = {
            "gene_id": gene_id,
            "gene_name": row["gene_name"] or annotation.get("gene_name", "")
        }

        for field in annotation_fields:
            out_row[field] = annotation.get(field, "")

        writer.writerow(out_row)

summary = {
    "input_count_matrix": str(counts_path),
    "input_coldata": str(COLDATA_PATH),
    "input_gene_annotation": str(annotation_path) if annotation_available else None,
    "output_standardized_counts": str(COUNTS_OUT),
    "output_gene_metadata": str(GENE_METADATA_OUT),
    "sample_count": len(sample_order),
    "input_gene_count": input_gene_count,
    "retained_gene_count": len(retained_rows),
    "dropped_all_zero_genes": dropped_all_zero,
    "sample_order": sample_order,
    "ignored_non_sample_columns": ignored_columns,
    "annotation_available": annotation_available
}

with SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues([])

print("Standardized RIP-seq count matrix.")
print(f"Samples: {len(sample_order)}")
print(f"Input genes: {input_gene_count}")
print(f"Retained genes: {len(retained_rows)}")
print(f"Dropped all-zero genes: {dropped_all_zero}")
print(f"Outputs written to: {OUTDIR}")