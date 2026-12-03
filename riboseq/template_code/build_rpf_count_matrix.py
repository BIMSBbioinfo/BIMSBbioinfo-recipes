#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("build_rpf_count_matrix")
ASSIGN_DIR = Path("assign_reads_to_genomic_features")
METADATA_DIR = Path("prepare_sample_metadata")

OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_ASSIGNMENTS = ASSIGN_DIR / "riboseq_gene_assignment_counts.tsv"
RNASEQ_ASSIGNMENTS = ASSIGN_DIR / "rnaseq_gene_assignment_counts.tsv"

RIBO_COLDATA = METADATA_DIR / "riboseq_coldata.tsv"
RNASEQ_COLDATA = METADATA_DIR / "rnaseq_coldata.tsv"
ALL_COLDATA = METADATA_DIR / "coldata.tsv"
CONTRASTS = METADATA_DIR / "contrasts.tsv"
MATCHED_SAMPLES = METADATA_DIR / "matched_riboseq_rnaseq_samples.tsv"

RPF_COUNTS = OUTDIR / "riboseq_rpf_counts.tsv"
RNASEQ_COUNTS = OUTDIR / "rnaseq_gene_counts.tsv"
GENE_METADATA = OUTDIR / "gene_metadata.tsv"
COUNT_SUMMARY = OUTDIR / "count_matrix_summary.tsv"
OUTPUT_PATHS = OUTDIR / "output_paths.tsv"
SUMMARY_JSON = OUTDIR / "rpf_count_matrix_summary.json"
REPORT_HTML = OUTDIR / "rpf_count_matrix_report.html"


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def as_bool(value, default=False):
    text = str(value).strip().lower()
    if text in ("yes", "true", "1", "y"):
        return True
    if text in ("no", "false", "0", "n"):
        return False
    return default


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return rows

        for row in reader:
            if any((value or "").strip() for value in row.values()):
                rows.append({key: (value or "").strip() for key, value in row.items()})

    return rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def html_table(rows, fieldnames):
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fieldnames)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fieldnames
        )
        body.append(f"<tr>{cells}</tr>")

    return "<table><thead><tr>" + header + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"


def parse_feature_selection(value, default_value):
    text = str(value or default_value).strip()

    if text == "":
        text = default_value

    if text.lower() in ("all", "any", "*"):
        return None, "all"

    selected = {
        item.strip().lower()
        for item in re.split(r"[;,]", text)
        if item.strip()
    }

    return selected, ",".join(sorted(selected))


def read_sample_order(path, assay_name, required=True):
    rows = read_tsv(path, required=required)
    sample_order = []

    for row in rows:
        sample = row.get("sample", "").strip()
        if sample:
            sample_order.append(sample)

    if required and not sample_order:
        raise SystemExit(f"No samples found in {assay_name} metadata: {path}")

    duplicates = [
        sample for sample, count in Counter(sample_order).items()
        if count > 1
    ]

    if duplicates:
        raise SystemExit(
            f"Duplicate sample names in {assay_name} metadata: " + ", ".join(sorted(duplicates))
        )

    return sample_order


def aggregate_assignment_counts(path, sample_order, selected_features, assay_name):
    rows = read_tsv(path, required=(assay_name == "riboseq"))

    sample_set = set(sample_order)
    counts_by_gene = defaultdict(lambda: defaultdict(int))
    gene_names = {}
    skipped_feature_counts = Counter()
    used_feature_counts = Counter()
    extra_samples = set()

    for row in rows:
        sample = row.get("sample", "").strip()
        gene_id = row.get("gene_id", "").strip()
        gene_name = row.get("gene_name", "").strip()
        feature_category = row.get("feature_category", "").strip()

        if not sample or not gene_id:
            continue

        if sample not in sample_set:
            extra_samples.add(sample)
            continue

        if selected_features is not None and feature_category.lower() not in selected_features:
            skipped_feature_counts[feature_category] += 1
            continue

        try:
            count = int(round(float(row.get("count", "0"))))
        except ValueError:
            raise SystemExit(
                f"Invalid count in {path}: sample={sample}, gene_id={gene_id}, count={row.get('count', '')}"
            )

        if count < 0:
            raise SystemExit(
                f"Negative count in {path}: sample={sample}, gene_id={gene_id}, count={count}"
            )

        counts_by_gene[gene_id][sample] += count
        used_feature_counts[feature_category] += count

        if gene_name:
            gene_names.setdefault(gene_id, gene_name)

    return {
        "counts_by_gene": counts_by_gene,
        "gene_names": gene_names,
        "used_feature_counts": used_feature_counts,
        "skipped_feature_counts": skipped_feature_counts,
        "extra_samples": sorted(extra_samples)
    }


def matrix_rows_from_counts(counts_by_gene, sample_order, gene_names, drop_all_zero):
    rows = []
    dropped_all_zero = 0

    for gene_id in sorted(counts_by_gene):
        values = [int(counts_by_gene[gene_id].get(sample, 0)) for sample in sample_order]

        if drop_all_zero and sum(values) == 0:
            dropped_all_zero += 1
            continue

        row = {
            "gene_id": gene_id,
            "gene_name": gene_names.get(gene_id, "")
        }

        for sample, value in zip(sample_order, values):
            row[sample] = value

        rows.append(row)

    return rows, dropped_all_zero


def write_count_matrix(path, rows, sample_order):
    fieldnames = ["gene_id", "gene_name"] + sample_order
    write_tsv(path, rows, fieldnames)


def total_counts(rows, sample_order):
    total = 0
    for row in rows:
        for sample in sample_order:
            total += int(row.get(sample, 0))
    return total


def copy_if_exists(src, dst_name):
    if src.exists():
        shutil.copyfile(src, OUTDIR / dst_name)
        return str(OUTDIR / dst_name)
    return ""


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

ribo_feature_value = get_input_value(inputs, "RIBOSEQ_COUNT_FEATURES", "CDS")
rnaseq_feature_value = get_input_value(inputs, "RNASEQ_COUNT_FEATURES", "all")
drop_all_zero = as_bool(get_input_value(inputs, "DROP_ALL_ZERO_GENES", "yes"), True)

ribo_selected_features, ribo_feature_label = parse_feature_selection(ribo_feature_value, "CDS")
rnaseq_selected_features, rnaseq_feature_label = parse_feature_selection(rnaseq_feature_value, "all")

ribo_sample_order = read_sample_order(RIBO_COLDATA, "Ribo-seq", required=True)
rnaseq_sample_order = read_sample_order(RNASEQ_COLDATA, "RNA-seq", required=False)

ribo_aggregation = aggregate_assignment_counts(
    path=RIBO_ASSIGNMENTS,
    sample_order=ribo_sample_order,
    selected_features=ribo_selected_features,
    assay_name="riboseq"
)

ribo_feature_selection_status = "selected_features"

if not ribo_aggregation["counts_by_gene"] and ribo_selected_features is not None:
    ribo_aggregation = aggregate_assignment_counts(
        path=RIBO_ASSIGNMENTS,
        sample_order=ribo_sample_order,
        selected_features=None,
        assay_name="riboseq"
    )
    ribo_feature_label = "all"
    ribo_feature_selection_status = "fallback_all_features_no_selected_counts"

if not ribo_aggregation["counts_by_gene"]:
    raise SystemExit(
        f"No Ribo-seq gene counts were available in {RIBO_ASSIGNMENTS}. Check feature assignment."
    )

rnaseq_aggregation = {
    "counts_by_gene": defaultdict(lambda: defaultdict(int)),
    "gene_names": {},
    "used_feature_counts": Counter(),
    "skipped_feature_counts": Counter(),
    "extra_samples": []
}

rnaseq_feature_selection_status = "not_available"

if rnaseq_sample_order and RNASEQ_ASSIGNMENTS.exists():
    rnaseq_aggregation = aggregate_assignment_counts(
        path=RNASEQ_ASSIGNMENTS,
        sample_order=rnaseq_sample_order,
        selected_features=rnaseq_selected_features,
        assay_name="rnaseq"
    )
    rnaseq_feature_selection_status = "selected_features"

    if not rnaseq_aggregation["counts_by_gene"] and rnaseq_selected_features is not None:
        rnaseq_aggregation = aggregate_assignment_counts(
            path=RNASEQ_ASSIGNMENTS,
            sample_order=rnaseq_sample_order,
            selected_features=None,
            assay_name="rnaseq"
        )
        rnaseq_feature_label = "all"
        rnaseq_feature_selection_status = "fallback_all_features_no_selected_counts"

gene_names = {}
gene_names.update(ribo_aggregation["gene_names"])
gene_names.update(rnaseq_aggregation["gene_names"])

rpf_rows, ribo_dropped_all_zero = matrix_rows_from_counts(
    counts_by_gene=ribo_aggregation["counts_by_gene"],
    sample_order=ribo_sample_order,
    gene_names=gene_names,
    drop_all_zero=drop_all_zero
)

if not rpf_rows:
    raise SystemExit("No non-zero Ribo-seq RPF features remain after matrix construction.")

rnaseq_rows = []
rnaseq_dropped_all_zero = 0

if rnaseq_sample_order and rnaseq_aggregation["counts_by_gene"]:
    rnaseq_rows, rnaseq_dropped_all_zero = matrix_rows_from_counts(
        counts_by_gene=rnaseq_aggregation["counts_by_gene"],
        sample_order=rnaseq_sample_order,
        gene_names=gene_names,
        drop_all_zero=drop_all_zero
    )

write_count_matrix(RPF_COUNTS, rpf_rows, ribo_sample_order)

if rnaseq_sample_order:
    write_count_matrix(RNASEQ_COUNTS, rnaseq_rows, rnaseq_sample_order)
else:
    write_tsv(RNASEQ_COUNTS, [], ["gene_id", "gene_name"])

all_gene_ids = sorted(
    set(row["gene_id"] for row in rpf_rows)
    | set(row["gene_id"] for row in rnaseq_rows)
)

gene_metadata_rows = []

for gene_id in all_gene_ids:
    ribo_total = sum(
        int(row.get(sample, 0))
        for row in rpf_rows
        if row["gene_id"] == gene_id
        for sample in ribo_sample_order
    )

    rnaseq_total = sum(
        int(row.get(sample, 0))
        for row in rnaseq_rows
        if row["gene_id"] == gene_id
        for sample in rnaseq_sample_order
    )

    gene_metadata_rows.append({
        "gene_id": gene_id,
        "gene_name": gene_names.get(gene_id, ""),
        "riboseq_total_count": ribo_total,
        "rnaseq_total_count": rnaseq_total,
        "detected_in_riboseq": "yes" if ribo_total > 0 else "no",
        "detected_in_rnaseq": "yes" if rnaseq_total > 0 else "no"
    })

write_tsv(
    GENE_METADATA,
    gene_metadata_rows,
    [
        "gene_id",
        "gene_name",
        "riboseq_total_count",
        "rnaseq_total_count",
        "detected_in_riboseq",
        "detected_in_rnaseq"
    ]
)

copied_paths = {
    "riboseq_coldata": copy_if_exists(RIBO_COLDATA, "riboseq_coldata.tsv"),
    "rnaseq_coldata": copy_if_exists(RNASEQ_COLDATA, "rnaseq_coldata.tsv"),
    "coldata": copy_if_exists(ALL_COLDATA, "coldata.tsv"),
    "contrasts": copy_if_exists(CONTRASTS, "contrasts.tsv"),
    "matched_samples": copy_if_exists(MATCHED_SAMPLES, "matched_riboseq_rnaseq_samples.tsv")
}

summary_rows = [
    {"metric": "riboseq_samples", "value": len(ribo_sample_order)},
    {"metric": "rnaseq_samples", "value": len(rnaseq_sample_order)},
    {"metric": "riboseq_features", "value": len(rpf_rows)},
    {"metric": "rnaseq_features", "value": len(rnaseq_rows)},
    {"metric": "riboseq_total_counts", "value": total_counts(rpf_rows, ribo_sample_order)},
    {"metric": "rnaseq_total_counts", "value": total_counts(rnaseq_rows, rnaseq_sample_order)},
    {"metric": "riboseq_count_features", "value": ribo_feature_label},
    {"metric": "rnaseq_count_features", "value": rnaseq_feature_label},
    {"metric": "riboseq_feature_selection_status", "value": ribo_feature_selection_status},
    {"metric": "rnaseq_feature_selection_status", "value": rnaseq_feature_selection_status},
    {"metric": "drop_all_zero_genes", "value": drop_all_zero},
    {"metric": "riboseq_dropped_all_zero_genes", "value": ribo_dropped_all_zero},
    {"metric": "rnaseq_dropped_all_zero_genes", "value": rnaseq_dropped_all_zero}
]

write_tsv(COUNT_SUMMARY, summary_rows, ["metric", "value"])

output_path_rows = [
    {"name": "RIBOSEQ_RPF_COUNTS", "path": str(RPF_COUNTS)},
    {"name": "RNASEQ_GENE_COUNTS", "path": str(RNASEQ_COUNTS)},
    {"name": "GENE_METADATA", "path": str(GENE_METADATA)},
    {"name": "RIBOSEQ_COLDATA", "path": copied_paths["riboseq_coldata"]},
    {"name": "RNASEQ_COLDATA", "path": copied_paths["rnaseq_coldata"]},
    {"name": "COLDATA", "path": copied_paths["coldata"]},
    {"name": "CONTRASTS", "path": copied_paths["contrasts"]},
    {"name": "MATCHED_SAMPLES", "path": copied_paths["matched_samples"]},
    {"name": "COUNT_SUMMARY", "path": str(COUNT_SUMMARY)}
]

write_tsv(OUTPUT_PATHS, output_path_rows, ["name", "path"])

summary = {
    "status": "PASS",
    "riboseq_samples": ribo_sample_order,
    "rnaseq_samples": rnaseq_sample_order,
    "rnaseq_branch_available": len(rnaseq_sample_order) > 0 and len(rnaseq_rows) > 0,
    "riboseq_sample_count": len(ribo_sample_order),
    "rnaseq_sample_count": len(rnaseq_sample_order),
    "riboseq_feature_count": len(rpf_rows),
    "rnaseq_feature_count": len(rnaseq_rows),
    "riboseq_total_counts": total_counts(rpf_rows, ribo_sample_order),
    "rnaseq_total_counts": total_counts(rnaseq_rows, rnaseq_sample_order),
    "riboseq_count_features": ribo_feature_label,
    "rnaseq_count_features": rnaseq_feature_label,
    "riboseq_feature_selection_status": ribo_feature_selection_status,
    "rnaseq_feature_selection_status": rnaseq_feature_selection_status,
    "riboseq_used_feature_counts": dict(ribo_aggregation["used_feature_counts"]),
    "rnaseq_used_feature_counts": dict(rnaseq_aggregation["used_feature_counts"]),
    "riboseq_extra_samples_ignored": ribo_aggregation["extra_samples"],
    "rnaseq_extra_samples_ignored": rnaseq_aggregation["extra_samples"],
    "drop_all_zero_genes": drop_all_zero,
    "outputs": {
        "riboseq_rpf_counts": str(RPF_COUNTS),
        "rnaseq_gene_counts": str(RNASEQ_COUNTS),
        "gene_metadata": str(GENE_METADATA),
        "count_matrix_summary": str(COUNT_SUMMARY),
        "output_paths": str(OUTPUT_PATHS),
        "report": str(REPORT_HTML)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_rows = [
    {"metric": "Status", "value": "PASS"},
    {"metric": "Ribo-seq samples", "value": len(ribo_sample_order)},
    {"metric": "RNA-seq samples", "value": len(rnaseq_sample_order)},
    {"metric": "RPF count features", "value": ribo_feature_label},
    {"metric": "Ribo-seq genes", "value": len(rpf_rows)},
    {"metric": "Ribo-seq total counts", "value": summary["riboseq_total_counts"]},
    {"metric": "RNA-seq genes", "value": len(rnaseq_rows)},
    {"metric": "RNA-seq total counts", "value": summary["rnaseq_total_counts"]},
    {"metric": "RNA-seq branch available", "value": summary["rnaseq_branch_available"]}
]

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RPF count matrix report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>RPF count matrix report</h1>
  <p>Feature-assigned reads were converted into gene-by-sample count matrices.</p>

  <h2>Summary</h2>
  {html_table(report_rows, ["metric", "value"])}

  <h2>Output Files</h2>
  {html_table(output_path_rows, ["name", "path"])}
</body>
</html>
"""

REPORT_HTML.write_text(report_html, encoding="utf-8")

print("RPF count matrix construction complete.")
print(f"Ribo-seq samples: {len(ribo_sample_order)}")
print(f"Ribo-seq genes: {len(rpf_rows)}")
print(f"Ribo-seq total counts: {summary['riboseq_total_counts']}")
print(f"RNA-seq branch available: {summary['rnaseq_branch_available']}")
print(f"Outputs written to: {OUTDIR}")