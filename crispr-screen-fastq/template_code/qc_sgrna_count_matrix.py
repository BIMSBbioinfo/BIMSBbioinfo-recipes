#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("qc_sgrna_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def get_input_value(inputs, key, default):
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
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_table(path):
    if not path.exists():
        raise SystemExit(f"Table does not exist: {path}")

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: clean_text(value) for key, value in row.items()}
            for row in reader
            if any(clean_text(value) for value in row.values())
        ]

    return list(reader.fieldnames), rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def load_optional_list(path):
    if not path or not path.exists():
        return set()

    values = set()
    with path.open("r", encoding="utf-8-sig") as fh:
        for line in fh:
            value = line.strip()
            if value and not value.startswith("#"):
                values.add(value)
    return values


def first_existing_field(fields, candidates):
    lower_map = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate in fields:
            return candidate
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def to_int_count(value, row_label, sample):
    try:
        numeric = float(value)
    except ValueError:
        raise SystemExit(f"Non-numeric count for {row_label}, sample {sample}: {value}")

    if numeric < 0:
        raise SystemExit(f"Negative count for {row_label}, sample {sample}: {value}")

    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise SystemExit(f"Non-integer count for {row_label}, sample {sample}: {value}")

    return rounded


def mean(values):
    return sum(values) / len(values) if values else 0.0


def median(values):
    if not values:
        return 0.0
    ordered = sorted(values)
    n = len(ordered)
    middle = n // 2
    if n % 2:
        return float(ordered[middle])
    return (ordered[middle - 1] + ordered[middle]) / 2.0


def quantile(values, q):
    if not values:
        return 0.0
    ordered = sorted(values)
    if len(ordered) == 1:
        return float(ordered[0])
    pos = (len(ordered) - 1) * q
    low = int(math.floor(pos))
    high = int(math.ceil(pos))
    if low == high:
        return float(ordered[low])
    frac = pos - low
    return ordered[low] * (1.0 - frac) + ordered[high] * frac


def pearson(x, y):
    if len(x) != len(y) or len(x) < 2:
        return ""
    mx = mean(x)
    my = mean(y)
    dx = [v - mx for v in x]
    dy = [v - my for v in y]
    denom_x = math.sqrt(sum(v * v for v in dx))
    denom_y = math.sqrt(sum(v * v for v in dy))
    if denom_x == 0 or denom_y == 0:
        return ""
    return sum(a * b for a, b in zip(dx, dy)) / (denom_x * denom_y)


def ranks(values):
    ordered = sorted((value, index) for index, value in enumerate(values))
    result = [0.0] * len(values)
    i = 0

    while i < len(ordered):
        j = i
        while j + 1 < len(ordered) and ordered[j + 1][0] == ordered[i][0]:
            j += 1

        rank = (i + j + 2) / 2.0
        for k in range(i, j + 1):
            result[ordered[k][1]] = rank

        i = j + 1

    return result


def spearman(x, y):
    if len(x) != len(y) or len(x) < 2:
        return ""
    return pearson(ranks(x), ranks(y))


def gini(values):
    if not values:
        return 0.0

    clean = sorted(v for v in values if v >= 0)
    total = sum(clean)

    if total == 0:
        return 0.0

    n = len(clean)
    weighted_sum = sum((i + 1) * value for i, value in enumerate(clean))
    return (2.0 * weighted_sum) / (n * total) - (n + 1.0) / n


inputs = read_input_json()

count_table_path = Path("standardize_sgrna_count_matrix/sgRNA_counts.tsv")
library_table_path = Path("prepare_mageck_count_library/mageck_count_library_with_header.tsv")
sample_metadata_path = Path("prepare_sample_design/coldata.tsv")
negative_controls_path = Path("prepare_mageck_count_library/negative_control_sgrnas.txt")
positive_controls_path = Path("prepare_mageck_count_library/positive_control_essential_genes.txt")

if not count_table_path.exists():
    count_table_path = Path(get_input_value(inputs, "COUNT_TABLE", "input/counts/sgRNA_counts.tsv"))

if not library_table_path.exists():
    library_table_path = Path(get_input_value(inputs, "LIBRARY_TABLE", "input/library/sgRNA_library.tsv"))

if not sample_metadata_path.exists():
    sample_metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))

if not negative_controls_path.exists():
    negative_controls_path = Path(get_input_value(inputs, "NEGATIVE_CONTROLS", "input/library/negative_control_sgrnas.txt"))

if not positive_controls_path.exists():
    positive_controls_path = Path(get_input_value(inputs, "POSITIVE_CONTROLS", "input/library/positive_control_essential_genes.txt"))

fdr_threshold = str(get_input_value(inputs, "FDR_THRESHOLD", "0.05"))

count_fields, count_rows = read_table(count_table_path)
library_fields, library_rows = read_table(library_table_path)

if not count_rows:
    raise SystemExit("Count table contains no sgRNA rows.")

guide_col = first_existing_field(count_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
gene_col = first_existing_field(count_fields, ["Gene", "gene", "gene_id", "target_gene"])

if guide_col is None:
    raise SystemExit("Count table must contain an sgRNA column.")

if gene_col is None:
    raise SystemExit("Count table must contain a Gene column.")

metadata_samples = []
sample_metadata = {}

if sample_metadata_path.exists():
    metadata_fields, metadata_rows = read_table(sample_metadata_path)
    sample_col = first_existing_field(metadata_fields, ["sample", "name"])

    if sample_col is None:
        raise SystemExit("Sample metadata must contain a sample column.")

    for row in metadata_rows:
        sample = clean_text(row.get(sample_col))
        if sample:
            metadata_samples.append(sample)
            sample_metadata[sample] = row

if metadata_samples:
    sample_columns = [sample for sample in metadata_samples if sample in count_fields]
else:
    sample_columns = [
        field for field in count_fields
        if field not in {guide_col, gene_col}
    ]

if not sample_columns:
    raise SystemExit("No sample count columns were found in the count table.")

missing_metadata_samples = [
    sample for sample in metadata_samples
    if sample not in count_fields
]

if missing_metadata_samples:
    raise SystemExit(
        "Samples from metadata missing in count table: "
        + ", ".join(missing_metadata_samples)
    )

library_guide_col = first_existing_field(library_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
library_gene_col = first_existing_field(library_fields, ["Gene", "gene", "gene_id", "target_gene"])
category_col = first_existing_field(library_fields, ["category", "type", "control_type", "class"])

if library_guide_col is None:
    raise SystemExit("Library table must contain an sgRNA column.")

if library_gene_col is None:
    raise SystemExit("Library table must contain a Gene column.")

library_by_guide = {}
for row in library_rows:
    guide = clean_text(row.get(library_guide_col))
    if guide:
        library_by_guide[guide] = row

negative_controls = load_optional_list(negative_controls_path)
positive_control_genes = load_optional_list(positive_controls_path)

guide_counts = {}
guide_to_gene = {}
guide_category = {}
duplicate_guides = set()
seen_guides = set()

for row_number, row in enumerate(count_rows, start=2):
    guide = clean_text(row.get(guide_col))
    gene = clean_text(row.get(gene_col))

    if not guide:
        raise SystemExit(f"Missing sgRNA ID at count table row {row_number}")

    if guide in seen_guides:
        duplicate_guides.add(guide)

    seen_guides.add(guide)

    if not gene:
        gene = "NA"

    values = {}
    for sample in sample_columns:
        values[sample] = to_int_count(row.get(sample, ""), guide, sample)

    guide_counts[guide] = values
    guide_to_gene[guide] = gene

    lib_row = library_by_guide.get(guide, {})
    guide_category[guide] = lib_row.get(category_col, "") if category_col else ""

if duplicate_guides:
    raise SystemExit("Duplicate sgRNAs in count table: " + ", ".join(sorted(duplicate_guides)))

sample_depth_rows = []
for sample in sample_columns:
    values = [guide_counts[guide][sample] for guide in guide_counts]
    total = sum(values)
    detected = sum(1 for value in values if value > 0)
    zero_guides = len(values) - detected
    low_count_guides = sum(1 for value in values if value <= 5)
    meta = sample_metadata.get(sample, {})

    sample_depth_rows.append({
        "sample": sample,
        "condition": meta.get("condition", meta.get("sample_type", "")),
        "treatment": meta.get("treatment", ""),
        "replicate": meta.get("replicate", ""),
        "batch": meta.get("batch", ""),
        "total_counts": total,
        "detected_guides": detected,
        "zero_guides": zero_guides,
        "zero_fraction": round(zero_guides / len(values), 6),
        "low_count_guides_le_5": low_count_guides,
        "median_count": round(median(values), 3),
        "mean_count": round(mean(values), 3),
        "q10_count": round(quantile(values, 0.10), 3),
        "q25_count": round(quantile(values, 0.25), 3),
        "q75_count": round(quantile(values, 0.75), 3),
        "q90_count": round(quantile(values, 0.90), 3),
        "gini": round(gini(values), 6)
    })

guide_qc_rows = []
for guide in sorted(guide_counts):
    values = [guide_counts[guide][sample] for sample in sample_columns]
    guide_qc_rows.append({
        "sgRNA": guide,
        "gene": guide_to_gene.get(guide, ""),
        "category": guide_category.get(guide, ""),
        "in_library": "yes" if guide in library_by_guide else "no",
        "is_negative_control": "yes" if guide in negative_controls else "no",
        "is_positive_control_gene": "yes" if guide_to_gene.get(guide, "") in positive_control_genes else "no",
        "total_count": sum(values),
        "detected_samples": sum(1 for value in values if value > 0),
        "zero_samples": sum(1 for value in values if value == 0),
        "median_count": round(median(values), 3),
        "max_count": max(values)
    })

gene_to_guides = {}
for guide, gene in guide_to_gene.items():
    gene_to_guides.setdefault(gene, []).append(guide)

gene_coverage_rows = []
for gene in sorted(gene_to_guides):
    guides = gene_to_guides[gene]
    per_sample_totals = [
        sum(guide_counts[guide][sample] for guide in guides)
        for sample in sample_columns
    ]

    gene_coverage_rows.append({
        "gene": gene,
        "guide_count": len(guides),
        "total_counts_all_samples": sum(per_sample_totals),
        "median_counts_per_sample": round(median(per_sample_totals), 3),
        "detected_samples": sum(1 for value in per_sample_totals if value > 0),
        "is_positive_control_gene": "yes" if gene in positive_control_genes else "no"
    })

category_rows = []
category_to_guides = {}

for guide in guide_counts:
    category = guide_category.get(guide, "") or "unannotated"
    category_to_guides.setdefault(category, []).append(guide)

for category in sorted(category_to_guides):
    guides = category_to_guides[category]
    row = {
        "category": category,
        "guide_count": len(guides)
    }

    for sample in sample_columns:
        row[f"{sample}_total_counts"] = sum(guide_counts[guide][sample] for guide in guides)

    category_rows.append(row)

correlation_rows = []
log_counts_by_sample = {}

for sample in sample_columns:
    log_counts_by_sample[sample] = [
        math.log2(guide_counts[guide][sample] + 1.0)
        for guide in sorted(guide_counts)
    ]

for i, sample_a in enumerate(sample_columns):
    for sample_b in sample_columns[i + 1:]:
        r = pearson(log_counts_by_sample[sample_a], log_counts_by_sample[sample_b])
        rho = spearman(log_counts_by_sample[sample_a], log_counts_by_sample[sample_b])

        meta_a = sample_metadata.get(sample_a, {})
        meta_b = sample_metadata.get(sample_b, {})

        correlation_rows.append({
            "sample_a": sample_a,
            "sample_b": sample_b,
            "condition_a": meta_a.get("condition", meta_a.get("sample_type", "")),
            "condition_b": meta_b.get("condition", meta_b.get("sample_type", "")),
            "pearson_log2_count": "" if r == "" else round(r, 6),
            "spearman_log2_count": "" if rho == "" else round(rho, 6)
        })

negative_control_rows = []
if negative_controls:
    present_controls = sorted(guide for guide in negative_controls if guide in guide_counts)

    for sample in sample_columns:
        values = [guide_counts[guide][sample] for guide in present_controls]
        negative_control_rows.append({
            "sample": sample,
            "negative_control_guides_expected": len(negative_controls),
            "negative_control_guides_present": len(present_controls),
            "total_negative_control_counts": sum(values),
            "median_negative_control_count": round(median(values), 3),
            "detected_negative_control_guides": sum(1 for value in values if value > 0)
        })

positive_control_rows = []
if positive_control_genes:
    for gene in sorted(positive_control_genes):
        guides = gene_to_guides.get(gene, [])
        row = {
            "gene": gene,
            "guide_count": len(guides)
        }

        for sample in sample_columns:
            row[f"{sample}_total_counts"] = sum(
                guide_counts[guide][sample] for guide in guides
            )

        positive_control_rows.append(row)

write_tsv(
    OUTDIR / "sample_depth_qc.tsv",
    sample_depth_rows,
    [
        "sample",
        "condition",
        "treatment",
        "replicate",
        "batch",
        "total_counts",
        "detected_guides",
        "zero_guides",
        "zero_fraction",
        "low_count_guides_le_5",
        "median_count",
        "mean_count",
        "q10_count",
        "q25_count",
        "q75_count",
        "q90_count",
        "gini"
    ]
)

write_tsv(
    OUTDIR / "guide_count_qc.tsv",
    guide_qc_rows,
    [
        "sgRNA",
        "gene",
        "category",
        "in_library",
        "is_negative_control",
        "is_positive_control_gene",
        "total_count",
        "detected_samples",
        "zero_samples",
        "median_count",
        "max_count"
    ]
)

write_tsv(
    OUTDIR / "gene_coverage_qc.tsv",
    gene_coverage_rows,
    [
        "gene",
        "guide_count",
        "total_counts_all_samples",
        "median_counts_per_sample",
        "detected_samples",
        "is_positive_control_gene"
    ]
)

if category_rows:
    category_fields = ["category", "guide_count"] + [
        f"{sample}_total_counts" for sample in sample_columns
    ]
    write_tsv(OUTDIR / "library_category_qc.tsv", category_rows, category_fields)

write_tsv(
    OUTDIR / "replicate_correlation.tsv",
    correlation_rows,
    [
        "sample_a",
        "sample_b",
        "condition_a",
        "condition_b",
        "pearson_log2_count",
        "spearman_log2_count"
    ]
)

if negative_control_rows:
    write_tsv(
        OUTDIR / "negative_control_qc.tsv",
        negative_control_rows,
        [
            "sample",
            "negative_control_guides_expected",
            "negative_control_guides_present",
            "total_negative_control_counts",
            "median_negative_control_count",
            "detected_negative_control_guides"
        ]
    )

if positive_control_rows:
    positive_fields = ["gene", "guide_count"] + [
        f"{sample}_total_counts" for sample in sample_columns
    ]
    write_tsv(OUTDIR / "positive_control_gene_qc.tsv", positive_control_rows, positive_fields)

sample_total_counts = [row["total_counts"] for row in sample_depth_rows]
guide_counts_per_gene = [len(guides) for guides in gene_to_guides.values()]
correlation_values = [
    row["pearson_log2_count"]
    for row in correlation_rows
    if row["pearson_log2_count"] != ""
]

summary = {
    "input_count_table": str(count_table_path),
    "input_library_table": str(library_table_path),
    "sample_count": len(sample_columns),
    "guide_count": len(guide_counts),
    "gene_count": len(gene_to_guides),
    "negative_control_guides_in_input": len(negative_controls),
    "positive_control_genes_in_input": len(positive_control_genes),
    "total_counts_min": min(sample_total_counts),
    "total_counts_max": max(sample_total_counts),
    "total_counts_median": median(sample_total_counts),
    "median_guides_per_gene": median(guide_counts_per_gene),
    "minimum_pairwise_pearson_log2_count": min(correlation_values) if correlation_values else None,
    "fdr_threshold_parameter": fdr_threshold,
    "outputs": {
        "sample_depth_qc": str(OUTDIR / "sample_depth_qc.tsv"),
        "guide_count_qc": str(OUTDIR / "guide_count_qc.tsv"),
        "gene_coverage_qc": str(OUTDIR / "gene_coverage_qc.tsv"),
        "library_category_qc": str(OUTDIR / "library_category_qc.tsv"),
        "replicate_correlation": str(OUTDIR / "replicate_correlation.tsv"),
        "negative_control_qc": str(OUTDIR / "negative_control_qc.tsv"),
        "positive_control_gene_qc": str(OUTDIR / "positive_control_gene_qc.tsv"),
        "html_report": str(OUTDIR / "qc_report.html")
    }
}

with (OUTDIR / "qc_sgrna_count_matrix_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

html_rows = []
for row in sample_depth_rows:
    html_rows.append(
        "<tr>"
        f"<td>{row['sample']}</td>"
        f"<td>{row['condition']}</td>"
        f"<td>{row['total_counts']}</td>"
        f"<td>{row['detected_guides']}</td>"
        f"<td>{row['zero_fraction']}</td>"
        f"<td>{row['gini']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR sgRNA Count Matrix QC</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin-top: 1rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.55rem; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>CRISPR sgRNA Count Matrix QC</h1>
  <p>Samples: {len(sample_columns)}</p>
  <p>sgRNAs: {len(guide_counts)}</p>
  <p>Genes: {len(gene_to_guides)}</p>
  <p>Median guides per gene: {round(median(guide_counts_per_gene), 3)}</p>

  <h2>Sample Depth</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Total counts</th>
        <th>Detected guides</th>
        <th>Zero fraction</th>
        <th>Gini</th>
      </tr>
    </thead>
    <tbody>
      {''.join(html_rows)}
    </tbody>
  </table>

  <h2>Output Files</h2>
  <ul>
    <li><a href="sample_depth_qc.tsv">sample_depth_qc.tsv</a></li>
    <li><a href="guide_count_qc.tsv">guide_count_qc.tsv</a></li>
    <li><a href="gene_coverage_qc.tsv">gene_coverage_qc.tsv</a></li>
    <li><a href="replicate_correlation.tsv">replicate_correlation.tsv</a></li>
    <li><a href="qc_sgrna_count_matrix_summary.json">qc_sgrna_count_matrix_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "qc_report.html").write_text(html, encoding="utf-8")

print(f"QC completed for {len(sample_columns)} sample(s).")
print(f"Guides: {len(guide_counts)}")
print(f"Genes: {len(gene_to_guides)}")
print(f"Outputs written to: {OUTDIR}")