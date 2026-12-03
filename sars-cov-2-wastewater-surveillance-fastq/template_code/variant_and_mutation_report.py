#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("variant_and_mutation_report")
PLOTS_DIR = OUTDIR / "plots"

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

SAMPLE_REPORT = OUTDIR / "variant_report_by_sample.tsv"
GENE_REPORT = OUTDIR / "mutation_report_by_gene.tsv"
RANKED_MUTATIONS = OUTDIR / "passing_mutations_ranked.tsv"
TRACKED_REPORT = OUTDIR / "tracked_mutation_report.tsv"
SIGNATURE_REPORT = OUTDIR / "signature_mutation_report.tsv"
MUTATION_TYPE_SUMMARY = OUTDIR / "mutation_type_summary.tsv"
REPORT_ISSUES = OUTDIR / "variant_and_mutation_report_issues.csv"
SUMMARY_JSON = OUTDIR / "variant_and_mutation_report_summary.json"
REPORT_HTML = OUTDIR / "report.html"

VARIANTS_PER_SAMPLE_SVG = PLOTS_DIR / "variants_per_sample.svg"
GENE_MUTATION_SVG = PLOTS_DIR / "mutations_by_gene.svg"
SIGNATURE_HEATMAP_SVG = PLOTS_DIR / "signature_mutation_alt_fraction_heatmap.svg"


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def to_float(value, default=0.0):
    try:
        if value in ("", None):
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def to_int(value, default=0):
    try:
        if value in ("", None):
            return default
        return int(float(value))
    except (TypeError, ValueError):
        return default


def pick(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in ("", None):
            return str(value).strip()
    return default


def split_values(value):
    return [
        item.strip()
        for item in str(value or "").split(";")
        if item.strip()
    ]


def load_sample_metadata():
    metadata = {}

    for path in [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    ]:
        rows = read_tsv(path)
        if not rows:
            continue

        for row in rows:
            sample = pick(row, ["sample", "name", "sample_id", "id"])
            if sample:
                metadata[sample] = {
                    "collection_date": pick(row, ["collection_date", "date", "sampling_date"]),
                    "location_name": pick(row, ["location_name", "location", "site"]),
                    "coordinates_lat": pick(row, ["coordinates_lat", "latitude", "lat"]),
                    "coordinates_long": pick(row, ["coordinates_long", "longitude", "lon", "long"]),
                }

        if metadata:
            return metadata

    return metadata


def load_coverage_qc():
    qc = {}
    for row in read_tsv(Path("alignment_and_coverage_qc/sample_alignment_qc.tsv")):
        sample = pick(row, ["sample"])
        if sample:
            qc[sample] = row
    return qc


def html_table(rows, fields, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
        + suffix
    )


def draw_barplot(path, rows, label_key, value_key, title, color="#3366AA"):
    width = 1100
    left = 240
    right = 80
    top = 64
    bar_h = 28
    gap = 13
    plot_w = width - left - right
    height = top + max(1, len(rows)) * (bar_h + gap) + 55

    max_value = max([to_float(row.get(value_key)) for row in rows] + [1.0])

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="20" y="34" font-family="Arial" font-size="21" font-weight="bold">{html.escape(title)}</text>',
    ]

    if not rows:
        svg.append('<text x="20" y="90" font-family="Arial" font-size="14">No rows available.</text>')

    for i, row in enumerate(rows):
        y = top + i * (bar_h + gap)
        label = str(row.get(label_key, ""))
        value = to_float(row.get(value_key))
        bar_w = plot_w * value / max_value if max_value else 0

        svg.append(f'<text x="20" y="{y + 19}" font-family="Arial" font-size="13">{html.escape(label)}</text>')
        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" fill="#EEEEEE"/>')
        svg.append(f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{bar_h}" fill="{color}"/>')
        svg.append(f'<text x="{left + bar_w + 8}" y="{y + 19}" font-family="Arial" font-size="12">{value:g}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


def draw_signature_heatmap(path, rows):
    samples = sorted(set(row["sample"] for row in rows if row.get("sample")))
    mutations = sorted(set(row["mutation_id"] for row in rows if row.get("mutation_id")))

    value_by_sample_mutation = {}
    for row in rows:
        sample = row.get("sample", "")
        mutation = row.get("mutation_id", "")
        if sample and mutation:
            value_by_sample_mutation[(sample, mutation)] = to_float(row.get("alt_fraction"))

    cell_w = 40
    cell_h = 28
    left = 185
    top = 175
    width = left + max(1, len(mutations)) * cell_w + 45
    height = top + max(1, len(samples)) * cell_h + 55

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="34" font-family="Arial" font-size="21" font-weight="bold">Signature mutation alternate-allele fractions</text>',
    ]

    if not samples or not mutations:
        svg.append('<text x="20" y="90" font-family="Arial" font-size="14">No signature mutation rows available.</text>')
        svg.append("</svg>")
        path.write_text("\n".join(svg), encoding="utf-8")
        return

    for j, mutation in enumerate(mutations):
        x = left + j * cell_w + 21
        svg.append(
            f'<text x="{x}" y="{top - 12}" font-family="Arial" font-size="11" '
            f'transform="rotate(-60 {x},{top - 12})">{html.escape(mutation)}</text>'
        )

    for i, sample in enumerate(samples):
        y = top + i * cell_h
        svg.append(f'<text x="20" y="{y + 18}" font-family="Arial" font-size="12">{html.escape(sample)}</text>')

        for j, mutation in enumerate(mutations):
            x = left + j * cell_w
            value = value_by_sample_mutation.get((sample, mutation), 0.0)
            clamped = max(0.0, min(value, 1.0))

            red = int(255 - 155 * clamped)
            green = int(255 - 215 * clamped)
            blue = int(255 - 215 * clamped)
            color = f"rgb({red},{green},{blue})"

            svg.append(
                f'<rect x="{x}" y="{y}" width="{cell_w}" height="{cell_h}" '
                f'fill="{color}" stroke="#FFFFFF" stroke-width="1"/>'
            )

            if value >= 0.05:
                svg.append(f'<text x="{x + 6}" y="{y + 18}" font-family="Arial" font-size="9">{value:.2f}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


issues = []

annotated_mutations_path = Path("annotate_and_parse_mutations/annotated_mutations.tsv")
annotated_tracked_path = Path("annotate_and_parse_mutations/annotated_tracked_mutations.tsv")
signature_observations_path = Path("annotate_and_parse_mutations/signature_mutation_observations.tsv")
sample_summary_path = Path("annotate_and_parse_mutations/mutation_summary_by_sample.tsv")
gene_summary_path = Path("annotate_and_parse_mutations/mutation_summary_by_gene.tsv")

if not annotated_mutations_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(annotated_mutations_path),
        "issue": "Annotated passing mutation table does not exist",
    })

if not annotated_tracked_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(annotated_tracked_path),
        "issue": "Annotated tracked mutation table does not exist",
    })

if not signature_observations_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(signature_observations_path),
        "issue": "Signature mutation observation table does not exist",
    })

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(REPORT_ISSUES, issues, ["severity", "file", "issue"])
    raise SystemExit(f"Variant and mutation report setup failed. See {REPORT_ISSUES}")

annotated_mutations = read_tsv(annotated_mutations_path)
annotated_tracked = read_tsv(annotated_tracked_path)
signature_observations = read_tsv(signature_observations_path)
upstream_sample_summary = read_tsv(sample_summary_path)
upstream_gene_summary = read_tsv(gene_summary_path)

metadata = load_sample_metadata()
coverage_qc = load_coverage_qc()

samples = sorted(
    set(row.get("sample", "") for row in annotated_mutations if row.get("sample"))
    | set(row.get("sample", "") for row in annotated_tracked if row.get("sample"))
    | set(metadata)
    | set(coverage_qc)
)

sample_mutations = defaultdict(list)
for row in annotated_mutations:
    sample = row.get("sample", "")
    if sample:
        sample_mutations[sample].append(row)

sample_tracked = defaultdict(list)
for row in annotated_tracked:
    sample = row.get("sample", "")
    if sample:
        sample_tracked[sample].append(row)

sample_signature = defaultdict(list)
for row in signature_observations:
    sample = row.get("sample", "")
    if sample:
        sample_signature[sample].append(row)

sample_report_rows = []

for sample in samples:
    mutations = sample_mutations.get(sample, [])
    tracked = sample_tracked.get(sample, [])
    signatures = sample_signature.get(sample, [])
    meta = metadata.get(sample, {})
    qc = coverage_qc.get(sample, {})

    genes = sorted(set(row.get("gene", "") for row in mutations if row.get("gene", "")))
    signature_lineages = sorted(set(
        lineage
        for row in signatures
        if (row.get("observed") == "yes" or to_float(row.get("alt_fraction")) > 0)
        for lineage in split_values(row.get("signature_lineages") or row.get("lineages"))
    ))

    mean_alt_fraction = ""
    if mutations:
        mean_alt_fraction = round(
            sum(to_float(row.get("alt_fraction")) for row in mutations) / len(mutations),
            5,
        )

    max_alt_fraction = ""
    if mutations:
        max_alt_fraction = round(max(to_float(row.get("alt_fraction")) for row in mutations), 5)

    sample_report_rows.append({
        "sample": sample,
        "collection_date": meta.get("collection_date", ""),
        "location_name": meta.get("location_name", ""),
        "passing_mutations": len(mutations),
        "tracked_sites_total": len(tracked),
        "tracked_sites_observed": sum(1 for row in tracked if row.get("observed") == "yes"),
        "tracked_sites_passing": sum(1 for row in tracked if row.get("passes_call_threshold") == "yes"),
        "signature_mutations_observed": sum(1 for row in signatures if row.get("observed") == "yes" or to_float(row.get("alt_fraction")) > 0),
        "signature_mutations_passing": sum(1 for row in signatures if row.get("passes_call_threshold") == "yes" or row.get("filter") == "PASS"),
        "genes_with_passing_mutations": len(genes),
        "genes": ";".join(genes),
        "signature_lineages_observed": ";".join(signature_lineages),
        "mean_passing_alt_fraction": mean_alt_fraction,
        "max_passing_alt_fraction": max_alt_fraction,
        "mean_depth": qc.get("mean_depth", ""),
        "breadth_ge10x": qc.get("breadth_ge10x", ""),
        "tracked_sites_passing_fraction": qc.get("tracked_sites_passing_fraction", ""),
    })

ranked_rows = []
for row in annotated_mutations:
    ranked_rows.append({
        "sample": row.get("sample", ""),
        "mutation_id": row.get("mutation_id", ""),
        "position_1based": row.get("position_1based", ""),
        "ref": row.get("ref", ""),
        "alt": row.get("alt", ""),
        "variant_type": row.get("variant_type", ""),
        "gene": row.get("gene", ""),
        "protein_change": row.get("protein_change", ""),
        "predicted_effect": row.get("predicted_effect", ""),
        "depth": row.get("depth", ""),
        "alt_count": row.get("alt_count", ""),
        "alt_fraction": row.get("alt_fraction", ""),
        "is_signature_mutation": row.get("is_signature_mutation", ""),
        "signature_lineages": row.get("signature_lineages", ""),
        "signature_weight": row.get("signature_weight", ""),
    })

ranked_rows = sorted(
    ranked_rows,
    key=lambda row: (
        to_float(row.get("alt_fraction")),
        to_int(row.get("depth")),
        to_int(row.get("alt_count")),
    ),
    reverse=True,
)

gene_counter = defaultdict(lambda: Counter())
gene_samples = defaultdict(set)

for row in annotated_mutations:
    gene = row.get("gene", "") or "intergenic"
    gene_counter[gene]["passing_mutations"] += 1
    gene_counter[gene][row.get("variant_type", "unknown")] += 1

    if row.get("is_signature_mutation") == "yes":
        gene_counter[gene]["signature_mutations"] += 1

    if row.get("predicted_effect"):
        gene_counter[gene][f"effect::{row.get('predicted_effect')}"] += 1

    if row.get("sample"):
        gene_samples[gene].add(row["sample"])

gene_report_rows = []
for gene, counts in sorted(gene_counter.items()):
    effects = []
    for key, value in counts.items():
        if key.startswith("effect::") and value:
            effects.append(f"{key.split('::', 1)[1]}:{value}")

    gene_report_rows.append({
        "gene": gene,
        "passing_mutations": counts["passing_mutations"],
        "signature_mutations": counts["signature_mutations"],
        "snv_count": counts["snv"],
        "insertion_count": counts["insertion"],
        "deletion_count": counts["deletion"],
        "other_count": counts["other"],
        "sample_count": len(gene_samples[gene]),
        "predicted_effect_counts": ";".join(sorted(effects)),
    })

gene_report_rows = sorted(
    gene_report_rows,
    key=lambda row: to_int(row["passing_mutations"]),
    reverse=True,
)

tracked_report_rows = []
for row in annotated_tracked:
    tracked_report_rows.append({
        "sample": row.get("sample", ""),
        "mutation_id": row.get("mutation_id", ""),
        "position_1based": row.get("position_1based", ""),
        "expected_ref": row.get("expected_ref", ""),
        "expected_alt": row.get("expected_alt", ""),
        "gene": row.get("gene", ""),
        "protein_change": row.get("protein_change", ""),
        "depth": row.get("depth", ""),
        "alt_count": row.get("alt_count", ""),
        "alt_fraction": row.get("alt_fraction", ""),
        "filter": row.get("filter", ""),
        "observed": row.get("observed", ""),
        "passes_call_threshold": row.get("passes_call_threshold", ""),
        "is_signature_mutation": row.get("is_signature_mutation", ""),
        "signature_lineages": row.get("signature_lineages", ""),
    })

signature_report_rows = []
for row in signature_observations:
    signature_report_rows.append({
        "sample": row.get("sample", ""),
        "mutation_id": row.get("mutation_id", ""),
        "position_1based": row.get("position_1based", ""),
        "gene": row.get("gene", ""),
        "protein_change": row.get("protein_change", ""),
        "lineages": row.get("signature_lineages", row.get("lineages", "")),
        "depth": row.get("depth", ""),
        "alt_count": row.get("alt_count", ""),
        "alt_fraction": row.get("alt_fraction", ""),
        "filter": row.get("filter", ""),
        "observed": row.get("observed", ""),
        "passes_call_threshold": row.get("passes_call_threshold", ""),
    })

mutation_type_counts = Counter()
effect_counts = Counter()

for row in annotated_mutations:
    mutation_type_counts[row.get("variant_type", "unknown") or "unknown"] += 1
    effect_counts[row.get("predicted_effect", "unannotated") or "unannotated"] += 1

mutation_type_rows = []

for key, count in sorted(mutation_type_counts.items()):
    mutation_type_rows.append({
        "category": "variant_type",
        "name": key,
        "count": count,
    })

for key, count in sorted(effect_counts.items()):
    mutation_type_rows.append({
        "category": "predicted_effect",
        "name": key,
        "count": count,
    })

if not annotated_mutations:
    issues.append({
        "severity": "WARNING",
        "file": str(annotated_mutations_path),
        "issue": "No passing annotated mutations were available for the report",
    })

if not signature_observations:
    issues.append({
        "severity": "WARNING",
        "file": str(signature_observations_path),
        "issue": "No signature mutation observations were available for the report",
    })

write_tsv(
    SAMPLE_REPORT,
    sample_report_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "passing_mutations",
        "tracked_sites_total",
        "tracked_sites_observed",
        "tracked_sites_passing",
        "signature_mutations_observed",
        "signature_mutations_passing",
        "genes_with_passing_mutations",
        "genes",
        "signature_lineages_observed",
        "mean_passing_alt_fraction",
        "max_passing_alt_fraction",
        "mean_depth",
        "breadth_ge10x",
        "tracked_sites_passing_fraction",
    ],
)

write_tsv(
    GENE_REPORT,
    gene_report_rows,
    [
        "gene",
        "passing_mutations",
        "signature_mutations",
        "snv_count",
        "insertion_count",
        "deletion_count",
        "other_count",
        "sample_count",
        "predicted_effect_counts",
    ],
)

write_tsv(
    RANKED_MUTATIONS,
    ranked_rows,
    [
        "sample",
        "mutation_id",
        "position_1based",
        "ref",
        "alt",
        "variant_type",
        "gene",
        "protein_change",
        "predicted_effect",
        "depth",
        "alt_count",
        "alt_fraction",
        "is_signature_mutation",
        "signature_lineages",
        "signature_weight",
    ],
)

write_tsv(
    TRACKED_REPORT,
    tracked_report_rows,
    [
        "sample",
        "mutation_id",
        "position_1based",
        "expected_ref",
        "expected_alt",
        "gene",
        "protein_change",
        "depth",
        "alt_count",
        "alt_fraction",
        "filter",
        "observed",
        "passes_call_threshold",
        "is_signature_mutation",
        "signature_lineages",
    ],
)

write_tsv(
    SIGNATURE_REPORT,
    signature_report_rows,
    [
        "sample",
        "mutation_id",
        "position_1based",
        "gene",
        "protein_change",
        "lineages",
        "depth",
        "alt_count",
        "alt_fraction",
        "filter",
        "observed",
        "passes_call_threshold",
    ],
)

write_tsv(
    MUTATION_TYPE_SUMMARY,
    mutation_type_rows,
    ["category", "name", "count"],
)

write_csv(
    REPORT_ISSUES,
    issues,
    ["severity", "file", "issue"],
)

draw_barplot(
    VARIANTS_PER_SAMPLE_SVG,
    sample_report_rows,
    "sample",
    "passing_mutations",
    "Passing mutations per sample",
    color="#3366AA",
)

draw_barplot(
    GENE_MUTATION_SVG,
    gene_report_rows[:15],
    "gene",
    "passing_mutations",
    "Passing mutations by gene",
    color="#2E7D32",
)

draw_signature_heatmap(SIGNATURE_HEATMAP_SVG, signature_report_rows)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

summary = {
    "status": status,
    "sample_count": len(samples),
    "passing_mutation_count": len(annotated_mutations),
    "tracked_mutation_rows": len(tracked_report_rows),
    "signature_mutation_rows": len(signature_report_rows),
    "genes_with_passing_mutations": len(gene_report_rows),
    "warnings": warning_count,
    "errors": error_count,
    "inputs": {
        "annotated_mutations": str(annotated_mutations_path),
        "annotated_tracked_mutations": str(annotated_tracked_path),
        "signature_mutation_observations": str(signature_observations_path),
    },
    "outputs": {
        "variant_report_by_sample": str(SAMPLE_REPORT),
        "mutation_report_by_gene": str(GENE_REPORT),
        "passing_mutations_ranked": str(RANKED_MUTATIONS),
        "tracked_mutation_report": str(TRACKED_REPORT),
        "signature_mutation_report": str(SIGNATURE_REPORT),
        "mutation_type_summary": str(MUTATION_TYPE_SUMMARY),
        "variants_per_sample_plot": str(VARIANTS_PER_SAMPLE_SVG),
        "mutations_by_gene_plot": str(GENE_MUTATION_SVG),
        "signature_heatmap": str(SIGNATURE_HEATMAP_SVG),
        "issues": str(REPORT_ISSUES),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 variant and mutation report</title>
</head>
<body>
  <h1>SARS-CoV-2 variant and mutation report</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Passing mutations: <code>{len(annotated_mutations)}</code></li>
    <li>Tracked mutation rows: <code>{len(tracked_report_rows)}</code></li>
    <li>Signature mutation rows: <code>{len(signature_report_rows)}</code></li>
    <li>Genes with passing mutations: <code>{len(gene_report_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <p><img src="plots/variants_per_sample.svg" alt="Passing mutations per sample" width="950"></p>
  <p><img src="plots/mutations_by_gene.svg" alt="Passing mutations by gene" width="950"></p>
  <p><img src="plots/signature_mutation_alt_fraction_heatmap.svg" alt="Signature mutation heatmap" width="950"></p>

  <h2>Sample Report</h2>
  {html_table(sample_report_rows, ["sample", "collection_date", "location_name", "passing_mutations", "tracked_sites_observed", "signature_mutations_observed", "genes_with_passing_mutations", "signature_lineages_observed"])}

  <h2>Gene Report</h2>
  {html_table(gene_report_rows, ["gene", "passing_mutations", "signature_mutations", "snv_count", "sample_count", "predicted_effect_counts"])}

  <h2>Top Passing Mutations</h2>
  {html_table(ranked_rows, ["sample", "mutation_id", "gene", "protein_change", "predicted_effect", "depth", "alt_count", "alt_fraction", "is_signature_mutation"], max_rows=50)}

  <h2>Output Files</h2>
  <ul>
    <li><a href="variant_report_by_sample.tsv">variant_report_by_sample.tsv</a></li>
    <li><a href="mutation_report_by_gene.tsv">mutation_report_by_gene.tsv</a></li>
    <li><a href="passing_mutations_ranked.tsv">passing_mutations_ranked.tsv</a></li>
    <li><a href="tracked_mutation_report.tsv">tracked_mutation_report.tsv</a></li>
    <li><a href="signature_mutation_report.tsv">signature_mutation_report.tsv</a></li>
    <li><a href="mutation_type_summary.tsv">mutation_type_summary.tsv</a></li>
    <li><a href="variant_and_mutation_report_issues.csv">variant_and_mutation_report_issues.csv</a></li>
    <li><a href="variant_and_mutation_report_summary.json">variant_and_mutation_report_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 variant and mutation report complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Passing mutations: {len(annotated_mutations)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Variant and mutation report failed. See {REPORT_ISSUES}")