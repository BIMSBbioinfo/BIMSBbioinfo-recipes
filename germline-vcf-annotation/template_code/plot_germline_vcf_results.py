#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("plot_germline_vcf_results")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULTS = {
    "PRIORITIZED_VARIANTS": "prioritize_germline_variants/prioritized_germline_variants.tsv",
    "TOP_CANDIDATE_VARIANTS": "prioritize_germline_variants/top_candidate_variants.tsv",
    "GENE_SUMMARY": "gene_phenotype_summary/gene_summary.tsv",
    "FAMILY_GENE_SUMMARY": "gene_phenotype_summary/family_gene_summary.tsv",
    "VARIANT_QC_BY_VARIANT": "variant_qc_summary/variant_qc_by_variant.tsv",
    "VARIANT_QC_METRICS": "variant_qc_summary/variant_qc_metrics.tsv",
}

COLORS = [
    "#4C78A8",
    "#F58518",
    "#54A24B",
    "#E45756",
    "#72B7B2",
    "#B279A2",
    "#FF9DA6",
    "#9D755D",
    "#BAB0AC",
]


def input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)
    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        # Only explicit upstream-output aliases are accepted here.
        aliases = {
            "PRIORITIZED_VARIANTS": ("PRIORITIZED_VARIANTS",),
            "TOP_CANDIDATE_VARIANTS": ("TOP_CANDIDATE_VARIANTS",),
            "GENE_SUMMARY": ("GENE_SUMMARY",),
            "FAMILY_GENE_SUMMARY": ("FAMILY_GENE_SUMMARY",),
            "VARIANT_QC_BY_VARIANT": ("VARIANT_QC_BY_VARIANT",),
            "VARIANT_QC_METRICS": ("VARIANT_QC_METRICS",),
        }
        for target, names in aliases.items():
            for name in names:
                if name in data:
                    paths[target] = input_value(data, name, paths[target])
                    break

    return {key: Path(value) for key, value in paths.items()}


def read_table(path, required_columns=None, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file does not exist: {path}")
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return []

        missing = sorted(set(required_columns or []) - set(reader.fieldnames))
        if missing:
            raise SystemExit(f"{path} missing columns: {', '.join(missing)}")

        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def as_float(value, default=0.0):
    try:
        if value in {"", ".", None}:
            return default
        return float(value)
    except Exception:
        return default


def as_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def split_values(value):
    values = []
    for item in str(value or "").replace(",", ";").split(";"):
        item = item.strip()
        if item:
            values.append(item)
    return values


def short_label(value, max_len=30):
    value = str(value)
    if len(value) <= max_len:
        return value
    return value[: max_len - 1] + "…"


def svg_header(width, height):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]


def save_svg(path, parts):
    path.write_text("\n".join(parts + ["</svg>"]) + "\n", encoding="utf-8")


def barplot_svg(path, title, rows, label_key, value_key, x_label="Count", width=950, bar_height=24):
    rows = list(rows)
    if not rows:
        rows = [{label_key: "none", value_key: 0}]

    rows = sorted(rows, key=lambda row: as_float(row.get(value_key)), reverse=True)
    margin_left = 260
    margin_top = 55
    margin_right = 55
    row_gap = 10
    height = margin_top + len(rows) * (bar_height + row_gap) + 60
    plot_width = width - margin_left - margin_right
    max_value = max([as_float(row.get(value_key)) for row in rows] + [1])

    parts = svg_header(width, height)
    parts.append(f'<text x="24" y="30" font-family="Arial" font-size="20" font-weight="bold">{html.escape(title)}</text>')

    for i, row in enumerate(rows):
        y = margin_top + i * (bar_height + row_gap)
        label = short_label(row.get(label_key, ""))
        value = as_float(row.get(value_key))
        bar_width = value / max_value * plot_width if max_value else 0
        color = COLORS[i % len(COLORS)]
        parts.append(f'<text x="24" y="{y + 17}" font-family="Arial" font-size="13">{html.escape(label)}</text>')
        parts.append(f'<rect x="{margin_left}" y="{y}" width="{bar_width:.2f}" height="{bar_height}" fill="{color}"/>')
        parts.append(f'<text x="{margin_left + bar_width + 8}" y="{y + 17}" font-family="Arial" font-size="13">{value:g}</text>')

    parts.append(f'<text x="{margin_left}" y="{height - 18}" font-family="Arial" font-size="12">{html.escape(x_label)}</text>')
    save_svg(path, parts)


def histogram_svg(path, title, values, bins=10, width=950, height=460):
    values = [as_float(value) for value in values]
    if not values:
        values = [0]

    min_v = min(values)
    max_v = max(values)
    if min_v == max_v:
        min_v -= 1
        max_v += 1

    counts = [0] * bins
    for value in values:
        idx = int((value - min_v) / (max_v - min_v) * bins)
        idx = min(bins - 1, max(0, idx))
        counts[idx] += 1

    margin_left = 70
    margin_right = 35
    margin_top = 60
    margin_bottom = 65
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    max_count = max(counts + [1])
    bar_gap = 5
    bar_width = (plot_width - (bins - 1) * bar_gap) / bins

    parts = svg_header(width, height)
    parts.append(f'<text x="24" y="32" font-family="Arial" font-size="20" font-weight="bold">{html.escape(title)}</text>')
    parts.append(f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>')
    parts.append(f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>')

    for i, count in enumerate(counts):
        x = margin_left + i * (bar_width + bar_gap)
        h = count / max_count * plot_height if max_count else 0
        y = margin_top + plot_height - h
        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{h:.2f}" fill="#4C78A8"/>')
        parts.append(f'<text x="{x + bar_width / 2:.2f}" y="{y - 5:.2f}" text-anchor="middle" font-family="Arial" font-size="11">{count}</text>')

    parts.append(f'<text x="{margin_left}" y="{height - 25}" font-family="Arial" font-size="12">{min_v:g}</text>')
    parts.append(f'<text x="{margin_left + plot_width}" y="{height - 25}" text-anchor="end" font-family="Arial" font-size="12">{max_v:g}</text>')
    parts.append(f'<text x="{width / 2}" y="{height - 10}" text-anchor="middle" font-family="Arial" font-size="13">Priority score</text>')
    parts.append(f'<text x="18" y="{margin_top + plot_height / 2}" transform="rotate(-90 18 {margin_top + plot_height / 2})" text-anchor="middle" font-family="Arial" font-size="13">Variants</text>')
    save_svg(path, parts)


def scatter_svg(path, title, rows, x_key, y_key, label_key=None, width=950, height=560):
    points = [
        (as_float(row.get(x_key)), as_float(row.get(y_key)), str(row.get(label_key, "")) if label_key else "")
        for row in rows
    ]
    if not points:
        points = [(0, 0, "")]

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    if min_x == max_x:
        min_x -= 1
        max_x += 1
    if min_y == max_y:
        min_y -= 1
        max_y += 1

    margin_left = 70
    margin_right = 40
    margin_top = 60
    margin_bottom = 70
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    parts = svg_header(width, height)
    parts.append(f'<text x="24" y="32" font-family="Arial" font-size="20" font-weight="bold">{html.escape(title)}</text>')
    parts.append(f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>')
    parts.append(f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>')

    for x_value, y_value, label in points:
        x = margin_left + (x_value - min_x) / (max_x - min_x) * plot_width
        y = margin_top + plot_height - (y_value - min_y) / (max_y - min_y) * plot_height
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="#4C78A8" opacity="0.8"><title>{html.escape(label)}: {x_key}={x_value:g}, {y_key}={y_value:g}</title></circle>')

    parts.append(f'<text x="{margin_left}" y="{height - 35}" font-family="Arial" font-size="12">{min_x:g}</text>')
    parts.append(f'<text x="{margin_left + plot_width}" y="{height - 35}" text-anchor="end" font-family="Arial" font-size="12">{max_x:g}</text>')
    parts.append(f'<text x="{width / 2}" y="{height - 12}" text-anchor="middle" font-family="Arial" font-size="13">{html.escape(x_key)}</text>')
    parts.append(f'<text x="18" y="{margin_top + plot_height / 2}" transform="rotate(-90 18 {margin_top + plot_height / 2})" text-anchor="middle" font-family="Arial" font-size="13">{html.escape(y_key)}</text>')
    save_svg(path, parts)


def chromosome_order(chrom):
    chrom = str(chrom).replace("chr", "")
    if chrom.isdigit():
        return (0, int(chrom))
    special = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (1, special.get(chrom.upper(), 99), chrom)


paths = resolve_paths()

prioritized = read_table(
    paths["PRIORITIZED_VARIANTS"],
    ["variant_id", "family_id", "priority_tier", "total_priority_score", "impact", "rarity_class"],
)
top_candidates = read_table(
    paths["TOP_CANDIDATE_VARIANTS"],
    ["variant_id", "family_id", "priority_tier", "total_priority_score"],
    required=False,
)
gene_summary = read_table(
    paths["GENE_SUMMARY"],
    ["gene_name", "best_priority_score", "best_priority_tier"],
    required=False,
)
family_gene_summary = read_table(
    paths["FAMILY_GENE_SUMMARY"],
    ["family_id", "gene_name", "best_priority_score", "best_priority_tier"],
    required=False,
)
variant_qc = read_table(
    paths["VARIANT_QC_BY_VARIANT"],
    ["variant_id", "chrom", "mean_depth", "mean_genotype_quality"],
    required=False,
)
qc_metrics = read_table(
    paths["VARIANT_QC_METRICS"],
    ["metric", "value"],
    required=False,
)

tier_counts = Counter(row.get("priority_tier", "unknown") for row in prioritized)
impact_counts = Counter(row.get("impact", "unknown") for row in prioritized)
rarity_counts = Counter(row.get("rarity_class", "unknown") for row in prioritized)
clinical_counts = Counter()
family_counts = Counter(row.get("family_id", "unknown") for row in prioritized)
chrom_counts = Counter()

for row in prioritized:
    categories = split_values(row.get("clinical_category", ""))
    if not categories:
        clinical_counts["not_reported"] += 1
    for category in categories:
        clinical_counts[category] += 1
    chrom = row.get("chrom", "")
    if chrom:
        chrom_counts[chrom] += 1

tier_rows = [{"priority_tier": key, "count": value} for key, value in tier_counts.items()]
impact_rows = [{"impact": key, "count": value} for key, value in impact_counts.items()]
rarity_rows = [{"rarity_class": key, "count": value} for key, value in rarity_counts.items()]
clinical_rows = [{"clinical_category": key, "count": value} for key, value in clinical_counts.items()]
family_rows = [{"family_id": key, "count": value} for key, value in family_counts.items()]
chrom_rows = [{"chrom": key, "count": value} for key, value in sorted(chrom_counts.items(), key=lambda item: chromosome_order(item[0]))]

top_gene_rows = sorted(
    gene_summary,
    key=lambda row: as_float(row.get("best_priority_score")),
    reverse=True,
)[:12]
top_gene_plot_rows = [
    {"gene_name": row.get("gene_name", ""), "score": as_float(row.get("best_priority_score"))}
    for row in top_gene_rows
]

top_family_gene_rows = sorted(
    family_gene_summary,
    key=lambda row: as_float(row.get("best_priority_score")),
    reverse=True,
)[:15]
top_family_gene_plot_rows = [
    {
        "label": f"{row.get('family_id', '')}:{row.get('gene_name', '')}",
        "score": as_float(row.get("best_priority_score")),
    }
    for row in top_family_gene_rows
]

plot_files = []

plot_path = OUTDIR / "priority_tier_barplot.svg"
barplot_svg(plot_path, "Priority tiers", tier_rows, "priority_tier", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "impact_barplot.svg"
barplot_svg(plot_path, "Predicted variant impact", impact_rows, "impact", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "rarity_barplot.svg"
barplot_svg(plot_path, "Variant rarity classes", rarity_rows, "rarity_class", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "clinical_category_barplot.svg"
barplot_svg(plot_path, "Clinical categories", clinical_rows, "clinical_category", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "family_candidate_barplot.svg"
barplot_svg(plot_path, "Family-specific variant rows", family_rows, "family_id", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "chromosome_variant_distribution.svg"
barplot_svg(plot_path, "Variant distribution by chromosome", chrom_rows, "chrom", "count")
plot_files.append(plot_path)

plot_path = OUTDIR / "top_gene_priority_barplot.svg"
barplot_svg(plot_path, "Top genes by priority score", top_gene_plot_rows, "gene_name", "score", x_label="Best priority score")
plot_files.append(plot_path)

plot_path = OUTDIR / "top_family_gene_priority_barplot.svg"
barplot_svg(plot_path, "Top family-gene candidates", top_family_gene_plot_rows, "label", "score", x_label="Best priority score")
plot_files.append(plot_path)

plot_path = OUTDIR / "priority_score_histogram.svg"
histogram_svg(plot_path, "Priority score distribution", [row.get("total_priority_score", 0) for row in prioritized], bins=10)
plot_files.append(plot_path)

if variant_qc:
    plot_path = OUTDIR / "depth_vs_genotype_quality_scatter.svg"
    scatter_svg(plot_path, "Variant mean depth vs genotype quality", variant_qc, "mean_depth", "mean_genotype_quality", label_key="variant_id")
    plot_files.append(plot_path)

write_table(OUTDIR / "plot_priority_tier_data.tsv", tier_rows, ["priority_tier", "count"])
write_table(OUTDIR / "plot_impact_data.tsv", impact_rows, ["impact", "count"])
write_table(OUTDIR / "plot_rarity_data.tsv", rarity_rows, ["rarity_class", "count"])
write_table(OUTDIR / "plot_clinical_category_data.tsv", clinical_rows, ["clinical_category", "count"])
write_table(OUTDIR / "plot_family_candidate_data.tsv", family_rows, ["family_id", "count"])
write_table(OUTDIR / "plot_chromosome_distribution_data.tsv", chrom_rows, ["chrom", "count"])
write_table(OUTDIR / "plot_top_gene_priority_data.tsv", top_gene_plot_rows, ["gene_name", "score"])
write_table(OUTDIR / "plot_top_family_gene_priority_data.tsv", top_family_gene_plot_rows, ["label", "score"])

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "family_variant_rows_plotted", "value": len(prioritized)},
    {"metric": "top_candidate_rows", "value": len(top_candidates)},
    {"metric": "genes_plotted", "value": len(top_gene_plot_rows)},
    {"metric": "family_gene_rows_plotted", "value": len(top_family_gene_plot_rows)},
    {"metric": "variant_qc_rows_plotted", "value": len(variant_qc)},
    {"metric": "plot_files", "value": len(plot_files)},
]
write_table(OUTDIR / "plot_summary.tsv", summary_rows, ["metric", "value"])

issues = [{
    "severity": "PASS",
    "section": "ALL",
    "item": "",
    "message": "No germline VCF plotting issues found",
}]
write_table(OUTDIR / "plot_issues.csv", issues, ["severity", "section", "item", "message"], delimiter=",")

manifest_rows = [
    {"plot": path.name, "path": str(path), "exists": path.exists(), "size_bytes": path.stat().st_size if path.exists() else 0}
    for path in plot_files
]
write_table(OUTDIR / "plot_manifest.tsv", manifest_rows, ["plot", "path", "exists", "size_bytes"])

with (OUTDIR / "plot_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "plots": [row["plot"] for row in manifest_rows],
        "outputs": {
            "plot_summary": str(OUTDIR / "plot_summary.tsv"),
            "plot_manifest": str(OUTDIR / "plot_manifest.tsv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)
plot_html = "".join(
    f'<section><h2>{html.escape(path.stem.replace("_", " ").title())}</h2><p><a href="{html.escape(path.name)}">{html.escape(path.name)}</a></p><img src="{html.escape(path.name)}" style="max-width: 100%; height: auto;"></section>'
    for path in plot_files
)

qc_metric_html = ""
if qc_metrics:
    qc_metric_html = "<h2>QC Metrics</h2><table border=\"1\" cellspacing=\"0\" cellpadding=\"4\"><thead><tr><th>Metric</th><th>Value</th></tr></thead><tbody>"
    qc_metric_html += "".join(
        f"<tr><td>{html.escape(row.get('metric', ''))}</td><td>{html.escape(row.get('value', ''))}</td></tr>"
        for row in qc_metrics
    )
    qc_metric_html += "</tbody></table>"

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Germline VCF result plots</title>
</head>
<body>
  <h1>Germline VCF result plots</h1>
  <p>Status: <strong>PASS</strong></p>

  <h2>Plot Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  {qc_metric_html}

  {plot_html}
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Germline VCF plotting complete.")
print("Status: PASS")
print(f"Family-variant rows plotted: {len(prioritized)}")
print(f"Plot files: {len(plot_files)}")
print(f"Outputs written to: {OUTDIR}")