#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("plot_structural_vcf_results")
OUTDIR.mkdir(parents=True, exist_ok=True)

BURDEN_DIR = Path("sv_burden_and_class_summary")
PRIORITY_DIR = Path("prioritize_structural_variants")
QC_DIR = Path("structural_variant_qc_summary")
GENE_PATHWAY_DIR = Path("gene_and_pathway_summary")

PER_SAMPLE_BURDEN = BURDEN_DIR / "per_sample_sv_burden.tsv"
COHORT_CLASS = BURDEN_DIR / "cohort_sv_class_summary.tsv"
COHORT_EFFECT = BURDEN_DIR / "cohort_effect_summary.tsv"
PRIORITIZED_VARIANTS = PRIORITY_DIR / "prioritized_structural_variants.tsv"
PRIORITY_CLASS_SUMMARY = PRIORITY_DIR / "priority_class_summary.tsv"
SAMPLE_PRIORITY_SUMMARY = PRIORITY_DIR / "sample_priority_summary.tsv"
QC_VARIANT_FLAGS = QC_DIR / "variant_quality_flags.tsv"
QC_SUMMARY = QC_DIR / "structural_variant_qc_summary.tsv"
GENE_SUMMARY = GENE_PATHWAY_DIR / "candidate_gene_pathway_summary.tsv"

PLOT_SUMMARY_OUT = OUTDIR / "plot_summary.tsv"
MANIFEST_OUT = OUTDIR / "plot_manifest.json"
REPORT_OUT = OUTDIR / "report.html"

PALETTE = [
    "#4C78A8",
    "#F58518",
    "#54A24B",
    "#E45756",
    "#72B7B2",
    "#B279A2",
    "#FF9DA6",
    "#9D755D",
    "#BAB0AC",
    "#8CD17D",
]


def read_tsv(path, optional=True):
    if not path.exists():
        if optional:
            return []
        raise SystemExit(f"Required input file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            {k: (v or "").strip() for k, v in row.items()}
            for row in reader
            if any((v or "").strip() for v in row.values())
        ]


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


def as_float(value, default=0.0):
    try:
        text = str(value).strip()
        if text == "" or text.upper() in {"NA", "NAN", "."}:
            return default
        return float(text)
    except Exception:
        return default


def as_int(value, default=0):
    return int(round(as_float(value, default)))


def split_values(value):
    if value is None:
        return []
    text = str(value).strip()
    if not text or text in {".", "NA", "None", "none"}:
        return []
    for sep in ["|", ","]:
        text = text.replace(sep, ";")
    return [x.strip() for x in text.split(";") if x.strip()]


def esc(value):
    return html.escape(str(value))


def svg_header(width, height, title):
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<style>
  text {{ font-family: Arial, sans-serif; fill: #222; }}
  .title {{ font-size: 20px; font-weight: 700; }}
  .axis {{ font-size: 11px; fill: #444; }}
  .label {{ font-size: 12px; fill: #222; }}
  .small {{ font-size: 10px; fill: #555; }}
  .grid {{ stroke: #e6e6e6; stroke-width: 1; }}
  .axisline {{ stroke: #555; stroke-width: 1; }}
</style>
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="24" y="32" class="title">{esc(title)}</text>
"""


def svg_barplot(path, data, title, x_label="", y_label="Count", width=980, height=560):
    data = [(str(k), as_float(v)) for k, v in data if as_float(v) >= 0]
    data = [item for item in data if item[1] > 0]

    if not data:
        path.write_text(
            svg_header(width, height, title)
            + '<text x="24" y="90" class="label">No data available.</text></svg>',
            encoding="utf-8"
        )
        return

    margin_left = 90
    margin_right = 30
    margin_top = 70
    margin_bottom = 125
    plot_w = width - margin_left - margin_right
    plot_h = height - margin_top - margin_bottom

    max_val = max(v for _, v in data)
    max_val = max(max_val, 1)
    bar_gap = 8
    bar_w = max(12, (plot_w - bar_gap * (len(data) - 1)) / len(data))

    parts = [svg_header(width, height, title)]
    parts.append(f'<line x1="{margin_left}" y1="{margin_top + plot_h}" x2="{margin_left + plot_w}" y2="{margin_top + plot_h}" class="axisline"/>')
    parts.append(f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_h}" class="axisline"/>')

    for i in range(5):
        y = margin_top + plot_h - (plot_h * i / 4)
        value = max_val * i / 4
        parts.append(f'<line x1="{margin_left}" y1="{y:.1f}" x2="{margin_left + plot_w}" y2="{y:.1f}" class="grid"/>')
        parts.append(f'<text x="{margin_left - 10}" y="{y + 4:.1f}" text-anchor="end" class="axis">{value:.0f}</text>')

    for i, (label, value) in enumerate(data):
        x = margin_left + i * (bar_w + bar_gap)
        bar_h = plot_h * value / max_val
        y = margin_top + plot_h - bar_h
        color = PALETTE[i % len(PALETTE)]
        parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w:.1f}" height="{bar_h:.1f}" fill="{color}"/>')
        parts.append(f'<text x="{x + bar_w / 2:.1f}" y="{y - 6:.1f}" text-anchor="middle" class="small">{value:.0f}</text>')
        parts.append(
            f'<text x="{x + bar_w / 2:.1f}" y="{margin_top + plot_h + 18}" '
            f'text-anchor="end" transform="rotate(-40 {x + bar_w / 2:.1f},{margin_top + plot_h + 18})" '
            f'class="axis">{esc(label)}</text>'
        )

    parts.append(f'<text x="{margin_left + plot_w / 2}" y="{height - 20}" text-anchor="middle" class="label">{esc(x_label)}</text>')
    parts.append(f'<text x="20" y="{margin_top + plot_h / 2}" text-anchor="middle" transform="rotate(-90 20,{margin_top + plot_h / 2})" class="label">{esc(y_label)}</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def svg_horizontal_barplot(path, rows, label_key, value_key, title, width=980, height=560):
    data = [(row.get(label_key, ""), as_float(row.get(value_key, 0))) for row in rows]
    data = [(label, value) for label, value in data if label and value > 0]
    data = sorted(data, key=lambda x: x[1], reverse=True)[:20]

    if not data:
        path.write_text(
            svg_header(width, height, title)
            + '<text x="24" y="90" class="label">No data available.</text></svg>',
            encoding="utf-8"
        )
        return

    margin_left = 230
    margin_right = 45
    margin_top = 70
    margin_bottom = 40
    plot_w = width - margin_left - margin_right
    row_h = min(28, max(18, (height - margin_top - margin_bottom) / len(data)))
    plot_h = row_h * len(data)
    max_val = max(value for _, value in data)

    parts = [svg_header(width, height, title)]
    parts.append(f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_h}" class="axisline"/>')

    for i, (label, value) in enumerate(data):
        y = margin_top + i * row_h
        bar_w = plot_w * value / max_val if max_val else 0
        color = PALETTE[i % len(PALETTE)]
        parts.append(f'<text x="{margin_left - 10}" y="{y + row_h * 0.68:.1f}" text-anchor="end" class="axis">{esc(label)}</text>')
        parts.append(f'<rect x="{margin_left}" y="{y + 3:.1f}" width="{bar_w:.1f}" height="{row_h - 7:.1f}" fill="{color}"/>')
        parts.append(f'<text x="{margin_left + bar_w + 6:.1f}" y="{y + row_h * 0.68:.1f}" class="small">{value:.0f}</text>')

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def rows_to_counter(rows, key_field, value_field):
    counter = Counter()
    for row in rows:
        key = row.get(key_field, "")
        if key:
            counter[key] += as_float(row.get(value_field, 0))
    return counter


def counter_data(counter):
    return sorted(counter.items(), key=lambda x: (-x[1], x[0]))


per_sample_burden = read_tsv(PER_SAMPLE_BURDEN)
cohort_class = read_tsv(COHORT_CLASS)
cohort_effect = read_tsv(COHORT_EFFECT)
prioritized = read_tsv(PRIORITIZED_VARIANTS)
priority_class = read_tsv(PRIORITY_CLASS_SUMMARY)
sample_priority = read_tsv(SAMPLE_PRIORITY_SUMMARY)
qc_flags = read_tsv(QC_VARIANT_FLAGS)
qc_summary = read_tsv(QC_SUMMARY)
gene_summary = read_tsv(GENE_SUMMARY)

plots = []

svtype_rows = [
    row for row in cohort_class
    if row.get("category_type") == "svtype"
]
sv_class_rows = [
    row for row in cohort_class
    if row.get("category_type") == "sv_class"
]
size_rows = [
    row for row in cohort_class
    if row.get("category_type") == "size_class"
]
effect_rows = [
    row for row in cohort_effect
    if row.get("summary_type") == "primary_sv_effect"
]
confidence_rows = [
    row for row in cohort_effect
    if row.get("summary_type") == "effect_confidence"
]
priority_rows = [
    row for row in priority_class
    if row.get("summary_type") == "priority_class"
]

plot_specs = [
    ("svtype_distribution.svg", svtype_rows, "category", "variant_count", "SV type distribution"),
    ("sv_class_distribution.svg", sv_class_rows, "category", "variant_count", "SV class distribution"),
    ("size_class_distribution.svg", size_rows, "category", "variant_count", "SV size-class distribution"),
    ("effect_distribution.svg", effect_rows, "category", "variant_count", "Predicted SV effect distribution"),
    ("effect_confidence_distribution.svg", confidence_rows, "category", "variant_count", "Effect-confidence distribution"),
    ("priority_class_distribution.svg", priority_rows, "category", "variant_count", "Priority-class distribution"),
]

for filename, rows, key, value, title in plot_specs:
    out = OUTDIR / filename
    svg_barplot(out, [(row.get(key, ""), row.get(value, 0)) for row in rows], title)
    plots.append({
        "plot": filename,
        "label": title,
        "path": str(out),
        "exists": out.exists()
    })

per_sample_plot = OUTDIR / "per_sample_sv_burden.svg"
svg_barplot(
    per_sample_plot,
    [(row.get("sample", ""), row.get("total_carrier_svs", 0)) for row in per_sample_burden],
    "Per-sample structural variant burden",
    x_label="Sample",
    y_label="Carrier SVs"
)
plots.append({
    "plot": per_sample_plot.name,
    "label": "Per-sample SV burden",
    "path": str(per_sample_plot),
    "exists": per_sample_plot.exists()
})

sample_priority_plot = OUTDIR / "sample_priority_summary.svg"
svg_barplot(
    sample_priority_plot,
    [(row.get("sample", ""), row.get("high_priority_variant_count", 0)) for row in sample_priority],
    "High-priority variants per sample",
    x_label="Sample",
    y_label="High-priority SVs"
)
plots.append({
    "plot": sample_priority_plot.name,
    "label": "High-priority variants per sample",
    "path": str(sample_priority_plot),
    "exists": sample_priority_plot.exists()
})

quality_counter = rows_to_counter(qc_flags, "quality_label", "quality_score")
quality_count_counter = Counter(row.get("quality_label", "unknown") for row in qc_flags if row.get("quality_label"))

quality_plot = OUTDIR / "qc_quality_label_distribution.svg"
svg_barplot(
    quality_plot,
    counter_data(quality_count_counter),
    "Variant QC label distribution",
    x_label="QC label",
    y_label="Variants"
)
plots.append({
    "plot": quality_plot.name,
    "label": "Variant QC label distribution",
    "path": str(quality_plot),
    "exists": quality_plot.exists()
})

top_score_plot = OUTDIR / "top_candidate_priority_scores.svg"
svg_horizontal_barplot(
    top_score_plot,
    prioritized[:15],
    "variant_id",
    "priority_score",
    "Top candidate structural variant scores"
)
plots.append({
    "plot": top_score_plot.name,
    "label": "Top candidate priority scores",
    "path": str(top_score_plot),
    "exists": top_score_plot.exists()
})

candidate_gene_plot = OUTDIR / "candidate_gene_variant_counts.svg"
if gene_summary:
    svg_horizontal_barplot(
        candidate_gene_plot,
        gene_summary,
        "gene",
        "variant_count",
        "Candidate gene variant counts"
    )
else:
    gene_counter = Counter()
    for row in prioritized:
        for gene in split_values(row.get("candidate_genes", "")):
            gene_counter[gene] += 1
    svg_horizontal_barplot(
        candidate_gene_plot,
        [{"gene": gene, "variant_count": count} for gene, count in gene_counter.items()],
        "gene",
        "variant_count",
        "Candidate gene variant counts"
    )

plots.append({
    "plot": candidate_gene_plot.name,
    "label": "Candidate gene variant counts",
    "path": str(candidate_gene_plot),
    "exists": candidate_gene_plot.exists()
})

summary_rows = [
    {"metric": "plots_created", "value": sum(1 for row in plots if row["exists"])},
    {"metric": "structural_variants_prioritized", "value": len(prioritized)},
    {"metric": "samples_with_burden", "value": len(per_sample_burden)},
    {"metric": "qc_variants_plotted", "value": len(qc_flags)},
    {"metric": "svtype_categories", "value": len(svtype_rows)},
    {"metric": "effect_categories", "value": len(effect_rows)},
    {"metric": "priority_categories", "value": len(priority_rows)},
]

write_tsv(PLOT_SUMMARY_OUT, summary_rows, ["metric", "value"])

manifest = {
    "status": "PASS",
    "inputs": {
        "per_sample_burden": str(PER_SAMPLE_BURDEN),
        "cohort_class_summary": str(COHORT_CLASS),
        "cohort_effect_summary": str(COHORT_EFFECT),
        "prioritized_structural_variants": str(PRIORITIZED_VARIANTS),
        "priority_class_summary": str(PRIORITY_CLASS_SUMMARY),
        "sample_priority_summary": str(SAMPLE_PRIORITY_SUMMARY),
        "variant_quality_flags": str(QC_VARIANT_FLAGS),
        "qc_summary": str(QC_SUMMARY),
        "gene_summary": str(GENE_SUMMARY) if GENE_SUMMARY.exists() else ""
    },
    "plots": plots,
    "outputs": {
        "plot_summary": str(PLOT_SUMMARY_OUT),
        "report": str(REPORT_OUT)
    }
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

plot_links = []
for plot in plots:
    if plot["exists"]:
        plot_links.append(
            f'<li><a href="{esc(plot["plot"])}">{esc(plot["label"])}</a><br>'
            f'<img src="{esc(plot["plot"])}" width="760"></li>'
        )
    else:
        plot_links.append(f'<li>Missing: {esc(plot["label"])}</li>')

summary_lookup = {row["metric"]: row["value"] for row in summary_rows}

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Structural VCF plots</title>
</head>
<body>
  <h1>Structural VCF plots</h1>
  <p>This page collects visual summaries for SV classes, predicted effects, QC labels, sample burden, and prioritized candidates.</p>

  <h2>Summary</h2>
  <ul>
    <li>Plots created: <code>{esc(summary_lookup.get("plots_created", 0))}</code></li>
    <li>Prioritized structural variants: <code>{esc(summary_lookup.get("structural_variants_prioritized", 0))}</code></li>
    <li>Samples with burden summaries: <code>{esc(summary_lookup.get("samples_with_burden", 0))}</code></li>
    <li>QC variants plotted: <code>{esc(summary_lookup.get("qc_variants_plotted", 0))}</code></li>
  </ul>

  <h2>Figures</h2>
  <ul>
    {''.join(plot_links)}
  </ul>

  <h2>Files</h2>
  <ul>
    <li><a href="plot_summary.tsv">plot_summary.tsv</a></li>
    <li><a href="plot_manifest.json">plot_manifest.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_OUT.write_text(report_html, encoding="utf-8")

print("Structural VCF plotting complete.")
print(f"Plots created: {summary_lookup.get('plots_created', 0)}")
print(f"Outputs written to: {OUTDIR}")