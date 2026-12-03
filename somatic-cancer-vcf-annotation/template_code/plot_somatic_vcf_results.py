#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from collections import Counter
from pathlib import Path

OUTDIR = Path("plot_somatic_vcf_results")
OUTDIR.mkdir(parents=True, exist_ok=True)

PRIORITIZED_PATH = Path("prioritize_somatic_cancer_variants/prioritized_somatic_variants.tsv")
TOP_VARIANTS_PATH = Path("prioritize_somatic_cancer_variants/top_somatic_candidate_variants.tsv")
TIER_SUMMARY_PATH = Path("prioritize_somatic_cancer_variants/priority_tier_summary.tsv")
GENE_SUMMARY_PATH = Path("cancer_gene_and_pathway_summary/candidate_cancer_genes.tsv")
PATHWAY_PATH = Path("cancer_gene_and_pathway_summary/pathway_enrichment.tsv")
SAMPLE_QC_PATH = Path("somatic_variant_qc_summary/sample_variant_qc_summary.tsv")
VARIANT_TYPE_PATH = Path("somatic_variant_qc_summary/variant_type_summary.tsv")
FILTER_SUMMARY_PATH = Path("somatic_variant_qc_summary/variant_filter_summary.tsv")
TMB_PATH = Path("mutation_burden_and_spectrum_summary/tumor_mutation_burden.tsv")
SPECTRUM_PATH = Path("mutation_burden_and_spectrum_summary/substitution_class_summary.tsv")
SPECTRUM_BY_SAMPLE_PATH = Path("mutation_burden_and_spectrum_summary/mutation_spectrum_by_sample.tsv")

TMB_PLOT = OUTDIR / "mutation_burden_by_sample.svg"
VARIANT_TYPE_PLOT = OUTDIR / "variant_type_distribution.svg"
FILTER_PLOT = OUTDIR / "vcf_filter_distribution.svg"
SPECTRUM_PLOT = OUTDIR / "substitution_spectrum.svg"
TIER_PLOT = OUTDIR / "priority_tier_distribution.svg"
TOP_GENE_PLOT = OUTDIR / "top_candidate_cancer_genes.svg"
PATHWAY_PLOT = OUTDIR / "pathway_enrichment.svg"
AF_DEPTH_PLOT = OUTDIR / "tumor_af_vs_depth.svg"

SUMMARY_PATH = OUTDIR / "plot_summary.tsv"
ISSUES_PATH = OUTDIR / "plot_issues.csv"
MANIFEST_PATH = OUTDIR / "plot_manifest.json"
REPORT_PATH = OUTDIR / "report.html"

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
    "#6B6ECF",
]

TIER_COLORS = {
    "tier_1_actionable_or_known_driver": "#B71C1C",
    "tier_2_likely_relevant": "#E64A19",
    "tier_3_candidate": "#F9A825",
    "tier_4_low_priority_or_review": "#607D8B",
}

SUBSTITUTION_COLORS = {
    "C>A": "#4C78A8",
    "C>G": "#54A24B",
    "C>T": "#E45756",
    "T>A": "#B279A2",
    "T>C": "#F58518",
    "T>G": "#72B7B2",
}


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []

        rows = []
        for row in reader:
            clean = {key: (value or "").strip() for key, value in row.items()}
            if any(clean.values()):
                rows.append(clean)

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
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def pick(row, aliases, default=""):
    lower = {key.lower(): key for key in row.keys()}
    for alias in aliases:
        if alias in row and str(row[alias]).strip() != "":
            return str(row[alias]).strip()
        key = lower.get(alias.lower())
        if key is not None and str(row.get(key, "")).strip() != "":
            return str(row[key]).strip()
    return default


def to_float(value, default=None):
    try:
        if value in (None, "", "NA", "NaN"):
            return default
        parsed = float(str(value))
        if not math.isfinite(parsed):
            return default
        return parsed
    except Exception:
        return default


def to_int(value, default=0):
    parsed = to_float(value)
    if parsed is None:
        return default
    return int(round(parsed))


def esc(value):
    return html.escape(str(value))


def short_label(value, limit=34):
    value = str(value)
    if len(value) <= limit:
        return value
    return value[:limit - 3] + "..."


def svg_header(width, height, title):
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="24" y="34" font-family="Arial, sans-serif" font-size="22" font-weight="700" fill="#202124">{esc(title)}</text>
'''


def svg_footer():
    return "</svg>\n"


def no_data_plot(path, title, message):
    width = 900
    height = 320
    body = svg_header(width, height, title)
    body += f'<text x="36" y="150" font-family="Arial, sans-serif" font-size="18" fill="#666">{esc(message)}</text>\n'
    body += svg_footer()
    path.write_text(body, encoding="utf-8")


def horizontal_barplot(path, title, rows, label_key, value_key, xlabel, max_items=20, color="#4C78A8"):
    rows = [
        row for row in rows
        if to_float(row.get(value_key)) is not None
    ]

    rows = sorted(rows, key=lambda row: to_float(row.get(value_key), 0), reverse=True)[:max_items]

    if not rows:
        no_data_plot(path, title, "No data available.")
        return False

    width = 1050
    left = 250
    right = 80
    top = 70
    bar_h = 24
    gap = 10
    height = top + len(rows) * (bar_h + gap) + 70
    plot_w = width - left - right
    max_value = max(to_float(row.get(value_key), 0) for row in rows) or 1

    svg = svg_header(width, height, title)
    svg += f'<text x="{left}" y="{height - 24}" font-family="Arial, sans-serif" font-size="13" fill="#555">{esc(xlabel)}</text>\n'

    for i, row in enumerate(rows):
        label = short_label(row.get(label_key, "NA"))
        value = to_float(row.get(value_key), 0)
        y = top + i * (bar_h + gap)
        bar_w = max(1, value / max_value * plot_w)

        svg += f'<text x="{left - 12}" y="{y + 17}" font-family="Arial, sans-serif" font-size="13" text-anchor="end" fill="#333">{esc(label)}</text>\n'
        svg += f'<rect x="{left}" y="{y}" width="{bar_w:.2f}" height="{bar_h}" fill="{color}" rx="2"/>\n'
        svg += f'<text x="{left + bar_w + 8}" y="{y + 17}" font-family="Arial, sans-serif" font-size="12" fill="#333">{value:.4g}</text>\n'

    svg += f'<line x1="{left}" y1="{top - 8}" x2="{left}" y2="{height - 50}" stroke="#999" stroke-width="1"/>\n'
    svg += svg_footer()
    path.write_text(svg, encoding="utf-8")
    return True


def vertical_barplot(path, title, rows, label_key, value_key, ylabel, colors=None):
    rows = [
        row for row in rows
        if to_float(row.get(value_key)) is not None
    ]

    if not rows:
        no_data_plot(path, title, "No data available.")
        return False

    width = max(800, 110 + len(rows) * 90)
    height = 520
    left = 80
    right = 40
    top = 70
    bottom = 115
    plot_w = width - left - right
    plot_h = height - top - bottom
    max_value = max(to_float(row.get(value_key), 0) for row in rows) or 1
    bar_w = min(54, plot_w / max(len(rows), 1) * 0.65)

    svg = svg_header(width, height, title)
    svg += f'<text x="22" y="{top + plot_h / 2}" transform="rotate(-90 22 {top + plot_h / 2})" font-family="Arial, sans-serif" font-size="13" fill="#555">{esc(ylabel)}</text>\n'
    svg += f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#999"/>\n'
    svg += f'<line x1="{left}" y1="{top + plot_h}" x2="{width - right}" y2="{top + plot_h}" stroke="#999"/>\n'

    for i, row in enumerate(rows):
        label = short_label(row.get(label_key, "NA"), 18)
        value = to_float(row.get(value_key), 0)
        x = left + (i + 0.5) * (plot_w / len(rows)) - bar_w / 2
        bar_h = value / max_value * plot_h
        y = top + plot_h - bar_h
        color = colors.get(row.get(label_key), PALETTE[i % len(PALETTE)]) if colors else PALETTE[i % len(PALETTE)]

        svg += f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_w:.2f}" height="{bar_h:.2f}" fill="{color}" rx="2"/>\n'
        svg += f'<text x="{x + bar_w / 2:.2f}" y="{y - 7:.2f}" font-family="Arial, sans-serif" font-size="12" text-anchor="middle" fill="#333">{value:.4g}</text>\n'
        svg += f'<text x="{x + bar_w / 2:.2f}" y="{top + plot_h + 22}" transform="rotate(35 {x + bar_w / 2:.2f} {top + plot_h + 22})" font-family="Arial, sans-serif" font-size="12" text-anchor="start" fill="#333">{esc(label)}</text>\n'

    svg += svg_footer()
    path.write_text(svg, encoding="utf-8")
    return True


def scatter_plot(path, title, rows):
    points = []

    for row in rows:
        af = to_float(pick(row, ["tumor_af", "tumor_vaf", "af"]))
        depth = to_float(pick(row, ["tumor_depth", "tumor_dp", "dp"]))
        if af is None or depth is None:
            continue

        points.append({
            "sample": pick(row, ["tumor_sample", "sample"]),
            "gene": pick(row, ["gene", "gene_name", "symbol"]),
            "tier": pick(row, ["priority_tier"]),
            "af": af,
            "depth": depth,
        })

    if not points:
        no_data_plot(path, title, "No tumor AF/depth data available.")
        return False

    width = 900
    height = 620
    left = 90
    right = 50
    top = 70
    bottom = 80
    plot_w = width - left - right
    plot_h = height - top - bottom

    max_depth = max(point["depth"] for point in points) or 1
    max_x = math.log10(max_depth + 1)

    svg = svg_header(width, height, title)
    svg += f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#999"/>\n'
    svg += f'<line x1="{left}" y1="{top + plot_h}" x2="{width - right}" y2="{top + plot_h}" stroke="#999"/>\n'
    svg += f'<text x="{left + plot_w / 2}" y="{height - 28}" font-family="Arial, sans-serif" font-size="14" text-anchor="middle" fill="#555">log10(tumor depth + 1)</text>\n'
    svg += f'<text x="28" y="{top + plot_h / 2}" transform="rotate(-90 28 {top + plot_h / 2})" font-family="Arial, sans-serif" font-size="14" text-anchor="middle" fill="#555">tumor allele fraction</text>\n'

    for y_value in [0.0, 0.25, 0.5, 0.75, 1.0]:
        y = top + plot_h - y_value * plot_h
        svg += f'<line x1="{left}" y1="{y:.2f}" x2="{width - right}" y2="{y:.2f}" stroke="#eeeeee"/>\n'
        svg += f'<text x="{left - 10}" y="{y + 4:.2f}" font-family="Arial, sans-serif" font-size="11" text-anchor="end" fill="#666">{y_value:.2f}</text>\n'

    for point in points:
        x_value = math.log10(point["depth"] + 1)
        x = left + (x_value / max_x) * plot_w if max_x > 0 else left
        y = top + plot_h - min(max(point["af"], 0), 1) * plot_h
        color = TIER_COLORS.get(point["tier"], "#4C78A8")
        label = f"{point['sample']} {point['gene']} AF={point['af']:.3f} depth={point['depth']:.0f}"

        svg += f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="{color}" opacity="0.82">\n'
        svg += f'<title>{esc(label)}</title>\n'
        svg += '</circle>\n'

    legend_y = top
    for tier, color in TIER_COLORS.items():
        svg += f'<rect x="{width - 330}" y="{legend_y}" width="13" height="13" fill="{color}"/>\n'
        svg += f'<text x="{width - 310}" y="{legend_y + 11}" font-family="Arial, sans-serif" font-size="11" fill="#333">{esc(tier)}</text>\n'
        legend_y += 20

    svg += svg_footer()
    path.write_text(svg, encoding="utf-8")
    return True


def pathway_plot(path, rows):
    plot_rows = []

    for row in rows:
        padj = to_float(row.get("padj"))
        overlap = to_int(row.get("overlap_count"), 0)
        if padj is None:
            continue

        value = -math.log10(max(padj, 1e-300))
        plot_rows.append({
            "gene_set": row.get("gene_set", "NA"),
            "minus_log10_padj": value,
            "overlap_count": overlap,
        })

    plot_rows = sorted(
        plot_rows,
        key=lambda row: (to_float(row["minus_log10_padj"], 0), row["overlap_count"]),
        reverse=True
    )

    return horizontal_barplot(
        path,
        "Pathway enrichment",
        plot_rows,
        "gene_set",
        "minus_log10_padj",
        "-log10(adjusted p-value)",
        max_items=15,
        color="#54A24B",
    )


def tier_rows_from_data(prioritized_rows, tier_summary_rows):
    if tier_summary_rows:
        rows = []
        for row in tier_summary_rows:
            tier = pick(row, ["priority_tier", "tier"])
            count = pick(row, ["variant_count", "count", "value"])
            if tier:
                rows.append({"priority_tier": tier, "variant_count": count})
        if rows:
            return rows

    counts = Counter(pick(row, ["priority_tier"], "NA") for row in prioritized_rows)
    return [
        {"priority_tier": tier, "variant_count": count}
        for tier, count in sorted(counts.items())
    ]


def gene_plot_rows(gene_rows):
    rows = []
    for row in gene_rows:
        gene = pick(row, ["gene", "gene_name", "symbol"])
        score = pick(row, ["best_priority_score", "priority_score", "score"])
        if gene:
            rows.append({"gene": gene, "best_priority_score": score})
    return rows


issues = []

prioritized_rows = read_tsv(PRIORITIZED_PATH)
top_variant_rows = read_tsv(TOP_VARIANTS_PATH)
tier_summary_rows = read_tsv(TIER_SUMMARY_PATH)
gene_rows = read_tsv(GENE_SUMMARY_PATH)
pathway_rows = read_tsv(PATHWAY_PATH)
sample_qc_rows = read_tsv(SAMPLE_QC_PATH)
variant_type_rows = read_tsv(VARIANT_TYPE_PATH)
filter_rows = read_tsv(FILTER_SUMMARY_PATH)
tmb_rows = read_tsv(TMB_PATH)
spectrum_rows = read_tsv(SPECTRUM_PATH)
spectrum_by_sample_rows = read_tsv(SPECTRUM_BY_SAMPLE_PATH)

required_inputs = [
    (PRIORITIZED_PATH, prioritized_rows),
    (GENE_SUMMARY_PATH, gene_rows),
    (SAMPLE_QC_PATH, sample_qc_rows),
]

for path, rows in required_inputs:
    if not rows:
        issues.append({
            "level": "WARNING",
            "source": str(path.parent),
            "item": str(path),
            "message": "Expected plotting input is missing or empty",
        })

plot_results = []

tmb_plot_rows = []
for row in tmb_rows:
    sample = pick(row, ["tumor_sample", "sample"])
    value = pick(row, ["tmb_variants_per_mb", "high_confidence_variants"])
    if sample:
        tmb_plot_rows.append({"tumor_sample": sample, "tmb": value})

plot_results.append({
    "plot": str(TMB_PLOT),
    "created": horizontal_barplot(
        TMB_PLOT,
        "Mutation burden by sample",
        tmb_plot_rows,
        "tumor_sample",
        "tmb",
        "variants per Mb or high-confidence variant count",
        max_items=30,
        color="#4C78A8",
    ),
})

variant_type_plot_rows = []
for row in variant_type_rows:
    label = pick(row, ["variant_type", "type"])
    value = pick(row, ["sample_variant_count", "count", "value"])
    if label:
        variant_type_plot_rows.append({"variant_type": label, "count": value})

plot_results.append({
    "plot": str(VARIANT_TYPE_PLOT),
    "created": vertical_barplot(
        VARIANT_TYPE_PLOT,
        "Variant type distribution",
        variant_type_plot_rows,
        "variant_type",
        "count",
        "sample-variant count",
    ),
})

filter_plot_rows = []
for row in filter_rows:
    label = pick(row, ["filter", "FILTER", "label"])
    value = pick(row, ["sample_variant_count", "count", "value"])
    if label:
        filter_plot_rows.append({"filter": label, "count": value})

plot_results.append({
    "plot": str(FILTER_PLOT),
    "created": vertical_barplot(
        FILTER_PLOT,
        "VCF filter distribution",
        filter_plot_rows,
        "filter",
        "count",
        "sample-variant count",
    ),
})

spectrum_plot_rows = []
for row in spectrum_rows:
    label = pick(row, ["substitution_class", "class"])
    value = pick(row, ["count", "sample_variant_count", "value"])
    if label:
        spectrum_plot_rows.append({"substitution_class": label, "count": value})

if not spectrum_plot_rows and spectrum_by_sample_rows:
    counts = Counter()
    for row in spectrum_by_sample_rows:
        label = pick(row, ["substitution_class", "class"])
        count = to_int(pick(row, ["count", "value"]), 0)
        if label:
            counts[label] += count
    spectrum_plot_rows = [
        {"substitution_class": label, "count": count}
        for label, count in counts.items()
    ]

plot_results.append({
    "plot": str(SPECTRUM_PLOT),
    "created": vertical_barplot(
        SPECTRUM_PLOT,
        "Substitution spectrum",
        spectrum_plot_rows,
        "substitution_class",
        "count",
        "SNV count",
        colors=SUBSTITUTION_COLORS,
    ),
})

tier_plot_rows = tier_rows_from_data(prioritized_rows, tier_summary_rows)
plot_results.append({
    "plot": str(TIER_PLOT),
    "created": vertical_barplot(
        TIER_PLOT,
        "Priority tier distribution",
        tier_plot_rows,
        "priority_tier",
        "variant_count",
        "variant count",
        colors=TIER_COLORS,
    ),
})

plot_results.append({
    "plot": str(TOP_GENE_PLOT),
    "created": horizontal_barplot(
        TOP_GENE_PLOT,
        "Top candidate cancer genes",
        gene_plot_rows(gene_rows),
        "gene",
        "best_priority_score",
        "best priority score",
        max_items=20,
        color="#E45756",
    ),
})

plot_results.append({
    "plot": str(PATHWAY_PLOT),
    "created": pathway_plot(PATHWAY_PLOT, pathway_rows),
})

plot_results.append({
    "plot": str(AF_DEPTH_PLOT),
    "created": scatter_plot(
        AF_DEPTH_PLOT,
        "Tumor allele fraction versus read depth",
        prioritized_rows if prioritized_rows else top_variant_rows,
    ),
})

status = "PASS"
if any(row["level"] == "WARNING" for row in issues):
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "prioritized_variant_rows", "value": len(prioritized_rows)},
    {"metric": "top_variant_rows", "value": len(top_variant_rows)},
    {"metric": "candidate_gene_rows", "value": len(gene_rows)},
    {"metric": "pathway_rows", "value": len(pathway_rows)},
    {"metric": "sample_qc_rows", "value": len(sample_qc_rows)},
    {"metric": "mutation_burden_rows", "value": len(tmb_rows)},
    {"metric": "plots_requested", "value": len(plot_results)},
    {"metric": "plots_created", "value": sum(1 for row in plot_results if row["created"])},
]

write_tsv(SUMMARY_PATH, summary_rows, ["metric", "value"])
write_tsv(ISSUES_PATH, issues, ["level", "source", "item", "message"])

manifest = {
    "status": status,
    "inputs": {
        "prioritized_somatic_variants": str(PRIORITIZED_PATH),
        "top_somatic_candidate_variants": str(TOP_VARIANTS_PATH),
        "priority_tier_summary": str(TIER_SUMMARY_PATH),
        "candidate_cancer_genes": str(GENE_SUMMARY_PATH),
        "pathway_enrichment": str(PATHWAY_PATH),
        "sample_variant_qc_summary": str(SAMPLE_QC_PATH),
        "variant_type_summary": str(VARIANT_TYPE_PATH),
        "variant_filter_summary": str(FILTER_SUMMARY_PATH),
        "tumor_mutation_burden": str(TMB_PATH),
        "substitution_class_summary": str(SPECTRUM_PATH),
    },
    "outputs": {
        "mutation_burden_by_sample": str(TMB_PLOT),
        "variant_type_distribution": str(VARIANT_TYPE_PLOT),
        "vcf_filter_distribution": str(FILTER_PLOT),
        "substitution_spectrum": str(SPECTRUM_PLOT),
        "priority_tier_distribution": str(TIER_PLOT),
        "top_candidate_cancer_genes": str(TOP_GENE_PLOT),
        "pathway_enrichment": str(PATHWAY_PLOT),
        "tumor_af_vs_depth": str(AF_DEPTH_PLOT),
        "plot_summary": str(SUMMARY_PATH),
        "plot_issues": str(ISSUES_PATH),
        "report": str(REPORT_PATH),
    },
    "plots": plot_results,
}

MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

plot_cards = []
for plot in [
    TMB_PLOT,
    TIER_PLOT,
    TOP_GENE_PLOT,
    PATHWAY_PLOT,
    SPECTRUM_PLOT,
    VARIANT_TYPE_PLOT,
    FILTER_PLOT,
    AF_DEPTH_PLOT,
]:
    plot_cards.append(
        f'<h2>{esc(plot.stem.replace("_", " ").title())}</h2>\n'
        f'<p><a href="{esc(plot.name)}">{esc(plot.name)}</a></p>\n'
        f'<img src="{esc(plot.name)}" style="max-width:100%; border:1px solid #ddd;">\n'
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Somatic VCF result plots</title>
</head>
<body>
  <h1>Somatic VCF result plots</h1>
  <p>Status: <strong>{esc(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Prioritized variant rows: <code>{len(prioritized_rows)}</code></li>
    <li>Candidate gene rows: <code>{len(gene_rows)}</code></li>
    <li>Pathway rows: <code>{len(pathway_rows)}</code></li>
    <li>Plots created: <code>{sum(1 for row in plot_results if row["created"])}</code> / <code>{len(plot_results)}</code></li>
  </ul>

  {''.join(plot_cards)}

  <h2>Output files</h2>
  <ul>
    <li><a href="mutation_burden_by_sample.svg">mutation_burden_by_sample.svg</a></li>
    <li><a href="priority_tier_distribution.svg">priority_tier_distribution.svg</a></li>
    <li><a href="top_candidate_cancer_genes.svg">top_candidate_cancer_genes.svg</a></li>
    <li><a href="pathway_enrichment.svg">pathway_enrichment.svg</a></li>
    <li><a href="substitution_spectrum.svg">substitution_spectrum.svg</a></li>
    <li><a href="variant_type_distribution.svg">variant_type_distribution.svg</a></li>
    <li><a href="vcf_filter_distribution.svg">vcf_filter_distribution.svg</a></li>
    <li><a href="tumor_af_vs_depth.svg">tumor_af_vs_depth.svg</a></li>
    <li><a href="plot_summary.tsv">plot_summary.tsv</a></li>
    <li><a href="plot_issues.csv">plot_issues.csv</a></li>
    <li><a href="plot_manifest.json">plot_manifest.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_PATH.write_text(report_html, encoding="utf-8")

print("Somatic VCF result plots complete.")
print(f"Status: {status}")
print(f"Plots created: {sum(1 for row in plot_results if row['created'])}/{len(plot_results)}")
print(f"Outputs written to: {OUTDIR}")