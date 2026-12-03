#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("plot_crispr_screen_results")
PLOTS_DIR = OUTDIR / "plots"
OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

GENE_SUMMARY = Path("summarize_crispr_hits/all_contrasts_gene_summary.tsv")
SUMMARY_BY_CONTRAST = Path("summarize_crispr_hits/summary_by_contrast.tsv")
TOP_HITS = Path("summarize_crispr_hits/top_hits_by_contrast.tsv")
PATHWAY_RESULTS = Path("gene_set_pathway_enrichment/significant_pathway_enrichments.tsv")


def read_tsv(path, required=True):
    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            if required:
                raise SystemExit(f"Table has no header: {path}")
            return [], []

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


def parse_float(value):
    if value is None:
        return None
    value = str(value).strip()
    if value == "" or value.upper() in {"NA", "NAN", "INF", "-INF"}:
        return None
    try:
        number = float(value)
    except ValueError:
        return None
    if math.isnan(number) or math.isinf(number):
        return None
    return number


def neg_log10(value):
    number = parse_float(value)
    if number is None:
        return None
    number = max(number, 1e-300)
    return -math.log10(number)


def html_escape(text):
    return (
        str(text)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def clean_label(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    result = "".join(cleaned).strip("_")
    return result or "contrast"


def scale(value, src_min, src_max, dst_min, dst_max):
    if src_max == src_min:
        return (dst_min + dst_max) / 2.0
    return dst_min + (value - src_min) * (dst_max - dst_min) / (src_max - src_min)


def nice_range(values, pad_fraction=0.08):
    clean = [value for value in values if value is not None]
    if not clean:
        return -1.0, 1.0

    minimum = min(clean)
    maximum = max(clean)

    if minimum == maximum:
        if minimum == 0:
            return -1.0, 1.0
        delta = abs(minimum) * 0.25
        return minimum - delta, maximum + delta

    pad = (maximum - minimum) * pad_fraction
    return minimum - pad, maximum + pad


def svg_scatter(points, title, x_label, y_label, output_path, highlight_field):
    width = 980
    height = 620
    left = 85
    right = 35
    top = 70
    bottom = 85

    plot_w = width - left - right
    plot_h = height - top - bottom

    x_values = [point["x"] for point in points if point["x"] is not None]
    y_values = [point["y"] for point in points if point["y"] is not None]

    x_min, x_max = nice_range(x_values)
    y_min, y_max = 0.0, max(y_values) * 1.10 if y_values else 1.0
    if y_max <= 0:
        y_max = 1.0

    lines = []
    lines.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">'
    )
    lines.append('<rect width="100%" height="100%" fill="white"/>')
    lines.append(
        f'<text x="{width / 2}" y="32" text-anchor="middle" '
        f'font-family="Arial" font-size="22" font-weight="700">{html_escape(title)}</text>'
    )

    x0 = left
    y0 = height - bottom
    x1 = width - right
    y1 = top

    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y0}" stroke="#222" stroke-width="1.5"/>')
    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y1}" stroke="#222" stroke-width="1.5"/>')

    for i in range(6):
        frac = i / 5
        x_tick_value = x_min + frac * (x_max - x_min)
        x_tick = scale(x_tick_value, x_min, x_max, x0, x1)
        lines.append(f'<line x1="{x_tick:.2f}" y1="{y0}" x2="{x_tick:.2f}" y2="{y0 + 6}" stroke="#222"/>')
        lines.append(
            f'<text x="{x_tick:.2f}" y="{y0 + 24}" text-anchor="middle" '
            f'font-family="Arial" font-size="12">{x_tick_value:.2f}</text>'
        )

    for i in range(6):
        frac = i / 5
        y_tick_value = y_min + frac * (y_max - y_min)
        y_tick = scale(y_tick_value, y_min, y_max, y0, y1)
        lines.append(f'<line x1="{x0 - 6}" y1="{y_tick:.2f}" x2="{x0}" y2="{y_tick:.2f}" stroke="#222"/>')
        lines.append(
            f'<text x="{x0 - 10}" y="{y_tick + 4:.2f}" text-anchor="end" '
            f'font-family="Arial" font-size="12">{y_tick_value:.1f}</text>'
        )
        if i > 0:
            lines.append(
                f'<line x1="{x0}" y1="{y_tick:.2f}" x2="{x1}" y2="{y_tick:.2f}" '
                f'stroke="#e8e8e8" stroke-width="1"/>'
            )

    lines.append(
        f'<text x="{(x0 + x1) / 2}" y="{height - 28}" text-anchor="middle" '
        f'font-family="Arial" font-size="15">{html_escape(x_label)}</text>'
    )
    lines.append(
        f'<text x="24" y="{(y0 + y1) / 2}" text-anchor="middle" '
        f'font-family="Arial" font-size="15" transform="rotate(-90 24 {(y0 + y1) / 2})">'
        f'{html_escape(y_label)}</text>'
    )

    for point in points:
        if point["x"] is None or point["y"] is None:
            continue

        x = scale(point["x"], x_min, x_max, x0, x1)
        y = scale(point["y"], y_min, y_max, y0, y1)

        if point.get(highlight_field) == "yes":
            fill = point.get("highlight_color", "#d73027")
            radius = 4.2
            opacity = 0.9
        else:
            fill = "#8f8f8f"
            radius = 2.5
            opacity = 0.55

        tooltip = html_escape(
            f"{point['gene']} | FDR={point.get('fdr', '')} | LFC={point.get('lfc', '')}"
        )

        lines.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" '
            f'fill="{fill}" opacity="{opacity}"><title>{tooltip}</title></circle>'
        )

    label_candidates = [
        point for point in points
        if point["x"] is not None
        and point["y"] is not None
        and point.get(highlight_field) == "yes"
    ]
    label_candidates.sort(key=lambda item: item["y"], reverse=True)

    for point in label_candidates[:10]:
        x = scale(point["x"], x_min, x_max, x0, x1)
        y = scale(point["y"], y_min, y_max, y0, y1)
        label = html_escape(point["gene"])
        lines.append(
            f'<text x="{x + 6:.2f}" y="{y - 6:.2f}" font-family="Arial" '
            f'font-size="11" fill="#222">{label}</text>'
        )

    lines.append(
        f'<text x="{x1 - 10}" y="{top + 18}" text-anchor="end" font-family="Arial" '
        f'font-size="12" fill="#555">Highlighted: significant hits</text>'
    )
    lines.append("</svg>")

    output_path.write_text("\n".join(lines), encoding="utf-8")


def svg_bar_chart(rows, output_path):
    width = 920
    height = 520
    left = 90
    right = 30
    top = 65
    bottom = 115

    plot_w = width - left - right
    plot_h = height - top - bottom

    max_value = 1
    for row in rows:
        max_value = max(
            max_value,
            int(row["significant_negative_selection_hits"]),
            int(row["significant_positive_selection_hits"])
        )

    bar_group_w = plot_w / max(len(rows), 1)
    bar_w = min(48, bar_group_w * 0.32)

    lines = []
    lines.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">'
    )
    lines.append('<rect width="100%" height="100%" fill="white"/>')
    lines.append(
        f'<text x="{width / 2}" y="32" text-anchor="middle" font-family="Arial" '
        f'font-size="22" font-weight="700">Significant CRISPR Hits by Contrast</text>'
    )

    x0 = left
    y0 = height - bottom
    x1 = width - right
    y1 = top

    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y0}" stroke="#222" stroke-width="1.5"/>')
    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y1}" stroke="#222" stroke-width="1.5"/>')

    for i in range(6):
        value = max_value * i / 5
        y = scale(value, 0, max_value, y0, y1)
        lines.append(f'<line x1="{x0 - 6}" y1="{y:.2f}" x2="{x0}" y2="{y:.2f}" stroke="#222"/>')
        lines.append(
            f'<text x="{x0 - 10}" y="{y + 4:.2f}" text-anchor="end" '
            f'font-family="Arial" font-size="12">{value:.0f}</text>'
        )
        if i > 0:
            lines.append(f'<line x1="{x0}" y1="{y:.2f}" x2="{x1}" y2="{y:.2f}" stroke="#e8e8e8"/>')

    for index, row in enumerate(rows):
        center = x0 + bar_group_w * index + bar_group_w / 2
        neg = int(row["significant_negative_selection_hits"])
        pos = int(row["significant_positive_selection_hits"])

        neg_h = scale(neg, 0, max_value, 0, plot_h)
        pos_h = scale(pos, 0, max_value, 0, plot_h)

        neg_x = center - bar_w - 3
        pos_x = center + 3

        lines.append(
            f'<rect x="{neg_x:.2f}" y="{y0 - neg_h:.2f}" width="{bar_w:.2f}" '
            f'height="{neg_h:.2f}" fill="#d73027"><title>{row["contrast_name"]}: {neg} negative-selection hits</title></rect>'
        )
        lines.append(
            f'<rect x="{pos_x:.2f}" y="{y0 - pos_h:.2f}" width="{bar_w:.2f}" '
            f'height="{pos_h:.2f}" fill="#4575b4"><title>{row["contrast_name"]}: {pos} positive-selection hits</title></rect>'
        )

        label = html_escape(row["contrast_name"])
        lines.append(
            f'<text x="{center:.2f}" y="{y0 + 22}" text-anchor="end" font-family="Arial" '
            f'font-size="12" transform="rotate(-35 {center:.2f} {y0 + 22})">{label}</text>'
        )

    lines.append(f'<rect x="{width - 245}" y="{top}" width="16" height="16" fill="#d73027"/>')
    lines.append(f'<text x="{width - 222}" y="{top + 13}" font-family="Arial" font-size="13">Negative selection</text>')
    lines.append(f'<rect x="{width - 245}" y="{top + 24}" width="16" height="16" fill="#4575b4"/>')
    lines.append(f'<text x="{width - 222}" y="{top + 37}" font-family="Arial" font-size="13">Positive selection</text>')
    lines.append("</svg>")

    output_path.write_text("\n".join(lines), encoding="utf-8")


gene_fields, gene_rows = read_tsv(GENE_SUMMARY)
summary_fields, summary_rows = read_tsv(SUMMARY_BY_CONTRAST)
top_fields, top_rows = read_tsv(TOP_HITS, required=False)
pathway_fields, pathway_rows = read_tsv(PATHWAY_RESULTS, required=False)

required_gene_columns = {
    "contrast_name",
    "gene",
    "negative_selection_fdr",
    "negative_selection_lfc",
    "positive_selection_fdr",
    "positive_selection_lfc",
    "significant_negative_selection",
    "significant_positive_selection"
}

missing_gene_columns = required_gene_columns - set(gene_fields)
if missing_gene_columns:
    raise SystemExit(
        "Gene summary missing columns: " + ", ".join(sorted(missing_gene_columns))
    )

required_summary_columns = {
    "contrast_name",
    "tested_genes",
    "significant_negative_selection_hits",
    "significant_positive_selection_hits"
}

missing_summary_columns = required_summary_columns - set(summary_fields)
if missing_summary_columns:
    raise SystemExit(
        "Summary by contrast missing columns: "
        + ", ".join(sorted(missing_summary_columns))
    )

plot_manifest = []
volcano_data_rows = []

contrast_names = sorted({row["contrast_name"] for row in gene_rows if row.get("contrast_name")})

for contrast_name in contrast_names:
    contrast_rows = [
        row for row in gene_rows
        if row["contrast_name"] == contrast_name
    ]

    safe_name = clean_label(contrast_name)

    negative_points = []
    positive_points = []

    for row in contrast_rows:
        gene = row["gene"]

        neg_lfc = parse_float(row.get("negative_selection_lfc"))
        neg_y = neg_log10(row.get("negative_selection_fdr"))
        neg_fdr = row.get("negative_selection_fdr", "")

        pos_lfc = parse_float(row.get("positive_selection_lfc"))
        pos_y = neg_log10(row.get("positive_selection_fdr"))
        pos_fdr = row.get("positive_selection_fdr", "")

        negative_points.append({
            "gene": gene,
            "x": neg_lfc,
            "y": neg_y,
            "fdr": neg_fdr,
            "lfc": row.get("negative_selection_lfc", ""),
            "significant_negative_selection": row.get("significant_negative_selection", ""),
            "highlight_color": "#d73027"
        })

        positive_points.append({
            "gene": gene,
            "x": pos_lfc,
            "y": pos_y,
            "fdr": pos_fdr,
            "lfc": row.get("positive_selection_lfc", ""),
            "significant_positive_selection": row.get("significant_positive_selection", ""),
            "highlight_color": "#4575b4"
        })

        volcano_data_rows.append({
            "contrast_name": contrast_name,
            "gene": gene,
            "negative_selection_lfc": row.get("negative_selection_lfc", ""),
            "negative_selection_fdr": neg_fdr,
            "negative_selection_neg_log10_fdr": "" if neg_y is None else f"{neg_y:.6g}",
            "significant_negative_selection": row.get("significant_negative_selection", ""),
            "positive_selection_lfc": row.get("positive_selection_lfc", ""),
            "positive_selection_fdr": pos_fdr,
            "positive_selection_neg_log10_fdr": "" if pos_y is None else f"{pos_y:.6g}",
            "significant_positive_selection": row.get("significant_positive_selection", "")
        })

    negative_plot = PLOTS_DIR / f"{safe_name}.negative_selection_volcano.svg"
    positive_plot = PLOTS_DIR / f"{safe_name}.positive_selection_volcano.svg"

    svg_scatter(
        negative_points,
        f"{contrast_name}: Negative Selection",
        "MAGeCK negative-selection LFC",
        "-log10(FDR)",
        negative_plot,
        "significant_negative_selection"
    )

    svg_scatter(
        positive_points,
        f"{contrast_name}: Positive Selection",
        "MAGeCK positive-selection LFC",
        "-log10(FDR)",
        positive_plot,
        "significant_positive_selection"
    )

    plot_manifest.append({
        "contrast_name": contrast_name,
        "plot_type": "negative_selection_volcano",
        "path": str(negative_plot)
    })
    plot_manifest.append({
        "contrast_name": contrast_name,
        "plot_type": "positive_selection_volcano",
        "path": str(positive_plot)
    })

summary_plot = PLOTS_DIR / "significant_hits_by_contrast.svg"
svg_bar_chart(summary_rows, summary_plot)

plot_manifest.append({
    "contrast_name": "all",
    "plot_type": "significant_hits_by_contrast",
    "path": str(summary_plot)
})

write_tsv(
    OUTDIR / "volcano_plot_data.tsv",
    volcano_data_rows,
    [
        "contrast_name",
        "gene",
        "negative_selection_lfc",
        "negative_selection_fdr",
        "negative_selection_neg_log10_fdr",
        "significant_negative_selection",
        "positive_selection_lfc",
        "positive_selection_fdr",
        "positive_selection_neg_log10_fdr",
        "significant_positive_selection"
    ]
)

write_tsv(
    OUTDIR / "plot_manifest.tsv",
    plot_manifest,
    ["contrast_name", "plot_type", "path"]
)

summary = {
    "input_gene_summary": str(GENE_SUMMARY),
    "input_summary_by_contrast": str(SUMMARY_BY_CONTRAST),
    "contrast_count": len(contrast_names),
    "plot_count": len(plot_manifest),
    "outputs": {
        "plot_manifest": str(OUTDIR / "plot_manifest.tsv"),
        "volcano_plot_data": str(OUTDIR / "volcano_plot_data.tsv"),
        "plots_dir": str(PLOTS_DIR),
        "html_report": str(OUTDIR / "plot_report.html")
    }
}

with (OUTDIR / "plot_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

summary_html_rows = []
for row in summary_rows:
    summary_html_rows.append(
        "<tr>"
        f"<td>{html_escape(row['contrast_name'])}</td>"
        f"<td>{html_escape(row['tested_genes'])}</td>"
        f"<td>{html_escape(row['significant_negative_selection_hits'])}</td>"
        f"<td>{html_escape(row['significant_positive_selection_hits'])}</td>"
        "</tr>"
    )

plot_sections = []
for contrast_name in contrast_names:
    safe_name = clean_label(contrast_name)
    plot_sections.append(
        f"""
        <section>
          <h2>{html_escape(contrast_name)}</h2>
          <div class="grid">
            <figure>
              <figcaption>Negative selection</figcaption>
              <img src="plots/{safe_name}.negative_selection_volcano.svg" alt="{html_escape(contrast_name)} negative-selection volcano plot">
            </figure>
            <figure>
              <figcaption>Positive selection</figcaption>
              <img src="plots/{safe_name}.positive_selection_volcano.svg" alt="{html_escape(contrast_name)} positive-selection volcano plot">
            </figure>
          </div>
        </section>
        """
    )

top_hit_rows_html = []
for row in top_rows[:30]:
    top_hit_rows_html.append(
        "<tr>"
        f"<td>{html_escape(row.get('contrast_name', ''))}</td>"
        f"<td>{html_escape(row.get('direction', ''))}</td>"
        f"<td>{html_escape(row.get('top_rank', ''))}</td>"
        f"<td>{html_escape(row.get('gene', ''))}</td>"
        f"<td>{html_escape(row.get('fdr', ''))}</td>"
        f"<td>{html_escape(row.get('lfc', ''))}</td>"
        "</tr>"
    )

pathway_rows_html = []
for row in pathway_rows[:20]:
    pathway_rows_html.append(
        "<tr>"
        f"<td>{html_escape(row.get('contrast_name', ''))}</td>"
        f"<td>{html_escape(row.get('direction', ''))}</td>"
        f"<td>{html_escape(row.get('gene_set', ''))}</td>"
        f"<td>{html_escape(row.get('overlap_count', ''))}</td>"
        f"<td>{html_escape(row.get('fold_enrichment', ''))}</td>"
        f"<td>{html_escape(row.get('fdr', ''))}</td>"
        "</tr>"
    )

pathway_section = ""
if pathway_rows_html:
    pathway_section = f"""
    <h2>Significant Pathway Enrichments</h2>
    <table>
      <thead>
        <tr>
          <th>Contrast</th>
          <th>Direction</th>
          <th>Gene set</th>
          <th>Overlap</th>
          <th>Fold enrichment</th>
          <th>FDR</th>
        </tr>
      </thead>
      <tbody>
        {''.join(pathway_rows_html)}
      </tbody>
    </table>
    """

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR Screen Plots</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.4; color: #222; }}
    table {{ border-collapse: collapse; margin-top: 1rem; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.55rem; text-align: left; }}
    th {{ background: #f2f2f2; }}
    .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 1.2rem; }}
    figure {{ margin: 0; }}
    figcaption {{ font-weight: 700; margin-bottom: 0.35rem; }}
    img {{ width: 100%; max-width: 980px; border: 1px solid #ddd; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>CRISPR Screen Plots</h1>

  <h2>Significant Hits by Contrast</h2>
  <img src="plots/significant_hits_by_contrast.svg" alt="Significant CRISPR hits by contrast">

  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Tested genes</th>
        <th>Negative-selection hits</th>
        <th>Positive-selection hits</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_html_rows)}
    </tbody>
  </table>

  {''.join(plot_sections)}

  <h2>Top Ranked Hits</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Direction</th>
        <th>Rank</th>
        <th>Gene</th>
        <th>FDR</th>
        <th>LFC</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_hit_rows_html)}
    </tbody>
  </table>

  {pathway_section}

  <h2>Output Files</h2>
  <ul>
    <li><a href="plot_manifest.tsv">plot_manifest.tsv</a></li>
    <li><a href="volcano_plot_data.tsv">volcano_plot_data.tsv</a></li>
    <li><a href="plot_summary.json">plot_summary.json</a></li>
    <li><a href="plots/significant_hits_by_contrast.svg">significant_hits_by_contrast.svg</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "plot_report.html").write_text(html, encoding="utf-8")

print(f"Created CRISPR screen plots for {len(contrast_names)} contrast(s).")
print(f"Plots written: {len(plot_manifest)}")
print(f"Outputs written to: {OUTDIR}")