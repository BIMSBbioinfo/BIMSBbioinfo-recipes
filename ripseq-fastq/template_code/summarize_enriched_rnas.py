#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("summarize_enriched_rnas")
OUTDIR.mkdir(parents=True, exist_ok=True)

RIP_ANALYSIS_DIR = Path("rip_enrichment_analysis")
CONTRAST_SUMMARY_PATH = RIP_ANALYSIS_DIR / "contrast_summary.tsv"
GENE_METADATA_PATH = Path("standardize_rip_count_matrix/gene_metadata.tsv")

ALL_SIGNIFICANT_OUT = OUTDIR / "all_significant_enriched_rnas.tsv"
RNA_SUMMARY_OUT = OUTDIR / "enriched_rna_summary.tsv"
CONTRAST_DIRECTION_OUT = OUTDIR / "contrast_direction_summary.tsv"
TOP_RNAS_OUT = OUTDIR / "top_enriched_rnas.tsv"
EXPECTED_RECOVERY_OUT = OUTDIR / "expected_enriched_rna_recovery.tsv"
SUMMARY_JSON_OUT = OUTDIR / "enriched_rna_summary.json"
REPORT_HTML_OUT = OUTDIR / "report_index.html"
ISSUES_OUT = OUTDIR / "summary_issues.csv"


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
                "item": "summarize_enriched_rnas",
                "message": "No issues found"
            })


def fail(message, item="summarize_enriched_rnas"):
    write_issues([{
        "level": "ERROR",
        "item": item,
        "message": message
    }])
    raise SystemExit(message)


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv_rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            fail(f"File has no header: {path}", str(path))
        return list(reader), list(reader.fieldnames)


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: format_value(row.get(field, ""))
                for field in fields
            })


def parse_float(value, default=None):
    if value is None:
        return default

    text = str(value).strip()
    if text == "":
        return default

    try:
        parsed = float(text)
    except ValueError:
        return default

    if not math.isfinite(parsed):
        return default

    return parsed


def format_value(value):
    if value is None:
        return ""
    if isinstance(value, float):
        if not math.isfinite(value):
            return ""
        return f"{value:.6g}"
    return str(value)


def load_gene_metadata(path):
    if not path.exists():
        return {}

    rows, fields = read_tsv_rows(path)

    if "gene_id" not in fields:
        return {}

    metadata = {}

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        metadata[gene_id] = {
            key: (row.get(key) or "").strip()
            for key in fields
        }

    return metadata


def best_identifier(row):
    gene_name = (row.get("gene_name") or "").strip()
    gene_id = (row.get("gene_id") or "").strip()
    return gene_name or gene_id


def normalized_direction(direction):
    direction = (direction or "").strip().lower()

    if direction in ("enriched_in_numerator", "numerator", "up", "positive"):
        return "enriched_in_numerator"

    if direction in ("enriched_in_denominator", "denominator", "down", "negative"):
        return "enriched_in_denominator"

    return direction or "unknown"


def load_expected_rows(path):
    if not path.exists():
        return [], []

    rows, fields = read_tsv_rows(path)

    if "gene_id" not in fields and "gene_name" not in fields:
        return [], fields

    cleaned = []

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        gene_name = (row.get("gene_name") or "").strip()

        if not gene_id and not gene_name:
            continue

        contrast_name = (
            row.get("contrast_name")
            or row.get("expected_contrast")
            or row.get("contrast")
            or ""
        )

        direction = (
            row.get("direction")
            or row.get("expected_direction")
            or row.get("expected_enrichment")
            or ""
        )

        cleaned.append({
            "gene_id": gene_id,
            "gene_name": gene_name,
            "contrast_name": str(contrast_name).strip(),
            "expected_direction": normalized_direction(direction),
            "label": (row.get("label") or row.get("category") or row.get("note") or "").strip()
        })

    return cleaned, fields


def draw_bar_svg(path, title, labels, values, color):
    width = 900
    height = 420
    left = 90
    right = 40
    top = 60
    bottom = 110
    plot_width = width - left - right
    plot_height = height - top - bottom

    max_value = max(values + [1])
    step = plot_width / max(len(values), 1)
    bar_width = step * 0.65

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="18">{html.escape(title)}</text>',
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="#333"/>'
    ]

    for i, (label, value) in enumerate(zip(labels, values)):
        x = left + i * step + (step - bar_width) / 2
        bar_height = 0 if max_value == 0 else value / max_value * plot_height
        y = top + plot_height - bar_height

        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')
        parts.append(f'<text x="{x + bar_width / 2:.2f}" y="{y - 6:.2f}" text-anchor="middle" font-family="Arial" font-size="11">{value}</text>')
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f},{top + plot_height + 18})" '
            f'font-family="Arial" font-size="11">{html.escape(label)}</text>'
        )

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


if not RIP_ANALYSIS_DIR.exists():
    fail(f"RIP enrichment analysis folder does not exist: {RIP_ANALYSIS_DIR}", str(RIP_ANALYSIS_DIR))

if not CONTRAST_SUMMARY_PATH.exists():
    fail(f"RIP enrichment contrast summary does not exist: {CONTRAST_SUMMARY_PATH}", str(CONTRAST_SUMMARY_PATH))

inputs = read_input_json()
expected_path = Path(get_input_value(inputs, "EXPECTED_ENRICHED_RNAS", "input/reference/expected_enriched_rnas.tsv"))

contrast_summary_rows, contrast_summary_fields = read_tsv_rows(CONTRAST_SUMMARY_PATH)

if "contrast_name" not in contrast_summary_fields:
    fail("contrast_summary.tsv must contain contrast_name column", str(CONTRAST_SUMMARY_PATH))

gene_metadata = load_gene_metadata(GENE_METADATA_PATH)

all_significant = []
warnings = []

for contrast in contrast_summary_rows:
    contrast_name = (contrast.get("contrast_name") or "").strip()
    significant_path_text = (contrast.get("significant_results") or "").strip()

    if not contrast_name:
        continue

    if significant_path_text:
        significant_path = Path(significant_path_text)
    else:
        significant_path = RIP_ANALYSIS_DIR / contrast_name / "significant_rip_enrichment_results.tsv"

    if not significant_path.exists():
        warnings.append({
            "level": "WARNING",
            "item": contrast_name,
            "message": f"Significant results file not found: {significant_path}"
        })
        continue

    rows, fields = read_tsv_rows(significant_path)

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        metadata = gene_metadata.get(gene_id, {})

        merged = dict(row)
        merged["contrast_name"] = (merged.get("contrast_name") or contrast_name).strip()
        merged["gene_name"] = (merged.get("gene_name") or metadata.get("gene_name") or "").strip()
        merged["gene_biotype"] = (merged.get("gene_biotype") or metadata.get("gene_biotype") or "").strip()
        merged["category"] = (merged.get("category") or metadata.get("category") or "").strip()
        merged["direction"] = normalized_direction(merged.get("direction"))
        merged["log2_fold_change"] = parse_float(merged.get("log2_fold_change"), 0.0)
        merged["pvalue"] = parse_float(merged.get("pvalue"), 1.0)
        merged["padj"] = parse_float(merged.get("padj"), 1.0)

        all_significant.append(merged)

significant_fields = [
    "gene_id",
    "gene_name",
    "gene_biotype",
    "category",
    "contrast_name",
    "variable",
    "numerator",
    "denominator",
    "subset_variable",
    "subset_value",
    "numerator_mean_normalized_count",
    "denominator_mean_normalized_count",
    "log2_fold_change",
    "pvalue",
    "padj",
    "direction",
    "test_method"
]

all_significant.sort(
    key=lambda row: (
        row.get("padj", 1.0),
        row.get("pvalue", 1.0),
        -abs(row.get("log2_fold_change", 0.0))
    )
)

write_tsv(ALL_SIGNIFICANT_OUT, all_significant, significant_fields)

summary_by_gene = {}

for row in all_significant:
    gene_id = row["gene_id"]

    if gene_id not in summary_by_gene:
        summary_by_gene[gene_id] = {
            "gene_id": gene_id,
            "gene_name": row.get("gene_name", ""),
            "gene_biotype": row.get("gene_biotype", ""),
            "category": row.get("category", ""),
            "significant_contrast_count": 0,
            "contrasts": [],
            "directions": [],
            "best_padj": 1.0,
            "best_pvalue": 1.0,
            "max_abs_log2_fold_change": 0.0,
            "mean_abs_log2_fold_change": 0.0,
            "sum_abs_log2_fold_change": 0.0
        }

    item = summary_by_gene[gene_id]
    log2fc = abs(parse_float(row.get("log2_fold_change"), 0.0))
    padj = parse_float(row.get("padj"), 1.0)
    pvalue = parse_float(row.get("pvalue"), 1.0)

    item["significant_contrast_count"] += 1
    item["contrasts"].append(row.get("contrast_name", ""))
    item["directions"].append(row.get("direction", ""))
    item["best_padj"] = min(item["best_padj"], padj)
    item["best_pvalue"] = min(item["best_pvalue"], pvalue)
    item["max_abs_log2_fold_change"] = max(item["max_abs_log2_fold_change"], log2fc)
    item["sum_abs_log2_fold_change"] += log2fc

summary_rows = []

for item in summary_by_gene.values():
    count = item["significant_contrast_count"]
    item["mean_abs_log2_fold_change"] = item["sum_abs_log2_fold_change"] / count if count else 0.0
    item["contrasts"] = ",".join(sorted(set(value for value in item["contrasts"] if value)))
    item["directions"] = ",".join(sorted(set(value for value in item["directions"] if value)))
    del item["sum_abs_log2_fold_change"]
    summary_rows.append(item)

summary_rows.sort(
    key=lambda row: (
        -int(row["significant_contrast_count"]),
        row["best_padj"],
        -row["max_abs_log2_fold_change"]
    )
)

rna_summary_fields = [
    "gene_id",
    "gene_name",
    "gene_biotype",
    "category",
    "significant_contrast_count",
    "contrasts",
    "directions",
    "best_padj",
    "best_pvalue",
    "max_abs_log2_fold_change",
    "mean_abs_log2_fold_change"
]

write_tsv(RNA_SUMMARY_OUT, summary_rows, rna_summary_fields)
write_tsv(TOP_RNAS_OUT, summary_rows[:25], rna_summary_fields)

contrast_direction_rows = []

for contrast in contrast_summary_rows:
    contrast_name = (contrast.get("contrast_name") or "").strip()
    contrast_rows = [
        row for row in all_significant
        if row.get("contrast_name") == contrast_name
    ]

    numerator_rows = [
        row for row in contrast_rows
        if row.get("direction") == "enriched_in_numerator"
    ]

    denominator_rows = [
        row for row in contrast_rows
        if row.get("direction") == "enriched_in_denominator"
    ]

    contrast_direction_rows.append({
        "contrast_name": contrast_name,
        "variable": contrast.get("variable", ""),
        "numerator": contrast.get("numerator", ""),
        "denominator": contrast.get("denominator", ""),
        "subset_variable": contrast.get("subset_variable", ""),
        "subset_value": contrast.get("subset_value", ""),
        "significant_rnas": len(contrast_rows),
        "enriched_in_numerator": len(numerator_rows),
        "enriched_in_denominator": len(denominator_rows),
        "top_numerator_rnas": ",".join(best_identifier(row) for row in numerator_rows[:10]),
        "top_denominator_rnas": ",".join(best_identifier(row) for row in denominator_rows[:10])
    })

contrast_direction_fields = [
    "contrast_name",
    "variable",
    "numerator",
    "denominator",
    "subset_variable",
    "subset_value",
    "significant_rnas",
    "enriched_in_numerator",
    "enriched_in_denominator",
    "top_numerator_rnas",
    "top_denominator_rnas"
]

write_tsv(CONTRAST_DIRECTION_OUT, contrast_direction_rows, contrast_direction_fields)

expected_rows, expected_fields = load_expected_rows(expected_path)
expected_recovery_rows = []

if expected_rows:
    significant_gene_ids = {row.get("gene_id", "") for row in all_significant if row.get("gene_id", "")}
    significant_gene_names = {row.get("gene_name", "") for row in all_significant if row.get("gene_name", "")}

    for expected in expected_rows:
        expected_gene_id = expected["gene_id"]
        expected_gene_name = expected["gene_name"]
        expected_contrast = expected["contrast_name"]
        expected_direction = expected["expected_direction"]

        matching_rows = []

        for row in all_significant:
            gene_match = (
                expected_gene_id and row.get("gene_id") == expected_gene_id
            ) or (
                expected_gene_name and row.get("gene_name") == expected_gene_name
            )

            if not gene_match:
                continue

            if expected_contrast and row.get("contrast_name") != expected_contrast:
                continue

            if expected_direction and expected_direction != "unknown" and row.get("direction") != expected_direction:
                continue

            matching_rows.append(row)

        expected_recovery_rows.append({
            "gene_id": expected_gene_id,
            "gene_name": expected_gene_name,
            "expected_contrast": expected_contrast,
            "expected_direction": expected_direction,
            "label": expected["label"],
            "recovered": "yes" if matching_rows else "no",
            "matched_contrasts": ",".join(sorted(set(row.get("contrast_name", "") for row in matching_rows))),
            "best_padj": min([parse_float(row.get("padj"), 1.0) for row in matching_rows], default=""),
            "max_abs_log2_fold_change": max([abs(parse_float(row.get("log2_fold_change"), 0.0)) for row in matching_rows], default="")
        })

expected_recovery_fields = [
    "gene_id",
    "gene_name",
    "expected_contrast",
    "expected_direction",
    "label",
    "recovered",
    "matched_contrasts",
    "best_padj",
    "max_abs_log2_fold_change"
]

write_tsv(EXPECTED_RECOVERY_OUT, expected_recovery_rows, expected_recovery_fields)

contrast_plot = OUTDIR / "significant_rnas_by_contrast.svg"
draw_bar_svg(
    contrast_plot,
    "Significant RIP-enriched RNAs by contrast",
    [row["contrast_name"] for row in contrast_direction_rows],
    [int(row["significant_rnas"]) for row in contrast_direction_rows],
    "#4C78A8"
)

direction_plot = OUTDIR / "enrichment_direction_by_contrast.svg"
draw_bar_svg(
    direction_plot,
    "RNAs enriched in numerator by contrast",
    [row["contrast_name"] for row in contrast_direction_rows],
    [int(row["enriched_in_numerator"]) for row in contrast_direction_rows],
    "#D95F02"
)

total_significant = len(all_significant)
unique_significant = len(summary_rows)
expected_recovered = sum(1 for row in expected_recovery_rows if row.get("recovered") == "yes")

summary = {
    "status": "WARNING" if warnings else "PASS",
    "contrast_count": len(contrast_summary_rows),
    "significant_rna_rows": total_significant,
    "unique_significant_rnas": unique_significant,
    "expected_rnas_checked": len(expected_recovery_rows),
    "expected_rnas_recovered": expected_recovered,
    "outputs": {
        "all_significant_enriched_rnas": str(ALL_SIGNIFICANT_OUT),
        "enriched_rna_summary": str(RNA_SUMMARY_OUT),
        "contrast_direction_summary": str(CONTRAST_DIRECTION_OUT),
        "top_enriched_rnas": str(TOP_RNAS_OUT),
        "expected_enriched_rna_recovery": str(EXPECTED_RECOVERY_OUT),
        "contrast_plot": str(contrast_plot),
        "direction_plot": str(direction_plot),
        "report_index": str(REPORT_HTML_OUT)
    }
}

with SUMMARY_JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues(warnings)

top_html_rows = []

for row in summary_rows[:20]:
    top_html_rows.append(
        "<tr>"
        f"<td>{html.escape(row['gene_id'])}</td>"
        f"<td>{html.escape(row['gene_name'])}</td>"
        f"<td>{html.escape(row['gene_biotype'])}</td>"
        f"<td>{html.escape(row['category'])}</td>"
        f"<td>{row['significant_contrast_count']}</td>"
        f"<td>{html.escape(row['contrasts'])}</td>"
        f"<td>{format_value(row['best_padj'])}</td>"
        f"<td>{format_value(row['max_abs_log2_fold_change'])}</td>"
        "</tr>"
    )

warning_html = ""
if warnings:
    warning_html = "<h2>Warnings</h2><ul>" + "".join(
        f"<li><strong>{html.escape(row['item'])}</strong>: {html.escape(row['message'])}</li>"
        for row in warnings
    ) + "</ul>"

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Summarized RIP-enriched RNAs</title>
</head>
<body>
  <h1>Summarized RIP-enriched RNAs</h1>
  <p>
    This report collects significant RIP-seq enrichment results across all contrasts,
    ranks recurrent enriched RNAs, and links compact output tables for downstream review.
  </p>

  <h2>Summary</h2>
  <ul>
    <li>Status: <code>{summary['status']}</code></li>
    <li>Contrasts: <code>{summary['contrast_count']}</code></li>
    <li>Significant RNA rows: <code>{summary['significant_rna_rows']}</code></li>
    <li>Unique significant RNAs: <code>{summary['unique_significant_rnas']}</code></li>
    <li>Expected RNAs checked: <code>{summary['expected_rnas_checked']}</code></li>
    <li>Expected RNAs recovered: <code>{summary['expected_rnas_recovered']}</code></li>
  </ul>

  {warning_html}

  <h2>Plots</h2>
  <ul>
    <li><a href="significant_rnas_by_contrast.svg">Significant RNAs by contrast</a></li>
    <li><a href="enrichment_direction_by_contrast.svg">Numerator-enriched RNAs by contrast</a></li>
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="all_significant_enriched_rnas.tsv">All significant enriched RNAs</a></li>
    <li><a href="enriched_rna_summary.tsv">Gene-level enriched RNA summary</a></li>
    <li><a href="contrast_direction_summary.tsv">Contrast direction summary</a></li>
    <li><a href="top_enriched_rnas.tsv">Top enriched RNAs</a></li>
    <li><a href="expected_enriched_rna_recovery.tsv">Expected enriched RNA recovery</a></li>
    <li><a href="enriched_rna_summary.json">JSON summary</a></li>
  </ul>

  <h2>Top Enriched RNAs</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>gene_id</th>
      <th>gene_name</th>
      <th>gene_biotype</th>
      <th>category</th>
      <th>significant contrasts</th>
      <th>contrasts</th>
      <th>best padj</th>
      <th>max abs log2FC</th>
    </tr>
    {''.join(top_html_rows)}
  </table>
</body>
</html>
"""

REPORT_HTML_OUT.write_text(report_html, encoding="utf-8")

print("Summarized RIP-enriched RNAs.")
print(f"Significant RNA rows: {total_significant}")
print(f"Unique significant RNAs: {unique_significant}")
print(f"Outputs written to: {OUTDIR}")