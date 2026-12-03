#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("gene_set_enrichment")
OUTDIR.mkdir(parents=True, exist_ok=True)

RIP_ANALYSIS_DIR = Path("rip_enrichment_analysis")
RIP_CONTRAST_SUMMARY = RIP_ANALYSIS_DIR / "contrast_summary.tsv"
ENRICHED_RNA_SUMMARY_DIR = Path("summarize_enriched_rnas")

ALL_ENRICHMENT_OUT = OUTDIR / "all_gene_set_enrichment.tsv"
SIGNIFICANT_ENRICHMENT_OUT = OUTDIR / "significant_gene_set_enrichment.tsv"
CONTRAST_SUMMARY_OUT = OUTDIR / "contrast_gene_set_summary.tsv"
TOP_GENE_SETS_OUT = OUTDIR / "top_gene_sets.tsv"
SUMMARY_JSON_OUT = OUTDIR / "gene_set_enrichment_summary.json"
REPORT_HTML_OUT = OUTDIR / "report_index.html"
ISSUES_OUT = OUTDIR / "gene_set_enrichment_issues.csv"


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
                "item": "gene_set_enrichment",
                "message": "No issues found"
            })


def fail(message, item="gene_set_enrichment"):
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


def sanitize_name(value):
    cleaned = []
    for char in str(value):
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    name = "".join(cleaned).strip("_")
    return name or "contrast"


def read_gmt(path):
    gene_sets = []

    with path.open("r", encoding="utf-8-sig") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                fail(f"GMT line {line_number} must contain name, description, and genes", str(path))

            name = parts[0].strip()
            description = parts[1].strip()
            members = [part.strip() for part in parts[2:] if part.strip()]

            if not name:
                fail(f"GMT line {line_number} has empty gene-set name", str(path))

            if not members:
                fail(f"GMT line {line_number} has no gene-set members", str(path))

            gene_sets.append({
                "gene_set": name,
                "description": description,
                "members": sorted(set(members))
            })

    if not gene_sets:
        fail(f"No gene sets found in GMT file: {path}", str(path))

    return gene_sets


def log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def logsumexp(values):
    finite = [value for value in values if math.isfinite(value)]
    if not finite:
        return float("-inf")

    max_value = max(finite)
    return max_value + math.log(sum(math.exp(value - max_value) for value in finite))


def hypergeom_right_tail(population_size, success_count, draw_count, observed_overlap):
    if population_size <= 0:
        return 1.0

    if success_count < 0 or draw_count < 0 or observed_overlap < 0:
        return 1.0

    if success_count > population_size or draw_count > population_size:
        return 1.0

    max_overlap = min(success_count, draw_count)

    if observed_overlap > max_overlap:
        return 1.0

    min_overlap = max(0, draw_count - (population_size - success_count))
    start = max(observed_overlap, min_overlap)

    denominator = log_comb(population_size, draw_count)

    terms = []
    for k in range(start, max_overlap + 1):
        terms.append(
            log_comb(success_count, k)
            + log_comb(population_size - success_count, draw_count - k)
            - denominator
        )

    pvalue = math.exp(logsumexp(terms))
    return min(max(pvalue, 0.0), 1.0)


def bh_adjust(pvalues):
    indexed = [
        (idx, p if p is not None and math.isfinite(p) else 1.0)
        for idx, p in enumerate(pvalues)
    ]

    indexed.sort(key=lambda item: item[1])

    adjusted = [1.0] * len(indexed)
    running = 1.0
    total = len(indexed)

    for rank_from_end, (idx, pvalue) in enumerate(reversed(indexed), start=1):
        rank = total - rank_from_end + 1
        value = min(running, pvalue * total / rank)
        running = value
        adjusted[idx] = min(value, 1.0)

    return adjusted


def build_gene_maps(result_rows):
    id_to_name = {}
    name_to_ids = {}

    for row in result_rows:
        gene_id = (row.get("gene_id") or "").strip()
        gene_name = (row.get("gene_name") or "").strip()

        if not gene_id:
            continue

        id_to_name[gene_id] = gene_name

        if gene_name:
            name_to_ids.setdefault(gene_name, set()).add(gene_id)

    return id_to_name, name_to_ids


def map_gene_set_members(members, background_ids, name_to_ids):
    mapped = set()

    for member in members:
        if member in background_ids:
            mapped.add(member)
            continue

        if member in name_to_ids:
            mapped.update(name_to_ids[member])

    return mapped & background_ids


def draw_top_enrichment_svg(path, title, rows):
    width = 1000
    height = 520
    left = 260
    right = 60
    top = 60
    bottom = 60
    plot_width = width - left - right
    plot_height = height - top - bottom

    selected = rows[:15]
    values = []

    for row in selected:
        padj = parse_float(row.get("padj"), 1.0)
        values.append(-math.log10(max(padj, 1e-300)))

    max_value = max(values + [1.0])
    bar_height = plot_height / max(len(selected), 1) * 0.65
    step = plot_height / max(len(selected), 1)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-family="Arial" font-size="18">{html.escape(title)}</text>',
        f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="#333"/>',
        f'<text x="{left + plot_width / 2}" y="{height - 18}" text-anchor="middle" font-family="Arial" font-size="13">-log10 adjusted p-value</text>'
    ]

    for i, row in enumerate(selected):
        value = values[i]
        x = left
        y = top + i * step + (step - bar_height) / 2
        width_value = 0 if max_value == 0 else value / max_value * plot_width

        label = row.get("gene_set", "")
        overlap = row.get("overlap_size", "")

        parts.append(f'<rect x="{x}" y="{y:.2f}" width="{width_value:.2f}" height="{bar_height:.2f}" fill="#4C78A8"/>')
        parts.append(f'<text x="{left - 8}" y="{y + bar_height / 2 + 4:.2f}" text-anchor="end" font-family="Arial" font-size="11">{html.escape(label)}</text>')
        parts.append(f'<text x="{x + width_value + 5:.2f}" y="{y + bar_height / 2 + 4:.2f}" font-family="Arial" font-size="10">overlap {html.escape(str(overlap))}</text>')

    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


inputs = read_input_json()
gene_sets_path = Path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))
fdr_threshold = float(get_input_value(inputs, "FDR_THRESHOLD", 0.05))

if not RIP_CONTRAST_SUMMARY.exists():
    fail(f"RIP enrichment contrast summary does not exist: {RIP_CONTRAST_SUMMARY}", str(RIP_CONTRAST_SUMMARY))

if not gene_sets_path.exists():
    fail(f"Gene set GMT file does not exist: {gene_sets_path}", str(gene_sets_path))

if fdr_threshold <= 0 or fdr_threshold > 1:
    fail("FDR_THRESHOLD must be > 0 and <= 1", "FDR_THRESHOLD")

gene_sets = read_gmt(gene_sets_path)
contrast_rows, contrast_fields = read_tsv_rows(RIP_CONTRAST_SUMMARY)

if "contrast_name" not in contrast_fields:
    fail("rip_enrichment_analysis/contrast_summary.tsv must contain contrast_name", str(RIP_CONTRAST_SUMMARY))

if "results" not in contrast_fields:
    fail("rip_enrichment_analysis/contrast_summary.tsv must contain results", str(RIP_CONTRAST_SUMMARY))

all_enrichment_rows = []
warnings = []

for contrast in contrast_rows:
    contrast_name = (contrast.get("contrast_name") or "").strip()
    results_path = Path((contrast.get("results") or "").strip())

    if not contrast_name:
        continue

    if not results_path.exists():
        warnings.append({
            "level": "WARNING",
            "item": contrast_name,
            "message": f"Full RIP enrichment result table not found: {results_path}"
        })
        continue

    result_rows, result_fields = read_tsv_rows(results_path)

    required = {"gene_id", "gene_name", "significant", "direction"}
    missing = required - set(result_fields)

    if missing:
        fail(
            f"RIP enrichment results for {contrast_name} missing columns: "
            + ", ".join(sorted(missing)),
            str(results_path)
        )

    id_to_name, name_to_ids = build_gene_maps(result_rows)
    background_ids = set(id_to_name)

    all_significant = {
        (row.get("gene_id") or "").strip()
        for row in result_rows
        if (row.get("significant") or "").strip().lower() == "yes"
    } & background_ids

    enriched_numerator = {
        (row.get("gene_id") or "").strip()
        for row in result_rows
        if (row.get("significant") or "").strip().lower() == "yes"
        and (row.get("direction") or "").strip().lower() == "enriched_in_numerator"
    } & background_ids

    enriched_denominator = {
        (row.get("gene_id") or "").strip()
        for row in result_rows
        if (row.get("significant") or "").strip().lower() == "yes"
        and (row.get("direction") or "").strip().lower() == "enriched_in_denominator"
    } & background_ids

    query_sets = [
        ("all_significant", all_significant),
        ("enriched_in_numerator", enriched_numerator),
        ("enriched_in_denominator", enriched_denominator)
    ]

    for test_subset, query_ids in query_sets:
        if not query_ids:
            continue

        for gene_set in gene_sets:
            mapped_members = map_gene_set_members(
                gene_set["members"],
                background_ids,
                name_to_ids
            )

            if not mapped_members:
                continue

            overlap_ids = sorted(query_ids & mapped_members)

            pvalue = hypergeom_right_tail(
                population_size=len(background_ids),
                success_count=len(mapped_members),
                draw_count=len(query_ids),
                observed_overlap=len(overlap_ids)
            )

            overlap_names = [
                id_to_name.get(gene_id, "")
                for gene_id in overlap_ids
                if id_to_name.get(gene_id, "")
            ]

            all_enrichment_rows.append({
                "contrast_name": contrast_name,
                "test_subset": test_subset,
                "gene_set": gene_set["gene_set"],
                "description": gene_set["description"],
                "background_genes": len(background_ids),
                "set_size_in_background": len(mapped_members),
                "query_size": len(query_ids),
                "overlap_size": len(overlap_ids),
                "overlap_gene_ids": ",".join(overlap_ids),
                "overlap_gene_names": ",".join(overlap_names),
                "pvalue": pvalue,
                "padj": None,
                "significant": None
            })

pvalues = [parse_float(row["pvalue"], 1.0) for row in all_enrichment_rows]
adjusted = bh_adjust(pvalues)

for row, padj in zip(all_enrichment_rows, adjusted):
    row["padj"] = padj
    row["significant"] = "yes" if padj <= fdr_threshold and int(row["overlap_size"]) > 0 else "no"

all_enrichment_rows.sort(
    key=lambda row: (
        row["padj"] if row["padj"] is not None else 1.0,
        row["pvalue"] if row["pvalue"] is not None else 1.0,
        -int(row["overlap_size"])
    )
)

enrichment_fields = [
    "contrast_name",
    "test_subset",
    "gene_set",
    "description",
    "background_genes",
    "set_size_in_background",
    "query_size",
    "overlap_size",
    "overlap_gene_ids",
    "overlap_gene_names",
    "pvalue",
    "padj",
    "significant"
]

write_tsv(ALL_ENRICHMENT_OUT, all_enrichment_rows, enrichment_fields)

significant_rows = [
    row for row in all_enrichment_rows
    if row.get("significant") == "yes"
]

write_tsv(SIGNIFICANT_ENRICHMENT_OUT, significant_rows, enrichment_fields)
write_tsv(TOP_GENE_SETS_OUT, all_enrichment_rows[:30], enrichment_fields)

contrast_summary = []

for contrast in contrast_rows:
    contrast_name = (contrast.get("contrast_name") or "").strip()
    if not contrast_name:
        continue

    contrast_enrichment = [
        row for row in all_enrichment_rows
        if row["contrast_name"] == contrast_name
    ]

    contrast_significant = [
        row for row in contrast_enrichment
        if row["significant"] == "yes"
    ]

    top_sets = [
        row["gene_set"]
        for row in contrast_significant[:10]
    ]

    contrast_summary.append({
        "contrast_name": contrast_name,
        "tested_gene_sets": len(contrast_enrichment),
        "significant_gene_sets": len(contrast_significant),
        "significant_all_significant": sum(
            1 for row in contrast_significant
            if row["test_subset"] == "all_significant"
        ),
        "significant_enriched_in_numerator": sum(
            1 for row in contrast_significant
            if row["test_subset"] == "enriched_in_numerator"
        ),
        "significant_enriched_in_denominator": sum(
            1 for row in contrast_significant
            if row["test_subset"] == "enriched_in_denominator"
        ),
        "top_gene_sets": ",".join(top_sets)
    })

contrast_summary_fields = [
    "contrast_name",
    "tested_gene_sets",
    "significant_gene_sets",
    "significant_all_significant",
    "significant_enriched_in_numerator",
    "significant_enriched_in_denominator",
    "top_gene_sets"
]

write_tsv(CONTRAST_SUMMARY_OUT, contrast_summary, contrast_summary_fields)

plot_paths = []

for contrast in contrast_summary:
    contrast_name = contrast["contrast_name"]
    rows = [
        row for row in all_enrichment_rows
        if row["contrast_name"] == contrast_name
        and row["test_subset"] == "all_significant"
    ]

    if not rows:
        rows = [
            row for row in all_enrichment_rows
            if row["contrast_name"] == contrast_name
        ]

    plot_path = OUTDIR / f"{sanitize_name(contrast_name)}_top_gene_sets.svg"
    draw_top_enrichment_svg(
        plot_path,
        f"Top gene sets: {contrast_name}",
        rows
    )
    plot_paths.append(plot_path)

global_plot_path = OUTDIR / "top_gene_sets_overall.svg"
draw_top_enrichment_svg(
    global_plot_path,
    "Top RIP-seq gene-set enrichment results",
    all_enrichment_rows
)

summary = {
    "status": "WARNING" if warnings else "PASS",
    "gene_sets_file": str(gene_sets_path),
    "gene_sets_loaded": len(gene_sets),
    "contrast_count": len(contrast_summary),
    "enrichment_tests": len(all_enrichment_rows),
    "significant_enrichment_tests": len(significant_rows),
    "fdr_threshold": fdr_threshold,
    "outputs": {
        "all_gene_set_enrichment": str(ALL_ENRICHMENT_OUT),
        "significant_gene_set_enrichment": str(SIGNIFICANT_ENRICHMENT_OUT),
        "contrast_gene_set_summary": str(CONTRAST_SUMMARY_OUT),
        "top_gene_sets": str(TOP_GENE_SETS_OUT),
        "top_gene_sets_overall_plot": str(global_plot_path),
        "report_index": str(REPORT_HTML_OUT)
    }
}

with SUMMARY_JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues(warnings)

top_html_rows = []
for row in all_enrichment_rows[:20]:
    top_html_rows.append(
        "<tr>"
        f"<td>{html.escape(row['contrast_name'])}</td>"
        f"<td>{html.escape(row['test_subset'])}</td>"
        f"<td>{html.escape(row['gene_set'])}</td>"
        f"<td>{row['overlap_size']}</td>"
        f"<td>{row['query_size']}</td>"
        f"<td>{row['set_size_in_background']}</td>"
        f"<td>{format_value(row['pvalue'])}</td>"
        f"<td>{format_value(row['padj'])}</td>"
        "</tr>"
    )

plot_links = []
plot_links.append(f'<li><a href="{global_plot_path.name}">Top gene sets overall</a></li>')

for plot_path in plot_paths:
    plot_links.append(f'<li><a href="{plot_path.name}">{html.escape(plot_path.stem)}</a></li>')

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
  <title>RIP-seq gene set enrichment</title>
</head>
<body>
  <h1>RIP-seq gene set enrichment</h1>
  <p>
    Over-representation analysis of RIP-enriched RNAs against supplied gene sets.
    Each contrast uses its own tested genes as background.
  </p>

  <h2>Summary</h2>
  <ul>
    <li>Status: <code>{summary['status']}</code></li>
    <li>Gene sets loaded: <code>{summary['gene_sets_loaded']}</code></li>
    <li>Contrasts: <code>{summary['contrast_count']}</code></li>
    <li>Enrichment tests: <code>{summary['enrichment_tests']}</code></li>
    <li>Significant enrichment tests: <code>{summary['significant_enrichment_tests']}</code></li>
    <li>FDR threshold: <code>{summary['fdr_threshold']}</code></li>
  </ul>

  {warning_html}

  <h2>Plots</h2>
  <ul>
    {''.join(plot_links)}
  </ul>

  <h2>Tables</h2>
  <ul>
    <li><a href="all_gene_set_enrichment.tsv">All gene-set enrichment results</a></li>
    <li><a href="significant_gene_set_enrichment.tsv">Significant gene-set enrichment results</a></li>
    <li><a href="contrast_gene_set_summary.tsv">Contrast gene-set summary</a></li>
    <li><a href="top_gene_sets.tsv">Top gene sets</a></li>
    <li><a href="gene_set_enrichment_summary.json">JSON summary</a></li>
  </ul>

  <h2>Top Enrichment Results</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>contrast</th>
      <th>subset</th>
      <th>gene set</th>
      <th>overlap</th>
      <th>query size</th>
      <th>set size</th>
      <th>p-value</th>
      <th>adjusted p-value</th>
    </tr>
    {''.join(top_html_rows)}
  </table>
</body>
</html>
"""

REPORT_HTML_OUT.write_text(report_html, encoding="utf-8")

print("RIP-seq gene set enrichment complete.")
print(f"Gene sets loaded: {len(gene_sets)}")
print(f"Enrichment tests: {len(all_enrichment_rows)}")
print(f"Significant tests: {len(significant_rows)}")
print(f"Outputs written to: {OUTDIR}")