#!/usr/bin/env python3
# language: python

import csv
import json
import math
import re
from pathlib import Path
from html import escape


OUTDIR = Path("functional_gene_set_enrichment")
OUTDIR.mkdir(parents=True, exist_ok=True)

PADJ_THRESHOLD = 0.05
MIN_OVERLAP = 1

DEFAULT_GENE_SETS = "input/reference/gene_sets.gmt"


def sanitize_name(value):
    value = str(value or "").strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = re.sub(r"^_+|_+$", "", value)
    return value or "item"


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


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader]


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()

        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def first_existing(paths):
    for path in paths:
        path = Path(path)
        if path.exists():
            return path
    return None


def clean_gene(value):
    value = str(value or "").strip()
    return value


def parse_gene_sets(path):
    path = Path(path)

    if not path.exists():
        raise SystemExit(f"Gene set GMT file does not exist: {path}")

    gene_sets = []

    with path.open("r", encoding="utf-8-sig") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                raise SystemExit(
                    f"GMT line {line_number} has fewer than 3 columns: {path}"
                )

            name = parts[0].strip()
            description = parts[1].strip()
            genes = {clean_gene(gene) for gene in parts[2:] if clean_gene(gene)}

            if not name:
                raise SystemExit(f"GMT line {line_number} has an empty gene-set name")

            if not genes:
                continue

            gene_sets.append({
                "gene_set": name,
                "description": description,
                "genes": genes
            })

    if not gene_sets:
        raise SystemExit(f"No usable gene sets found in GMT file: {path}")

    return gene_sets


def collect_gene_universe():
    universe = {}
    candidate_paths = [
        "standardize_isoform_count_matrix/isoform_metadata.tsv",
        "validate_isoform_count_data/isoform_metadata.tsv",
        "build_isoform_count_matrix/isoform_metadata.tsv",
        "summarize_expressed_isoforms/gene_expression_summary.tsv",
        "standardize_isoform_count_matrix/standardized_isoform_counts.tsv",
        "validate_isoform_count_data/isoform_counts.tsv",
    ]

    for path in candidate_paths:
        rows = read_tsv(path)
        if not rows:
            continue

        for row in rows:
            gene_id = clean_gene(row.get("gene_id", ""))
            gene_name = clean_gene(row.get("gene_name", ""))

            if not gene_id:
                gene_id = clean_gene(
                    row.get("isoform_id", "") or
                    row.get("transcript_id", "") or
                    row.get("feature_id", "")
                )

            if not gene_id:
                continue

            if gene_id not in universe:
                universe[gene_id] = {
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "source": path
                }
            elif not universe[gene_id].get("gene_name") and gene_name:
                universe[gene_id]["gene_name"] = gene_name

    if not universe:
        raise SystemExit(
            "Could not define a gene universe from standardized isoform outputs."
        )

    return universe


def collect_genes_from_table(path, fallback_id_columns=None):
    fallback_id_columns = fallback_id_columns or [
        "gene_id",
        "gene",
        "gene_name",
        "feature_id",
        "isoform_id",
        "transcript_id",
    ]

    rows = read_tsv(path)
    genes = set()

    for row in rows:
        gene_id = ""
        for column in fallback_id_columns:
            if column in row and clean_gene(row.get(column)):
                gene_id = clean_gene(row.get(column))
                break

        if gene_id:
            genes.add(gene_id)

    return genes


def collect_query_gene_lists():
    queries = []

    expressed_path = Path("summarize_expressed_isoforms/expressed_isoforms.tsv")
    high_conf_path = Path("summarize_expressed_isoforms/high_confidence_expressed_isoforms.tsv")
    gene_summary_path = Path("summarize_expressed_isoforms/gene_expression_summary.tsv")

    expressed_genes = set()

    if expressed_path.exists():
        expressed_genes = collect_genes_from_table(expressed_path)
    elif gene_summary_path.exists():
        expressed_genes = collect_genes_from_table(gene_summary_path)

    if expressed_genes:
        queries.append({
            "query_name": "expressed_genes",
            "category": "expression",
            "contrast_name": "",
            "source": str(expressed_path if expressed_path.exists() else gene_summary_path),
            "genes": expressed_genes
        })

    high_conf_genes = set()

    if high_conf_path.exists():
        high_conf_genes = collect_genes_from_table(high_conf_path)

    if high_conf_genes:
        queries.append({
            "query_name": "high_confidence_expressed_genes",
            "category": "expression",
            "contrast_name": "",
            "source": str(high_conf_path),
            "genes": high_conf_genes
        })

    differential_isoform_by_contrast = {}
    differential_usage_by_contrast = {}

    die_dir = Path("differential_isoform_expression")
    die_summary = die_dir / "contrast_summary.tsv"

    if die_summary.exists():
        for row in read_tsv(die_summary):
            contrast_name = clean_gene(row.get("contrast_name", "contrast"))
            contrast_dir = die_dir / sanitize_name(contrast_name)
            significant_path = contrast_dir / "significant_isoform_results.tsv"

            genes = collect_genes_from_table(significant_path)
            differential_isoform_by_contrast[contrast_name] = genes

            queries.append({
                "query_name": f"differential_isoform_expression_{sanitize_name(contrast_name)}",
                "category": "differential_isoform_expression",
                "contrast_name": contrast_name,
                "source": str(significant_path),
                "genes": genes
            })

    dtu_dir = Path("differential_transcript_usage")
    dtu_summary = dtu_dir / "contrast_summary.tsv"

    if dtu_summary.exists():
        for row in read_tsv(dtu_summary):
            contrast_name = clean_gene(row.get("contrast_name", "contrast"))
            contrast_dir = dtu_dir / sanitize_name(contrast_name)
            significant_gene_path = contrast_dir / "significant_dtu_genes.tsv"
            significant_isoform_path = contrast_dir / "significant_isoform_usage_changes.tsv"

            genes = collect_genes_from_table(significant_gene_path)

            if not genes and significant_isoform_path.exists():
                genes = collect_genes_from_table(significant_isoform_path)

            differential_usage_by_contrast[contrast_name] = genes

            queries.append({
                "query_name": f"differential_transcript_usage_{sanitize_name(contrast_name)}",
                "category": "differential_transcript_usage",
                "contrast_name": contrast_name,
                "source": str(significant_gene_path),
                "genes": genes
            })

    all_contrasts = sorted(
        set(differential_isoform_by_contrast) |
        set(differential_usage_by_contrast)
    )

    for contrast_name in all_contrasts:
        combined = set()
        combined.update(differential_isoform_by_contrast.get(contrast_name, set()))
        combined.update(differential_usage_by_contrast.get(contrast_name, set()))

        queries.append({
            "query_name": f"combined_isoform_or_usage_{sanitize_name(contrast_name)}",
            "category": "combined_differential_isoform_usage",
            "contrast_name": contrast_name,
            "source": "differential_isoform_expression;differential_transcript_usage",
            "genes": combined
        })

    return queries


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, population_size, success_count, draw_count):
    if k <= 0:
        return 1.0

    max_i = min(success_count, draw_count)
    min_i = max(0, draw_count - (population_size - success_count))

    if k > max_i:
        return 0.0

    start = max(k, min_i)

    log_denom = log_choose(population_size, draw_count)
    log_terms = []

    for i in range(start, max_i + 1):
        log_prob = (
            log_choose(success_count, i) +
            log_choose(population_size - success_count, draw_count - i) -
            log_denom
        )
        log_terms.append(log_prob)

    if not log_terms:
        return 1.0

    max_log = max(log_terms)
    probability = math.exp(max_log) * sum(math.exp(term - max_log) for term in log_terms)

    return min(1.0, max(0.0, probability))


def bh_adjust(pvalues):
    indexed = [
        (index, pvalue)
        for index, pvalue in enumerate(pvalues)
        if pvalue is not None and not math.isnan(pvalue)
    ]

    adjusted = ["" for _ in pvalues]

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    running = 1.0

    for rank_from_end, (index, pvalue) in enumerate(reversed(indexed), start=1):
        rank = m - rank_from_end + 1
        value = min(running, pvalue * m / rank)
        running = value
        adjusted[index] = value

    return adjusted


def run_enrichment(query, gene_sets, universe):
    universe_genes = set(universe)
    query_genes = set(query["genes"]) & universe_genes

    rows = []
    pvalues = []

    population_size = len(universe_genes)
    draw_count = len(query_genes)

    for gene_set in gene_sets:
        set_genes = gene_set["genes"] & universe_genes
        success_count = len(set_genes)

        if success_count == 0:
            continue

        overlap = query_genes & set_genes
        overlap_size = len(overlap)

        if draw_count == 0:
            pvalue = 1.0
            expected = 0.0
            enrichment_ratio = ""
        else:
            pvalue = hypergeom_sf(
                overlap_size,
                population_size,
                success_count,
                draw_count
            )
            expected = draw_count * success_count / population_size
            enrichment_ratio = (
                (overlap_size / expected)
                if expected > 0
                else ""
            )

        row = {
            "query_name": query["query_name"],
            "category": query["category"],
            "contrast_name": query["contrast_name"],
            "gene_set": gene_set["gene_set"],
            "description": gene_set["description"],
            "universe_size": population_size,
            "query_size": draw_count,
            "gene_set_size": success_count,
            "overlap_size": overlap_size,
            "expected_overlap": expected,
            "enrichment_ratio": enrichment_ratio,
            "pvalue": pvalue,
            "padj": "",
            "overlap_genes": ",".join(sorted(overlap)),
        }

        rows.append(row)
        pvalues.append(pvalue)

    adjusted = bh_adjust(pvalues)

    for row, padj in zip(rows, adjusted):
        row["padj"] = padj
        row["significant"] = (
            padj != "" and
            float(padj) < PADJ_THRESHOLD and
            int(row["overlap_size"]) >= MIN_OVERLAP
        )

    rows.sort(
        key=lambda row: (
            float(row["padj"]) if row["padj"] != "" else 1.0,
            -int(row["overlap_size"]),
            row["gene_set"]
        )
    )

    return rows


def format_value(value):
    if isinstance(value, float):
        if math.isnan(value):
            return ""
        return f"{value:.6g}"
    return value


def normalize_rows_for_write(rows, fieldnames):
    normalized = []

    for row in rows:
        normalized_row = {}

        for field in fieldnames:
            value = row.get(field, "")
            normalized_row[field] = format_value(value)

        normalized.append(normalized_row)

    return normalized


def write_svg_barplot(path, title, rows):
    path = Path(path)

    plot_rows = [
        row for row in rows
        if row.get("padj") not in ("", None) and float(row["padj"]) > 0
    ]
    plot_rows = [
        row for row in plot_rows
        if int(row.get("overlap_size", 0)) > 0
    ]

    plot_rows.sort(
        key=lambda row: (
            float(row["padj"]),
            -int(row["overlap_size"])
        )
    )

    plot_rows = plot_rows[:20]

    width = 1100
    row_height = 32
    margin_left = 330
    margin_right = 80
    margin_top = 70
    margin_bottom = 60
    height = max(260, margin_top + margin_bottom + row_height * max(1, len(plot_rows)))
    plot_width = width - margin_left - margin_right

    if not plot_rows:
        svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">
  <rect width="100%" height="100%" fill="white"/>
  <text x="30" y="42" font-family="Arial" font-size="24" font-weight="bold">{escape(title)}</text>
  <text x="30" y="130" font-family="Arial" font-size="18" fill="#555">No enriched gene sets to plot.</text>
</svg>
"""
        path.write_text(svg, encoding="utf-8")
        return

    scores = [
        -math.log10(max(float(row["padj"]), 1e-300))
        for row in plot_rows
    ]
    max_score = max(scores) if scores else 1.0

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="30" y="42" font-family="Arial" font-size="24" font-weight="bold">{escape(title)}</text>',
        f'<text x="{margin_left}" y="{height - 25}" font-family="Arial" font-size="13" fill="#555">-log10 adjusted p-value</text>',
    ]

    for i, row in enumerate(plot_rows):
        y = margin_top + i * row_height
        score = scores[i]
        bar_width = int((score / max_score) * plot_width) if max_score > 0 else 0
        label = row["gene_set"]
        overlap = row["overlap_size"]

        lines.append(
            f'<text x="30" y="{y + 19}" font-family="Arial" font-size="13" fill="#222">{escape(label[:42])}</text>'
        )
        lines.append(
            f'<rect x="{margin_left}" y="{y}" width="{bar_width}" height="22" fill="#4C78A8"/>'
        )
        lines.append(
            f'<text x="{margin_left + bar_width + 8}" y="{y + 16}" font-family="Arial" font-size="12" fill="#333">overlap {overlap}</text>'
        )

    lines.append("</svg>")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


inputs = read_input_json()
gene_sets_path = Path(get_input_value(inputs, "GENE_SETS", DEFAULT_GENE_SETS))

gene_sets = parse_gene_sets(gene_sets_path)
universe = collect_gene_universe()
queries = collect_query_gene_lists()

if not queries:
    raise SystemExit(
        "No query gene lists found. Expected outputs from summarize_expressed_isoforms, "
        "differential_isoform_expression, or differential_transcript_usage."
    )

universe_rows = sorted(universe.values(), key=lambda row: row["gene_id"])
write_tsv(
    OUTDIR / "gene_universe.tsv",
    universe_rows,
    ["gene_id", "gene_name", "source"]
)

gene_set_rows = []
for gene_set in gene_sets:
    genes_in_universe = gene_set["genes"] & set(universe)
    gene_set_rows.append({
        "gene_set": gene_set["gene_set"],
        "description": gene_set["description"],
        "genes_total": len(gene_set["genes"]),
        "genes_in_universe": len(genes_in_universe),
        "genes": ",".join(sorted(genes_in_universe)),
    })

write_tsv(
    OUTDIR / "gene_set_summary.tsv",
    gene_set_rows,
    ["gene_set", "description", "genes_total", "genes_in_universe", "genes"]
)

query_summary_rows = []
enrichment_summary_rows = []
all_result_rows = []

result_fields = [
    "query_name",
    "category",
    "contrast_name",
    "gene_set",
    "description",
    "universe_size",
    "query_size",
    "gene_set_size",
    "overlap_size",
    "expected_overlap",
    "enrichment_ratio",
    "pvalue",
    "padj",
    "significant",
    "overlap_genes",
]

for query in queries:
    query_name = query["query_name"]
    query_dir = OUTDIR / sanitize_name(query_name)
    query_dir.mkdir(parents=True, exist_ok=True)

    query_genes = sorted(set(query["genes"]) & set(universe))
    missing_genes = sorted(set(query["genes"]) - set(universe))

    write_tsv(
        query_dir / "query_genes.tsv",
        [
            {
                "gene_id": gene_id,
                "gene_name": universe.get(gene_id, {}).get("gene_name", "")
            }
            for gene_id in query_genes
        ],
        ["gene_id", "gene_name"]
    )

    if missing_genes:
        write_tsv(
            query_dir / "query_genes_not_in_universe.tsv",
            [{"gene_id": gene_id} for gene_id in missing_genes],
            ["gene_id"]
        )

    results = run_enrichment(query, gene_sets, universe)

    significant = [
        row for row in results
        if row.get("significant") is True
    ]

    write_tsv(
        query_dir / "enrichment_results.tsv",
        normalize_rows_for_write(results, result_fields),
        result_fields
    )

    write_tsv(
        query_dir / "significant_enrichment.tsv",
        normalize_rows_for_write(significant, result_fields),
        result_fields
    )

    write_svg_barplot(
        query_dir / "top_enrichment.svg",
        f"Top enriched gene sets: {query_name}",
        results
    )

    report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Gene set enrichment: {escape(query_name)}</title>
</head>
<body>
  <h1>Gene set enrichment: {escape(query_name)}</h1>
  <p>Category: <code>{escape(query["category"])}</code></p>
  <p>Contrast: <code>{escape(query["contrast_name"])}</code></p>
  <ul>
    <li>Query genes in universe: <code>{len(query_genes)}</code></li>
    <li>Gene sets tested: <code>{len(results)}</code></li>
    <li>Significant gene sets: <code>{len(significant)}</code></li>
    <li>Adjusted p-value threshold: <code>{PADJ_THRESHOLD}</code></li>
  </ul>
  <h2>Plot</h2>
  <p><a href="top_enrichment.svg">Top enrichment plot</a></p>
  <h2>Tables</h2>
  <ul>
    <li><a href="query_genes.tsv">Query genes</a></li>
    <li><a href="enrichment_results.tsv">All enrichment results</a></li>
    <li><a href="significant_enrichment.tsv">Significant enrichment results</a></li>
  </ul>
</body>
</html>
"""
    (query_dir / "report.html").write_text(report_html, encoding="utf-8")

    query_summary_rows.append({
        "query_name": query_name,
        "category": query["category"],
        "contrast_name": query["contrast_name"],
        "source": query["source"],
        "input_gene_count": len(set(query["genes"])),
        "query_gene_count_in_universe": len(query_genes),
        "genes_not_in_universe": len(missing_genes),
        "tested_gene_sets": len(results),
        "significant_gene_sets": len(significant),
        "report": str(query_dir / "report.html"),
        "enrichment_results": str(query_dir / "enrichment_results.tsv"),
        "significant_enrichment": str(query_dir / "significant_enrichment.tsv"),
    })

    enrichment_summary_rows.append({
        "query_name": query_name,
        "category": query["category"],
        "contrast_name": query["contrast_name"],
        "query_gene_count": len(query_genes),
        "tested_gene_sets": len(results),
        "significant_gene_sets": len(significant),
        "top_gene_set": significant[0]["gene_set"] if significant else "",
        "top_padj": format_value(significant[0]["padj"]) if significant else "",
    })

    all_result_rows.extend(results)

write_tsv(
    OUTDIR / "query_gene_lists.tsv",
    query_summary_rows,
    [
        "query_name",
        "category",
        "contrast_name",
        "source",
        "input_gene_count",
        "query_gene_count_in_universe",
        "genes_not_in_universe",
        "tested_gene_sets",
        "significant_gene_sets",
        "report",
        "enrichment_results",
        "significant_enrichment",
    ]
)

write_tsv(
    OUTDIR / "enrichment_summary.tsv",
    enrichment_summary_rows,
    [
        "query_name",
        "category",
        "contrast_name",
        "query_gene_count",
        "tested_gene_sets",
        "significant_gene_sets",
        "top_gene_set",
        "top_padj",
    ]
)

write_tsv(
    OUTDIR / "all_enrichment_results.tsv",
    normalize_rows_for_write(all_result_rows, result_fields),
    result_fields
)

output_paths = [
    {"name": "QUERY_GENE_LISTS", "path": str(OUTDIR / "query_gene_lists.tsv")},
    {"name": "GENE_UNIVERSE", "path": str(OUTDIR / "gene_universe.tsv")},
    {"name": "GENE_SET_SUMMARY", "path": str(OUTDIR / "gene_set_summary.tsv")},
    {"name": "ENRICHMENT_SUMMARY", "path": str(OUTDIR / "enrichment_summary.tsv")},
    {"name": "ALL_ENRICHMENT_RESULTS", "path": str(OUTDIR / "all_enrichment_results.tsv")},
    {"name": "REPORT_INDEX", "path": str(OUTDIR / "report_index.html")},
]

write_tsv(
    OUTDIR / "output_paths.tsv",
    output_paths,
    ["name", "path"]
)

query_items = []
for row in query_summary_rows:
    query_dir = sanitize_name(row["query_name"])
    query_items.append(
        "<tr>"
        f"<td><a href=\"{query_dir}/report.html\">{escape(row['query_name'])}</a></td>"
        f"<td>{escape(row['category'])}</td>"
        f"<td>{escape(row['contrast_name'])}</td>"
        f"<td>{row['query_gene_count_in_universe']}</td>"
        f"<td>{row['tested_gene_sets']}</td>"
        f"<td>{row['significant_gene_sets']}</td>"
        "</tr>"
    )

index_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Functional gene set enrichment</title>
</head>
<body>
  <h1>Functional gene set enrichment</h1>
  <p>Over-representation analysis for expressed and differential long-read RNA-seq gene lists.</p>
  <ul>
    <li>Gene-set file: <code>{escape(str(gene_sets_path))}</code></li>
    <li>Gene universe size: <code>{len(universe)}</code></li>
    <li>Gene sets loaded: <code>{len(gene_sets)}</code></li>
    <li>Query lists tested: <code>{len(query_summary_rows)}</code></li>
  </ul>
  <h2>Queries</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Query</th>
        <th>Category</th>
        <th>Contrast</th>
        <th>Genes</th>
        <th>Gene sets tested</th>
        <th>Significant gene sets</th>
      </tr>
    </thead>
    <tbody>
      {''.join(query_items)}
    </tbody>
  </table>
  <h2>Summary files</h2>
  <ul>
    <li><a href="query_gene_lists.tsv">query_gene_lists.tsv</a></li>
    <li><a href="gene_universe.tsv">gene_universe.tsv</a></li>
    <li><a href="gene_set_summary.tsv">gene_set_summary.tsv</a></li>
    <li><a href="enrichment_summary.tsv">enrichment_summary.tsv</a></li>
    <li><a href="all_enrichment_results.tsv">all_enrichment_results.tsv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report_index.html").write_text(index_html, encoding="utf-8")

total_significant = sum(int(row["significant_gene_sets"]) for row in query_summary_rows)
status = "PASS" if query_summary_rows else "WARNING"

summary = {
    "status": status,
    "gene_sets": str(gene_sets_path),
    "gene_universe_size": len(universe),
    "gene_set_count": len(gene_sets),
    "query_count": len(query_summary_rows),
    "total_significant_gene_sets": total_significant,
    "outputs": {
        "report_index": str(OUTDIR / "report_index.html"),
        "query_gene_lists": str(OUTDIR / "query_gene_lists.tsv"),
        "enrichment_summary": str(OUTDIR / "enrichment_summary.tsv"),
        "all_enrichment_results": str(OUTDIR / "all_enrichment_results.tsv"),
    }
}

with (OUTDIR / "functional_gene_set_enrichment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Functional gene set enrichment complete.")
print(f"Gene universe: {len(universe)}")
print(f"Gene sets loaded: {len(gene_sets)}")
print(f"Query lists tested: {len(query_summary_rows)}")
print(f"Total significant gene sets: {total_significant}")
print(f"Outputs written to: {OUTDIR}")