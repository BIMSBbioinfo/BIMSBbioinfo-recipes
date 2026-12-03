#!/usr/bin/env python3
# language: python

import csv
import json
import math
import re
from pathlib import Path
from html import escape


OUTDIR = Path("pathway_enrichment")
RESULTSDIR = OUTDIR / "results"
PLOTDIR = OUTDIR / "plots"

for d in [OUTDIR, RESULTSDIR, PLOTDIR]:
    d.mkdir(parents=True, exist_ok=True)

FDR_THRESHOLD = 0.05
MIN_OVERLAP = 1


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_inputs():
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
        if reader.fieldnames is None:
            return []
        return [dict(row) for row in reader]


def write_tsv(rows, path, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_status(status, message, extra=None):
    payload = {
        "status": status,
        "message": message,
        "fdr_threshold": FDR_THRESHOLD,
        "min_overlap": MIN_OVERLAP,
    }
    if extra:
        payload.update(extra)

    with (OUTDIR / "pathway_enrichment_status.json").open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)


def write_empty_report(message):
    write_status("skipped", message)
    write_tsv(
        [{"status": "skipped", "message": message}],
        OUTDIR / "pathway_enrichment_summary.tsv",
        ["status", "message"],
    )

    html = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Pathway Enrichment</title></head>
<body>
  <h1>Pathway Enrichment</h1>
  <p><strong>Status:</strong> skipped</p>
  <p>{escape(message)}</p>
</body>
</html>
"""
    (OUTDIR / "report_index.html").write_text(html, encoding="utf-8")
    print(message)


def as_float(value, default=None):
    try:
        if value is None:
            return default
        value = str(value).strip()
        if value == "" or value.lower() in {"na", "nan", "none", "null"}:
            return default
        return float(value)
    except Exception:
        return default


def sanitize_name(value):
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))
    return value.strip("_") or "gene_list"


def read_gene_list(path):
    path = Path(path)
    if not path.exists():
        return []

    genes = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            gene = line.strip()
            if gene and not gene.startswith("#"):
                genes.append(gene)

    return sorted(set(genes))


def parse_gmt(path):
    path = Path(path)
    gene_sets = []

    if not path.exists():
        return gene_sets

    with path.open("r", encoding="utf-8-sig") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n")
            if not line.strip():
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                continue

            term_id = parts[0].strip()
            description = parts[1].strip()
            genes = sorted(set(g.strip() for g in parts[2:] if g.strip()))

            if not term_id or not genes:
                continue

            gene_sets.append({
                "term_id": term_id,
                "term_name": description if description else term_id,
                "genes": genes,
                "source_line": line_number,
            })

    return gene_sets


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, universe_size, gene_set_size, selected_size):
    if k <= 0:
        return 1.0

    max_k = min(gene_set_size, selected_size)
    if k > max_k:
        return 1.0

    denom = log_choose(universe_size, selected_size)
    terms = []

    for i in range(k, max_k + 1):
        if selected_size - i > universe_size - gene_set_size:
            continue
        terms.append(
            log_choose(gene_set_size, i)
            + log_choose(universe_size - gene_set_size, selected_size - i)
            - denom
        )

    if not terms:
        return 1.0

    m = max(terms)
    p = math.exp(m) * sum(math.exp(x - m) for x in terms)
    return min(1.0, max(0.0, p))


def bh_adjust(pvalues):
    indexed = [(p, i) for i, p in enumerate(pvalues) if p is not None and math.isfinite(p)]
    m = len(indexed)
    adjusted = [None] * len(pvalues)

    if m == 0:
        return adjusted

    indexed.sort(key=lambda x: x[0])
    prev = 1.0

    for rank_from_end, (p, i) in enumerate(reversed(indexed), start=1):
        rank = m - rank_from_end + 1
        q = min(prev, p * m / rank)
        adjusted[i] = min(1.0, q)
        prev = q

    return adjusted


def canonical_gene(raw, alias_to_feature):
    raw = str(raw).strip()
    if not raw:
        return ""
    return alias_to_feature.get(raw, raw)


def svg_empty(path, title, message):
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="900" height="260" viewBox="0 0 900 260">
<rect width="100%" height="100%" fill="white"/>
<text x="35" y="50" font-family="Arial" font-size="22" font-weight="700">{escape(title)}</text>
<text x="35" y="105" font-family="Arial" font-size="15">{escape(message)}</text>
</svg>
"""
    Path(path).write_text(svg, encoding="utf-8")


def svg_bar(path, title, rows):
    rows = rows[:20]
    if not rows:
        svg_empty(path, title, "No enriched terms passed the plotting filters.")
        return

    values = []
    for row in rows:
        padj = as_float(row.get("padj"), 1.0)
        score = -math.log10(max(padj, 1e-300))
        values.append((row.get("term_name", row.get("term_id", "")), score, row.get("overlap_count", "")))

    width = 1150
    left = 330
    right = 80
    top = 80
    bar_h = 22
    gap = 8
    height = max(340, top + len(values) * (bar_h + gap) + 80)
    plot_w = width - left - right
    max_value = max(v for _, v, _ in values) or 1.0

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#222}.title{font-size:22px;font-weight:700}.small{font-size:11px;fill:#555}.label{font-size:12px}</style>',
        f'<text class="title" x="35" y="45">{escape(title)}</text>',
        f'<text class="small" x="{left}" y="{height - 25}">-log10 adjusted p-value</text>',
        f'<line x1="{left}" y1="{height - 58}" x2="{width - right}" y2="{height - 58}" stroke="#333"/>',
    ]

    for i, (label, value, overlap) in enumerate(values):
        y = top + i * (bar_h + gap)
        w = (value / max_value) * plot_w
        lines.append(f'<text class="label" x="35" y="{y + 16}">{escape(label[:42])}</text>')
        lines.append(f'<rect x="{left}" y="{y}" width="{w:.2f}" height="{bar_h}" fill="#3B75AF"/>')
        lines.append(f'<text class="small" x="{left + w + 7:.2f}" y="{y + 15}">{value:.3g} | overlap {escape(str(overlap))}</text>')

    lines.append("</svg>")
    Path(path).write_text("\n".join(lines), encoding="utf-8")


inputs = read_inputs()
gene_sets_path = Path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))

summary_path = Path("summarize_translated_genes/translated_gene_summary.tsv")
pathway_input_path = Path("summarize_translated_genes/genes_for_pathway_enrichment.tsv")
gene_list_dir = Path("summarize_translated_genes/gene_lists")

summary_rows = read_tsv(summary_path)

if not summary_rows:
    write_empty_report("No translated-gene summary was found. Run Summarize Translated Genes first.")
    raise SystemExit(0)

gene_sets = parse_gmt(gene_sets_path)

if not gene_sets:
    write_empty_report(f"No valid gene sets were found in GMT file: {gene_sets_path}")
    raise SystemExit(0)

alias_to_feature = {}
feature_to_name = {}

for row in summary_rows:
    feature_id = str(row.get("feature_id", "")).strip()
    gene_name = str(row.get("gene_name", "")).strip()

    if not feature_id:
        continue

    alias_to_feature[feature_id] = feature_id
    alias_to_feature[feature_id.upper()] = feature_id
    feature_to_name[feature_id] = gene_name if gene_name else feature_id

    if gene_name:
        alias_to_feature[gene_name] = feature_id
        alias_to_feature[gene_name.upper()] = feature_id

universe = set(alias_to_feature.values())

gene_lists = {
    "translated_genes": read_gene_list(gene_list_dir / "translated_gene_ids.txt"),
    "high_confidence_translated_genes": read_gene_list(gene_list_dir / "high_confidence_translated_gene_ids.txt"),
    "differential_occupancy_genes": read_gene_list(gene_list_dir / "differential_occupancy_gene_ids.txt"),
    "differential_te_genes": read_gene_list(gene_list_dir / "differential_te_gene_ids.txt"),
    "differentially_translated_genes": read_gene_list(gene_list_dir / "differentially_translated_gene_ids.txt"),
}

if not any(gene_lists.values()):
    translated = [
        row["feature_id"]
        for row in summary_rows
        if row.get("is_translated", "").lower() == "yes"
    ]
    gene_lists["translated_genes"] = translated

canonical_gene_sets = []

for gene_set in gene_sets:
    canonical = set()

    for gene in gene_set["genes"]:
        mapped = canonical_gene(gene, alias_to_feature)
        mapped_upper = canonical_gene(gene.upper(), alias_to_feature)
        if mapped in universe:
            canonical.add(mapped)
        elif mapped_upper in universe:
            canonical.add(mapped_upper)

    if canonical:
        canonical_gene_sets.append({
            "term_id": gene_set["term_id"],
            "term_name": gene_set["term_name"],
            "genes": canonical,
            "original_gene_count": len(gene_set["genes"]),
        })

if not canonical_gene_sets:
    write_empty_report("Gene sets were loaded, but none of their genes matched the translated-gene universe.")
    raise SystemExit(0)

all_results = []
summary = []

for list_name, raw_genes in gene_lists.items():
    selected = set()

    for gene in raw_genes:
        mapped = canonical_gene(gene, alias_to_feature)
        mapped_upper = canonical_gene(gene.upper(), alias_to_feature)
        if mapped in universe:
            selected.add(mapped)
        elif mapped_upper in universe:
            selected.add(mapped_upper)

    selected = selected & universe

    if not selected:
        rows = []
        write_tsv(
            rows,
            RESULTSDIR / f"{sanitize_name(list_name)}_pathway_enrichment.tsv",
            [
                "gene_list",
                "term_id",
                "term_name",
                "universe_size",
                "selected_gene_count",
                "gene_set_size",
                "overlap_count",
                "pvalue",
                "padj",
                "fold_enrichment",
                "odds_ratio",
                "overlap_genes",
                "overlap_gene_names",
            ],
        )
        svg_empty(
            PLOTDIR / f"{sanitize_name(list_name)}_top_pathways.svg",
            f"Pathway Enrichment: {list_name}",
            "No genes were available for this gene list."
        )
        summary.append({
            "gene_list": list_name,
            "selected_gene_count": 0,
            "tested_gene_sets": 0,
            "significant_gene_sets": 0,
            "top_term": "",
            "top_padj": "",
        })
        continue

    universe_size = len(universe)
    selected_size = len(selected)
    rows = []

    for gene_set in canonical_gene_sets:
        gs_genes = gene_set["genes"] & universe
        overlap = selected & gs_genes

        gene_set_size = len(gs_genes)
        overlap_count = len(overlap)

        if overlap_count < MIN_OVERLAP:
            continue

        pvalue = hypergeom_sf(
            overlap_count,
            universe_size,
            gene_set_size,
            selected_size,
        )

        expected = selected_size * gene_set_size / universe_size if universe_size else 0.0
        fold_enrichment = overlap_count / expected if expected > 0 else 0.0

        a = overlap_count + 0.5
        b = selected_size - overlap_count + 0.5
        c = gene_set_size - overlap_count + 0.5
        d = universe_size - selected_size - gene_set_size + overlap_count + 0.5
        odds_ratio = (a * d) / (b * c) if b * c != 0 else 0.0

        overlap_genes = sorted(overlap)
        overlap_names = [feature_to_name.get(gene, gene) for gene in overlap_genes]

        rows.append({
            "gene_list": list_name,
            "term_id": gene_set["term_id"],
            "term_name": gene_set["term_name"],
            "universe_size": universe_size,
            "selected_gene_count": selected_size,
            "gene_set_size": gene_set_size,
            "overlap_count": overlap_count,
            "pvalue": pvalue,
            "padj": None,
            "fold_enrichment": fold_enrichment,
            "odds_ratio": odds_ratio,
            "overlap_genes": ",".join(overlap_genes),
            "overlap_gene_names": ",".join(overlap_names),
        })

    padj = bh_adjust([row["pvalue"] for row in rows])
    for row, q in zip(rows, padj):
        row["padj"] = q

    rows.sort(
        key=lambda row: (
            row["padj"] is None,
            row["padj"] if row["padj"] is not None else 1.0,
            -row["overlap_count"],
            -row["fold_enrichment"],
        )
    )

    significant = [
        row for row in rows
        if row["padj"] is not None and row["padj"] < FDR_THRESHOLD
    ]

    formatted_rows = []
    for row in rows:
        formatted = dict(row)
        for key in ["pvalue", "padj", "fold_enrichment", "odds_ratio"]:
            value = formatted[key]
            formatted[key] = "" if value is None else f"{value:.6g}"
        formatted_rows.append(formatted)

    result_path = RESULTSDIR / f"{sanitize_name(list_name)}_pathway_enrichment.tsv"
    write_tsv(
        formatted_rows,
        result_path,
        [
            "gene_list",
            "term_id",
            "term_name",
            "universe_size",
            "selected_gene_count",
            "gene_set_size",
            "overlap_count",
            "pvalue",
            "padj",
            "fold_enrichment",
            "odds_ratio",
            "overlap_genes",
            "overlap_gene_names",
        ],
    )

    plot_rows = significant if significant else rows[:20]
    svg_bar(
        PLOTDIR / f"{sanitize_name(list_name)}_top_pathways.svg",
        f"Pathway Enrichment: {list_name}",
        plot_rows,
    )

    top = rows[0] if rows else {}

    summary.append({
        "gene_list": list_name,
        "selected_gene_count": selected_size,
        "tested_gene_sets": len(rows),
        "significant_gene_sets": len(significant),
        "top_term": top.get("term_name", ""),
        "top_padj": "" if top.get("padj") is None else f"{top.get('padj'):.6g}",
    })

    all_results.extend(formatted_rows)

write_tsv(
    summary,
    OUTDIR / "pathway_enrichment_summary.tsv",
    [
        "gene_list",
        "selected_gene_count",
        "tested_gene_sets",
        "significant_gene_sets",
        "top_term",
        "top_padj",
    ],
)

write_tsv(
    all_results,
    OUTDIR / "all_pathway_enrichment_results.tsv",
)

write_status(
    "ok",
    "Pathway enrichment completed.",
    {
        "gene_sets_path": str(gene_sets_path),
        "gene_set_count": len(gene_sets),
        "matched_gene_set_count": len(canonical_gene_sets),
        "universe_size": len(universe),
        "gene_list_count": len(gene_lists),
    },
)

manifest = []
for path in sorted(OUTDIR.rglob("*")):
    if path.is_file():
        manifest.append({
            "path": str(path),
            "exists": True,
            "size_bytes": path.stat().st_size,
        })

with (OUTDIR / "output_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_rows_html = []
for row in summary:
    summary_rows_html.append(
        "<tr>"
        f"<td>{escape(str(row['gene_list']))}</td>"
        f"<td>{escape(str(row['selected_gene_count']))}</td>"
        f"<td>{escape(str(row['tested_gene_sets']))}</td>"
        f"<td>{escape(str(row['significant_gene_sets']))}</td>"
        f"<td>{escape(str(row['top_term']))}</td>"
        f"<td>{escape(str(row['top_padj']))}</td>"
        "</tr>"
    )

plot_sections = []
for list_name in gene_lists:
    safe = sanitize_name(list_name)
    plot_path = f"plots/{safe}_top_pathways.svg"
    result_path = f"results/{safe}_pathway_enrichment.tsv"
    plot_sections.append(
        f"<section><h2>{escape(list_name)}</h2>"
        f'<p><a href="{escape(result_path)}">Enrichment table</a></p>'
        f'<img src="{escape(plot_path)}" style="max-width:100%; border:1px solid #ddd;">'
        "</section>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Pathway Enrichment</title>
  <style>
    body {{ font-family: Arial, Helvetica, sans-serif; margin: 32px; color: #222; }}
    table {{ border-collapse: collapse; margin-top: 1rem; }}
    th, td {{ border: 1px solid #ddd; padding: 6px 8px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    section {{ margin: 32px 0; }}
    code {{ background: #f5f5f5; padding: 2px 4px; }}
    img {{ background: white; }}
  </style>
</head>
<body>
  <h1>Pathway Enrichment</h1>
  <p>Gene sets: <code>{escape(str(gene_sets_path))}</code></p>
  <p>Universe: {len(universe)} genes from <code>{escape(str(summary_path))}</code></p>

  <h2>Summary</h2>
  <table>
    <thead>
      <tr>
        <th>Gene list</th>
        <th>Selected genes</th>
        <th>Tested gene sets</th>
        <th>Significant gene sets</th>
        <th>Top term</th>
        <th>Top adjusted p-value</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_rows_html)}
    </tbody>
  </table>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="pathway_enrichment_summary.tsv">Summary table</a></li>
    <li><a href="all_pathway_enrichment_results.tsv">All enrichment results</a></li>
    <li><a href="pathway_enrichment_status.json">Status JSON</a></li>
    <li><a href="output_manifest.json">Output manifest</a></li>
  </ul>

  {''.join(plot_sections)}
</body>
</html>
"""

(OUTDIR / "report_index.html").write_text(html, encoding="utf-8")

print(f"Pathway enrichment report written to: {OUTDIR / 'report_index.html'}")
print(f"Gene-set file: {gene_sets_path}")
print(f"Gene lists tested: {len(gene_lists)}")
print(f"Matched gene sets: {len(canonical_gene_sets)}")