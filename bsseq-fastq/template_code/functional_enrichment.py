#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


ANNOTATION_DIR = Path("annotate_differentially_methylated_regions")
REFERENCE_DIR = Path("check_reference_genome")
OUTDIR = Path("functional_enrichment")

ANNOTATION_SUMMARY = ANNOTATION_DIR / "annotation_summary.tsv"
GENE_ANNOTATION = REFERENCE_DIR / "gene_annotation.tsv"
GENE_SET_MEMBERSHIP = REFERENCE_DIR / "gene_set_membership.tsv"

FDR_THRESHOLD = 0.10
MIN_OVERLAP_GENES = 1

OUTDIR.mkdir(parents=True, exist_ok=True)


def read_tsv(path):
    if not path.exists():
        raise SystemExit(f"Required file does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")
        rows = [dict(row) for row in reader if any((value or "").strip() for value in row.values())]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def sanitize_name(value):
    value = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in str(value))
    value = value.strip("_")
    return value or "contrast"


def parse_int(value, default=0):
    try:
        return int(float(value))
    except Exception:
        return default


def parse_float(value, default=None):
    try:
        parsed = float(value)
    except Exception:
        return default

    if math.isnan(parsed) or math.isinf(parsed):
        return default

    return parsed


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_right_tail(universe_size, foreground_size, gene_set_size, overlap_size):
    if universe_size <= 0:
        return None

    if foreground_size < 0 or gene_set_size < 0 or overlap_size < 0:
        return None

    if foreground_size > universe_size or gene_set_size > universe_size:
        return None

    max_overlap = min(foreground_size, gene_set_size)
    min_overlap = max(0, foreground_size + gene_set_size - universe_size)

    if overlap_size < min_overlap or overlap_size > max_overlap:
        return None

    denominator = log_choose(universe_size, foreground_size)
    pvalue = 0.0

    for x in range(overlap_size, max_overlap + 1):
        log_p = log_choose(gene_set_size, x) + log_choose(universe_size - gene_set_size, foreground_size - x) - denominator
        pvalue += math.exp(log_p)

    return min(1.0, max(0.0, pvalue))


def benjamini_hochberg(pvalues):
    adjusted = [None] * len(pvalues)
    indexed = [(i, p) for i, p in enumerate(pvalues) if p is not None and not math.isnan(p)]

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    running_min = 1.0

    for rank_from_end, (idx, pvalue) in enumerate(reversed(indexed), start=1):
        rank = m - rank_from_end + 1
        adjusted_value = min(1.0, pvalue * m / rank)
        running_min = min(running_min, adjusted_value)
        adjusted[idx] = running_min

    return adjusted


def fmt(value, digits=6):
    if value is None:
        return ""
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return ""
        return f"{value:.{digits}g}"
    return str(value)


def load_gene_universe():
    fieldnames, rows = read_tsv(GENE_ANNOTATION)

    if "gene_id" not in fieldnames:
        raise SystemExit("gene_annotation.tsv must contain gene_id")

    universe = set()
    gene_names = {}

    for row in rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue
        universe.add(gene_id)
        gene_names[gene_id] = (row.get("gene_name") or "").strip()

    if not universe:
        raise SystemExit("No genes found in check_reference_genome/gene_annotation.tsv")

    return universe, gene_names


def load_gene_sets(universe):
    fieldnames, rows = read_tsv(GENE_SET_MEMBERSHIP)

    required = {"gene_set", "gene"}
    missing = required - set(fieldnames)
    if missing:
        raise SystemExit("gene_set_membership.tsv missing columns: " + ", ".join(sorted(missing)))

    gene_sets = {}

    for row in rows:
        gene_set = (row.get("gene_set") or "").strip()
        gene = (row.get("gene") or "").strip()
        present = (row.get("present_in_annotation") or "yes").strip().lower()

        if not gene_set or not gene:
            continue

        if present not in {"yes", "true", "1", ""}:
            continue

        if gene not in universe:
            continue

        gene_sets.setdefault(gene_set, set()).add(gene)

    gene_sets = {name: genes for name, genes in gene_sets.items() if genes}

    if not gene_sets:
        raise SystemExit("No usable gene sets found in check_reference_genome/gene_set_membership.tsv")

    return gene_sets


def load_annotation_summary():
    fieldnames, rows = read_tsv(ANNOTATION_SUMMARY)

    required = {"contrast_name", "gene_level_summary"}
    missing = required - set(fieldnames)
    if missing:
        raise SystemExit("annotation_summary.tsv missing columns: " + ", ".join(sorted(missing)))

    return rows


def classify_foregrounds(gene_summary_rows):
    all_significant = set()
    hypermethylated = set()
    hypomethylated = set()
    mixed = set()

    for row in gene_summary_rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue

        significant_count = parse_int(row.get("significant_cytosines"), 0)
        if significant_count <= 0:
            continue

        all_significant.add(gene_id)

        direction = (row.get("gene_level_direction") or "").strip().lower()
        hyper_count = parse_int(row.get("hypermethylated_cytosines"), 0)
        hypo_count = parse_int(row.get("hypomethylated_cytosines"), 0)

        if direction == "hypermethylated" or (hyper_count > 0 and hypo_count == 0):
            hypermethylated.add(gene_id)
        elif direction == "hypomethylated" or (hypo_count > 0 and hyper_count == 0):
            hypomethylated.add(gene_id)
        else:
            mixed.add(gene_id)

    return {
        "all_significant_genes": all_significant,
        "hypermethylated_genes": hypermethylated,
        "hypomethylated_genes": hypomethylated,
        "mixed_direction_genes": mixed,
    }


def run_enrichment(contrast_name, foreground_name, foreground_genes, universe, gene_sets, gene_names):
    universe = set(universe)
    foreground_genes = set(gene for gene in foreground_genes if gene in universe)

    results = []
    pvalues = []
    universe_size = len(universe)
    foreground_size = len(foreground_genes)

    for gene_set, members in sorted(gene_sets.items()):
        members = set(gene for gene in members if gene in universe)
        overlap = sorted(foreground_genes & members)

        overlap_size = len(overlap)
        gene_set_size = len(members)

        if foreground_size == 0 or gene_set_size == 0:
            pvalue = None
        else:
            pvalue = fisher_right_tail(
                universe_size=universe_size,
                foreground_size=foreground_size,
                gene_set_size=gene_set_size,
                overlap_size=overlap_size,
            )

        pvalues.append(pvalue)

        expected_overlap = foreground_size * gene_set_size / universe_size if universe_size else 0.0
        enrichment_ratio = (overlap_size / expected_overlap) if expected_overlap > 0 else None

        overlap_labels = []
        for gene in overlap:
            name = gene_names.get(gene, "")
            overlap_labels.append(f"{gene}({name})" if name else gene)

        results.append({
            "contrast_name": contrast_name,
            "foreground": foreground_name,
            "gene_set": gene_set,
            "universe_genes": universe_size,
            "foreground_genes": foreground_size,
            "gene_set_genes": gene_set_size,
            "overlap_genes": overlap_size,
            "expected_overlap": fmt(expected_overlap),
            "enrichment_ratio": fmt(enrichment_ratio),
            "pvalue": fmt(pvalue),
            "padj": "",
            "significant": "no",
            "overlap_gene_ids": ",".join(overlap),
            "overlap_gene_labels": ",".join(overlap_labels),
        })

    adjusted = benjamini_hochberg(pvalues)

    for row, padj in zip(results, adjusted):
        row["padj"] = fmt(padj)

        overlap_count = parse_int(row["overlap_genes"], 0)
        row["significant"] = (
            "yes"
            if padj is not None
            and padj <= FDR_THRESHOLD
            and overlap_count >= MIN_OVERLAP_GENES
            else "no"
        )

    results.sort(
        key=lambda row: (
            parse_float(row["padj"], 1.0),
            parse_float(row["pvalue"], 1.0),
            -parse_float(row["enrichment_ratio"], 0.0),
            row["gene_set"],
        )
    )

    return results


def svg_enrichment_plot(path, rows, title):
    width = 1000
    height = 660
    margin_left = 280
    margin_right = 60
    margin_top = 70
    margin_bottom = 80

    plot_rows = []
    for row in rows:
        padj = parse_float(row.get("padj"), None)
        if padj is None:
            continue

        score = -math.log10(max(padj, 1e-300))
        plot_rows.append({
            "label": row.get("gene_set", ""),
            "score": score,
            "overlap": parse_int(row.get("overlap_genes"), 0),
            "significant": row.get("significant") == "yes",
        })

    plot_rows = plot_rows[:15]

    if not plot_rows:
        path.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
            f'<rect width="100%" height="100%" fill="white"/>'
            f'<text x="30" y="40" font-family="Arial" font-size="18">{html.escape(title)}: no enrichment terms</text>'
            f'</svg>',
            encoding="utf-8"
        )
        return

    max_score = max(row["score"] for row in plot_rows)
    if max_score <= 0:
        max_score = 1.0

    plot_width = width - margin_left - margin_right
    row_height = min(32, (height - margin_top - margin_bottom) / max(1, len(plot_rows)))

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="34" text-anchor="middle" font-size="22" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{margin_left + plot_width / 2}" y="{height - 26}" text-anchor="middle" font-size="14" font-family="Arial">-log10 adjusted p-value</text>',
    ]

    for i, row in enumerate(plot_rows):
        y = margin_top + i * row_height
        bar_width = row["score"] / max_score * plot_width
        color = "#c62828" if row["significant"] else "#4c78a8"

        elements.append(
            f'<text x="{margin_left - 12}" y="{y + row_height * 0.65:.1f}" '
            f'text-anchor="end" font-size="12" font-family="Arial">{html.escape(row["label"])}</text>'
        )
        elements.append(
            f'<rect x="{margin_left}" y="{y + 4:.1f}" width="{bar_width:.1f}" '
            f'height="{max(2, row_height - 8):.1f}" fill="{color}" opacity="0.85"/>'
        )
        elements.append(
            f'<text x="{margin_left + bar_width + 6:.1f}" y="{y + row_height * 0.65:.1f}" '
            f'font-size="12" font-family="Arial">overlap={row["overlap"]}</text>'
        )

    elements.append("</svg>")
    path.write_text("\n".join(elements), encoding="utf-8")


enrichment_fields = [
    "contrast_name",
    "foreground",
    "gene_set",
    "universe_genes",
    "foreground_genes",
    "gene_set_genes",
    "overlap_genes",
    "expected_overlap",
    "enrichment_ratio",
    "pvalue",
    "padj",
    "significant",
    "overlap_gene_ids",
    "overlap_gene_labels",
]

universe, gene_names = load_gene_universe()
gene_sets = load_gene_sets(universe)
annotation_summary = load_annotation_summary()

combined_rows = []
summary_rows = []
contrast_outputs = []

for contrast in annotation_summary:
    contrast_name = contrast["contrast_name"]
    contrast_dir = OUTDIR / sanitize_name(contrast_name)
    plots_dir = contrast_dir / "plots"

    contrast_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)

    gene_summary_path = Path(contrast["gene_level_summary"])
    gene_summary_fields, gene_summary_rows = read_tsv(gene_summary_path)

    foregrounds = classify_foregrounds(gene_summary_rows)
    contrast_enrichment_rows = []
    foreground_summaries = []

    for foreground_name, foreground_genes in foregrounds.items():
        rows = run_enrichment(
            contrast_name=contrast_name,
            foreground_name=foreground_name,
            foreground_genes=foreground_genes,
            universe=universe,
            gene_sets=gene_sets,
            gene_names=gene_names,
        )

        out_path = contrast_dir / f"enrichment_{foreground_name}.tsv"
        write_tsv(out_path, rows, enrichment_fields)

        significant_rows = [row for row in rows if row["significant"] == "yes"]
        significant_path = contrast_dir / f"significant_enrichment_{foreground_name}.tsv"
        write_tsv(significant_path, significant_rows, enrichment_fields)

        plot_path = plots_dir / f"top_terms_{foreground_name}.svg"
        svg_enrichment_plot(
            plot_path,
            rows,
            f"{contrast_name}: {foreground_name.replace('_', ' ')}",
        )

        foreground_summaries.append({
            "contrast_name": contrast_name,
            "foreground": foreground_name,
            "foreground_gene_count": len(foreground_genes),
            "tested_gene_sets": len(rows),
            "significant_gene_sets": len(significant_rows),
            "enrichment_table": str(out_path),
            "significant_enrichment_table": str(significant_path),
            "plot": str(plot_path),
        })

        contrast_enrichment_rows.extend(rows)
        combined_rows.extend(rows)

    enriched_all = [row for row in contrast_enrichment_rows if row["significant"] == "yes"]
    enriched_all.sort(
        key=lambda row: (
            row["foreground"],
            parse_float(row["padj"], 1.0),
            parse_float(row["pvalue"], 1.0),
            row["gene_set"],
        )
    )

    enriched_all_path = contrast_dir / "significant_gene_set_enrichment.tsv"
    write_tsv(enriched_all_path, enriched_all, enrichment_fields)

    foreground_summary_path = contrast_dir / "foreground_enrichment_summary.tsv"
    write_tsv(
        foreground_summary_path,
        foreground_summaries,
        [
            "contrast_name",
            "foreground",
            "foreground_gene_count",
            "tested_gene_sets",
            "significant_gene_sets",
            "enrichment_table",
            "significant_enrichment_table",
            "plot",
        ],
    )

    summary_rows.extend(foreground_summaries)

    foreground_items = []
    for row in foreground_summaries:
        table_rel = Path(row["enrichment_table"]).relative_to(contrast_dir)
        sig_rel = Path(row["significant_enrichment_table"]).relative_to(contrast_dir)
        plot_rel = Path(row["plot"]).relative_to(contrast_dir)

        foreground_items.append(
            f'<li><strong>{html.escape(row["foreground"])}</strong>: '
            f'{row["foreground_gene_count"]} foreground gene(s), '
            f'{row["significant_gene_sets"]} significant gene set(s). '
            f'<a href="{html.escape(str(table_rel))}">all terms</a>, '
            f'<a href="{html.escape(str(sig_rel))}">significant terms</a>, '
            f'<a href="{html.escape(str(plot_rel))}">plot</a></li>'
        )

    report_path = contrast_dir / "report.html"
    report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Functional enrichment: {html.escape(contrast_name)}</title>
</head>
<body>
  <h1>Functional enrichment: {html.escape(contrast_name)}</h1>
  <p>Gene-set over-representation analysis for genes affected by differential methylation.</p>

  <h2>Foregrounds</h2>
  <ul>
    {''.join(foreground_items)}
  </ul>

  <h2>Combined Tables</h2>
  <ul>
    <li><a href="foreground_enrichment_summary.tsv">Foreground enrichment summary</a></li>
    <li><a href="significant_gene_set_enrichment.tsv">All significant enriched gene sets</a></li>
  </ul>
</body>
</html>
"""
    report_path.write_text(report_html, encoding="utf-8")

    contrast_outputs.append({
        "contrast_name": contrast_name,
        "foreground_summary": str(foreground_summary_path),
        "significant_gene_set_enrichment": str(enriched_all_path),
        "report": str(report_path),
        "significant_gene_sets": len(enriched_all),
    })

combined_path = OUTDIR / "combined_gene_set_enrichment.tsv"
write_tsv(combined_path, combined_rows, enrichment_fields)

summary_path = OUTDIR / "enrichment_summary.tsv"
summary_fields = [
    "contrast_name",
    "foreground",
    "foreground_gene_count",
    "tested_gene_sets",
    "significant_gene_sets",
    "enrichment_table",
    "significant_enrichment_table",
    "plot",
]
write_tsv(summary_path, summary_rows, summary_fields)

significant_combined = [row for row in combined_rows if row["significant"] == "yes"]
significant_combined_path = OUTDIR / "combined_significant_gene_set_enrichment.tsv"
write_tsv(significant_combined_path, significant_combined, enrichment_fields)

index_items = []
for item in contrast_outputs:
    report_rel = Path(item["report"]).relative_to(OUTDIR)
    index_items.append(
        f'<li><a href="{html.escape(str(report_rel))}">{html.escape(item["contrast_name"])}</a>: '
        f'{item["significant_gene_sets"]} significant enriched gene-set result(s)</li>'
    )

index_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq functional enrichment</title>
</head>
<body>
  <h1>BS-seq functional enrichment</h1>
  <p>Functional enrichment analysis for genes linked to differential methylation.</p>

  <h2>Contrasts</h2>
  <ul>
    {''.join(index_items)}
  </ul>

  <h2>Combined Outputs</h2>
  <ul>
    <li><a href="enrichment_summary.tsv">Enrichment summary</a></li>
    <li><a href="combined_gene_set_enrichment.tsv">Combined enrichment table</a></li>
    <li><a href="combined_significant_gene_set_enrichment.tsv">Combined significant enrichment table</a></li>
  </ul>
</body>
</html>
"""

index_path = OUTDIR / "report_index.html"
index_path.write_text(index_html, encoding="utf-8")

manifest = {
    "status": "PASS",
    "fdr_threshold": FDR_THRESHOLD,
    "minimum_overlap_genes": MIN_OVERLAP_GENES,
    "inputs": {
        "annotation_summary": str(ANNOTATION_SUMMARY),
        "gene_annotation": str(GENE_ANNOTATION),
        "gene_set_membership": str(GENE_SET_MEMBERSHIP),
    },
    "outputs": {
        "enrichment_summary": str(summary_path),
        "combined_gene_set_enrichment": str(combined_path),
        "combined_significant_gene_set_enrichment": str(significant_combined_path),
        "report_index": str(index_path),
        "contrast_outputs": contrast_outputs,
    },
    "universe_gene_count": len(universe),
    "gene_set_count": len(gene_sets),
    "contrast_count": len(contrast_outputs),
    "total_enrichment_rows": len(combined_rows),
    "total_significant_enrichment_rows": len(significant_combined),
}

write_json(OUTDIR / "functional_enrichment_manifest.json", manifest)

print("Functional enrichment complete.")
print(f"Contrasts: {len(contrast_outputs)}")
print(f"Gene sets tested: {len(gene_sets)}")
print(f"Significant enrichment rows: {len(significant_combined)}")
print(f"Outputs written to: {OUTDIR}")