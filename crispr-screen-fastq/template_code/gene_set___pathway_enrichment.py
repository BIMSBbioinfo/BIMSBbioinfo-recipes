#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("gene_set_pathway_enrichment")
OUTDIR.mkdir(parents=True, exist_ok=True)

GENE_SUMMARY = Path("summarize_crispr_hits/all_contrasts_gene_summary.tsv")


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
    if not path.exists():
        raise SystemExit(f"Required file not found: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Table has no header: {path}")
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


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def parse_gmt(path):
    if not path.exists():
        raise SystemExit(f"Gene-set GMT file does not exist: {path}")

    gene_sets = []

    with path.open("r", encoding="utf-8-sig") as fh:
        for line_number, line in enumerate(fh, start=1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                raise SystemExit(
                    f"GMT line {line_number} has fewer than 3 columns: {path}"
                )

            name = parts[0].strip()
            description = parts[1].strip()
            genes = sorted({gene.strip() for gene in parts[2:] if gene.strip()})

            if not name:
                raise SystemExit(f"GMT line {line_number} has empty gene-set name")

            if genes:
                gene_sets.append({
                    "gene_set": name,
                    "description": description,
                    "genes": set(genes)
                })

    if not gene_sets:
        raise SystemExit(f"No gene sets found in GMT file: {path}")

    return gene_sets


def log_choose(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_right_tail(population_size, success_count, draw_count, observed_successes):
    N = population_size
    K = success_count
    n = draw_count
    k = observed_successes

    if N <= 0 or K <= 0 or n <= 0 or k <= 0:
        return 1.0

    upper = min(K, n)
    denominator = log_choose(N, n)

    probabilities = []
    for i in range(k, upper + 1):
        if n - i > N - K:
            continue
        log_p = log_choose(K, i) + log_choose(N - K, n - i) - denominator
        probabilities.append(math.exp(log_p))

    p_value = sum(probabilities)
    if p_value > 1.0:
        p_value = 1.0

    return p_value


def benjamini_hochberg(rows, p_field, out_field):
    valid = []
    for index, row in enumerate(rows):
        p_value = parse_float(row.get(p_field))
        if p_value is not None:
            valid.append((index, p_value))

    valid.sort(key=lambda item: item[1])
    m = len(valid)

    adjusted = [None] * len(rows)
    running_min = 1.0

    for rank_from_end, (index, p_value) in enumerate(reversed(valid), start=1):
        rank = m - rank_from_end + 1
        q_value = min(running_min, p_value * m / rank)
        running_min = q_value
        adjusted[index] = min(q_value, 1.0)

    for index, row in enumerate(rows):
        row[out_field] = fmt(adjusted[index])


inputs = read_input_json()

gene_sets_path = Path(
    get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt")
)
fdr_threshold = parse_float(get_input_value(inputs, "FDR_THRESHOLD", "0.05"))
if fdr_threshold is None:
    fdr_threshold = 0.05

fields, gene_rows = read_tsv(GENE_SUMMARY)

required_cols = {
    "contrast_name",
    "gene",
    "significant_negative_selection",
    "significant_positive_selection"
}
missing_cols = required_cols - set(fields)
if missing_cols:
    raise SystemExit(
        "Gene summary missing columns: "
        + ", ".join(sorted(missing_cols))
    )

gene_sets = parse_gmt(gene_sets_path)

contrast_names = sorted({row["contrast_name"] for row in gene_rows if row.get("contrast_name")})

results = []
leading_edges = []
summary_rows = []

for contrast_name in contrast_names:
    rows_for_contrast = [
        row for row in gene_rows
        if row.get("contrast_name") == contrast_name
    ]

    universe = sorted({
        row.get("gene", "").strip()
        for row in rows_for_contrast
        if row.get("gene", "").strip()
    })

    universe_set = set(universe)
    population_size = len(universe_set)

    directions = [
        ("negative_selection", "significant_negative_selection"),
        ("positive_selection", "significant_positive_selection")
    ]

    for direction, flag_col in directions:
        hit_genes = sorted({
            row.get("gene", "").strip()
            for row in rows_for_contrast
            if row.get(flag_col) == "yes" and row.get("gene", "").strip()
        })

        hit_set = set(hit_genes)
        draw_count = len(hit_set)

        direction_rows = []

        for gene_set in gene_sets:
            set_genes = gene_set["genes"] & universe_set
            success_count = len(set_genes)
            overlap_genes = sorted(hit_set & set_genes)
            observed_successes = len(overlap_genes)

            if success_count == 0:
                continue

            p_value = hypergeom_right_tail(
                population_size,
                success_count,
                draw_count,
                observed_successes
            )

            expected_overlap = (
                draw_count * success_count / population_size
                if population_size > 0 else 0.0
            )

            if expected_overlap > 0:
                fold_enrichment = observed_successes / expected_overlap
            else:
                fold_enrichment = 0.0

            result = {
                "contrast_name": contrast_name,
                "direction": direction,
                "gene_set": gene_set["gene_set"],
                "description": gene_set["description"],
                "universe_gene_count": population_size,
                "hit_gene_count": draw_count,
                "gene_set_size_in_universe": success_count,
                "overlap_count": observed_successes,
                "expected_overlap": fmt(expected_overlap),
                "fold_enrichment": fmt(fold_enrichment),
                "p_value": fmt(p_value),
                "fdr": "",
                "overlap_genes": ",".join(overlap_genes)
            }

            direction_rows.append(result)

            if overlap_genes:
                leading_edges.append({
                    "contrast_name": contrast_name,
                    "direction": direction,
                    "gene_set": gene_set["gene_set"],
                    "overlap_genes": ",".join(overlap_genes),
                    "overlap_count": observed_successes
                })

        benjamini_hochberg(direction_rows, "p_value", "fdr")
        direction_rows.sort(
            key=lambda row: (
                parse_float(row["fdr"]) is None,
                parse_float(row["fdr"]) if parse_float(row["fdr"]) is not None else 1e9,
                parse_float(row["p_value"]) if parse_float(row["p_value"]) is not None else 1e9,
                -int(row["overlap_count"])
            )
        )

        significant_count = sum(
            1 for row in direction_rows
            if parse_float(row["fdr"]) is not None
            and parse_float(row["fdr"]) <= fdr_threshold
        )

        summary_rows.append({
            "contrast_name": contrast_name,
            "direction": direction,
            "universe_gene_count": population_size,
            "hit_gene_count": draw_count,
            "tested_gene_sets": len(direction_rows),
            "significant_gene_sets": significant_count
        })

        results.extend(direction_rows)

result_fields = [
    "contrast_name",
    "direction",
    "gene_set",
    "description",
    "universe_gene_count",
    "hit_gene_count",
    "gene_set_size_in_universe",
    "overlap_count",
    "expected_overlap",
    "fold_enrichment",
    "p_value",
    "fdr",
    "overlap_genes"
]

write_tsv(OUTDIR / "pathway_enrichment_results.tsv", results, result_fields)

significant_results = [
    row for row in results
    if parse_float(row["fdr"]) is not None
    and parse_float(row["fdr"]) <= fdr_threshold
]

write_tsv(
    OUTDIR / "significant_pathway_enrichments.tsv",
    significant_results,
    result_fields
)

write_tsv(
    OUTDIR / "enrichment_summary_by_contrast.tsv",
    summary_rows,
    [
        "contrast_name",
        "direction",
        "universe_gene_count",
        "hit_gene_count",
        "tested_gene_sets",
        "significant_gene_sets"
    ]
)

write_tsv(
    OUTDIR / "leading_edge_genes.tsv",
    leading_edges,
    [
        "contrast_name",
        "direction",
        "gene_set",
        "overlap_genes",
        "overlap_count"
    ]
)

summary = {
    "input_gene_summary": str(GENE_SUMMARY),
    "input_gene_sets": str(gene_sets_path),
    "contrast_count": len(contrast_names),
    "gene_set_count": len(gene_sets),
    "fdr_threshold": fdr_threshold,
    "tested_enrichment_rows": len(results),
    "significant_enrichment_rows": len(significant_results),
    "outputs": {
        "pathway_enrichment_results": str(OUTDIR / "pathway_enrichment_results.tsv"),
        "significant_pathway_enrichments": str(OUTDIR / "significant_pathway_enrichments.tsv"),
        "enrichment_summary_by_contrast": str(OUTDIR / "enrichment_summary_by_contrast.tsv"),
        "leading_edge_genes": str(OUTDIR / "leading_edge_genes.tsv"),
        "html_report": str(OUTDIR / "pathway_enrichment_report.html")
    }
}

with (OUTDIR / "pathway_enrichment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

summary_html_rows = []
for row in summary_rows:
    summary_html_rows.append(
        "<tr>"
        f"<td>{row['contrast_name']}</td>"
        f"<td>{row['direction']}</td>"
        f"<td>{row['hit_gene_count']}</td>"
        f"<td>{row['tested_gene_sets']}</td>"
        f"<td>{row['significant_gene_sets']}</td>"
        "</tr>"
    )

top_html_rows = []
for row in results[:50]:
    top_html_rows.append(
        "<tr>"
        f"<td>{row['contrast_name']}</td>"
        f"<td>{row['direction']}</td>"
        f"<td>{row['gene_set']}</td>"
        f"<td>{row['overlap_count']}</td>"
        f"<td>{row['fold_enrichment']}</td>"
        f"<td>{row['p_value']}</td>"
        f"<td>{row['fdr']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR Pathway Enrichment</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin-top: 1rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.55rem; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>CRISPR Pathway Enrichment</h1>
  <p>Gene-set file: <code>{gene_sets_path}</code></p>
  <p>Gene sets tested: {len(gene_sets)}</p>
  <p>FDR threshold: {fdr_threshold}</p>
  <p>Significant enrichment rows: {len(significant_results)}</p>

  <h2>Summary by Contrast</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Direction</th>
        <th>Hit genes</th>
        <th>Tested gene sets</th>
        <th>Significant gene sets</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_html_rows)}
    </tbody>
  </table>

  <h2>Top Enrichment Results</h2>
  <table>
    <thead>
      <tr>
        <th>Contrast</th>
        <th>Direction</th>
        <th>Gene set</th>
        <th>Overlap</th>
        <th>Fold enrichment</th>
        <th>P-value</th>
        <th>FDR</th>
      </tr>
    </thead>
    <tbody>
      {''.join(top_html_rows)}
    </tbody>
  </table>

  <h2>Output Files</h2>
  <ul>
    <li><a href="pathway_enrichment_results.tsv">pathway_enrichment_results.tsv</a></li>
    <li><a href="significant_pathway_enrichments.tsv">significant_pathway_enrichments.tsv</a></li>
    <li><a href="enrichment_summary_by_contrast.tsv">enrichment_summary_by_contrast.tsv</a></li>
    <li><a href="leading_edge_genes.tsv">leading_edge_genes.tsv</a></li>
    <li><a href="pathway_enrichment_summary.json">pathway_enrichment_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "pathway_enrichment_report.html").write_text(html, encoding="utf-8")

print(f"Pathway enrichment completed for {len(contrast_names)} contrast(s).")
print(f"Gene sets tested: {len(gene_sets)}")
print(f"Significant enrichment rows: {len(significant_results)}")
print(f"Outputs written to: {OUTDIR}")