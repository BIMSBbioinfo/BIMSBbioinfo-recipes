#!/usr/bin/env python3
# language: python

import csv
import html
import json
import math
from pathlib import Path


OUTDIR = Path("protein_set_enrichment")
OUTDIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default=None):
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
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Input table has no header: {path}")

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


def sanitize_name(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    name = "".join(cleaned).strip("_")
    return name or "contrast"


def load_gmt(path):
    protein_sets = []

    with path.open("r", encoding="utf-8") as fh:
        for line_number, line in enumerate(fh, start=1):
            line = line.strip()
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                raise SystemExit(
                    f"Malformed GMT line {line_number}: expected set_name, description, and at least one member"
                )

            set_name = parts[0].strip()
            description = parts[1].strip()
            members = sorted({member.strip() for member in parts[2:] if member.strip()})

            if not set_name:
                raise SystemExit(f"GMT line {line_number} has an empty set name")

            if not members:
                raise SystemExit(f"GMT line {line_number} has no protein/gene members")

            protein_sets.append({
                "set_name": set_name,
                "description": description,
                "members": set(members),
            })

    if not protein_sets:
        raise SystemExit(f"No protein sets found in GMT file: {path}")

    return protein_sets


def row_aliases(row):
    aliases = set()

    for column in ("protein_id", "gene_name", "protein_group"):
        value = row.get(column, "").strip()
        if not value:
            continue

        aliases.add(value)

        if ";" in value:
            for part in value.split(";"):
                part = part.strip()
                if part:
                    aliases.add(part)

    return aliases


def row_label(row):
    gene_name = row.get("gene_name", "").strip()
    protein_id = row.get("protein_id", "").strip()

    if gene_name and protein_id:
        return f"{gene_name}({protein_id})"
    return gene_name or protein_id


def row_matches_set(row, members):
    return bool(row_aliases(row) & members)


def log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_tail(k, K, n, N):
    if k <= 0:
        return 1.0

    max_x = min(K, n)
    min_x = max(0, n - (N - K))

    if k > max_x:
        return 0.0

    denominator = log_comb(N, n)
    probs = []

    for x in range(max(k, min_x), max_x + 1):
        log_p = log_comb(K, x) + log_comb(N - K, n - x) - denominator
        probs.append(log_p)

    if not probs:
        return 1.0

    max_log = max(probs)
    tail = sum(math.exp(value - max_log) for value in probs) * math.exp(max_log)

    return max(0.0, min(1.0, tail))


def benjamini_hochberg(pvalues):
    indexed = [
        (index, pvalue)
        for index, pvalue in enumerate(pvalues)
        if pvalue is not None and math.isfinite(pvalue)
    ]

    adjusted = [None] * len(pvalues)

    if not indexed:
        return adjusted

    indexed.sort(key=lambda item: item[1])
    m = len(indexed)
    previous = 1.0

    for rank_index in range(m - 1, -1, -1):
        original_index, pvalue = indexed[rank_index]
        rank = rank_index + 1
        value = min(previous, pvalue * m / rank)
        adjusted[original_index] = min(value, 1.0)
        previous = value

    return adjusted


inputs = read_input_json()

protein_sets_path = Path(get_input_value(inputs, "PROTEIN_SETS", "input/reference/protein_sets.gmt"))
fdr_threshold = float(get_input_value(inputs, "FDR_THRESHOLD", 0.05))

contrast_summary_path = Path("differential_protein_abundance/contrast_summary.tsv")
significant_summary_path = Path("summarize_significant_proteins/significant_protein_summary.tsv")

if not protein_sets_path.exists():
    raise SystemExit(f"Protein-set GMT file does not exist: {protein_sets_path}")

if not contrast_summary_path.exists():
    raise SystemExit(f"Differential protein abundance summary does not exist: {contrast_summary_path}")

if not significant_summary_path.exists():
    raise SystemExit(f"Significant protein summary does not exist: {significant_summary_path}")

protein_sets = load_gmt(protein_sets_path)
_, contrast_rows = read_tsv(contrast_summary_path)

all_results = []

for contrast in contrast_rows:
    contrast_name = contrast.get("contrast_name", "").strip()
    results_path = Path(contrast.get("results", "").strip())
    significant_path = Path(contrast.get("significant_results", "").strip())

    if not results_path.exists():
        fallback = Path("differential_protein_abundance") / sanitize_name(contrast_name) / "differential_protein_abundance.tsv"
        if fallback.exists():
            results_path = fallback
        else:
            raise SystemExit(f"Differential result file does not exist: {results_path}")

    if not significant_path.exists():
        fallback = Path("differential_protein_abundance") / sanitize_name(contrast_name) / "significant_proteins.tsv"
        if fallback.exists():
            significant_path = fallback
        else:
            raise SystemExit(f"Significant protein file does not exist: {significant_path}")

    _, tested_rows = read_tsv(results_path)
    _, significant_rows = read_tsv(significant_path)

    background_rows = tested_rows
    significant_all = significant_rows
    significant_up = [row for row in significant_rows if row.get("direction", "") == "up"]
    significant_down = [row for row in significant_rows if row.get("direction", "") == "down"]

    subsets = [
        ("all_significant", significant_all),
        ("upregulated", significant_up),
        ("downregulated", significant_down),
    ]

    N = len(background_rows)

    if N == 0:
        continue

    for subset_name, subset_rows in subsets:
        n = len(subset_rows)

        for protein_set in protein_sets:
            members = protein_set["members"]

            background_hits = [
                row for row in background_rows
                if row_matches_set(row, members)
            ]

            subset_hits = [
                row for row in subset_rows
                if row_matches_set(row, members)
            ]

            K = len(background_hits)
            k = len(subset_hits)

            if n == 0 or K == 0:
                p_value = 1.0
            else:
                p_value = hypergeom_tail(k, K, n, N)

            enrichment_ratio = ""
            if n > 0 and N > 0 and K > 0:
                observed_fraction = k / n
                background_fraction = K / N
                enrichment_ratio = observed_fraction / background_fraction if background_fraction > 0 else ""

            matched = sorted({row_label(row) for row in subset_hits if row_label(row)})

            all_results.append({
                "contrast_name": contrast_name,
                "subset": subset_name,
                "set_name": protein_set["set_name"],
                "description": protein_set["description"],
                "set_size_in_background": K,
                "background_size": N,
                "significant_subset_size": n,
                "overlap_count": k,
                "enrichment_ratio": f"{enrichment_ratio:.6f}" if enrichment_ratio != "" else "",
                "p_value": f"{p_value:.8g}",
                "adjusted_p_value": "",
                "significant": "no",
                "matched_proteins": ",".join(matched),
            })

adjusted_values = benjamini_hochberg([
    float(row["p_value"])
    for row in all_results
])

for row, padj in zip(all_results, adjusted_values):
    row["adjusted_p_value"] = f"{padj:.8g}" if padj is not None else ""
    row["significant"] = (
        "yes"
        if padj is not None
        and padj <= fdr_threshold
        and int(row["overlap_count"]) > 0
        else "no"
    )

all_results.sort(
    key=lambda row: (
        float(row["adjusted_p_value"]) if row["adjusted_p_value"] else 1.0,
        float(row["p_value"]),
        -int(row["overlap_count"]),
        row["contrast_name"],
        row["subset"],
        row["set_name"],
    )
)

fields = [
    "contrast_name",
    "subset",
    "set_name",
    "description",
    "set_size_in_background",
    "background_size",
    "significant_subset_size",
    "overlap_count",
    "enrichment_ratio",
    "p_value",
    "adjusted_p_value",
    "significant",
    "matched_proteins",
]

enrichment_path = OUTDIR / "enrichment_results.tsv"
write_tsv(enrichment_path, all_results, fields)

significant_results = [row for row in all_results if row["significant"] == "yes"]
significant_path = OUTDIR / "significant_enrichment.tsv"
write_tsv(significant_path, significant_results, fields)

summary_rows = []

for contrast in sorted({row["contrast_name"] for row in all_results}):
    for subset in ["all_significant", "upregulated", "downregulated"]:
        rows = [
            row for row in all_results
            if row["contrast_name"] == contrast and row["subset"] == subset
        ]
        sig_rows = [row for row in rows if row["significant"] == "yes"]

        summary_rows.append({
            "contrast_name": contrast,
            "subset": subset,
            "tested_sets": len(rows),
            "significant_sets": len(sig_rows),
            "top_set": rows[0]["set_name"] if rows else "",
            "top_adjusted_p_value": rows[0]["adjusted_p_value"] if rows else "",
        })

summary_table_path = OUTDIR / "enrichment_summary.tsv"
write_tsv(
    summary_table_path,
    summary_rows,
    [
        "contrast_name",
        "subset",
        "tested_sets",
        "significant_sets",
        "top_set",
        "top_adjusted_p_value",
    ],
)

summary = {
    "status": "PASS",
    "protein_sets": str(protein_sets_path),
    "protein_set_count": len(protein_sets),
    "contrast_count": len(contrast_rows),
    "tested_enrichment_rows": len(all_results),
    "significant_enrichment_rows": len(significant_results),
    "fdr_threshold": fdr_threshold,
    "outputs": {
        "enrichment_results": str(enrichment_path),
        "significant_enrichment": str(significant_path),
        "enrichment_summary": str(summary_table_path),
        "report": str(OUTDIR / "report.html"),
        "summary": str(OUTDIR / "protein_set_enrichment_summary.json"),
    },
}

with (OUTDIR / "protein_set_enrichment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

top_rows = all_results[:25]
top_rows_html = "\n".join(
    "<tr>"
    + f"<td>{html.escape(row['contrast_name'])}</td>"
    + f"<td>{html.escape(row['subset'])}</td>"
    + f"<td>{html.escape(row['set_name'])}</td>"
    + f"<td>{row['overlap_count']}/{row['significant_subset_size']}</td>"
    + f"<td>{html.escape(row['enrichment_ratio'])}</td>"
    + f"<td>{html.escape(row['adjusted_p_value'])}</td>"
    + f"<td>{html.escape(row['significant'])}</td>"
    + "</tr>"
    for row in top_rows
)

summary_rows_html = "\n".join(
    "<tr>"
    + f"<td>{html.escape(row['contrast_name'])}</td>"
    + f"<td>{html.escape(row['subset'])}</td>"
    + f"<td>{row['tested_sets']}</td>"
    + f"<td>{row['significant_sets']}</td>"
    + f"<td>{html.escape(row['top_set'])}</td>"
    + f"<td>{html.escape(row['top_adjusted_p_value'])}</td>"
    + "</tr>"
    for row in summary_rows
)

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Protein Set Enrichment</title>
</head>
<body>
  <h1>Protein Set Enrichment</h1>
  <p>
    Over-representation analysis of significant differentially abundant proteins
    against the protein sets supplied in <code>{html.escape(str(protein_sets_path))}</code>.
  </p>

  <h2>Overview</h2>
  <ul>
    <li>Protein sets tested: <code>{len(protein_sets)}</code></li>
    <li>Contrasts: <code>{len(contrast_rows)}</code></li>
    <li>Enrichment tests: <code>{len(all_results)}</code></li>
    <li>Significant enrichment rows: <code>{len(significant_results)}</code></li>
    <li>FDR threshold: <code>{fdr_threshold}</code></li>
  </ul>

  <h2>Summary by Contrast and Direction</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Contrast</th>
      <th>Subset</th>
      <th>Tested sets</th>
      <th>Significant sets</th>
      <th>Top set</th>
      <th>Top adjusted p-value</th>
    </tr>
    {summary_rows_html}
  </table>

  <h2>Top Enrichment Results</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Contrast</th>
      <th>Subset</th>
      <th>Set</th>
      <th>Overlap</th>
      <th>Enrichment ratio</th>
      <th>Adjusted p-value</th>
      <th>Significant</th>
    </tr>
    {top_rows_html}
  </table>

  <h2>Tables</h2>
  <ul>
    <li><a href="enrichment_results.tsv">enrichment_results.tsv</a></li>
    <li><a href="significant_enrichment.tsv">significant_enrichment.tsv</a></li>
    <li><a href="enrichment_summary.tsv">enrichment_summary.tsv</a></li>
    <li><a href="protein_set_enrichment_summary.json">protein_set_enrichment_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("Protein set enrichment complete.")
print(f"Protein sets: {len(protein_sets)}")
print(f"Enrichment tests: {len(all_results)}")
print(f"Significant enrichment rows: {len(significant_results)}")
print(f"Outputs written to: {OUTDIR}")