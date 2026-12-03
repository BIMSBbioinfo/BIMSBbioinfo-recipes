#!/usr/bin/env python3
# language: python

import csv
import html
import json
from pathlib import Path


OUTDIR = Path("summarize_significant_proteins")
OUTDIR.mkdir(parents=True, exist_ok=True)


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


def safe_float(value, default=None):
    try:
        return float(value)
    except Exception:
        return default


def sanitize_name(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    name = "".join(cleaned).strip("_")
    return name or "contrast"


def load_expected_labels(path):
    if not path.exists():
        return {}

    _, rows = read_tsv(path)
    labels = {}

    for row in rows:
        gene_name = row.get("gene_name", "").strip()
        direction = row.get("expected_direction", "").strip()
        if gene_name:
            labels[gene_name] = direction

    return labels


contrast_summary_path = Path("differential_protein_abundance/contrast_summary.tsv")
expected_labels_path = Path("input/reference/expected_changed_proteins.tsv")

if not contrast_summary_path.exists():
    raise SystemExit(f"Differential protein abundance contrast summary does not exist: {contrast_summary_path}")

contrast_fields, contrast_rows = read_tsv(contrast_summary_path)

required_contrast_columns = {"contrast_name", "results", "significant_results"}
missing_contrast_columns = required_contrast_columns - set(contrast_fields)
if missing_contrast_columns:
    raise SystemExit(
        "Contrast summary missing columns: "
        + ", ".join(sorted(missing_contrast_columns))
    )

expected_labels = load_expected_labels(expected_labels_path)

all_significant_rows = []
all_tested_rows = []
protein_summary = {}

for contrast in contrast_rows:
    contrast_name = contrast.get("contrast_name", "").strip()
    results_path = Path(contrast.get("results", "").strip())
    significant_path = Path(contrast.get("significant_results", "").strip())

    if not contrast_name:
        raise SystemExit("Contrast summary contains a row with empty contrast_name")

    if not results_path.exists():
        # Some older nodes may store paths relative to the contrast directory.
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

    for row in tested_rows:
        row_copy = dict(row)
        row_copy["contrast_name"] = contrast_name
        all_tested_rows.append(row_copy)

    for row in significant_rows:
        row_copy = dict(row)
        row_copy["contrast_name"] = contrast_name

        gene_name = row_copy.get("gene_name", "").strip()
        protein_id = row_copy.get("protein_id", "").strip()
        key = protein_id or gene_name

        if not key:
            continue

        direction = row_copy.get("direction", "").strip()
        log2fc = safe_float(row_copy.get("log2_fold_change", ""), 0.0)
        padj = safe_float(row_copy.get("adjusted_p_value", ""), 1.0)

        row_copy["expected_direction"] = expected_labels.get(gene_name, "")
        row_copy["matches_expected_direction"] = ""

        if row_copy["expected_direction"]:
            row_copy["matches_expected_direction"] = (
                "yes" if row_copy["expected_direction"] == direction else "no"
            )

        all_significant_rows.append(row_copy)

        if key not in protein_summary:
            protein_summary[key] = {
                "protein_id": protein_id,
                "protein_group": row_copy.get("protein_group", ""),
                "gene_name": gene_name,
                "protein_name": row_copy.get("protein_name", ""),
                "significant_contrasts": [],
                "directions": [],
                "best_adjusted_p_value": padj,
                "max_abs_log2_fold_change": abs(log2fc),
                "largest_log2_fold_change": log2fc,
                "expected_direction": expected_labels.get(gene_name, ""),
            }

        entry = protein_summary[key]
        entry["significant_contrasts"].append(contrast_name)
        entry["directions"].append(direction)

        if padj is not None and padj < entry["best_adjusted_p_value"]:
            entry["best_adjusted_p_value"] = padj

        if abs(log2fc) > entry["max_abs_log2_fold_change"]:
            entry["max_abs_log2_fold_change"] = abs(log2fc)
            entry["largest_log2_fold_change"] = log2fc

summary_rows = []

for key, entry in protein_summary.items():
    direction_set = sorted(set(entry["directions"]))
    recurring = len(set(entry["significant_contrasts"]))

    if len(direction_set) == 1:
        consensus_direction = direction_set[0]
    else:
        consensus_direction = "mixed"

    matches_expected = ""
    if entry["expected_direction"]:
        matches_expected = "yes" if entry["expected_direction"] == consensus_direction else "no"

    summary_rows.append({
        "protein_id": entry["protein_id"],
        "protein_group": entry["protein_group"],
        "gene_name": entry["gene_name"],
        "protein_name": entry["protein_name"],
        "significant_contrast_count": recurring,
        "significant_contrasts": ",".join(sorted(set(entry["significant_contrasts"]))),
        "consensus_direction": consensus_direction,
        "largest_log2_fold_change": f"{entry['largest_log2_fold_change']:.6f}",
        "max_abs_log2_fold_change": f"{entry['max_abs_log2_fold_change']:.6f}",
        "best_adjusted_p_value": f"{entry['best_adjusted_p_value']:.8g}",
        "expected_direction": entry["expected_direction"],
        "matches_expected_direction": matches_expected,
    })

summary_rows.sort(
    key=lambda row: (
        -int(row["significant_contrast_count"]),
        float(row["best_adjusted_p_value"]),
        -float(row["max_abs_log2_fold_change"]),
    )
)

summary_fields = [
    "protein_id",
    "protein_group",
    "gene_name",
    "protein_name",
    "significant_contrast_count",
    "significant_contrasts",
    "consensus_direction",
    "largest_log2_fold_change",
    "max_abs_log2_fold_change",
    "best_adjusted_p_value",
    "expected_direction",
    "matches_expected_direction",
]

write_tsv(OUTDIR / "significant_protein_summary.tsv", summary_rows, summary_fields)

significant_fields = [
    "contrast_name",
    "protein_id",
    "protein_group",
    "gene_name",
    "protein_name",
    "numerator_mean_log2",
    "denominator_mean_log2",
    "log2_fold_change",
    "p_value",
    "adjusted_p_value",
    "significant",
    "direction",
    "expected_direction",
    "matches_expected_direction",
]

if all_significant_rows:
    write_tsv(OUTDIR / "all_significant_proteins.tsv", all_significant_rows, significant_fields)
else:
    write_tsv(OUTDIR / "all_significant_proteins.tsv", [], significant_fields)

direction_rows = []
for contrast in contrast_rows:
    contrast_name = contrast.get("contrast_name", "").strip()
    contrast_sig = [
        row for row in all_significant_rows
        if row.get("contrast_name", "") == contrast_name
    ]

    up_count = sum(1 for row in contrast_sig if row.get("direction") == "up")
    down_count = sum(1 for row in contrast_sig if row.get("direction") == "down")

    direction_rows.append({
        "contrast_name": contrast_name,
        "significant_proteins": len(contrast_sig),
        "upregulated_proteins": up_count,
        "downregulated_proteins": down_count,
    })

write_tsv(
    OUTDIR / "significant_direction_summary.tsv",
    direction_rows,
    ["contrast_name", "significant_proteins", "upregulated_proteins", "downregulated_proteins"],
)

expected_evaluation_rows = []
if expected_labels:
    observed_by_gene = {
        row.get("gene_name", ""): row.get("consensus_direction", "")
        for row in summary_rows
        if row.get("gene_name", "")
    }

    for gene_name, expected_direction in sorted(expected_labels.items()):
        observed_direction = observed_by_gene.get(gene_name, "")
        expected_evaluation_rows.append({
            "gene_name": gene_name,
            "expected_direction": expected_direction,
            "observed_direction": observed_direction,
            "detected_as_significant": "yes" if observed_direction else "no",
            "matches_expected_direction": (
                "yes" if observed_direction == expected_direction else "no"
            ) if observed_direction else "no",
        })

write_tsv(
    OUTDIR / "expected_response_evaluation.tsv",
    expected_evaluation_rows,
    [
        "gene_name",
        "expected_direction",
        "observed_direction",
        "detected_as_significant",
        "matches_expected_direction",
    ],
)

total_significant = len(all_significant_rows)
unique_significant = len(summary_rows)
up_total = sum(1 for row in all_significant_rows if row.get("direction") == "up")
down_total = sum(1 for row in all_significant_rows if row.get("direction") == "down")

expected_detected = sum(
    1 for row in expected_evaluation_rows
    if row["detected_as_significant"] == "yes"
)
expected_matching = sum(
    1 for row in expected_evaluation_rows
    if row["matches_expected_direction"] == "yes"
)

summary = {
    "status": "PASS",
    "contrast_count": len(contrast_rows),
    "tested_rows": len(all_tested_rows),
    "significant_result_rows": total_significant,
    "unique_significant_proteins": unique_significant,
    "upregulated_result_rows": up_total,
    "downregulated_result_rows": down_total,
    "expected_labels_available": bool(expected_labels),
    "expected_labels": len(expected_labels),
    "expected_detected": expected_detected,
    "expected_matching_direction": expected_matching,
    "outputs": {
        "significant_protein_summary": str(OUTDIR / "significant_protein_summary.tsv"),
        "all_significant_proteins": str(OUTDIR / "all_significant_proteins.tsv"),
        "significant_direction_summary": str(OUTDIR / "significant_direction_summary.tsv"),
        "expected_response_evaluation": str(OUTDIR / "expected_response_evaluation.tsv"),
        "report": str(OUTDIR / "report.html"),
        "summary": str(OUTDIR / "significant_proteins_summary.json"),
    },
}

with (OUTDIR / "significant_proteins_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

top_rows = summary_rows[:25]

top_rows_html = "\n".join(
    "<tr>"
    + f"<td>{html.escape(row['protein_id'])}</td>"
    + f"<td>{html.escape(row['gene_name'])}</td>"
    + f"<td>{html.escape(row['consensus_direction'])}</td>"
    + f"<td>{html.escape(row['largest_log2_fold_change'])}</td>"
    + f"<td>{html.escape(row['best_adjusted_p_value'])}</td>"
    + f"<td>{html.escape(row['significant_contrasts'])}</td>"
    + "</tr>"
    for row in top_rows
)

direction_rows_html = "\n".join(
    "<tr>"
    + f"<td>{html.escape(row['contrast_name'])}</td>"
    + f"<td>{row['significant_proteins']}</td>"
    + f"<td>{row['upregulated_proteins']}</td>"
    + f"<td>{row['downregulated_proteins']}</td>"
    + "</tr>"
    for row in direction_rows
)

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Significant Protein Summary</title>
</head>
<body>
  <h1>Significant Protein Summary</h1>
  <p>Summary of significant differentially abundant proteins across contrasts.</p>

  <h2>Overview</h2>
  <ul>
    <li>Contrasts: <code>{len(contrast_rows)}</code></li>
    <li>Significant result rows: <code>{total_significant}</code></li>
    <li>Unique significant proteins: <code>{unique_significant}</code></li>
    <li>Upregulated result rows: <code>{up_total}</code></li>
    <li>Downregulated result rows: <code>{down_total}</code></li>
  </ul>

  <h2>Direction Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Contrast</th>
      <th>Significant proteins</th>
      <th>Upregulated</th>
      <th>Downregulated</th>
    </tr>
    {direction_rows_html}
  </table>

  <h2>Top Significant Proteins</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr>
      <th>Protein ID</th>
      <th>Gene</th>
      <th>Direction</th>
      <th>Largest log2FC</th>
      <th>Best adjusted p-value</th>
      <th>Contrasts</th>
    </tr>
    {top_rows_html}
  </table>

  <h2>Tables</h2>
  <ul>
    <li><a href="significant_protein_summary.tsv">significant_protein_summary.tsv</a></li>
    <li><a href="all_significant_proteins.tsv">all_significant_proteins.tsv</a></li>
    <li><a href="significant_direction_summary.tsv">significant_direction_summary.tsv</a></li>
    <li><a href="expected_response_evaluation.tsv">expected_response_evaluation.tsv</a></li>
    <li><a href="significant_proteins_summary.json">significant_proteins_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("Summarized significant proteins.")
print(f"Unique significant proteins: {unique_significant}")
print(f"Significant result rows: {total_significant}")
print(f"Outputs written to: {OUTDIR}")