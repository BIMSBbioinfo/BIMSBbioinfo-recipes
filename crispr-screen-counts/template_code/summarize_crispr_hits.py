#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path


OUTDIR = Path("summarize_crispr_hits")
CONTRAST_DIR = OUTDIR / "contrasts"
OUTDIR.mkdir(parents=True, exist_ok=True)
CONTRAST_DIR.mkdir(parents=True, exist_ok=True)

RUN_MANIFEST = Path("run_mageck_test/mageck_run_manifest.tsv")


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


def guess_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def read_table(path, delimiter=None):
    if delimiter is None:
        delimiter = guess_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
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


def first_existing_field(fields, candidates):
    for candidate in candidates:
        if candidate in fields:
            return candidate

    lower_map = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]

    return None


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


def clean_label(value):
    cleaned = []
    for char in value:
        if char.isalnum() or char in ("_", "-", "."):
            cleaned.append(char)
        else:
            cleaned.append("_")
    result = "".join(cleaned).strip("_")
    return result or "contrast"


def load_plain_list(path):
    values = set()
    if not path.exists():
        return values
    with path.open("r", encoding="utf-8-sig") as fh:
        for line in fh:
            value = line.strip()
            if value and not value.startswith("#"):
                values.add(value)
    return values


def normalize_expected_direction(value):
    text = (value or "").strip().lower()

    if not text:
        return ""

    if (
        "positive" in text
        or "enrich" in text
        or "resistance" in text
        or "resistant" in text
    ):
        return "positive_selection"

    if (
        "negative" in text
        or "deplet" in text
        or "sensit" in text
        or "essential" in text
        or "dropout" in text
    ):
        return "negative_selection"

    return ""


def load_expected_hits(path):
    expected = []
    if not path.exists():
        return expected

    fields, rows = read_table(path)

    gene_col = first_existing_field(fields, ["gene", "Gene", "gene_id", "target_gene"])
    contrast_col = first_existing_field(fields, ["contrast_name", "contrast", "comparison"])
    behavior_col = first_existing_field(
        fields,
        ["expected_behavior", "expected_direction", "direction", "selection", "behavior"]
    )

    if gene_col is None:
        return expected

    for row in rows:
        behavior = row.get(behavior_col, "") if behavior_col else ""
        expected.append({
            "gene": row.get(gene_col, ""),
            "contrast_name": row.get(contrast_col, "") if contrast_col else "",
            "expected_behavior": behavior,
            "expected_direction": normalize_expected_direction(behavior)
        })

    return expected


inputs = read_input_json()

fdr_threshold = parse_float(get_input_value(inputs, "FDR_THRESHOLD", "0.05"))
if fdr_threshold is None:
    fdr_threshold = 0.05

expected_hits_path = Path(
    get_input_value(inputs, "EXPECTED_HITS", "input/reference/expected_hits.tsv")
)
positive_controls_path = Path(
    get_input_value(inputs, "POSITIVE_CONTROLS", "input/library/positive_control_essential_genes.txt")
)

if not RUN_MANIFEST.exists():
    raise SystemExit(f"MAGeCK run manifest not found: {RUN_MANIFEST}")

manifest_fields, manifest_rows = read_table(RUN_MANIFEST)

required_manifest_cols = {"contrast_name", "status", "gene_summary"}
missing_manifest_cols = required_manifest_cols - set(manifest_fields)
if missing_manifest_cols:
    raise SystemExit(
        "MAGeCK run manifest missing columns: "
        + ", ".join(sorted(missing_manifest_cols))
    )

all_gene_rows = []
negative_hits = []
positive_hits = []
top_hit_rows = []

for manifest_row in manifest_rows:
    contrast_name = manifest_row["contrast_name"]
    safe_name = manifest_row.get("safe_contrast_name", "") or clean_label(contrast_name)
    status = manifest_row.get("status", "")

    if status != "ok":
        raise SystemExit(
            f"MAGeCK contrast {contrast_name} is not marked ok in run manifest: {status}"
        )

    gene_summary_path = Path(manifest_row["gene_summary"])
    if not gene_summary_path.exists():
        raise SystemExit(
            f"Gene summary file does not exist for {contrast_name}: {gene_summary_path}"
        )

    fields, rows = read_table(gene_summary_path, delimiter="\t")

    gene_col = first_existing_field(fields, ["id", "gene", "Gene", "gene_id"])
    if gene_col is None:
        raise SystemExit(f"Could not find gene column in {gene_summary_path}")

    neg_score_col = first_existing_field(fields, ["neg|score", "neg_score"])
    neg_p_col = first_existing_field(fields, ["neg|p-value", "neg|pvalue", "neg_p_value"])
    neg_fdr_col = first_existing_field(fields, ["neg|fdr", "neg_fdr"])
    neg_rank_col = first_existing_field(fields, ["neg|rank", "neg_rank"])
    neg_lfc_col = first_existing_field(fields, ["neg|lfc", "neg_lfc"])

    pos_score_col = first_existing_field(fields, ["pos|score", "pos_score"])
    pos_p_col = first_existing_field(fields, ["pos|p-value", "pos|pvalue", "pos_p_value"])
    pos_fdr_col = first_existing_field(fields, ["pos|fdr", "pos_fdr"])
    pos_rank_col = first_existing_field(fields, ["pos|rank", "pos_rank"])
    pos_lfc_col = first_existing_field(fields, ["pos|lfc", "pos_lfc"])

    if neg_fdr_col is None or pos_fdr_col is None:
        raise SystemExit(
            f"MAGeCK gene summary missing neg|fdr or pos|fdr columns: {gene_summary_path}"
        )

    contrast_rows_out = []

    for row in rows:
        gene = row.get(gene_col, "").strip()

        neg_fdr = parse_float(row.get(neg_fdr_col))
        neg_p = parse_float(row.get(neg_p_col)) if neg_p_col else None
        neg_score = parse_float(row.get(neg_score_col)) if neg_score_col else None
        neg_rank = parse_float(row.get(neg_rank_col)) if neg_rank_col else None
        neg_lfc = parse_float(row.get(neg_lfc_col)) if neg_lfc_col else None

        pos_fdr = parse_float(row.get(pos_fdr_col))
        pos_p = parse_float(row.get(pos_p_col)) if pos_p_col else None
        pos_score = parse_float(row.get(pos_score_col)) if pos_score_col else None
        pos_rank = parse_float(row.get(pos_rank_col)) if pos_rank_col else None
        pos_lfc = parse_float(row.get(pos_lfc_col)) if pos_lfc_col else None

        is_negative_hit = neg_fdr is not None and neg_fdr <= fdr_threshold
        is_positive_hit = pos_fdr is not None and pos_fdr <= fdr_threshold

        out_row = {
            "contrast_name": contrast_name,
            "gene": gene,
            "negative_selection_fdr": fmt(neg_fdr),
            "negative_selection_pvalue": fmt(neg_p),
            "negative_selection_score": fmt(neg_score),
            "negative_selection_rank": fmt(neg_rank),
            "negative_selection_lfc": fmt(neg_lfc),
            "positive_selection_fdr": fmt(pos_fdr),
            "positive_selection_pvalue": fmt(pos_p),
            "positive_selection_score": fmt(pos_score),
            "positive_selection_rank": fmt(pos_rank),
            "positive_selection_lfc": fmt(pos_lfc),
            "significant_negative_selection": "yes" if is_negative_hit else "no",
            "significant_positive_selection": "yes" if is_positive_hit else "no",
            "source_gene_summary": str(gene_summary_path)
        }

        all_gene_rows.append(out_row)
        contrast_rows_out.append(out_row)

        if is_negative_hit:
            negative_hits.append(out_row)

        if is_positive_hit:
            positive_hits.append(out_row)

    contrast_outdir = CONTRAST_DIR / safe_name
    contrast_outdir.mkdir(parents=True, exist_ok=True)

    all_fields = [
        "contrast_name",
        "gene",
        "negative_selection_fdr",
        "negative_selection_pvalue",
        "negative_selection_score",
        "negative_selection_rank",
        "negative_selection_lfc",
        "positive_selection_fdr",
        "positive_selection_pvalue",
        "positive_selection_score",
        "positive_selection_rank",
        "positive_selection_lfc",
        "significant_negative_selection",
        "significant_positive_selection",
        "source_gene_summary"
    ]

    write_tsv(
        contrast_outdir / "gene_summary_standardized.tsv",
        contrast_rows_out,
        all_fields
    )

    neg_sorted = sorted(
        contrast_rows_out,
        key=lambda item: (
            parse_float(item["negative_selection_fdr"]) is None,
            parse_float(item["negative_selection_fdr"]) if parse_float(item["negative_selection_fdr"]) is not None else 1e9,
            parse_float(item["negative_selection_rank"]) if parse_float(item["negative_selection_rank"]) is not None else 1e9
        )
    )

    pos_sorted = sorted(
        contrast_rows_out,
        key=lambda item: (
            parse_float(item["positive_selection_fdr"]) is None,
            parse_float(item["positive_selection_fdr"]) if parse_float(item["positive_selection_fdr"]) is not None else 1e9,
            parse_float(item["positive_selection_rank"]) if parse_float(item["positive_selection_rank"]) is not None else 1e9
        )
    )

    for rank, item in enumerate(neg_sorted[:20], start=1):
        top_hit_rows.append({
            "contrast_name": contrast_name,
            "direction": "negative_selection",
            "top_rank": rank,
            "gene": item["gene"],
            "fdr": item["negative_selection_fdr"],
            "pvalue": item["negative_selection_pvalue"],
            "score": item["negative_selection_score"],
            "lfc": item["negative_selection_lfc"]
        })

    for rank, item in enumerate(pos_sorted[:20], start=1):
        top_hit_rows.append({
            "contrast_name": contrast_name,
            "direction": "positive_selection",
            "top_rank": rank,
            "gene": item["gene"],
            "fdr": item["positive_selection_fdr"],
            "pvalue": item["positive_selection_pvalue"],
            "score": item["positive_selection_score"],
            "lfc": item["positive_selection_lfc"]
        })


all_fields = [
    "contrast_name",
    "gene",
    "negative_selection_fdr",
    "negative_selection_pvalue",
    "negative_selection_score",
    "negative_selection_rank",
    "negative_selection_lfc",
    "positive_selection_fdr",
    "positive_selection_pvalue",
    "positive_selection_score",
    "positive_selection_rank",
    "positive_selection_lfc",
    "significant_negative_selection",
    "significant_positive_selection",
    "source_gene_summary"
]

write_tsv(OUTDIR / "all_contrasts_gene_summary.tsv", all_gene_rows, all_fields)
write_tsv(OUTDIR / "significant_negative_selection_hits.tsv", negative_hits, all_fields)
write_tsv(OUTDIR / "significant_positive_selection_hits.tsv", positive_hits, all_fields)

top_fields = [
    "contrast_name",
    "direction",
    "top_rank",
    "gene",
    "fdr",
    "pvalue",
    "score",
    "lfc"
]
write_tsv(OUTDIR / "top_hits_by_contrast.tsv", top_hit_rows, top_fields)

expected_hits = load_expected_hits(expected_hits_path)
expected_rows = []

if expected_hits:
    hit_lookup = {}
    for row in all_gene_rows:
        hit_lookup[(row["contrast_name"], row["gene"])] = row

    for expected in expected_hits:
        gene = expected["gene"]
        contrast_name = expected["contrast_name"]
        expected_behavior = expected["expected_behavior"]
        expected_direction = expected["expected_direction"]

        candidate_rows = []
        if contrast_name:
            if (contrast_name, gene) in hit_lookup:
                candidate_rows = [hit_lookup[(contrast_name, gene)]]
        else:
            candidate_rows = [
                row for row in all_gene_rows
                if row["gene"] == gene
            ]

        if not candidate_rows:
            expected_rows.append({
                "expected_gene": gene,
                "expected_contrast": contrast_name,
                "expected_behavior": expected_behavior,
                "expected_direction": expected_direction,
                "observed_contrast": "",
                "recovered": "no",
                "observed_direction": "",
                "negative_selection_fdr": "",
                "positive_selection_fdr": ""
            })
            continue

        for row in candidate_rows:
            observed_directions = []
            if row["significant_negative_selection"] == "yes":
                observed_directions.append("negative_selection")
            if row["significant_positive_selection"] == "yes":
                observed_directions.append("positive_selection")

            if not observed_directions:
                observed_directions = ["not_significant"]

            if expected_direction == "negative_selection":
                recovered = "yes" if row["significant_negative_selection"] == "yes" else "no"
            elif expected_direction == "positive_selection":
                recovered = "yes" if row["significant_positive_selection"] == "yes" else "no"
            else:
                recovered = "yes" if (
                    row["significant_negative_selection"] == "yes"
                    or row["significant_positive_selection"] == "yes"
                ) else "no"

            expected_rows.append({
                "expected_gene": gene,
                "expected_contrast": contrast_name,
                "expected_behavior": expected_behavior,
                "expected_direction": expected_direction,
                "observed_contrast": row["contrast_name"],
                "recovered": recovered,
                "observed_direction": ",".join(observed_directions),
                "negative_selection_fdr": row["negative_selection_fdr"],
                "positive_selection_fdr": row["positive_selection_fdr"]
            })

if expected_rows:
    write_tsv(
        OUTDIR / "expected_hit_recovery.tsv",
        expected_rows,
        [
            "expected_gene",
            "expected_contrast",
            "expected_behavior",
            "expected_direction",
            "observed_contrast",
            "recovered",
            "observed_direction",
            "negative_selection_fdr",
            "positive_selection_fdr"
        ]
    )

positive_controls = load_plain_list(positive_controls_path)
positive_control_rows = []

if positive_controls:
    for gene in sorted(positive_controls):
        gene_rows = [row for row in all_gene_rows if row["gene"] == gene]
        if not gene_rows:
            positive_control_rows.append({
                "gene": gene,
                "observed": "no",
                "best_contrast": "",
                "best_negative_selection_fdr": "",
                "significant_negative_selection": "no"
            })
            continue

        best = sorted(
            gene_rows,
            key=lambda item: (
                parse_float(item["negative_selection_fdr"]) is None,
                parse_float(item["negative_selection_fdr"]) if parse_float(item["negative_selection_fdr"]) is not None else 1e9
            )
        )[0]

        positive_control_rows.append({
            "gene": gene,
            "observed": "yes",
            "best_contrast": best["contrast_name"],
            "best_negative_selection_fdr": best["negative_selection_fdr"],
            "significant_negative_selection": best["significant_negative_selection"]
        })

if positive_control_rows:
    write_tsv(
        OUTDIR / "positive_control_recovery.tsv",
        positive_control_rows,
        [
            "gene",
            "observed",
            "best_contrast",
            "best_negative_selection_fdr",
            "significant_negative_selection"
        ]
    )

summary_by_contrast = []
for manifest_row in manifest_rows:
    contrast_name = manifest_row["contrast_name"]
    rows_for_contrast = [
        row for row in all_gene_rows
        if row["contrast_name"] == contrast_name
    ]
    neg_count = sum(
        1 for row in rows_for_contrast
        if row["significant_negative_selection"] == "yes"
    )
    pos_count = sum(
        1 for row in rows_for_contrast
        if row["significant_positive_selection"] == "yes"
    )
    summary_by_contrast.append({
        "contrast_name": contrast_name,
        "tested_genes": len(rows_for_contrast),
        "significant_negative_selection_hits": neg_count,
        "significant_positive_selection_hits": pos_count
    })

write_tsv(
    OUTDIR / "summary_by_contrast.tsv",
    summary_by_contrast,
    [
        "contrast_name",
        "tested_genes",
        "significant_negative_selection_hits",
        "significant_positive_selection_hits"
    ]
)

summary = {
    "input_run_manifest": str(RUN_MANIFEST),
    "contrast_count": len(manifest_rows),
    "tested_gene_rows": len(all_gene_rows),
    "fdr_threshold": fdr_threshold,
    "significant_negative_selection_hits": len(negative_hits),
    "significant_positive_selection_hits": len(positive_hits),
    "expected_hits_checked": len(expected_hits),
    "positive_control_genes_checked": len(positive_controls),
    "outputs": {
        "all_contrasts_gene_summary": str(OUTDIR / "all_contrasts_gene_summary.tsv"),
        "significant_negative_selection_hits": str(OUTDIR / "significant_negative_selection_hits.tsv"),
        "significant_positive_selection_hits": str(OUTDIR / "significant_positive_selection_hits.tsv"),
        "top_hits_by_contrast": str(OUTDIR / "top_hits_by_contrast.tsv"),
        "summary_by_contrast": str(OUTDIR / "summary_by_contrast.tsv"),
        "expected_hit_recovery": str(OUTDIR / "expected_hit_recovery.tsv"),
        "positive_control_recovery": str(OUTDIR / "positive_control_recovery.tsv"),
        "html_report": str(OUTDIR / "crispr_hit_summary.html")
    }
}

with (OUTDIR / "crispr_hit_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

summary_rows_html = []
for row in summary_by_contrast:
    summary_rows_html.append(
        "<tr>"
        f"<td>{row['contrast_name']}</td>"
        f"<td>{row['tested_genes']}</td>"
        f"<td>{row['significant_negative_selection_hits']}</td>"
        f"<td>{row['significant_positive_selection_hits']}</td>"
        "</tr>"
    )

top_rows_html = []
for row in top_hit_rows[:40]:
    top_rows_html.append(
        "<tr>"
        f"<td>{row['contrast_name']}</td>"
        f"<td>{row['direction']}</td>"
        f"<td>{row['top_rank']}</td>"
        f"<td>{row['gene']}</td>"
        f"<td>{row['fdr']}</td>"
        f"<td>{row['lfc']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR Hit Summary</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin-top: 1rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.55rem; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>CRISPR Hit Summary</h1>
  <p>FDR threshold: {fdr_threshold}</p>
  <p>Total significant negative-selection hits: {len(negative_hits)}</p>
  <p>Total significant positive-selection hits: {len(positive_hits)}</p>

  <h2>Summary by Contrast</h2>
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
      {''.join(summary_rows_html)}
    </tbody>
  </table>

  <h2>Top Hits</h2>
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
      {''.join(top_rows_html)}
    </tbody>
  </table>

  <h2>Output Files</h2>
  <ul>
    <li><a href="all_contrasts_gene_summary.tsv">all_contrasts_gene_summary.tsv</a></li>
    <li><a href="significant_negative_selection_hits.tsv">significant_negative_selection_hits.tsv</a></li>
    <li><a href="significant_positive_selection_hits.tsv">significant_positive_selection_hits.tsv</a></li>
    <li><a href="top_hits_by_contrast.tsv">top_hits_by_contrast.tsv</a></li>
    <li><a href="summary_by_contrast.tsv">summary_by_contrast.tsv</a></li>
    <li><a href="expected_hit_recovery.tsv">expected_hit_recovery.tsv</a></li>
    <li><a href="positive_control_recovery.tsv">positive_control_recovery.tsv</a></li>
    <li><a href="crispr_hit_summary.json">crispr_hit_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "crispr_hit_summary.html").write_text(html, encoding="utf-8")

print(f"Summarized CRISPR hits for {len(manifest_rows)} contrast(s).")
print(f"Negative-selection hits: {len(negative_hits)}")
print(f"Positive-selection hits: {len(positive_hits)}")
print(f"Outputs written to: {OUTDIR}")