#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("signature_mutation_and_lineage_summary")
PLOTS_DIR = OUTDIR / "plots"

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

LINEAGE_EVIDENCE = OUTDIR / "lineage_evidence_by_sample.tsv"
TOP_LINEAGE = OUTDIR / "top_lineage_by_sample.tsv"
SIGNATURE_MATRIX = OUTDIR / "signature_mutation_alt_fraction_matrix.tsv"
SIGNATURE_OBSERVATION_SUMMARY = OUTDIR / "signature_mutation_observation_summary.tsv"
LINEAGE_BY_LOCATION_DATE = OUTDIR / "lineage_summary_by_location_date.tsv"
LINEAGE_MANIFEST = OUTDIR / "lineage_summary_manifest.tsv"
ISSUES_CSV = OUTDIR / "lineage_summary_issues.csv"
SUMMARY_JSON = OUTDIR / "signature_mutation_and_lineage_summary.json"
REPORT_HTML = OUTDIR / "report.html"

LINEAGE_SUPPORT_PLOT = PLOTS_DIR / "lineage_relative_support.svg"
SIGNATURE_HEATMAP = PLOTS_DIR / "signature_mutation_heatmap.svg"

MIN_COVERAGE_DEPTH = 10
MIN_OBSERVED_ALT_FRACTION = 0.02
MIN_PASSING_ALT_FRACTION = 0.05
MIN_LINEAGE_SUPPORT = 0.10


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def to_float(value, default=0.0):
    try:
        if value in ("", None):
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def to_int(value, default=0):
    try:
        if value in ("", None):
            return default
        return int(float(value))
    except (TypeError, ValueError):
        return default


def pick(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value not in ("", None):
            return str(value).strip()
    return default


def split_values(value):
    return [
        item.strip()
        for item in str(value or "").split(";")
        if item.strip()
    ]


def load_sample_metadata():
    metadata = {}

    for path in [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    ]:
        rows = read_tsv(path)
        if not rows:
            continue

        for row in rows:
            sample = pick(row, ["sample", "name", "sample_id", "id"])
            if not sample:
                continue

            metadata[sample] = {
                "collection_date": pick(row, ["collection_date", "date", "sampling_date"]),
                "location_name": pick(row, ["location_name", "location", "site"]),
                "coordinates_lat": pick(row, ["coordinates_lat", "latitude", "lat"]),
                "coordinates_long": pick(row, ["coordinates_long", "longitude", "lon", "long"]),
            }

        if metadata:
            return metadata

    return metadata


def load_coverage_qc():
    coverage = {}

    for row in read_tsv(Path("alignment_and_coverage_qc/sample_alignment_qc.tsv")):
        sample = pick(row, ["sample"])
        if sample:
            coverage[sample] = {
                "mean_depth": row.get("mean_depth", ""),
                "median_depth": row.get("median_depth", ""),
                "breadth_ge10x": row.get("breadth_ge10x", ""),
                "tracked_sites_passing_fraction": row.get("tracked_sites_passing_fraction", ""),
            }

    return coverage


def load_signature_definitions():
    signature_rows = read_tsv(Path("check_sarscov2_reference_resources/signature_mutations.tsv"))
    lineage_rows = read_tsv(Path("check_sarscov2_reference_resources/lineage_signature_summary.tsv"))

    signature_by_lineage = defaultdict(dict)
    mutation_metadata = {}
    lineage_description = {}

    for row in lineage_rows:
        lineage = pick(row, ["lineage"])
        if lineage:
            lineage_description[lineage] = row.get("description", "")

    for row in signature_rows:
        lineage = pick(row, ["lineage"])
        mutation_id = pick(row, ["mutation_id"])
        if not lineage or not mutation_id:
            continue

        weight = to_float(row.get("signature_weight"), 1.0)
        signature_by_lineage[lineage][mutation_id] = weight

        mutation_metadata[mutation_id] = {
            "position_1based": row.get("genome_position", ""),
            "ref": row.get("ref", ""),
            "alt": row.get("alt", ""),
            "gene": row.get("gene", ""),
            "protein_change": row.get("protein_change", ""),
        }

    return signature_by_lineage, mutation_metadata, lineage_description


def infer_signature_definitions_from_observations(rows):
    signature_by_lineage = defaultdict(dict)
    mutation_metadata = {}

    for row in rows:
        mutation_id = pick(row, ["mutation_id"])
        if not mutation_id:
            continue

        weight = to_float(row.get("signature_weight"), 1.0)
        lineages = split_values(row.get("signature_lineages") or row.get("lineages"))

        for lineage in lineages:
            signature_by_lineage[lineage][mutation_id] = weight

        mutation_metadata[mutation_id] = {
            "position_1based": row.get("position_1based", ""),
            "ref": row.get("expected_ref", ""),
            "alt": row.get("expected_alt", ""),
            "gene": row.get("gene", ""),
            "protein_change": row.get("protein_change", ""),
        }

    return signature_by_lineage, mutation_metadata


def classify_observation(row):
    depth = to_int(row.get("depth"))
    alt_fraction = to_float(row.get("alt_fraction"))
    observed = pick(row, ["observed"]).lower()
    passes = pick(row, ["passes_call_threshold"]).lower()
    filter_status = pick(row, ["filter"])

    covered = depth >= MIN_COVERAGE_DEPTH

    is_observed = (
        observed == "yes"
        or alt_fraction >= MIN_OBSERVED_ALT_FRACTION
        or to_int(row.get("alt_count")) > 0
    )

    is_passing = (
        passes == "yes"
        or filter_status == "PASS"
        or (depth >= MIN_COVERAGE_DEPTH and alt_fraction >= MIN_PASSING_ALT_FRACTION)
    )

    return covered, is_observed, is_passing


def html_table(rows, fields, max_rows=90):
    if not rows:
        return "<p>No rows.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
        + suffix
    )


def draw_lineage_support_svg(path, rows):
    samples = sorted(set(row["sample"] for row in rows))
    lineages = sorted(set(row["lineage"] for row in rows))

    colors = [
        "#3366AA",
        "#CC6677",
        "#228833",
        "#AA4499",
        "#DDCC77",
        "#44AA99",
        "#882255",
        "#999933",
    ]
    color_by_lineage = {
        lineage: colors[i % len(colors)]
        for i, lineage in enumerate(lineages)
    }

    by_sample_lineage = defaultdict(dict)
    for row in rows:
        by_sample_lineage[row["sample"]][row["lineage"]] = to_float(row.get("relative_signature_support"))

    width = 1150
    left = 210
    right = 80
    top = 78
    bar_h = 30
    gap = 13
    plot_w = width - left - right
    height = top + max(1, len(samples)) * (bar_h + gap) + 90

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="32" font-family="Arial" font-size="21" font-weight="bold">Relative lineage signature support</text>',
    ]

    legend_x = left
    legend_y = 54
    for lineage in lineages:
        svg.append(f'<rect x="{legend_x}" y="{legend_y - 12}" width="14" height="14" fill="{color_by_lineage[lineage]}"/>')
        svg.append(f'<text x="{legend_x + 20}" y="{legend_y}" font-family="Arial" font-size="12">{html.escape(lineage)}</text>')
        legend_x += 125

    for i, sample in enumerate(samples):
        y = top + i * (bar_h + gap)
        x = left

        svg.append(f'<text x="20" y="{y + 20}" font-family="Arial" font-size="13">{html.escape(sample)}</text>')
        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" fill="#EEEEEE"/>')

        for lineage in lineages:
            value = by_sample_lineage[sample].get(lineage, 0.0)
            segment = plot_w * value
            if segment > 0:
                svg.append(
                    f'<rect x="{x:.2f}" y="{y}" width="{segment:.2f}" height="{bar_h}" fill="{color_by_lineage[lineage]}"/>'
                )
            x += segment

        svg.append(f'<rect x="{left}" y="{y}" width="{plot_w}" height="{bar_h}" fill="none" stroke="#333" stroke-width="0.5"/>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


def draw_signature_heatmap_svg(path, matrix_rows, mutation_ids):
    samples = [row["sample"] for row in matrix_rows]
    cell_w = 36
    cell_h = 28
    left = 180
    top = 170
    right = 30
    bottom = 50
    width = left + max(1, len(mutation_ids)) * cell_w + right
    height = top + max(1, len(samples)) * cell_h + bottom

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="32" font-family="Arial" font-size="21" font-weight="bold">Signature mutation alternate-allele fractions</text>',
    ]

    for j, mutation_id in enumerate(mutation_ids):
        x = left + j * cell_w + 20
        svg.append(
            f'<text x="{x}" y="{top - 12}" font-family="Arial" font-size="11" transform="rotate(-60 {x},{top - 12})">{html.escape(mutation_id)}</text>'
        )

    for i, row in enumerate(matrix_rows):
        y = top + i * cell_h
        sample = row["sample"]
        svg.append(f'<text x="20" y="{y + 18}" font-family="Arial" font-size="12">{html.escape(sample)}</text>')

        for j, mutation_id in enumerate(mutation_ids):
            x = left + j * cell_w
            value = to_float(row.get(mutation_id))
            clamped = max(0.0, min(value, 1.0))
            red = int(255 - 155 * clamped)
            green = int(255 - 215 * clamped)
            blue = int(255 - 215 * clamped)
            color = f"rgb({red},{green},{blue})"

            svg.append(f'<rect x="{x}" y="{y}" width="{cell_w}" height="{cell_h}" fill="{color}" stroke="#FFFFFF" stroke-width="1"/>')
            if value >= 0.05:
                svg.append(f'<text x="{x + 6}" y="{y + 18}" font-family="Arial" font-size="9">{value:.2f}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


issues = []

signature_observations_path = Path("annotate_and_parse_mutations/signature_mutation_observations.tsv")
if not signature_observations_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(signature_observations_path),
        "issue": "Signature mutation observation table does not exist",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])
    raise SystemExit(f"Signature mutation and lineage summary setup failed. See {ISSUES_CSV}")

signature_observations = read_tsv(signature_observations_path)

if not signature_observations:
    issues.append({
        "severity": "ERROR",
        "file": str(signature_observations_path),
        "issue": "Signature mutation observation table contains no rows",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])
    raise SystemExit(f"Signature mutation and lineage summary setup failed. See {ISSUES_CSV}")

signature_by_lineage, mutation_metadata, lineage_description = load_signature_definitions()

if not signature_by_lineage:
    signature_by_lineage, mutation_metadata = infer_signature_definitions_from_observations(signature_observations)
    issues.append({
        "severity": "WARNING",
        "file": str(signature_observations_path),
        "issue": "Lineage signature definitions were inferred from observed annotation rows",
    })

if not signature_by_lineage:
    issues.append({
        "severity": "ERROR",
        "file": str(signature_observations_path),
        "issue": "No lineage-to-signature mutation mapping could be determined",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])
    raise SystemExit(f"Signature mutation and lineage summary setup failed. See {ISSUES_CSV}")

metadata = load_sample_metadata()
coverage_qc = load_coverage_qc()

samples = sorted(set(row.get("sample", "") for row in signature_observations if row.get("sample", "")))
lineages = sorted(signature_by_lineage)

observation_by_sample_mutation = {}
for row in signature_observations:
    sample = pick(row, ["sample"])
    mutation_id = pick(row, ["mutation_id"])
    if sample and mutation_id:
        observation_by_sample_mutation[(sample, mutation_id)] = row

signature_observation_rows = []
for row in signature_observations:
    sample = pick(row, ["sample"])
    mutation_id = pick(row, ["mutation_id"])
    lineages_for_mutation = split_values(row.get("signature_lineages") or row.get("lineages"))
    covered, observed, passing = classify_observation(row)

    signature_observation_rows.append({
        "sample": sample,
        "mutation_id": mutation_id,
        "position_1based": row.get("position_1based", ""),
        "gene": row.get("gene", ""),
        "protein_change": row.get("protein_change", ""),
        "lineages": ";".join(lineages_for_mutation),
        "depth": row.get("depth", ""),
        "alt_count": row.get("alt_count", ""),
        "alt_fraction": row.get("alt_fraction", ""),
        "covered": "yes" if covered else "no",
        "observed": "yes" if observed else "no",
        "passing": "yes" if passing else "no",
        "filter": row.get("filter", ""),
    })

lineage_evidence_rows = []

for sample in samples:
    sample_scores = {}
    raw_rows_for_sample = []

    for lineage in lineages:
        mutation_weights = signature_by_lineage[lineage]
        total_weight = sum(mutation_weights.values())

        covered_weight = 0.0
        observed_weight = 0.0
        passing_weight = 0.0
        weighted_alt_fraction_sum = 0.0

        covered_count = 0
        observed_count = 0
        passing_count = 0
        defined_count = len(mutation_weights)

        alt_fractions = []

        for mutation_id, weight in mutation_weights.items():
            obs = observation_by_sample_mutation.get((sample, mutation_id))
            if obs is None:
                continue

            alt_fraction = to_float(obs.get("alt_fraction"))
            covered, observed, passing = classify_observation(obs)

            if covered:
                covered_count += 1
                covered_weight += weight

            if observed:
                observed_count += 1
                observed_weight += weight
                weighted_alt_fraction_sum += alt_fraction * weight
                alt_fractions.append(alt_fraction)

            if passing:
                passing_count += 1
                passing_weight += weight

        mean_alt_fraction = round(sum(alt_fractions) / len(alt_fractions), 5) if alt_fractions else 0.0
        coverage_fraction = round(covered_count / defined_count, 5) if defined_count else 0.0
        observed_fraction = round(observed_count / defined_count, 5) if defined_count else 0.0
        passing_fraction = round(passing_count / defined_count, 5) if defined_count else 0.0

        if covered_weight > 0:
            weighted_signature_score = weighted_alt_fraction_sum / covered_weight
        else:
            weighted_signature_score = 0.0

        weighted_signature_score = round(weighted_signature_score, 6)
        sample_scores[lineage] = weighted_signature_score

        row = {
            "sample": sample,
            "collection_date": metadata.get(sample, {}).get("collection_date", ""),
            "location_name": metadata.get(sample, {}).get("location_name", ""),
            "lineage": lineage,
            "description": lineage_description.get(lineage, ""),
            "defined_signature_count": defined_count,
            "covered_signature_count": covered_count,
            "observed_signature_count": observed_count,
            "passing_signature_count": passing_count,
            "coverage_fraction": coverage_fraction,
            "observed_fraction": observed_fraction,
            "passing_fraction": passing_fraction,
            "total_signature_weight": round(total_weight, 5),
            "covered_signature_weight": round(covered_weight, 5),
            "observed_signature_weight": round(observed_weight, 5),
            "passing_signature_weight": round(passing_weight, 5),
            "weighted_alt_fraction_sum": round(weighted_alt_fraction_sum, 6),
            "mean_observed_alt_fraction": mean_alt_fraction,
            "weighted_signature_score": weighted_signature_score,
            "relative_signature_support": 0.0,
            "sample_mean_depth": coverage_qc.get(sample, {}).get("mean_depth", ""),
            "sample_breadth_ge10x": coverage_qc.get(sample, {}).get("breadth_ge10x", ""),
        }

        raw_rows_for_sample.append(row)

    total_score = sum(sample_scores.values())

    for row in raw_rows_for_sample:
        if total_score > 0:
            row["relative_signature_support"] = round(row["weighted_signature_score"] / total_score, 6)
        else:
            row["relative_signature_support"] = 0.0

        if row["relative_signature_support"] >= MIN_LINEAGE_SUPPORT and row["observed_signature_count"] > 0:
            row["support_status"] = "supported"
        elif row["covered_signature_count"] == 0:
            row["support_status"] = "not_evaluable"
        else:
            row["support_status"] = "low_support"

        lineage_evidence_rows.append(row)

top_lineage_rows = []

for sample in samples:
    rows = [row for row in lineage_evidence_rows if row["sample"] == sample]
    rows = sorted(
        rows,
        key=lambda row: (
            to_float(row["relative_signature_support"]),
            to_float(row["weighted_signature_score"]),
            to_int(row["observed_signature_count"]),
        ),
        reverse=True,
    )

    if rows:
        top = rows[0]
        top_lineage_rows.append({
            "sample": sample,
            "collection_date": top.get("collection_date", ""),
            "location_name": top.get("location_name", ""),
            "top_lineage": top["lineage"],
            "top_relative_signature_support": top["relative_signature_support"],
            "top_weighted_signature_score": top["weighted_signature_score"],
            "top_observed_signature_count": top["observed_signature_count"],
            "top_passing_signature_count": top["passing_signature_count"],
            "support_status": top["support_status"],
        })

mutation_ids = sorted(
    set(
        mutation_id
        for mutation_map in signature_by_lineage.values()
        for mutation_id in mutation_map
    )
)

matrix_rows = []
for sample in samples:
    row = {"sample": sample}
    for mutation_id in mutation_ids:
        obs = observation_by_sample_mutation.get((sample, mutation_id))
        row[mutation_id] = to_float(obs.get("alt_fraction")) if obs else 0.0
    matrix_rows.append(row)

grouped = defaultdict(list)
for row in lineage_evidence_rows:
    key = (
        row.get("collection_date", ""),
        row.get("location_name", ""),
        row.get("lineage", ""),
    )
    grouped[key].append(row)

lineage_by_location_date_rows = []
for (collection_date, location_name, lineage), rows in sorted(grouped.items()):
    supports = [to_float(row.get("relative_signature_support")) for row in rows]
    scores = [to_float(row.get("weighted_signature_score")) for row in rows]
    supported_samples = sum(1 for row in rows if row.get("support_status") == "supported")

    lineage_by_location_date_rows.append({
        "collection_date": collection_date,
        "location_name": location_name,
        "lineage": lineage,
        "sample_count": len(rows),
        "supported_sample_count": supported_samples,
        "mean_relative_signature_support": round(sum(supports) / len(supports), 6) if supports else 0.0,
        "max_relative_signature_support": round(max(supports), 6) if supports else 0.0,
        "mean_weighted_signature_score": round(sum(scores) / len(scores), 6) if scores else 0.0,
    })

if not any(to_float(row["relative_signature_support"]) >= MIN_LINEAGE_SUPPORT for row in lineage_evidence_rows):
    issues.append({
        "severity": "WARNING",
        "file": str(signature_observations_path),
        "issue": "No lineage reached the reporting support threshold",
    })

write_tsv(
    LINEAGE_EVIDENCE,
    lineage_evidence_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "lineage",
        "description",
        "defined_signature_count",
        "covered_signature_count",
        "observed_signature_count",
        "passing_signature_count",
        "coverage_fraction",
        "observed_fraction",
        "passing_fraction",
        "total_signature_weight",
        "covered_signature_weight",
        "observed_signature_weight",
        "passing_signature_weight",
        "weighted_alt_fraction_sum",
        "mean_observed_alt_fraction",
        "weighted_signature_score",
        "relative_signature_support",
        "support_status",
        "sample_mean_depth",
        "sample_breadth_ge10x",
    ],
)

write_tsv(
    TOP_LINEAGE,
    top_lineage_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "top_lineage",
        "top_relative_signature_support",
        "top_weighted_signature_score",
        "top_observed_signature_count",
        "top_passing_signature_count",
        "support_status",
    ],
)

write_tsv(
    SIGNATURE_MATRIX,
    matrix_rows,
    ["sample"] + mutation_ids,
)

write_tsv(
    SIGNATURE_OBSERVATION_SUMMARY,
    signature_observation_rows,
    [
        "sample",
        "mutation_id",
        "position_1based",
        "gene",
        "protein_change",
        "lineages",
        "depth",
        "alt_count",
        "alt_fraction",
        "covered",
        "observed",
        "passing",
        "filter",
    ],
)

write_tsv(
    LINEAGE_BY_LOCATION_DATE,
    lineage_by_location_date_rows,
    [
        "collection_date",
        "location_name",
        "lineage",
        "sample_count",
        "supported_sample_count",
        "mean_relative_signature_support",
        "max_relative_signature_support",
        "mean_weighted_signature_score",
    ],
)

write_tsv(
    LINEAGE_MANIFEST,
    [
        {"name": "LINEAGE_EVIDENCE", "path": str(LINEAGE_EVIDENCE)},
        {"name": "TOP_LINEAGE", "path": str(TOP_LINEAGE)},
        {"name": "SIGNATURE_MATRIX", "path": str(SIGNATURE_MATRIX)},
        {"name": "SIGNATURE_OBSERVATION_SUMMARY", "path": str(SIGNATURE_OBSERVATION_SUMMARY)},
        {"name": "LINEAGE_BY_LOCATION_DATE", "path": str(LINEAGE_BY_LOCATION_DATE)},
    ],
    ["name", "path"],
)

write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])

draw_lineage_support_svg(LINEAGE_SUPPORT_PLOT, lineage_evidence_rows)
draw_signature_heatmap_svg(SIGNATURE_HEATMAP, matrix_rows, mutation_ids)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

supported_rows = [
    row for row in lineage_evidence_rows
    if row.get("support_status") == "supported"
]

summary = {
    "status": status,
    "sample_count": len(samples),
    "lineage_count": len(lineages),
    "signature_mutation_count": len(mutation_ids),
    "supported_sample_lineage_rows": len(supported_rows),
    "thresholds": {
        "min_coverage_depth": MIN_COVERAGE_DEPTH,
        "min_observed_alt_fraction": MIN_OBSERVED_ALT_FRACTION,
        "min_passing_alt_fraction": MIN_PASSING_ALT_FRACTION,
        "min_lineage_support": MIN_LINEAGE_SUPPORT,
    },
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "lineage_evidence_by_sample": str(LINEAGE_EVIDENCE),
        "top_lineage_by_sample": str(TOP_LINEAGE),
        "signature_mutation_alt_fraction_matrix": str(SIGNATURE_MATRIX),
        "signature_mutation_observation_summary": str(SIGNATURE_OBSERVATION_SUMMARY),
        "lineage_summary_by_location_date": str(LINEAGE_BY_LOCATION_DATE),
        "lineage_summary_manifest": str(LINEAGE_MANIFEST),
        "lineage_relative_support_plot": str(LINEAGE_SUPPORT_PLOT),
        "signature_mutation_heatmap": str(SIGNATURE_HEATMAP),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 signature mutation and lineage summary</title>
</head>
<body>
  <h1>SARS-CoV-2 signature mutation and lineage summary</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <p>
    Lineage support is calculated from configured signature mutations and should be
    interpreted as surveillance evidence, not as an isolate-level lineage assignment.
  </p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Lineages: <code>{len(lineages)}</code></li>
    <li>Signature mutations: <code>{len(mutation_ids)}</code></li>
    <li>Supported sample-lineage rows: <code>{len(supported_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <p><img src="plots/lineage_relative_support.svg" alt="Lineage relative support" width="950"></p>
  <p><img src="plots/signature_mutation_heatmap.svg" alt="Signature mutation heatmap" width="950"></p>

  <h2>Top Lineage By Sample</h2>
  {html_table(top_lineage_rows, ["sample", "collection_date", "location_name", "top_lineage", "top_relative_signature_support", "top_observed_signature_count", "support_status"])}

  <h2>Lineage By Date And Location</h2>
  {html_table(lineage_by_location_date_rows, ["collection_date", "location_name", "lineage", "sample_count", "supported_sample_count", "mean_relative_signature_support", "max_relative_signature_support"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="lineage_evidence_by_sample.tsv">lineage_evidence_by_sample.tsv</a></li>
    <li><a href="top_lineage_by_sample.tsv">top_lineage_by_sample.tsv</a></li>
    <li><a href="signature_mutation_alt_fraction_matrix.tsv">signature_mutation_alt_fraction_matrix.tsv</a></li>
    <li><a href="signature_mutation_observation_summary.tsv">signature_mutation_observation_summary.tsv</a></li>
    <li><a href="lineage_summary_by_location_date.tsv">lineage_summary_by_location_date.tsv</a></li>
    <li><a href="lineage_summary_manifest.tsv">lineage_summary_manifest.tsv</a></li>
    <li><a href="lineage_summary_issues.csv">lineage_summary_issues.csv</a></li>
    <li><a href="signature_mutation_and_lineage_summary.json">signature_mutation_and_lineage_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 signature mutation and lineage summary complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Lineages: {len(lineages)}")
print(f"Signature mutations: {len(mutation_ids)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Signature mutation and lineage summary failed. See {ISSUES_CSV}")