#!/usr/bin/env python3
# language: python

import csv
import json
import math
import re
from collections import Counter, defaultdict
from html import escape
from pathlib import Path


OUTDIR = Path("sarscov2_surveillance_overview")
PLOTS_DIR = OUTDIR / "plots"
OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

ISSUES = []


def norm_key(value):
    return re.sub(r"[^a-z0-9]+", "_", str(value).strip().lower()).strip("_")


def read_table(path, required=True):
    path = Path(path)
    if not path.exists():
        if required:
            ISSUES.append({
                "severity": "WARNING",
                "source": str(path),
                "issue": "Expected upstream table was not found"
            })
        return []

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            ISSUES.append({
                "severity": "WARNING",
                "source": str(path),
                "issue": "Table has no header"
            })
            return []

        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def write_table(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def first_value(row, candidates, default=""):
    if not row:
        return default

    by_norm = {norm_key(key): key for key in row.keys()}

    for candidate in candidates:
        if candidate in row and row[candidate] != "":
            return row[candidate]

        normalized = norm_key(candidate)
        if normalized in by_norm:
            value = row.get(by_norm[normalized], "")
            if value != "":
                return value

    return default


def to_float(value):
    if value is None:
        return None

    text = str(value).strip()
    if text == "" or text.lower() in {"na", "nan", "none", "null"}:
        return None

    text = text.replace("%", "")
    try:
        number = float(text)
    except ValueError:
        return None

    if not math.isfinite(number):
        return None

    return number


def to_int(value):
    number = to_float(value)
    if number is None:
        return None
    return int(round(number))


def percent_value(value):
    number = to_float(value)
    if number is None:
        return None
    if 0 <= number <= 1:
        return number * 100
    return number


def fmt_number(value, digits=3):
    number = to_float(value)
    if number is None:
        return ""
    if abs(number - round(number)) < 1e-9:
        return str(int(round(number)))
    return f"{number:.{digits}f}"


def fmt_percent(value):
    number = percent_value(value)
    if number is None:
        return ""
    return f"{number:.2f}"


def by_sample(rows):
    result = {}
    for row in rows:
        sample = first_value(row, ["sample", "sample_id", "name"])
        if sample:
            result[sample] = row
    return result


def build_lineage_evidence_lookup(rows):
    lookup = {}
    by_sample_rows = defaultdict(list)

    for row in rows:
        sample = first_value(row, ["sample", "sample_id", "name"])
        lineage = first_value(row, ["lineage", "lineage_name", "variant", "variant_name"])
        if not sample:
            continue

        by_sample_rows[sample].append(row)

        if lineage:
            lookup[(sample, lineage)] = row

    return lookup, by_sample_rows


def count_by_key(rows, key):
    counter = Counter()
    for row in rows:
        value = row.get(key, "")
        if value:
            counter[value] += 1
    return counter


def svg_barplot(path, title, rows, label_key, value_key, color="#3569A8"):
    width = 920
    height = 480
    margin_left = 170
    margin_right = 40
    margin_top = 55
    margin_bottom = 70

    values = []
    for row in rows:
        value = to_float(row.get(value_key))
        if value is not None:
            values.append(value)

    max_value = max(values + [1])
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_gap = 8
    bar_height = max(
        14,
        min(34, (plot_height - bar_gap * max(len(rows) - 1, 0)) / max(len(rows), 1))
    )

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{margin_left}" y="30" font-size="20" font-family="Arial" font-weight="bold">{escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{width - margin_right}" y2="{margin_top + plot_height}" stroke="#333"/>'
    ]

    for i, row in enumerate(rows):
        label = str(row.get(label_key, ""))
        value = to_float(row.get(value_key)) or 0.0
        y = margin_top + i * (bar_height + bar_gap)
        bar_width = 0 if max_value == 0 else (value / max_value) * plot_width

        parts.append(
            f'<text x="10" y="{y + bar_height * 0.75:.1f}" font-size="12" '
            f'font-family="Arial">{escape(label[:26])}</text>'
        )
        parts.append(
            f'<rect x="{margin_left}" y="{y}" width="{bar_width:.1f}" '
            f'height="{bar_height:.1f}" fill="{color}"/>'
        )
        parts.append(
            f'<text x="{margin_left + bar_width + 6:.1f}" '
            f'y="{y + bar_height * 0.75:.1f}" font-size="12" '
            f'font-family="Arial">{fmt_number(value)}</text>'
        )

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def svg_status_plot(path, status_counts):
    rows = [{"status": key, "count": value} for key, value in sorted(status_counts.items())]
    svg_barplot(path, "Sample QC Status", rows, "status", "count", "#5B6C8F")


def svg_scatter(path, title, rows, x_key, y_key, label_key):
    width = 820
    height = 560
    left = 90
    right = 40
    top = 60
    bottom = 80

    points = []
    for row in rows:
        x = to_float(row.get(x_key))
        y = to_float(row.get(y_key))
        label = row.get(label_key, "")
        if x is not None and y is not None:
            points.append((x, y, label))

    if not points:
        Path(path).write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="820" height="220">'
            '<rect width="100%" height="100%" fill="white"/>'
            f'<text x="20" y="40" font-family="Arial" font-size="18">{escape(title)}</text>'
            '<text x="20" y="85" font-family="Arial" font-size="13">No numeric data available.</text>'
            '</svg>',
            encoding="utf-8"
        )
        return

    min_x = min(p[0] for p in points)
    max_x = max(p[0] for p in points)
    min_y = min(p[1] for p in points)
    max_y = max(p[1] for p in points)

    if min_x == max_x:
        max_x = min_x + 1
    if min_y == max_y:
        max_y = min_y + 1

    plot_w = width - left - right
    plot_h = height - top - bottom

    def sx(x):
        return left + ((x - min_x) / (max_x - min_x)) * plot_w

    def sy(y):
        return top + plot_h - ((y - min_y) / (max_y - min_y)) * plot_h

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{left}" y="32" font-size="20" font-family="Arial" font-weight="bold">{escape(title)}</text>',
        f'<line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#333"/>',
        f'<text x="{left + plot_w / 2}" y="{height - 25}" font-size="13" font-family="Arial" text-anchor="middle">{escape(x_key)}</text>',
        f'<text x="20" y="{top + plot_h / 2}" font-size="13" font-family="Arial" transform="rotate(-90 20 {top + plot_h / 2})" text-anchor="middle">{escape(y_key)}</text>'
    ]

    for x, y, label in points:
        px = sx(x)
        py = sy(y)
        parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5" fill="#C44E52"/>')
        parts.append(
            f'<text x="{px + 7:.1f}" y="{py - 7:.1f}" '
            f'font-size="10" font-family="Arial">{escape(label)}</text>'
        )

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def html_table(rows, fieldnames, max_rows=20):
    if not rows:
        return "<p>No records available.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{escape(field)}</th>" for field in fieldnames)
    body_rows = []

    for row in shown:
        cells = "".join(f"<td>{escape(str(row.get(field, '')))}</td>" for field in fieldnames)
        body_rows.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return f"<table><thead><tr>{header}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>{suffix}"


metadata_rows = read_table("prepare_sample_metadata/sample_metadata.tsv")
sample_qc_metrics_rows = read_table("sample_qc_report/sample_qc_metrics.tsv")
sample_qc_status_rows = read_table("sample_qc_report/sample_qc_status.tsv")
variant_sample_rows = read_table("variant_and_mutation_report/variant_report_by_sample.tsv")
mutation_gene_rows = read_table("variant_and_mutation_report/mutation_report_by_gene.tsv")
passing_mutation_rows = read_table("variant_and_mutation_report/passing_mutations_ranked.tsv")
tracked_mutation_rows = read_table("variant_and_mutation_report/tracked_mutation_report.tsv")
signature_mutation_rows = read_table("variant_and_mutation_report/signature_mutation_report.tsv")
top_lineage_rows = read_table("signature_mutation_and_lineage_summary/top_lineage_by_sample.tsv")
lineage_evidence_rows = read_table("signature_mutation_and_lineage_summary/lineage_evidence_by_sample.tsv")
taxonomy_sample_rows = read_table("taxonomy_report/sample_taxonomy_report.tsv")

metadata = by_sample(metadata_rows)
sample_qc_metrics = by_sample(sample_qc_metrics_rows)
sample_qc_status = by_sample(sample_qc_status_rows)
variant_by_sample = by_sample(variant_sample_rows)
top_lineage_by_sample = by_sample(top_lineage_rows)
taxonomy_by_sample = by_sample(taxonomy_sample_rows)
lineage_evidence_by_pair, lineage_evidence_by_sample = build_lineage_evidence_lookup(lineage_evidence_rows)

samples = sorted(
    set(metadata) |
    set(sample_qc_metrics) |
    set(sample_qc_status) |
    set(variant_by_sample) |
    set(top_lineage_by_sample) |
    set(taxonomy_by_sample)
)

if not samples:
    write_table(OUTDIR / "surveillance_overview_issues.csv", ISSUES, ["severity", "source", "issue"])
    raise SystemExit("No sample-level upstream outputs were found for the surveillance overview.")

overview_rows = []

for sample in samples:
    meta = metadata.get(sample, {})
    qc_metrics = sample_qc_metrics.get(sample, {})
    qc_status_row = sample_qc_status.get(sample, {})
    variant_row = variant_by_sample.get(sample, {})
    lineage_row = top_lineage_by_sample.get(sample, {})
    taxonomy_row = taxonomy_by_sample.get(sample, {})

    qc_status = first_value(
        qc_status_row,
        ["overall_status", "final_status", "qc_status", "status"],
        first_value(qc_metrics, ["overall_status", "final_status", "qc_status", "status"], "UNKNOWN")
    )

    mean_depth = first_value(
        qc_metrics,
        ["mean_depth", "mean_coverage", "average_depth", "median_depth", "coverage_mean_depth"],
        first_value(variant_row, ["mean_depth", "mean_coverage"], "")
    )

    breadth_10x = first_value(
        qc_metrics,
        [
            "breadth_ge10x",
            "sample_breadth_ge10x",
            "genome_breadth_10x",
            "coverage_breadth_10x",
            "breadth_10x",
            "fraction_bases_ge_10x",
            "genome_fraction_covered_10x"
        ],
        first_value(variant_row, ["breadth_ge10x", "sample_breadth_ge10x"], "")
    )

    passing_mutations = first_value(
        variant_row,
        [
            "passing_mutations",
            "passing_mutation_count",
            "variants_passing_filters",
            "variant_count",
            "mutation_count"
        ],
        "0"
    )

    tracked_mutations = first_value(
        variant_row,
        [
            "tracked_sites_passing",
            "tracked_sites_observed",
            "tracked_mutations",
            "tracked_mutation_count",
            "tracked_sites_detected"
        ],
        "0"
    )

    signature_mutations = first_value(
        variant_row,
        [
            "signature_mutations_passing",
            "signature_mutations_observed",
            "signature_mutations",
            "signature_mutation_count",
            "signature_sites_detected"
        ],
        "0"
    )

    top_lineage = first_value(
        lineage_row,
        ["top_lineage", "lineage", "lineage_name", "best_lineage"],
        ""
    )

    evidence_row = lineage_evidence_by_pair.get((sample, top_lineage), {})

    lineage_support = first_value(
        lineage_row,
        [
            "top_relative_signature_support",
            "relative_signature_support",
            "support_score",
            "relative_support",
            "lineage_support",
            "weighted_support",
            "top_weighted_signature_score",
            "weighted_signature_score",
            "score"
        ],
        first_value(evidence_row, ["relative_signature_support", "weighted_signature_score"], "")
    )

    lineage_fraction = first_value(
        evidence_row,
        ["passing_fraction", "observed_fraction", "coverage_fraction", "signature_fraction"],
        first_value(
            lineage_row,
            [
                "top_signature_fraction",
                "signature_fraction",
                "observed_signature_fraction",
                "mutation_fraction",
                "fraction_observed"
            ],
            ""
        )
    )

    if lineage_fraction == "":
        passing_count = to_float(first_value(lineage_row, ["top_passing_signature_count"], ""))
        observed_count = to_float(first_value(lineage_row, ["top_observed_signature_count"], ""))
        if passing_count is not None and observed_count not in {None, 0}:
            lineage_fraction = passing_count / observed_count

    top_taxon = first_value(
        taxonomy_row,
        ["top_taxon", "dominant_taxon", "taxon", "classification"],
        ""
    )

    unaligned_classified = first_value(
        taxonomy_row,
        ["classified_reads", "total_classified_reads", "unaligned_reads_classified", "classified_count"],
        ""
    )

    notes = []
    qc_upper = qc_status.upper()
    if qc_upper not in {"PASS", "OK"}:
        notes.append("QC review")
    if percent_value(breadth_10x) is not None and percent_value(breadth_10x) < 80:
        notes.append("low 10x breadth")
    if not top_lineage:
        notes.append("no lineage summary")
    if to_int(passing_mutations) == 0:
        notes.append("no passing mutations")

    overview_rows.append({
        "sample": sample,
        "date": first_value(meta, ["date", "collection_date", "sampling_date"]),
        "location_name": first_value(meta, ["location_name", "location", "site"]),
        "qc_status": qc_status,
        "mean_depth": fmt_number(mean_depth, 2),
        "genome_breadth_10x_percent": fmt_percent(breadth_10x),
        "passing_mutations": str(to_int(passing_mutations) or 0),
        "tracked_mutations": str(to_int(tracked_mutations) or 0),
        "signature_mutations": str(to_int(signature_mutations) or 0),
        "top_lineage": top_lineage,
        "top_lineage_support": fmt_number(lineage_support, 3),
        "top_lineage_signature_fraction": fmt_number(lineage_fraction, 3),
        "unaligned_reads_classified": str(to_int(unaligned_classified) or 0),
        "top_unaligned_taxon": top_taxon,
        "notes": "; ".join(notes)
    })

overview_fields = [
    "sample",
    "date",
    "location_name",
    "qc_status",
    "mean_depth",
    "genome_breadth_10x_percent",
    "passing_mutations",
    "tracked_mutations",
    "signature_mutations",
    "top_lineage",
    "top_lineage_support",
    "top_lineage_signature_fraction",
    "unaligned_reads_classified",
    "top_unaligned_taxon",
    "notes"
]

write_table(OUTDIR / "surveillance_overview_by_sample.tsv", overview_rows, overview_fields)

location_groups = defaultdict(list)
for row in overview_rows:
    key = (row["location_name"] or "unspecified", row["date"] or "unspecified")
    location_groups[key].append(row)

location_rows = []
for (location, date), rows in sorted(location_groups.items()):
    lineage_scores = defaultdict(float)

    for row in rows:
        lineage = row.get("top_lineage", "")
        support = to_float(row.get("top_lineage_support")) or 0.0
        if lineage:
            lineage_scores[lineage] += support

    dominant_lineage = ""
    dominant_support = ""
    if lineage_scores:
        dominant_lineage, support = max(lineage_scores.items(), key=lambda item: item[1])
        dominant_support = fmt_number(support, 3)

    breadth_values = [
        to_float(row.get("genome_breadth_10x_percent"))
        for row in rows
        if to_float(row.get("genome_breadth_10x_percent")) is not None
    ]

    depth_values = [
        to_float(row.get("mean_depth"))
        for row in rows
        if to_float(row.get("mean_depth")) is not None
    ]

    location_rows.append({
        "location_name": location,
        "date": date,
        "sample_count": str(len(rows)),
        "qc_pass_count": str(sum(1 for row in rows if row.get("qc_status", "").upper() in {"PASS", "OK"})),
        "mean_depth_average": fmt_number(sum(depth_values) / len(depth_values), 2) if depth_values else "",
        "genome_breadth_10x_average_percent": fmt_number(sum(breadth_values) / len(breadth_values), 2) if breadth_values else "",
        "passing_mutations_total": str(sum(to_int(row.get("passing_mutations")) or 0 for row in rows)),
        "dominant_lineage": dominant_lineage,
        "dominant_lineage_support_sum": dominant_support
    })

location_fields = [
    "location_name",
    "date",
    "sample_count",
    "qc_pass_count",
    "mean_depth_average",
    "genome_breadth_10x_average_percent",
    "passing_mutations_total",
    "dominant_lineage",
    "dominant_lineage_support_sum"
]

write_table(OUTDIR / "location_date_surveillance_summary.tsv", location_rows, location_fields)

lineage_rows = []

if lineage_evidence_rows:
    for sample, rows in lineage_evidence_by_sample.items():
        rows = sorted(
            rows,
            key=lambda row: to_float(first_value(row, ["relative_signature_support", "weighted_signature_score"], "0")) or 0,
            reverse=True
        )

        for rank, row in enumerate(rows, start=1):
            lineage_rows.append({
                "sample": sample,
                "lineage": first_value(row, ["lineage", "lineage_name", "variant", "variant_name"]),
                "relative_signature_support": fmt_number(first_value(row, ["relative_signature_support"], ""), 4),
                "weighted_signature_score": fmt_number(first_value(row, ["weighted_signature_score"], ""), 4),
                "defined_signature_count": str(to_int(first_value(row, ["defined_signature_count"], "")) or ""),
                "covered_signature_count": str(to_int(first_value(row, ["covered_signature_count"], "")) or ""),
                "observed_signature_count": str(to_int(first_value(row, ["observed_signature_count"], "")) or ""),
                "passing_signature_count": str(to_int(first_value(row, ["passing_signature_count"], "")) or ""),
                "coverage_fraction": fmt_number(first_value(row, ["coverage_fraction"], ""), 4),
                "observed_fraction": fmt_number(first_value(row, ["observed_fraction"], ""), 4),
                "passing_fraction": fmt_number(first_value(row, ["passing_fraction"], ""), 4),
                "support_status": first_value(row, ["support_status", "status"], ""),
                "rank": str(rank)
            })
else:
    for row in overview_rows:
        lineage_rows.append({
            "sample": row["sample"],
            "lineage": row["top_lineage"],
            "relative_signature_support": row["top_lineage_support"],
            "weighted_signature_score": "",
            "defined_signature_count": "",
            "covered_signature_count": "",
            "observed_signature_count": "",
            "passing_signature_count": "",
            "coverage_fraction": "",
            "observed_fraction": "",
            "passing_fraction": row["top_lineage_signature_fraction"],
            "support_status": "",
            "rank": "1" if row["top_lineage"] else ""
        })

lineage_fields = [
    "sample",
    "lineage",
    "relative_signature_support",
    "weighted_signature_score",
    "defined_signature_count",
    "covered_signature_count",
    "observed_signature_count",
    "passing_signature_count",
    "coverage_fraction",
    "observed_fraction",
    "passing_fraction",
    "support_status",
    "rank"
]

write_table(OUTDIR / "lineage_support_overview.tsv", lineage_rows, lineage_fields)

watchlist_rows = []


def add_mutation_rows(rows, source):
    for row in rows:
        sample = first_value(row, ["sample", "sample_id", "name"])
        mutation = first_value(
            row,
            ["mutation", "mutation_label", "nucleotide_change", "aa_change", "protein_change", "variant"]
        )
        gene = first_value(row, ["gene", "gene_name", "feature", "protein"])
        alt_fraction = first_value(row, ["alt_fraction", "variant_fraction", "allele_fraction", "frequency"])
        depth = first_value(row, ["depth", "site_depth", "coverage", "total_depth"])
        status = first_value(row, ["status", "call_status", "filter", "decision"])
        lineage = first_value(row, ["lineage", "lineage_tags", "signature_lineage", "lineages"])

        if not sample and not mutation and not gene:
            continue

        watchlist_rows.append({
            "source": source,
            "sample": sample,
            "gene": gene,
            "mutation": mutation,
            "alt_fraction": fmt_number(alt_fraction, 4),
            "depth": str(to_int(depth) or ""),
            "status": status,
            "lineage": lineage
        })


add_mutation_rows(tracked_mutation_rows, "tracked_mutation")
add_mutation_rows(signature_mutation_rows, "signature_mutation")
add_mutation_rows(passing_mutation_rows, "passing_mutation")

seen = set()
deduplicated_watchlist = []
for row in watchlist_rows:
    key = (row["source"], row["sample"], row["gene"], row["mutation"])
    if key in seen:
        continue
    seen.add(key)
    deduplicated_watchlist.append(row)

watchlist_fields = [
    "source",
    "sample",
    "gene",
    "mutation",
    "alt_fraction",
    "depth",
    "status",
    "lineage"
]

write_table(OUTDIR / "mutation_watchlist_overview.tsv", deduplicated_watchlist, watchlist_fields)

qc_overview_rows = []
for row in overview_rows:
    qc_overview_rows.append({
        "sample": row["sample"],
        "qc_status": row["qc_status"],
        "mean_depth": row["mean_depth"],
        "genome_breadth_10x_percent": row["genome_breadth_10x_percent"],
        "passing_mutations": row["passing_mutations"],
        "top_lineage": row["top_lineage"],
        "notes": row["notes"]
    })

write_table(
    OUTDIR / "qc_integrated_overview.tsv",
    qc_overview_rows,
    [
        "sample",
        "qc_status",
        "mean_depth",
        "genome_breadth_10x_percent",
        "passing_mutations",
        "top_lineage",
        "notes"
    ]
)

status_counts = count_by_key(overview_rows, "qc_status")
svg_status_plot(PLOTS_DIR / "sample_qc_status.svg", status_counts)

svg_barplot(
    PLOTS_DIR / "coverage_breadth_by_sample.svg",
    "Genome Breadth >=10x by Sample",
    overview_rows,
    "sample",
    "genome_breadth_10x_percent",
    "#4C78A8"
)

svg_barplot(
    PLOTS_DIR / "passing_mutations_by_sample.svg",
    "Passing Mutations by Sample",
    overview_rows,
    "sample",
    "passing_mutations",
    "#C44E52"
)

svg_barplot(
    PLOTS_DIR / "top_lineage_support_by_sample.svg",
    "Top Lineage Support by Sample",
    overview_rows,
    "sample",
    "top_lineage_support",
    "#59A14F"
)

svg_scatter(
    PLOTS_DIR / "coverage_vs_mutations.svg",
    "Coverage Breadth vs Passing Mutations",
    overview_rows,
    "genome_breadth_10x_percent",
    "passing_mutations",
    "sample"
)

gene_plot_rows = []
for row in mutation_gene_rows:
    gene = first_value(row, ["gene", "gene_name", "feature"])
    count = first_value(row, ["mutation_count", "passing_mutations", "variant_count", "sample_count"])
    if gene:
        gene_plot_rows.append({"gene": gene, "mutation_count": str(to_int(count) or 0)})

gene_plot_rows = sorted(
    gene_plot_rows,
    key=lambda row: to_int(row.get("mutation_count")) or 0,
    reverse=True
)[:20]

svg_barplot(
    PLOTS_DIR / "mutations_by_gene.svg",
    "Mutations by Gene",
    gene_plot_rows,
    "gene",
    "mutation_count",
    "#F28E2B"
)

write_table(
    OUTDIR / "surveillance_overview_issues.csv",
    ISSUES,
    ["severity", "source", "issue"]
)

qc_review_count = sum(
    1 for row in overview_rows
    if row.get("qc_status", "").upper() not in {"PASS", "OK"}
)

summary = {
    "status": "WARNING" if ISSUES or qc_review_count > 0 else "PASS",
    "sample_count": len(overview_rows),
    "location_date_count": len(location_rows),
    "qc_review_sample_count": qc_review_count,
    "mutation_watchlist_records": len(deduplicated_watchlist),
    "lineage_support_records": len(lineage_rows),
    "outputs": {
        "sample_overview": str(OUTDIR / "surveillance_overview_by_sample.tsv"),
        "location_date_summary": str(OUTDIR / "location_date_surveillance_summary.tsv"),
        "lineage_support_overview": str(OUTDIR / "lineage_support_overview.tsv"),
        "mutation_watchlist_overview": str(OUTDIR / "mutation_watchlist_overview.tsv"),
        "qc_integrated_overview": str(OUTDIR / "qc_integrated_overview.tsv"),
        "issues": str(OUTDIR / "surveillance_overview_issues.csv"),
        "report": str(OUTDIR / "report.html")
    }
}

write_json(OUTDIR / "sarscov2_surveillance_overview_summary.json", summary)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 Surveillance Overview</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      line-height: 1.45;
      margin: 32px;
      color: #222;
    }}
    table {{
      border-collapse: collapse;
      margin: 16px 0 28px 0;
      font-size: 13px;
    }}
    th, td {{
      border: 1px solid #ccc;
      padding: 6px 8px;
      vertical-align: top;
    }}
    th {{
      background: #f2f2f2;
    }}
    code {{
      background: #f6f6f6;
      padding: 1px 4px;
    }}
    .status {{
      font-weight: bold;
    }}
    .plots img {{
      max-width: 920px;
      width: 100%;
      border: 1px solid #ddd;
      margin-bottom: 20px;
    }}
  </style>
</head>
<body>
  <h1>SARS-CoV-2 Wastewater Surveillance Overview</h1>

  <p>
    This report integrates sample-level QC, SARS-CoV-2 coverage, mutation calls,
    signature mutation evidence, lineage-support summaries, and taxonomy summaries
    from reads that did not align to the SARS-CoV-2 reference.
  </p>

  <h2>Run Summary</h2>
  <ul>
    <li>Status: <span class="status">{escape(summary["status"])}</span></li>
    <li>Samples: <code>{summary["sample_count"]}</code></li>
    <li>Location/date groups: <code>{summary["location_date_count"]}</code></li>
    <li>Samples flagged for QC review: <code>{summary["qc_review_sample_count"]}</code></li>
    <li>Mutation watchlist records: <code>{summary["mutation_watchlist_records"]}</code></li>
    <li>Lineage support records: <code>{summary["lineage_support_records"]}</code></li>
  </ul>

  <h2>Main Tables</h2>
  <ul>
    <li><a href="surveillance_overview_by_sample.tsv">surveillance_overview_by_sample.tsv</a></li>
    <li><a href="location_date_surveillance_summary.tsv">location_date_surveillance_summary.tsv</a></li>
    <li><a href="lineage_support_overview.tsv">lineage_support_overview.tsv</a></li>
    <li><a href="mutation_watchlist_overview.tsv">mutation_watchlist_overview.tsv</a></li>
    <li><a href="qc_integrated_overview.tsv">qc_integrated_overview.tsv</a></li>
    <li><a href="surveillance_overview_issues.csv">surveillance_overview_issues.csv</a></li>
  </ul>

  <h2>Sample Overview</h2>
  {html_table(overview_rows, overview_fields, max_rows=20)}

  <h2>Location and Date Summary</h2>
  {html_table(location_rows, location_fields, max_rows=20)}

  <h2>Mutation Watchlist</h2>
  {html_table(deduplicated_watchlist, watchlist_fields, max_rows=30)}

  <h2>Plots</h2>
  <div class="plots">
    <h3>Sample QC Status</h3>
    <img src="plots/sample_qc_status.svg" alt="Sample QC status">
    <h3>Coverage Breadth</h3>
    <img src="plots/coverage_breadth_by_sample.svg" alt="Coverage breadth by sample">
    <h3>Passing Mutations</h3>
    <img src="plots/passing_mutations_by_sample.svg" alt="Passing mutations by sample">
    <h3>Lineage Support</h3>
    <img src="plots/top_lineage_support_by_sample.svg" alt="Top lineage support by sample">
    <h3>Coverage Versus Mutations</h3>
    <img src="plots/coverage_vs_mutations.svg" alt="Coverage versus mutations">
    <h3>Mutations by Gene</h3>
    <img src="plots/mutations_by_gene.svg" alt="Mutations by gene">
  </div>

  <p>
    Lineage evidence is summarized from signature mutation support and should be
    interpreted as wastewater surveillance evidence, not as an isolate-level lineage call.
  </p>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("SARS-CoV-2 surveillance overview complete.")
print(f"Status: {summary['status']}")
print(f"Samples: {summary['sample_count']}")
print(f"Mutation watchlist records: {summary['mutation_watchlist_records']}")
print(f"Outputs written to: {OUTDIR}")