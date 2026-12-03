#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("taxonomy_report")
OUTDIR.mkdir(parents=True, exist_ok=True)

SAMPLE_TAXONOMY_REPORT = OUTDIR / "sample_taxonomy_report.tsv"
TAXONOMY_BY_TAXON = OUTDIR / "taxonomy_summary_by_taxon.tsv"
SAMPLE_TAXON_MATRIX = OUTDIR / "sample_taxon_count_matrix.tsv"
CLASSIFICATION_OVERVIEW = OUTDIR / "classification_overview.tsv"
ISSUES_CSV = OUTDIR / "taxonomy_report_issues.csv"
SUMMARY_JSON = OUTDIR / "taxonomy_report_summary.json"
REPORT_HTML = OUTDIR / "report.html"

COMPOSITION_SVG = OUTDIR / "classification_composition.svg"
TOP_TAXA_SVG = OUTDIR / "top_taxa_barplot.svg"


def read_tsv(path):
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


def to_int(value):
    try:
        if value in (None, ""):
            return 0
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def to_float(value):
    try:
        if value in (None, ""):
            return 0.0
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def pick(row, names, default=""):
    for name in names:
        if name in row and str(row.get(name, "")).strip():
            return str(row.get(name, "")).strip()
    return default


def load_sample_metadata():
    candidates = [
        Path("prepare_sample_metadata/sample_metadata.tsv"),
        Path("prepare_sample_metadata/prepared_sample_metadata.tsv"),
    ]

    metadata = {}

    for path in candidates:
        if not path.exists():
            continue

        rows = read_tsv(path)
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


def html_table(rows, fields, max_rows=80):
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


def draw_composition_svg(path, rows):
    width = 1100
    bar_height = 28
    left_margin = 210
    right_margin = 40
    top_margin = 70
    row_gap = 14
    height = top_margin + len(rows) * (bar_height + row_gap) + 70
    plot_width = width - left_margin - right_margin

    colors = {
        "classified_reads": "#2E7D32",
        "ambiguous_reads": "#F9A825",
        "unclassified_reads": "#757575",
        "invalid_fastq_records": "#B71C1C",
    }

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="34" font-family="Arial" font-size="22" font-weight="bold">Unaligned-read classification composition</text>',
    ]

    legend_x = left_margin
    legend_y = 48
    for label, color in colors.items():
        clean_label = label.replace("_reads", "").replace("_", " ")
        svg.append(f'<rect x="{legend_x}" y="{legend_y - 12}" width="14" height="14" fill="{color}"/>')
        svg.append(f'<text x="{legend_x + 20}" y="{legend_y}" font-family="Arial" font-size="12">{html.escape(clean_label)}</text>')
        legend_x += 150

    for i, row in enumerate(rows):
        y = top_margin + i * (bar_height + row_gap)
        sample = row["sample"]

        values = {
            "classified_reads": to_int(row.get("classified_reads")),
            "ambiguous_reads": to_int(row.get("ambiguous_reads")),
            "unclassified_reads": to_int(row.get("unclassified_reads")),
            "invalid_fastq_records": to_int(row.get("invalid_fastq_records")),
        }

        total = max(sum(values.values()), 1)
        x = left_margin

        svg.append(f'<text x="20" y="{y + 19}" font-family="Arial" font-size="13">{html.escape(sample)}</text>')

        for key, value in values.items():
            segment_width = plot_width * value / total
            if segment_width > 0:
                svg.append(
                    f'<rect x="{x:.2f}" y="{y}" width="{segment_width:.2f}" height="{bar_height}" fill="{colors[key]}"/>'
                )
            x += segment_width

        svg.append(
            f'<rect x="{left_margin}" y="{y}" width="{plot_width}" height="{bar_height}" fill="none" stroke="#333" stroke-width="0.5"/>'
        )
        svg.append(
            f'<text x="{left_margin + plot_width + 8}" y="{y + 19}" font-family="Arial" font-size="12">{total}</text>'
        )

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


def draw_top_taxa_svg(path, rows):
    top_rows = [row for row in rows if row["taxon"] != "unclassified"]
    top_rows = sorted(top_rows, key=lambda row: to_int(row["total_read_count"]), reverse=True)[:12]

    width = 1100
    left_margin = 260
    right_margin = 60
    top_margin = 70
    bar_height = 30
    row_gap = 12
    height = top_margin + max(len(top_rows), 1) * (bar_height + row_gap) + 50
    plot_width = width - left_margin - right_margin

    max_count = max([to_int(row["total_read_count"]) for row in top_rows] + [1])

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="20" y="34" font-family="Arial" font-size="22" font-weight="bold">Top marker-supported taxa among unaligned reads</text>',
    ]

    if not top_rows:
        svg.append('<text x="20" y="90" font-family="Arial" font-size="14">No classified non-reference taxa were detected.</text>')
    else:
        for i, row in enumerate(top_rows):
            y = top_margin + i * (bar_height + row_gap)
            count = to_int(row["total_read_count"])
            bar_width = plot_width * count / max_count
            taxon = row["taxon"]

            svg.append(f'<text x="20" y="{y + 20}" font-family="Arial" font-size="13">{html.escape(taxon)}</text>')
            svg.append(f'<rect x="{left_margin}" y="{y}" width="{bar_width:.2f}" height="{bar_height}" fill="#3366AA"/>')
            svg.append(f'<text x="{left_margin + bar_width + 8}" y="{y + 20}" font-family="Arial" font-size="12">{count}</text>')

    svg.append("</svg>")
    path.write_text("\n".join(svg), encoding="utf-8")


issues = []

counts_path = Path("classify_unaligned_reads/per_sample_taxonomy_counts.tsv")
classification_summary_path = Path("classify_unaligned_reads/classification_summary.tsv")
marker_summary_path = Path("classify_unaligned_reads/marker_index_summary.tsv")
classification_run_summary_path = Path("classify_unaligned_reads/classify_unaligned_reads_summary.json")

if not counts_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(counts_path),
        "issue": "Per-sample taxonomy count table does not exist",
    })

if not classification_summary_path.exists():
    issues.append({
        "severity": "ERROR",
        "file": str(classification_summary_path),
        "issue": "Classification summary table does not exist",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "file", "issue"])
    raise SystemExit(f"Taxonomy report setup failed. See {ISSUES_CSV}")

taxonomy_counts = read_tsv(counts_path)
classification_rows = read_tsv(classification_summary_path)
metadata = load_sample_metadata()

classification_by_sample = defaultdict(lambda: {
    "reads_inspected": 0,
    "invalid_fastq_records": 0,
    "classified_reads": 0,
    "ambiguous_reads": 0,
    "unclassified_reads": 0,
})

for row in classification_rows:
    sample = pick(row, ["sample"])
    if not sample:
        continue

    classification_by_sample[sample]["reads_inspected"] += to_int(row.get("reads_inspected"))
    classification_by_sample[sample]["invalid_fastq_records"] += to_int(row.get("invalid_fastq_records"))
    classification_by_sample[sample]["classified_reads"] += to_int(row.get("classified_reads"))
    classification_by_sample[sample]["ambiguous_reads"] += to_int(row.get("ambiguous_reads"))
    classification_by_sample[sample]["unclassified_reads"] += to_int(row.get("unclassified_reads"))

taxon_counts_by_sample = defaultdict(Counter)
taxon_total_counts = Counter()
taxon_sample_presence = defaultdict(set)

for row in taxonomy_counts:
    sample = pick(row, ["sample"])
    taxon = pick(row, ["taxon"], "unclassified")
    count = to_int(row.get("read_count"))

    if not sample:
        continue

    taxon_counts_by_sample[sample][taxon] += count
    taxon_total_counts[taxon] += count

    if count > 0:
        taxon_sample_presence[taxon].add(sample)

samples = sorted(set(classification_by_sample) | set(taxon_counts_by_sample))
taxa = sorted(taxon_total_counts)

sample_report_rows = []

for sample in samples:
    cls = classification_by_sample[sample]
    total_unaligned = cls["reads_inspected"]

    if total_unaligned == 0:
        total_unaligned = sum(taxon_counts_by_sample[sample].values())

    non_unclassified = [
        (taxon, count)
        for taxon, count in taxon_counts_by_sample[sample].items()
        if taxon != "unclassified"
    ]

    if non_unclassified:
        top_taxon, top_count = sorted(non_unclassified, key=lambda item: item[1], reverse=True)[0]
    elif taxon_counts_by_sample[sample]:
        top_taxon, top_count = sorted(taxon_counts_by_sample[sample].items(), key=lambda item: item[1], reverse=True)[0]
    else:
        top_taxon, top_count = "", 0

    classified_fraction = round(cls["classified_reads"] / total_unaligned, 5) if total_unaligned else ""
    ambiguous_fraction = round(cls["ambiguous_reads"] / total_unaligned, 5) if total_unaligned else ""
    unclassified_fraction = round(cls["unclassified_reads"] / total_unaligned, 5) if total_unaligned else ""
    top_taxon_fraction = round(top_count / total_unaligned, 5) if total_unaligned else ""

    sample_meta = metadata.get(sample, {})

    sample_report_rows.append({
        "sample": sample,
        "collection_date": sample_meta.get("collection_date", ""),
        "location_name": sample_meta.get("location_name", ""),
        "coordinates_lat": sample_meta.get("coordinates_lat", ""),
        "coordinates_long": sample_meta.get("coordinates_long", ""),
        "total_unaligned_reads": total_unaligned,
        "classified_reads": cls["classified_reads"],
        "ambiguous_reads": cls["ambiguous_reads"],
        "unclassified_reads": cls["unclassified_reads"],
        "invalid_fastq_records": cls["invalid_fastq_records"],
        "classified_fraction": classified_fraction,
        "ambiguous_fraction": ambiguous_fraction,
        "unclassified_fraction": unclassified_fraction,
        "top_taxon": top_taxon,
        "top_taxon_reads": top_count,
        "top_taxon_fraction": top_taxon_fraction,
    })

taxon_rows = []

for taxon in taxa:
    counts_by_sample = {
        sample: taxon_counts_by_sample[sample].get(taxon, 0)
        for sample in samples
    }

    total_count = sum(counts_by_sample.values())
    top_sample = ""
    top_sample_count = 0

    if counts_by_sample:
        top_sample, top_sample_count = sorted(counts_by_sample.items(), key=lambda item: item[1], reverse=True)[0]

    taxon_rows.append({
        "taxon": taxon,
        "total_read_count": total_count,
        "sample_count": len(taxon_sample_presence[taxon]),
        "top_sample": top_sample,
        "top_sample_count": top_sample_count,
    })

taxon_rows = sorted(taxon_rows, key=lambda row: to_int(row["total_read_count"]), reverse=True)

matrix_rows = []
for sample in samples:
    row = {"sample": sample}
    for taxon in taxa:
        row[taxon] = taxon_counts_by_sample[sample].get(taxon, 0)
    matrix_rows.append(row)

overview_rows = []
for sample in samples:
    cls = classification_by_sample[sample]
    overview_rows.append({
        "sample": sample,
        "reads_inspected": cls["reads_inspected"],
        "classified_reads": cls["classified_reads"],
        "ambiguous_reads": cls["ambiguous_reads"],
        "unclassified_reads": cls["unclassified_reads"],
        "invalid_fastq_records": cls["invalid_fastq_records"],
    })

if not samples:
    issues.append({
        "severity": "WARNING",
        "file": str(classification_summary_path),
        "issue": "No sample-level classification rows were available",
    })

if sum(to_int(row["classified_reads"]) for row in sample_report_rows) == 0:
    issues.append({
        "severity": "WARNING",
        "file": str(counts_path),
        "issue": "No classified unaligned reads were reported",
    })

write_tsv(
    SAMPLE_TAXONOMY_REPORT,
    sample_report_rows,
    [
        "sample",
        "collection_date",
        "location_name",
        "coordinates_lat",
        "coordinates_long",
        "total_unaligned_reads",
        "classified_reads",
        "ambiguous_reads",
        "unclassified_reads",
        "invalid_fastq_records",
        "classified_fraction",
        "ambiguous_fraction",
        "unclassified_fraction",
        "top_taxon",
        "top_taxon_reads",
        "top_taxon_fraction",
    ],
)

write_tsv(
    TAXONOMY_BY_TAXON,
    taxon_rows,
    [
        "taxon",
        "total_read_count",
        "sample_count",
        "top_sample",
        "top_sample_count",
    ],
)

write_tsv(
    SAMPLE_TAXON_MATRIX,
    matrix_rows,
    ["sample"] + taxa,
)

write_tsv(
    CLASSIFICATION_OVERVIEW,
    overview_rows,
    [
        "sample",
        "reads_inspected",
        "classified_reads",
        "ambiguous_reads",
        "unclassified_reads",
        "invalid_fastq_records",
    ],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "file", "issue"],
)

draw_composition_svg(COMPOSITION_SVG, sample_report_rows)
draw_top_taxa_svg(TOP_TAXA_SVG, taxon_rows)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

total_unaligned_reads = sum(to_int(row["total_unaligned_reads"]) for row in sample_report_rows)
total_classified_reads = sum(to_int(row["classified_reads"]) for row in sample_report_rows)
total_ambiguous_reads = sum(to_int(row["ambiguous_reads"]) for row in sample_report_rows)
total_unclassified_reads = sum(to_int(row["unclassified_reads"]) for row in sample_report_rows)

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

upstream_summary = {}
if classification_run_summary_path.exists():
    with classification_run_summary_path.open("r", encoding="utf-8") as fh:
        upstream_summary = json.load(fh)

summary = {
    "status": status,
    "sample_count": len(samples),
    "taxon_count": len(taxa),
    "total_unaligned_reads": total_unaligned_reads,
    "classified_reads": total_classified_reads,
    "ambiguous_reads": total_ambiguous_reads,
    "unclassified_reads": total_unclassified_reads,
    "classified_fraction": round(total_classified_reads / total_unaligned_reads, 5) if total_unaligned_reads else "",
    "warnings": warning_count,
    "errors": error_count,
    "upstream_classification_summary": upstream_summary,
    "outputs": {
        "sample_taxonomy_report": str(SAMPLE_TAXONOMY_REPORT),
        "taxonomy_summary_by_taxon": str(TAXONOMY_BY_TAXON),
        "sample_taxon_count_matrix": str(SAMPLE_TAXON_MATRIX),
        "classification_overview": str(CLASSIFICATION_OVERVIEW),
        "classification_composition_svg": str(COMPOSITION_SVG),
        "top_taxa_barplot_svg": str(TOP_TAXA_SVG),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

marker_section = ""
if marker_summary_path.exists():
    marker_section = '<li><a href="../classify_unaligned_reads/marker_index_summary.tsv">Marker index summary</a></li>'

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 unaligned-read taxonomy report</title>
</head>
<body>
  <h1>SARS-CoV-2 unaligned-read taxonomy report</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>Taxa reported: <code>{len(taxa)}</code></li>
    <li>Total unaligned reads: <code>{total_unaligned_reads}</code></li>
    <li>Classified reads: <code>{total_classified_reads}</code></li>
    <li>Ambiguous reads: <code>{total_ambiguous_reads}</code></li>
    <li>Unclassified reads: <code>{total_unclassified_reads}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="classification_composition.svg">Classification composition</a></li>
    <li><a href="top_taxa_barplot.svg">Top taxa barplot</a></li>
  </ul>
  <p><img src="classification_composition.svg" alt="Classification composition" width="950"></p>
  <p><img src="top_taxa_barplot.svg" alt="Top taxa" width="950"></p>

  <h2>Sample Summary</h2>
  {html_table(sample_report_rows, ["sample", "collection_date", "location_name", "total_unaligned_reads", "classified_reads", "ambiguous_reads", "unclassified_reads", "top_taxon", "top_taxon_reads"])}

  <h2>Taxon Summary</h2>
  {html_table(taxon_rows, ["taxon", "total_read_count", "sample_count", "top_sample", "top_sample_count"])}

  <h2>Output Tables</h2>
  <ul>
    <li><a href="sample_taxonomy_report.tsv">sample_taxonomy_report.tsv</a></li>
    <li><a href="taxonomy_summary_by_taxon.tsv">taxonomy_summary_by_taxon.tsv</a></li>
    <li><a href="sample_taxon_count_matrix.tsv">sample_taxon_count_matrix.tsv</a></li>
    <li><a href="classification_overview.tsv">classification_overview.tsv</a></li>
    <li><a href="taxonomy_report_issues.csv">taxonomy_report_issues.csv</a></li>
    <li><a href="taxonomy_report_summary.json">taxonomy_report_summary.json</a></li>
    {marker_section}
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 taxonomy report complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"Taxa reported: {len(taxa)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 taxonomy report failed. See {ISSUES_CSV}")