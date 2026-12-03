#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("riboseq_qc_and_periodicity")
FILTER_DIR = Path("filter_aligned_reads")
OFFSET_DIR = Path("infer_p_site_offsets")
ASSIGN_DIR = Path("assign_reads_to_genomic_features")

OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

FILTER_SUMMARY = FILTER_DIR / "filter_summary.tsv"
READ_LENGTH_DISTRIBUTION = FILTER_DIR / "aligned_read_length_distribution.tsv"

P_SITE_OFFSETS = OFFSET_DIR / "p_site_offsets.tsv"
START_PROFILE = OFFSET_DIR / "start_codon_metagene_profile.tsv"
P_SITE_SUMMARY = OFFSET_DIR / "p_site_offset_summary.json"

ASSIGNMENT_SUMMARY = ASSIGN_DIR / "assignment_summary.tsv"
FEATURE_CATEGORY_COUNTS = ASSIGN_DIR / "feature_category_counts.tsv"
RIBO_FRAME_COUNTS = ASSIGN_DIR / "riboseq_cds_frame_counts.tsv"
READ_LENGTH_FEATURE_COUNTS = ASSIGN_DIR / "read_length_feature_counts.tsv"

QC_SUMMARY = OUTDIR / "qc_summary.tsv"
READ_LENGTH_QC = OUTDIR / "read_length_qc.tsv"
FEATURE_ASSIGNMENT_QC = OUTDIR / "feature_assignment_qc.tsv"
PERIODICITY_BY_SAMPLE = OUTDIR / "periodicity_by_sample.tsv"
PERIODICITY_BY_READ_LENGTH = OUTDIR / "periodicity_by_read_length.tsv"
START_CODON_PROFILE_SUMMARY = OUTDIR / "start_codon_profile_summary.tsv"
P_SITE_OFFSET_QC = OUTDIR / "p_site_offset_qc.tsv"
QC_WARNINGS = OUTDIR / "qc_warnings.csv"
SUMMARY_JSON = OUTDIR / "riboseq_qc_and_periodicity_summary.json"
REPORT_HTML = OUTDIR / "riboseq_qc_and_periodicity_report.html"

DEFAULT_READ_LENGTH_MIN = 25
DEFAULT_READ_LENGTH_MAX = 35
DEFAULT_MIN_CDS_FRACTION = 0.50
DEFAULT_MIN_FRAME0_FRACTION = 0.45
DEFAULT_MIN_ASSIGNED_FRACTION = 0.50


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def as_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(float(str(value).strip()))
    except Exception:
        return default


def as_float(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(str(value).strip())
    except Exception:
        return default


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"File has no header: {path}")
            return rows

        for row in reader:
            if any((value or "").strip() for value in row.values()):
                rows.append({key: (value or "").strip() for key, value in row.items()})

    return rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def html_table(rows, fieldnames):
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fieldnames)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fieldnames
        )
        body.append(f"<tr>{cells}</tr>")

    return "<table><thead><tr>" + header + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"


def numeric(value, default=0):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except Exception:
        return default


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

read_length_min = as_int(get_input_value(inputs, "READ_LENGTH_MIN", DEFAULT_READ_LENGTH_MIN), DEFAULT_READ_LENGTH_MIN)
read_length_max = as_int(get_input_value(inputs, "READ_LENGTH_MAX", DEFAULT_READ_LENGTH_MAX), DEFAULT_READ_LENGTH_MAX)
min_cds_fraction = as_float(get_input_value(inputs, "MIN_CDS_FRACTION", DEFAULT_MIN_CDS_FRACTION), DEFAULT_MIN_CDS_FRACTION)
min_frame0_fraction = as_float(get_input_value(inputs, "MIN_FRAME0_FRACTION", DEFAULT_MIN_FRAME0_FRACTION), DEFAULT_MIN_FRAME0_FRACTION)
min_assigned_fraction = as_float(get_input_value(inputs, "MIN_ASSIGNED_FRACTION", DEFAULT_MIN_ASSIGNED_FRACTION), DEFAULT_MIN_ASSIGNED_FRACTION)

if read_length_min > read_length_max:
    read_length_min, read_length_max = read_length_max, read_length_min

filter_rows = read_tsv(FILTER_SUMMARY, required=True)
length_rows = read_tsv(READ_LENGTH_DISTRIBUTION, required=True)
assignment_rows = read_tsv(ASSIGNMENT_SUMMARY, required=True)
feature_rows = read_tsv(FEATURE_CATEGORY_COUNTS, required=True)
frame_rows = read_tsv(RIBO_FRAME_COUNTS, required=False)
length_feature_rows = read_tsv(READ_LENGTH_FEATURE_COUNTS, required=False)
offset_rows = read_tsv(P_SITE_OFFSETS, required=False)
start_profile_rows = read_tsv(START_PROFILE, required=False)

p_site_summary = {}
if P_SITE_SUMMARY.exists():
    with P_SITE_SUMMARY.open("r", encoding="utf-8") as fh:
        p_site_summary = json.load(fh)

warnings = []

riboseq_samples = sorted({
    row.get("sample", "")
    for row in assignment_rows
    if row.get("assay") == "riboseq" and row.get("sample", "")
})

if not riboseq_samples:
    raise SystemExit("No Ribo-seq samples found in assignment summary.")

length_counts_by_sample = defaultdict(Counter)
length_totals_by_sample = Counter()

for row in length_rows:
    if row.get("assay") != "riboseq":
        continue

    sample = row.get("sample", "")
    try:
        read_length = int(row.get("read_length", ""))
        count = int(float(row.get("count", "0")))
    except ValueError:
        continue

    length_counts_by_sample[sample][read_length] += count
    length_totals_by_sample[sample] += count

read_length_qc_rows = []

for sample in riboseq_samples:
    total = length_totals_by_sample.get(sample, 0)
    in_window = sum(
        count
        for length, count in length_counts_by_sample[sample].items()
        if read_length_min <= length <= read_length_max
    )

    dominant_length = ""
    dominant_count = 0
    if length_counts_by_sample[sample]:
        dominant_length, dominant_count = length_counts_by_sample[sample].most_common(1)[0]

    in_window_fraction = in_window / total if total else 0

    status = "PASS"
    if total == 0:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "read_length",
            "issue": "No aligned Ribo-seq read lengths were observed"
        })
    elif in_window_fraction < 0.50:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "read_length",
            "issue": "Less than 50 percent of aligned Ribo-seq reads fall in the expected footprint length range"
        })

    read_length_qc_rows.append({
        "sample": sample,
        "total_aligned_reads": total,
        "expected_length_min": read_length_min,
        "expected_length_max": read_length_max,
        "reads_in_expected_window": in_window,
        "fraction_in_expected_window": round(in_window_fraction, 6),
        "dominant_read_length": dominant_length,
        "dominant_read_length_count": dominant_count,
        "status": status
    })

feature_counts_by_sample = defaultdict(Counter)

for row in feature_rows:
    if row.get("assay") != "riboseq":
        continue

    sample = row.get("sample", "")
    feature_category = row.get("feature_category", "")
    count = int(float(row.get("count", "0")))

    feature_counts_by_sample[sample][feature_category] += count

assignment_by_sample = {}

for row in assignment_rows:
    if row.get("assay") != "riboseq":
        continue

    sample = row.get("sample", "")
    assignment_by_sample[sample] = row

feature_qc_rows = []

for sample in riboseq_samples:
    counts = feature_counts_by_sample[sample]
    total_features = sum(counts.values())
    cds_count = counts.get("CDS", 0)
    utr_count = counts.get("UTR", 0) + counts.get("five_prime_utr", 0) + counts.get("three_prime_utr", 0)
    exon_count = counts.get("exon", 0)
    gene_count = counts.get("gene", 0)
    intergenic_count = counts.get("intergenic", 0)

    assignment = assignment_by_sample.get(sample, {})
    inspected = numeric(assignment.get("inspected_alignments", ""), 0)
    assigned = numeric(assignment.get("assigned_alignments", ""), 0)
    assigned_fraction = assigned / inspected if inspected else 0
    cds_fraction = cds_count / total_features if total_features else 0
    intergenic_fraction = intergenic_count / total_features if total_features else 0

    status = "PASS"

    if assigned_fraction < min_assigned_fraction:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "feature_assignment",
            "issue": "Assigned-read fraction is below threshold"
        })

    if cds_fraction < min_cds_fraction:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "feature_assignment",
            "issue": "CDS-assigned fraction is below threshold"
        })

    feature_qc_rows.append({
        "sample": sample,
        "inspected_alignments": int(inspected),
        "assigned_alignments": int(assigned),
        "assigned_fraction": round(assigned_fraction, 6),
        "feature_count_total": total_features,
        "cds_count": cds_count,
        "utr_count": utr_count,
        "exon_count": exon_count,
        "gene_body_count": gene_count,
        "intergenic_count": intergenic_count,
        "cds_fraction": round(cds_fraction, 6),
        "intergenic_fraction": round(intergenic_fraction, 6),
        "status": status
    })

frame_counts_by_sample = defaultdict(Counter)
frame_counts_by_sample_length = defaultdict(Counter)

for row in frame_rows:
    sample = row.get("sample", "")

    try:
        read_length = int(row.get("read_length", ""))
        frame = int(row.get("frame", ""))
        count = int(float(row.get("count", "0")))
    except ValueError:
        continue

    frame_counts_by_sample[sample][frame] += count
    frame_counts_by_sample_length[(sample, read_length)][frame] += count

periodicity_sample_rows = []

for sample in riboseq_samples:
    counts = frame_counts_by_sample[sample]
    frame0 = counts.get(0, 0)
    frame1 = counts.get(1, 0)
    frame2 = counts.get(2, 0)
    total = frame0 + frame1 + frame2

    frame0_fraction = frame0 / total if total else 0
    frame1_fraction = frame1 / total if total else 0
    frame2_fraction = frame2 / total if total else 0

    dominant_frame = ""
    dominant_fraction = 0

    if total:
        dominant_frame, dominant_count = counts.most_common(1)[0]
        dominant_fraction = dominant_count / total

    status = "PASS"

    if total == 0:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "periodicity",
            "issue": "No CDS frame counts were available"
        })
    elif frame0_fraction < min_frame0_fraction:
        status = "WARN"
        warnings.append({
            "severity": "WARN",
            "sample": sample,
            "metric": "periodicity",
            "issue": "Frame 0 fraction is below threshold"
        })

    periodicity_sample_rows.append({
        "sample": sample,
        "cds_frame_count_total": total,
        "frame0_count": frame0,
        "frame1_count": frame1,
        "frame2_count": frame2,
        "frame0_fraction": round(frame0_fraction, 6),
        "frame1_fraction": round(frame1_fraction, 6),
        "frame2_fraction": round(frame2_fraction, 6),
        "dominant_frame": dominant_frame,
        "dominant_frame_fraction": round(dominant_fraction, 6),
        "status": status
    })

periodicity_length_rows = []

for (sample, read_length), counts in sorted(frame_counts_by_sample_length.items()):
    frame0 = counts.get(0, 0)
    frame1 = counts.get(1, 0)
    frame2 = counts.get(2, 0)
    total = frame0 + frame1 + frame2

    periodicity_length_rows.append({
        "sample": sample,
        "read_length": read_length,
        "cds_frame_count_total": total,
        "frame0_count": frame0,
        "frame1_count": frame1,
        "frame2_count": frame2,
        "frame0_fraction": round(frame0 / total, 6) if total else 0,
        "frame1_fraction": round(frame1 / total, 6) if total else 0,
        "frame2_fraction": round(frame2 / total, 6) if total else 0
    })

start_profile_by_sample = defaultdict(Counter)

for row in start_profile_rows:
    sample = row.get("sample", "")

    try:
        distance = int(row.get("distance_to_start_codon", ""))
        count = int(float(row.get("count", "0")))
    except ValueError:
        continue

    start_profile_by_sample[sample][distance] += count

start_profile_qc_rows = []

for sample in riboseq_samples:
    counts = start_profile_by_sample[sample]
    total = sum(counts.values())
    at_start = counts.get(0, 0)
    near_start = sum(count for distance, count in counts.items() if -1 <= distance <= 1)
    upstream = sum(count for distance, count in counts.items() if distance < 0)
    downstream = sum(count for distance, count in counts.items() if distance > 0)

    peak_distance = ""
    peak_count = 0

    if counts:
        peak_distance, peak_count = counts.most_common(1)[0]

    start_profile_qc_rows.append({
        "sample": sample,
        "profile_count_total": total,
        "at_start_count": at_start,
        "near_start_count": near_start,
        "near_start_fraction": round(near_start / total, 6) if total else 0,
        "upstream_count": upstream,
        "downstream_count": downstream,
        "peak_distance_to_start_codon": peak_distance,
        "peak_count": peak_count
    })

offset_qc_rows = []

for row in offset_rows:
    read_length = row.get("read_length", "")
    status = row.get("inference_status", "")
    support_reads = int(float(row.get("support_reads", "0") or 0))

    offset_qc_rows.append({
        "read_length": read_length,
        "p_site_offset": row.get("p_site_offset", ""),
        "inference_status": status,
        "support_reads": support_reads,
        "near_start_hits": row.get("near_start_hits", ""),
        "exact_start_hits": row.get("exact_start_hits", ""),
        "observed_aligned_reads": row.get("observed_aligned_reads", "")
    })

    if str(status).startswith("fallback"):
        warnings.append({
            "severity": "WARN",
            "sample": "",
            "metric": "p_site_offset",
            "issue": f"P-site offset for read length {read_length} used fallback status: {status}"
        })

write_tsv(
    READ_LENGTH_QC,
    read_length_qc_rows,
    [
        "sample",
        "total_aligned_reads",
        "expected_length_min",
        "expected_length_max",
        "reads_in_expected_window",
        "fraction_in_expected_window",
        "dominant_read_length",
        "dominant_read_length_count",
        "status"
    ]
)

write_tsv(
    FEATURE_ASSIGNMENT_QC,
    feature_qc_rows,
    [
        "sample",
        "inspected_alignments",
        "assigned_alignments",
        "assigned_fraction",
        "feature_count_total",
        "cds_count",
        "utr_count",
        "exon_count",
        "gene_body_count",
        "intergenic_count",
        "cds_fraction",
        "intergenic_fraction",
        "status"
    ]
)

write_tsv(
    PERIODICITY_BY_SAMPLE,
    periodicity_sample_rows,
    [
        "sample",
        "cds_frame_count_total",
        "frame0_count",
        "frame1_count",
        "frame2_count",
        "frame0_fraction",
        "frame1_fraction",
        "frame2_fraction",
        "dominant_frame",
        "dominant_frame_fraction",
        "status"
    ]
)

write_tsv(
    PERIODICITY_BY_READ_LENGTH,
    periodicity_length_rows,
    [
        "sample",
        "read_length",
        "cds_frame_count_total",
        "frame0_count",
        "frame1_count",
        "frame2_count",
        "frame0_fraction",
        "frame1_fraction",
        "frame2_fraction"
    ]
)

write_tsv(
    START_CODON_PROFILE_SUMMARY,
    start_profile_qc_rows,
    [
        "sample",
        "profile_count_total",
        "at_start_count",
        "near_start_count",
        "near_start_fraction",
        "upstream_count",
        "downstream_count",
        "peak_distance_to_start_codon",
        "peak_count"
    ]
)

write_tsv(
    P_SITE_OFFSET_QC,
    offset_qc_rows,
    [
        "read_length",
        "p_site_offset",
        "inference_status",
        "support_reads",
        "near_start_hits",
        "exact_start_hits",
        "observed_aligned_reads"
    ]
)

write_csv(
    QC_WARNINGS,
    warnings,
    ["severity", "sample", "metric", "issue"]
)

summary_rows = [
    {"metric": "riboseq_sample_count", "value": len(riboseq_samples)},
    {"metric": "read_length_min", "value": read_length_min},
    {"metric": "read_length_max", "value": read_length_max},
    {"metric": "min_cds_fraction", "value": min_cds_fraction},
    {"metric": "min_frame0_fraction", "value": min_frame0_fraction},
    {"metric": "min_assigned_fraction", "value": min_assigned_fraction},
    {"metric": "warning_count", "value": len(warnings)},
    {"metric": "p_site_start_codon_count", "value": p_site_summary.get("start_codon_count", "")},
    {"metric": "p_site_inferred_offset_count", "value": p_site_summary.get("inferred_offset_count", "")},
    {"metric": "p_site_fallback_offset_count", "value": p_site_summary.get("fallback_offset_count", "")}
]

write_tsv(QC_SUMMARY, summary_rows, ["metric", "value"])

mean_read_window_fraction = 0
if read_length_qc_rows:
    mean_read_window_fraction = sum(
        float(row["fraction_in_expected_window"])
        for row in read_length_qc_rows
    ) / len(read_length_qc_rows)

mean_cds_fraction = 0
if feature_qc_rows:
    mean_cds_fraction = sum(float(row["cds_fraction"]) for row in feature_qc_rows) / len(feature_qc_rows)

mean_frame0_fraction = 0
if periodicity_sample_rows:
    mean_frame0_fraction = sum(float(row["frame0_fraction"]) for row in periodicity_sample_rows) / len(periodicity_sample_rows)

summary = {
    "status": "PASS" if not warnings else "WARN",
    "riboseq_sample_count": len(riboseq_samples),
    "read_length_min": read_length_min,
    "read_length_max": read_length_max,
    "mean_fraction_in_expected_length_window": round(mean_read_window_fraction, 6),
    "mean_cds_fraction": round(mean_cds_fraction, 6),
    "mean_frame0_fraction": round(mean_frame0_fraction, 6),
    "warning_count": len(warnings),
    "p_site_summary": p_site_summary,
    "outputs": {
        "qc_summary": str(QC_SUMMARY),
        "read_length_qc": str(READ_LENGTH_QC),
        "feature_assignment_qc": str(FEATURE_ASSIGNMENT_QC),
        "periodicity_by_sample": str(PERIODICITY_BY_SAMPLE),
        "periodicity_by_read_length": str(PERIODICITY_BY_READ_LENGTH),
        "start_codon_profile_summary": str(START_CODON_PROFILE_SUMMARY),
        "p_site_offset_qc": str(P_SITE_OFFSET_QC),
        "qc_warnings": str(QC_WARNINGS),
        "report": str(REPORT_HTML)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_rows = [
    {"metric": "Status", "value": summary["status"]},
    {"metric": "Ribo-seq samples", "value": len(riboseq_samples)},
    {"metric": "Mean expected-length fraction", "value": summary["mean_fraction_in_expected_length_window"]},
    {"metric": "Mean CDS fraction", "value": summary["mean_cds_fraction"]},
    {"metric": "Mean frame 0 fraction", "value": summary["mean_frame0_fraction"]},
    {"metric": "Warnings", "value": len(warnings)}
]

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Ribo-seq QC and periodicity report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Ribo-seq QC and periodicity report</h1>
  <p>Ribo-seq footprint length, feature assignment, P-site offset, start-codon profile, and CDS frame periodicity metrics.</p>

  <h2>Summary</h2>
  {html_table(report_rows, ["metric", "value"])}

  <h2>Read Length QC</h2>
  {html_table(read_length_qc_rows, ["sample", "fraction_in_expected_window", "dominant_read_length", "status"])}

  <h2>Feature Assignment QC</h2>
  {html_table(feature_qc_rows, ["sample", "assigned_fraction", "cds_fraction", "intergenic_fraction", "status"])}

  <h2>Periodicity QC</h2>
  {html_table(periodicity_sample_rows, ["sample", "frame0_fraction", "frame1_fraction", "frame2_fraction", "dominant_frame", "status"])}
</body>
</html>
"""

REPORT_HTML.write_text(report_html, encoding="utf-8")

print("Ribo-seq QC and periodicity summary complete.")
print(f"Status: {summary['status']}")
print(f"Ribo-seq samples: {len(riboseq_samples)}")
print(f"Mean CDS fraction: {summary['mean_cds_fraction']}")
print(f"Mean frame 0 fraction: {summary['mean_frame0_fraction']}")
print(f"Warnings: {len(warnings)}")
print(f"Outputs written to: {OUTDIR}")