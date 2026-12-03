#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
from collections import defaultdict
from pathlib import Path


OUTDIR = Path("build_methylation_count_and_percentage_tables")

CALLS_MANIFEST = Path("extract_methylation_calls/methylation_calls_manifest.tsv")
SAMPLE_METADATA = Path("prepare_sample_metadata/sample_metadata.tsv")
COLDATA = Path("prepare_sample_metadata/coldata.tsv")
CONTRASTS = Path("prepare_sample_metadata/contrasts.tsv")

MIN_COVERAGE_FOR_PERCENT = 1

OUTDIR.mkdir(parents=True, exist_ok=True)


def open_text(path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [dict(row) for row in reader], list(reader.fieldnames or [])


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def parse_int(value, default=None):
    try:
        return int(float(str(value).strip()))
    except Exception:
        return default


def parse_float(value, default=None):
    try:
        return float(str(value).strip())
    except Exception:
        return default


def safe_relative(path, start):
    try:
        return str(Path(path).relative_to(start))
    except ValueError:
        return str(path)


def read_coverage_file(path, sample, condition):
    rows = []
    issues = []

    if not path.exists():
        return rows, [{
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Coverage file does not exist: {path}",
        }]

    with open_text(path) as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 6:
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Coverage row {line_number} has fewer than 6 columns",
                })
                continue

            contig = parts[0]
            start = parse_int(parts[1])
            end = parse_int(parts[2])
            percent = parse_float(parts[3])
            methylated = parse_int(parts[4])
            unmethylated = parse_int(parts[5])

            if None in (start, end, percent, methylated, unmethylated):
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Coverage row {line_number} has non-numeric values",
                })
                continue

            if methylated < 0 or unmethylated < 0:
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Coverage row {line_number} has negative methylation counts",
                })
                continue

            total = methylated + unmethylated
            if total == 0:
                continue

            cytosine_id = f"{contig}:{start}-{end}"

            rows.append({
                "cytosine_id": cytosine_id,
                "contig": contig,
                "start": start,
                "end": end,
                "context": "CpG",
                "sample": sample,
                "condition": condition,
                "methylated_count": methylated,
                "unmethylated_count": unmethylated,
                "total_count": total,
                "methylation_percentage": round(percent, 6),
                "methylation_fraction": round(percent / 100.0, 8),
            })

    if not rows:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"No usable methylation rows found in coverage file: {path}",
        })

    return rows, issues


def read_cytosine_report(path, sample, condition):
    rows = []
    summary = defaultdict(lambda: {
        "cytosines": 0,
        "methylated_count": 0,
        "unmethylated_count": 0,
    })
    issues = []

    if not path or not path.exists():
        return rows, [], [{
            "severity": "WARNING",
            "sample": sample,
            "issue": "Cytosine report is missing; context-level summary will be incomplete",
        }]

    with open_text(path) as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 6:
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Cytosine report row {line_number} has fewer than 6 columns",
                })
                continue

            contig = parts[0]
            position = parse_int(parts[1])
            strand = parts[2]
            methylated = parse_int(parts[3])
            unmethylated = parse_int(parts[4])
            context = parts[5]
            trinucleotide = parts[6] if len(parts) > 6 else ""

            if None in (position, methylated, unmethylated):
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"Cytosine report row {line_number} has non-numeric values",
                })
                continue

            total = methylated + unmethylated
            if total == 0:
                continue

            context_key = context if context else "unknown"
            summary[context_key]["cytosines"] += 1
            summary[context_key]["methylated_count"] += methylated
            summary[context_key]["unmethylated_count"] += unmethylated

            rows.append({
                "sample": sample,
                "condition": condition,
                "contig": contig,
                "position": position,
                "strand": strand,
                "context": context_key,
                "trinucleotide": trinucleotide,
                "methylated_count": methylated,
                "unmethylated_count": unmethylated,
                "total_count": total,
                "methylation_percentage": round((methylated / total) * 100.0, 6),
            })

    summary_rows = []
    for context, metrics in sorted(summary.items()):
        total = metrics["methylated_count"] + metrics["unmethylated_count"]
        summary_rows.append({
            "sample": sample,
            "condition": condition,
            "context": context,
            "cytosines_with_coverage": metrics["cytosines"],
            "methylated_count": metrics["methylated_count"],
            "unmethylated_count": metrics["unmethylated_count"],
            "total_count": total,
            "methylation_percentage": round((metrics["methylated_count"] / total) * 100.0, 6) if total else "",
        })

    return rows, summary_rows, issues


def build_matrix(cytosine_order, samples, values_by_cytosine, value_name):
    matrix_rows = []

    for cytosine_id in cytosine_order:
        row = {"cytosine_id": cytosine_id}
        for sample in samples:
            row[sample] = values_by_cytosine.get(cytosine_id, {}).get(sample, "")
        matrix_rows.append(row)

    return matrix_rows, ["cytosine_id"] + samples


if not CALLS_MANIFEST.exists():
    raise SystemExit(f"Methylation calls manifest does not exist: {CALLS_MANIFEST}")

if not SAMPLE_METADATA.exists():
    raise SystemExit(f"Prepared sample metadata does not exist: {SAMPLE_METADATA}")

calls_rows, calls_fields = read_tsv(CALLS_MANIFEST)
metadata_rows, metadata_fields = read_tsv(SAMPLE_METADATA)

required_calls = {"sample", "condition", "coverage_file"}
missing_calls = required_calls - set(calls_fields)
if missing_calls:
    raise SystemExit(
        "methylation_calls_manifest.tsv missing columns: "
        + ", ".join(sorted(missing_calls))
    )

if "sample" not in metadata_fields:
    raise SystemExit("sample_metadata.tsv must contain a sample column")

sample_order = [row["sample"].strip() for row in metadata_rows if row.get("sample", "").strip()]
if not sample_order:
    raise SystemExit("Prepared sample metadata contains no samples")

calls_by_sample = {row["sample"].strip(): row for row in calls_rows}

missing_samples = [sample for sample in sample_order if sample not in calls_by_sample]
if missing_samples:
    raise SystemExit(
        "Methylation calls are missing for samples: " + ", ".join(missing_samples)
    )

all_long_rows = []
all_context_rows = []
context_summary_rows = []
issue_rows = []

methylated_by_cytosine = defaultdict(dict)
unmethylated_by_cytosine = defaultdict(dict)
total_by_cytosine = defaultdict(dict)
percent_by_cytosine = defaultdict(dict)

cytosine_metadata = {}

sample_summary_rows = []

for sample in sample_order:
    call_row = calls_by_sample[sample]
    condition = call_row.get("condition", "").strip()
    coverage_file = Path(call_row.get("coverage_file", "").strip())
    cytosine_report = Path(call_row.get("cytosine_report_file", "").strip()) if call_row.get("cytosine_report_file", "").strip() else None

    coverage_rows, coverage_issues = read_coverage_file(coverage_file, sample, condition)
    issue_rows.extend(coverage_issues)

    context_rows, sample_context_summary, context_issues = read_cytosine_report(
        cytosine_report,
        sample,
        condition,
    )
    issue_rows.extend(context_issues)

    all_long_rows.extend(coverage_rows)
    all_context_rows.extend(context_rows)
    context_summary_rows.extend(sample_context_summary)

    total_sites = len(coverage_rows)
    covered_5x = 0
    covered_10x = 0
    methylated_total = 0
    total_coverage = 0

    for row in coverage_rows:
        cytosine_id = row["cytosine_id"]
        methylated = int(row["methylated_count"])
        unmethylated = int(row["unmethylated_count"])
        total = int(row["total_count"])
        percent = float(row["methylation_percentage"])

        cytosine_metadata[cytosine_id] = {
            "cytosine_id": cytosine_id,
            "contig": row["contig"],
            "start": row["start"],
            "end": row["end"],
            "context": row["context"],
        }

        methylated_by_cytosine[cytosine_id][sample] = methylated
        unmethylated_by_cytosine[cytosine_id][sample] = unmethylated
        total_by_cytosine[cytosine_id][sample] = total
        percent_by_cytosine[cytosine_id][sample] = percent if total >= MIN_COVERAGE_FOR_PERCENT else ""

        if total >= 5:
            covered_5x += 1
        if total >= 10:
            covered_10x += 1

        methylated_total += methylated
        total_coverage += total

    sample_summary_rows.append({
        "sample": sample,
        "condition": condition,
        "coverage_file": str(coverage_file),
        "cytosine_report_file": str(cytosine_report) if cytosine_report else "",
        "covered_cytosines": total_sites,
        "covered_cytosines_5x": covered_5x,
        "covered_cytosines_10x": covered_10x,
        "total_methylated_counts": methylated_total,
        "total_coverage": total_coverage,
        "mean_coverage": round(total_coverage / total_sites, 6) if total_sites else "",
        "global_methylation_percentage": round((methylated_total / total_coverage) * 100.0, 6) if total_coverage else "",
    })

all_cytosines = sorted(
    cytosine_metadata,
    key=lambda cyt_id: (
        str(cytosine_metadata[cyt_id]["contig"]),
        int(cytosine_metadata[cyt_id]["start"]),
        int(cytosine_metadata[cyt_id]["end"]),
    ),
)

methylated_matrix_rows, matrix_fields = build_matrix(
    all_cytosines,
    sample_order,
    methylated_by_cytosine,
    "methylated_count",
)

unmethylated_matrix_rows, _ = build_matrix(
    all_cytosines,
    sample_order,
    unmethylated_by_cytosine,
    "unmethylated_count",
)

total_matrix_rows, _ = build_matrix(
    all_cytosines,
    sample_order,
    total_by_cytosine,
    "total_count",
)

percent_matrix_rows, _ = build_matrix(
    all_cytosines,
    sample_order,
    percent_by_cytosine,
    "methylation_percentage",
)

cytosine_annotation_rows = [
    cytosine_metadata[cytosine_id]
    for cytosine_id in all_cytosines
]

write_tsv(
    OUTDIR / "methylation_long_table.tsv",
    all_long_rows,
    [
        "cytosine_id",
        "contig",
        "start",
        "end",
        "context",
        "sample",
        "condition",
        "methylated_count",
        "unmethylated_count",
        "total_count",
        "methylation_percentage",
        "methylation_fraction",
    ],
)

write_tsv(
    OUTDIR / "cytosine_annotation.tsv",
    cytosine_annotation_rows,
    ["cytosine_id", "contig", "start", "end", "context"],
)

write_tsv(
    OUTDIR / "methylated_counts_matrix.tsv",
    methylated_matrix_rows,
    matrix_fields,
)

write_tsv(
    OUTDIR / "unmethylated_counts_matrix.tsv",
    unmethylated_matrix_rows,
    matrix_fields,
)

write_tsv(
    OUTDIR / "total_coverage_matrix.tsv",
    total_matrix_rows,
    matrix_fields,
)

write_tsv(
    OUTDIR / "percent_methylation_matrix.tsv",
    percent_matrix_rows,
    matrix_fields,
)

write_tsv(
    OUTDIR / "sample_methylation_summary.tsv",
    sample_summary_rows,
    [
        "sample",
        "condition",
        "coverage_file",
        "cytosine_report_file",
        "covered_cytosines",
        "covered_cytosines_5x",
        "covered_cytosines_10x",
        "total_methylated_counts",
        "total_coverage",
        "mean_coverage",
        "global_methylation_percentage",
    ],
)

write_tsv(
    OUTDIR / "context_methylation_summary.tsv",
    context_summary_rows,
    [
        "sample",
        "condition",
        "context",
        "cytosines_with_coverage",
        "methylated_count",
        "unmethylated_count",
        "total_count",
        "methylation_percentage",
    ],
)

write_tsv(
    OUTDIR / "cytosine_context_long_table.tsv",
    all_context_rows,
    [
        "sample",
        "condition",
        "contig",
        "position",
        "strand",
        "context",
        "trinucleotide",
        "methylated_count",
        "unmethylated_count",
        "total_count",
        "methylation_percentage",
    ],
)

write_csv(
    OUTDIR / "table_build_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

if COLDATA.exists():
    coldata_rows, coldata_fields = read_tsv(COLDATA)
    write_tsv(OUTDIR / "coldata.tsv", coldata_rows, coldata_fields)

if CONTRASTS.exists():
    contrast_rows, contrast_fields = read_tsv(CONTRASTS)
    write_tsv(OUTDIR / "contrasts.tsv", contrast_rows, contrast_fields)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

summary = {
    "status": status,
    "sample_count": len(sample_order),
    "cytosine_count": len(all_cytosines),
    "long_table_rows": len(all_long_rows),
    "context_table_rows": len(all_context_rows),
    "min_coverage_for_percent": MIN_COVERAGE_FOR_PERCENT,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "methylation_long_table": str(OUTDIR / "methylation_long_table.tsv"),
        "cytosine_annotation": str(OUTDIR / "cytosine_annotation.tsv"),
        "methylated_counts_matrix": str(OUTDIR / "methylated_counts_matrix.tsv"),
        "unmethylated_counts_matrix": str(OUTDIR / "unmethylated_counts_matrix.tsv"),
        "total_coverage_matrix": str(OUTDIR / "total_coverage_matrix.tsv"),
        "percent_methylation_matrix": str(OUTDIR / "percent_methylation_matrix.tsv"),
        "sample_methylation_summary": str(OUTDIR / "sample_methylation_summary.tsv"),
        "context_methylation_summary": str(OUTDIR / "context_methylation_summary.tsv"),
        "cytosine_context_long_table": str(OUTDIR / "cytosine_context_long_table.tsv"),
        "table_build_issues": str(OUTDIR / "table_build_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "methylation_tables_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

sample_table_rows = []
for row in sample_summary_rows:
    sample_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['condition']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines_5x']))}</td>"
        f"<td>{html.escape(str(row['covered_cytosines_10x']))}</td>"
        f"<td>{html.escape(str(row['mean_coverage']))}</td>"
        f"<td>{html.escape(str(row['global_methylation_percentage']))}</td>"
        "</tr>"
    )

issue_table_rows = []
for row in issue_rows:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['severity']))}</td>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['issue']))}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"3\">No table-building issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq methylation count and percentage tables</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq methylation count and percentage tables</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Cytosines in matrix: <code>{len(all_cytosines)}</code></li>
    <li>Long-table rows: <code>{len(all_long_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Sample summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Covered cytosines</th>
        <th>Covered cytosines 5x</th>
        <th>Covered cytosines 10x</th>
        <th>Mean coverage</th>
        <th>Global methylation (%)</th>
      </tr>
    </thead>
    <tbody>
      {''.join(sample_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Sample</th>
        <th>Issue</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="methylation_long_table.tsv">methylation_long_table.tsv</a></li>
    <li><a href="cytosine_annotation.tsv">cytosine_annotation.tsv</a></li>
    <li><a href="methylated_counts_matrix.tsv">methylated_counts_matrix.tsv</a></li>
    <li><a href="unmethylated_counts_matrix.tsv">unmethylated_counts_matrix.tsv</a></li>
    <li><a href="total_coverage_matrix.tsv">total_coverage_matrix.tsv</a></li>
    <li><a href="percent_methylation_matrix.tsv">percent_methylation_matrix.tsv</a></li>
    <li><a href="sample_methylation_summary.tsv">sample_methylation_summary.tsv</a></li>
    <li><a href="context_methylation_summary.tsv">context_methylation_summary.tsv</a></li>
    <li><a href="cytosine_context_long_table.tsv">cytosine_context_long_table.tsv</a></li>
    <li><a href="methylation_tables_manifest.json">methylation_tables_manifest.json</a></li>
    <li><a href="table_build_issues.csv">table_build_issues.csv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq methylation count and percentage table build complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_order)}")
print(f"Cytosines in matrix: {len(all_cytosines)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"BS-seq methylation table build failed. See {OUTDIR / 'table_build_issues.csv'}"
    )