#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("alignment_qc")
PLOTS_DIR = OUTDIR / "plots"
LOGS_DIR = OUTDIR / "logs"

ALIGNMENT_MANIFEST = Path("align_bisulfite_reads/bismark_bam_manifest.tsv")
DEDUP_MANIFEST = Path("deduplicate_alignments/deduplicated_bam_manifest.tsv")

MIN_MAPPING_EFFICIENCY = 50.0
MAX_DUPLICATE_FRACTION = 0.50
THREADS = 2

OUTDIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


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


def require_executable(name):
    exe = shutil.which(name)
    if exe is None:
        raise SystemExit(f"Required executable not found: {name}")
    return exe


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(str(x) for x in cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


def parse_int(value):
    if value is None:
        return None

    value = str(value).strip().replace(",", "")
    if value == "":
        return None

    try:
        return int(float(value))
    except ValueError:
        return None


def parse_fraction(value):
    if value is None:
        return None

    value = str(value).strip().replace("%", "")
    if value == "":
        return None

    try:
        number = float(value)
    except ValueError:
        return None

    if number > 1:
        return number / 100.0
    return number


def parse_percent(value):
    fraction = parse_fraction(value)
    if fraction is None:
        return None
    return fraction * 100.0


def parse_flagstat(stdout):
    metrics = {
        "total_records": "",
        "secondary_records": "",
        "supplementary_records": "",
        "duplicate_records": "",
        "mapped_records": "",
        "mapped_fraction": "",
        "paired_records": "",
        "read1_records": "",
        "read2_records": "",
        "properly_paired_records": "",
        "properly_paired_fraction": "",
        "singleton_records": "",
        "singleton_fraction": "",
    }

    for line in stdout.splitlines():
        match = re.match(r"^(\d+)\s+\+\s+\d+\s+(.+)$", line.strip())
        if not match:
            continue

        count = match.group(1)
        label = match.group(2)

        pct_match = re.search(r"\(([0-9.]+)%", label)
        pct_value = ""
        if pct_match:
            pct_value = round(float(pct_match.group(1)) / 100.0, 6)

        if "in total" in label:
            metrics["total_records"] = count
        elif label.startswith("secondary"):
            metrics["secondary_records"] = count
        elif label.startswith("supplementary"):
            metrics["supplementary_records"] = count
        elif label.startswith("duplicates"):
            metrics["duplicate_records"] = count
        elif label.startswith("mapped"):
            metrics["mapped_records"] = count
            metrics["mapped_fraction"] = pct_value
        elif label.startswith("paired in sequencing"):
            metrics["paired_records"] = count
        elif label.startswith("read1"):
            metrics["read1_records"] = count
        elif label.startswith("read2"):
            metrics["read2_records"] = count
        elif label.startswith("properly paired"):
            metrics["properly_paired_records"] = count
            metrics["properly_paired_fraction"] = pct_value
        elif label.startswith("singletons"):
            metrics["singleton_records"] = count
            metrics["singleton_fraction"] = pct_value

    return metrics


def parse_idxstats(stdout, sample, bam_role, bam_path):
    rows = []

    for line in stdout.splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 4:
            continue

        contig, length, mapped, unmapped = parts
        rows.append({
            "sample": sample,
            "bam_role": bam_role,
            "bam": str(bam_path),
            "contig": contig,
            "contig_length": length,
            "mapped_reads": mapped,
            "unmapped_reads": unmapped,
        })

    return rows


def run_bam_qc(sample, bam_role, bam_path, samtools):
    if not bam_path.exists():
        return None, [], [{
            "severity": "ERROR",
            "sample": sample,
            "issue": f"{bam_role} BAM does not exist: {bam_path}",
        }]

    flagstat_log = LOGS_DIR / f"{sample}.{bam_role}.flagstat.log"
    flagstat_result = run_command(
        [samtools, "flagstat", str(bam_path)],
        flagstat_log,
    )

    issues = []

    if flagstat_result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools flagstat failed for {bam_role} BAM; see {flagstat_log}",
        })
        return None, [], issues

    idxstats_log = LOGS_DIR / f"{sample}.{bam_role}.idxstats.log"
    idxstats_result = run_command(
        [samtools, "idxstats", str(bam_path)],
        idxstats_log,
    )

    if idxstats_result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"samtools idxstats failed for {bam_role} BAM; see {idxstats_log}",
        })
        return None, [], issues

    flagstat_metrics = parse_flagstat(flagstat_result.stdout)
    idxstats_rows = parse_idxstats(idxstats_result.stdout, sample, bam_role, bam_path)

    total_mapped = sum(parse_int(row["mapped_reads"]) or 0 for row in idxstats_rows)
    total_unmapped = sum(parse_int(row["unmapped_reads"]) or 0 for row in idxstats_rows)

    top_contig = ""
    top_contig_mapped = 0

    for row in idxstats_rows:
        mapped = parse_int(row["mapped_reads"]) or 0
        if mapped > top_contig_mapped:
            top_contig = row["contig"]
            top_contig_mapped = mapped

    metrics = {
        "flagstat_log": str(flagstat_log),
        "idxstats_log": str(idxstats_log),
        "total_records": flagstat_metrics.get("total_records", ""),
        "mapped_records": flagstat_metrics.get("mapped_records", ""),
        "mapped_fraction": flagstat_metrics.get("mapped_fraction", ""),
        "properly_paired_records": flagstat_metrics.get("properly_paired_records", ""),
        "properly_paired_fraction": flagstat_metrics.get("properly_paired_fraction", ""),
        "duplicate_records": flagstat_metrics.get("duplicate_records", ""),
        "singleton_records": flagstat_metrics.get("singleton_records", ""),
        "singleton_fraction": flagstat_metrics.get("singleton_fraction", ""),
        "idxstats_mapped_reads": total_mapped,
        "idxstats_unmapped_reads": total_unmapped,
        "top_contig": top_contig,
        "top_contig_mapped_reads": top_contig_mapped,
    }

    return metrics, idxstats_rows, issues


def svg_bar_chart(path, values, title, y_label, color="#4C78A8", max_y=None):
    width = 900
    height = 480
    margin_left = 70
    margin_right = 30
    margin_top = 60
    margin_bottom = 110

    items = [(key, value) for key, value in values.items() if value is not None]

    if not items:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="180">'
            '<rect width="100%" height="100%" fill="white"/>'
            '<text x="30" y="60" font-family="Arial" font-size="16">No data available</text>'
            '</svg>',
            encoding="utf-8",
        )
        return

    max_value = max_y if max_y is not None else max(value for _, value in items)
    if max_value == 0:
        max_value = 1

    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_gap = 12
    bar_width = max(20, (plot_width - bar_gap * (len(items) - 1)) / len(items))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="30" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text transform="translate(18 {height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for idx, (label, value) in enumerate(items):
        x = margin_left + idx * (bar_width + bar_gap)
        bar_height = (value / max_value) * plot_height if max_value else 0
        y = margin_top + plot_height - bar_height

        parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>'
        )
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 18}" '
            f'text-anchor="end" font-size="11" font-family="Arial" transform="rotate(-35 {x + bar_width / 2:.2f},{margin_top + plot_height + 18})">'
            f'{html.escape(label)}</text>'
        )
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{y - 5:.2f}" text-anchor="middle" font-size="10" font-family="Arial">'
            f'{value:.3f}</text>'
        )

    parts.append(
        f'<text x="{margin_left - 8}" y="{margin_top + 5}" text-anchor="end" font-size="11" font-family="Arial">{max_value:.2f}</text>'
    )
    parts.append("</svg>")

    path.write_text("\n".join(parts), encoding="utf-8")


if not ALIGNMENT_MANIFEST.exists():
    raise SystemExit(f"Alignment manifest does not exist: {ALIGNMENT_MANIFEST}")

if not DEDUP_MANIFEST.exists():
    raise SystemExit(f"Deduplicated BAM manifest does not exist: {DEDUP_MANIFEST}")

samtools = require_executable("samtools")

alignment_rows, alignment_fields = read_tsv(ALIGNMENT_MANIFEST)
dedup_rows, dedup_fields = read_tsv(DEDUP_MANIFEST)

required_alignment_cols = {"sample", "condition", "sorted_bam", "mapping_efficiency"}
missing_alignment_cols = required_alignment_cols - set(alignment_fields)
if missing_alignment_cols:
    raise SystemExit(
        "bismark_bam_manifest.tsv missing columns: "
        + ", ".join(sorted(missing_alignment_cols))
    )

required_dedup_cols = {"sample", "sorted_deduplicated_bam", "duplicate_fraction"}
missing_dedup_cols = required_dedup_cols - set(dedup_fields)
if missing_dedup_cols:
    raise SystemExit(
        "deduplicated_bam_manifest.tsv missing columns: "
        + ", ".join(sorted(missing_dedup_cols))
    )

dedup_by_sample = {row["sample"].strip(): row for row in dedup_rows}

qc_rows = []
idxstats_rows_all = []
flagstat_rows = []
issue_rows = []

for row in alignment_rows:
    sample = row["sample"].strip()
    condition = row.get("condition", "").strip()
    raw_sorted_bam = Path(row["sorted_bam"].strip())

    dedup_row = dedup_by_sample.get(sample)
    if dedup_row is None:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "No deduplicated BAM row found for sample",
        })
        continue

    dedup_sorted_bam = Path(dedup_row["sorted_deduplicated_bam"].strip())

    raw_metrics, raw_idxstats, raw_issues = run_bam_qc(
        sample,
        "raw_sorted",
        raw_sorted_bam,
        samtools,
    )
    idxstats_rows_all.extend(raw_idxstats)
    issue_rows.extend(raw_issues)

    dedup_metrics, dedup_idxstats, dedup_issues = run_bam_qc(
        sample,
        "deduplicated_sorted",
        dedup_sorted_bam,
        samtools,
    )
    idxstats_rows_all.extend(dedup_idxstats)
    issue_rows.extend(dedup_issues)

    if raw_metrics is None or dedup_metrics is None:
        continue

    for role, metrics in [("raw_sorted", raw_metrics), ("deduplicated_sorted", dedup_metrics)]:
        for key, value in metrics.items():
            if key.endswith("_log"):
                continue
            flagstat_rows.append({
                "sample": sample,
                "bam_role": role,
                "metric": key,
                "value": value,
            })

    mapping_percent = parse_percent(row.get("mapping_efficiency", ""))
    duplicate_fraction = parse_fraction(dedup_row.get("duplicate_fraction", ""))

    raw_mapped = parse_int(raw_metrics.get("mapped_records"))
    dedup_mapped = parse_int(dedup_metrics.get("mapped_records"))

    if raw_mapped and dedup_mapped is not None:
        dedup_mapped_retained_fraction = round(dedup_mapped / raw_mapped, 6)
    else:
        dedup_mapped_retained_fraction = ""

    if mapping_percent is not None and mapping_percent < MIN_MAPPING_EFFICIENCY:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": f"Mapping efficiency below {MIN_MAPPING_EFFICIENCY}%: {row.get('mapping_efficiency')}",
        })

    if duplicate_fraction is not None and duplicate_fraction > MAX_DUPLICATE_FRACTION:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": f"Duplicate fraction above {MAX_DUPLICATE_FRACTION}: {duplicate_fraction}",
        })

    properly_paired_fraction = parse_fraction(raw_metrics.get("properly_paired_fraction"))
    if properly_paired_fraction is not None and properly_paired_fraction < 0.50:
        issue_rows.append({
            "severity": "WARNING",
            "sample": sample,
            "issue": f"Properly paired fraction below 0.50: {properly_paired_fraction}",
        })

    qc_rows.append({
        "sample": sample,
        "condition": condition,
        "mapping_efficiency": row.get("mapping_efficiency", ""),
        "mapping_efficiency_percent": round(mapping_percent, 3) if mapping_percent is not None else "",
        "sequence_pairs_analysed": row.get("sequence_pairs_analysed", ""),
        "unique_best_alignments": row.get("unique_best_alignments", ""),
        "ambiguous_alignments": row.get("ambiguous_alignments", ""),
        "unmapped_pairs": row.get("unmapped_pairs", ""),
        "raw_sorted_bam": str(raw_sorted_bam),
        "raw_total_records": raw_metrics.get("total_records", ""),
        "raw_mapped_records": raw_metrics.get("mapped_records", ""),
        "raw_mapped_fraction": raw_metrics.get("mapped_fraction", ""),
        "raw_properly_paired_records": raw_metrics.get("properly_paired_records", ""),
        "raw_properly_paired_fraction": raw_metrics.get("properly_paired_fraction", ""),
        "deduplicated_sorted_bam": str(dedup_sorted_bam),
        "dedup_total_alignments": dedup_row.get("total_alignments", ""),
        "duplicates_removed": dedup_row.get("duplicates_removed", ""),
        "remaining_alignments": dedup_row.get("remaining_alignments", ""),
        "duplicate_fraction": round(duplicate_fraction, 6) if duplicate_fraction is not None else "",
        "dedup_total_records": dedup_metrics.get("total_records", ""),
        "dedup_mapped_records": dedup_metrics.get("mapped_records", ""),
        "dedup_mapped_fraction": dedup_metrics.get("mapped_fraction", ""),
        "dedup_mapped_retained_fraction": dedup_mapped_retained_fraction,
        "top_contig_raw": raw_metrics.get("top_contig", ""),
        "top_contig_raw_mapped_reads": raw_metrics.get("top_contig_mapped_reads", ""),
        "top_contig_dedup": dedup_metrics.get("top_contig", ""),
        "top_contig_dedup_mapped_reads": dedup_metrics.get("top_contig_mapped_reads", ""),
        "raw_flagstat_log": raw_metrics.get("flagstat_log", ""),
        "raw_idxstats_log": raw_metrics.get("idxstats_log", ""),
        "dedup_flagstat_log": dedup_metrics.get("flagstat_log", ""),
        "dedup_idxstats_log": dedup_metrics.get("idxstats_log", ""),
    })

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "alignment_qc_summary.tsv",
    qc_rows,
    [
        "sample",
        "condition",
        "mapping_efficiency",
        "mapping_efficiency_percent",
        "sequence_pairs_analysed",
        "unique_best_alignments",
        "ambiguous_alignments",
        "unmapped_pairs",
        "raw_sorted_bam",
        "raw_total_records",
        "raw_mapped_records",
        "raw_mapped_fraction",
        "raw_properly_paired_records",
        "raw_properly_paired_fraction",
        "deduplicated_sorted_bam",
        "dedup_total_alignments",
        "duplicates_removed",
        "remaining_alignments",
        "duplicate_fraction",
        "dedup_total_records",
        "dedup_mapped_records",
        "dedup_mapped_fraction",
        "dedup_mapped_retained_fraction",
        "top_contig_raw",
        "top_contig_raw_mapped_reads",
        "top_contig_dedup",
        "top_contig_dedup_mapped_reads",
        "raw_flagstat_log",
        "raw_idxstats_log",
        "dedup_flagstat_log",
        "dedup_idxstats_log",
    ],
)

write_tsv(
    OUTDIR / "flagstat_metrics.tsv",
    flagstat_rows,
    ["sample", "bam_role", "metric", "value"],
)

write_tsv(
    OUTDIR / "idxstats_metrics.tsv",
    idxstats_rows_all,
    [
        "sample",
        "bam_role",
        "bam",
        "contig",
        "contig_length",
        "mapped_reads",
        "unmapped_reads",
    ],
)

write_csv(
    OUTDIR / "alignment_qc_issues.csv",
    issue_rows,
    ["severity", "sample", "issue"],
)

mapping_values = {}
duplicate_values = {}
dedup_retained_values = {}

for row in qc_rows:
    sample = row["sample"]

    mapping_values[sample] = parse_percent(row.get("mapping_efficiency", ""))

    duplicate_fraction = parse_fraction(row.get("duplicate_fraction", ""))
    duplicate_values[sample] = duplicate_fraction

    retained_fraction = parse_fraction(row.get("dedup_mapped_retained_fraction", ""))
    dedup_retained_values[sample] = retained_fraction

svg_bar_chart(
    PLOTS_DIR / "mapping_efficiency.svg",
    mapping_values,
    "Bismark Mapping Efficiency",
    "Mapping efficiency (%)",
    color="#4C78A8",
    max_y=100,
)

svg_bar_chart(
    PLOTS_DIR / "duplicate_fraction.svg",
    duplicate_values,
    "Duplicate Fraction",
    "Duplicate fraction",
    color="#E45756",
    max_y=1,
)

svg_bar_chart(
    PLOTS_DIR / "deduplicated_mapped_retained_fraction.svg",
    dedup_retained_values,
    "Mapped Reads Retained After Deduplication",
    "Retained fraction",
    color="#54A24B",
    max_y=1,
)

summary = {
    "status": status,
    "sample_count": len(alignment_rows),
    "qc_sample_count": len(qc_rows),
    "samtools": samtools,
    "min_mapping_efficiency_percent": MIN_MAPPING_EFFICIENCY,
    "max_duplicate_fraction": MAX_DUPLICATE_FRACTION,
    "warning_count": warning_count,
    "error_count": error_count,
    "outputs": {
        "alignment_qc_summary": str(OUTDIR / "alignment_qc_summary.tsv"),
        "flagstat_metrics": str(OUTDIR / "flagstat_metrics.tsv"),
        "idxstats_metrics": str(OUTDIR / "idxstats_metrics.tsv"),
        "alignment_qc_issues": str(OUTDIR / "alignment_qc_issues.csv"),
        "plots_dir": str(PLOTS_DIR),
        "logs_dir": str(LOGS_DIR),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "alignment_qc_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

qc_table_rows = []
for row in qc_rows:
    qc_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['condition'])}</td>"
        f"<td>{html.escape(str(row['mapping_efficiency']))}</td>"
        f"<td>{html.escape(str(row['raw_mapped_fraction']))}</td>"
        f"<td>{html.escape(str(row['raw_properly_paired_fraction']))}</td>"
        f"<td>{html.escape(str(row['duplicate_fraction']))}</td>"
        f"<td>{html.escape(str(row['dedup_mapped_fraction']))}</td>"
        f"<td>{html.escape(str(row['dedup_mapped_retained_fraction']))}</td>"
        "</tr>"
    )

issue_table_rows = []
for row in issue_rows:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(row['severity'])}</td>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['issue'])}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"3\">No alignment QC issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq alignment QC</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq alignment QC</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(alignment_rows)}</code></li>
    <li>QC-complete samples: <code>{len(qc_rows)}</code></li>
    <li>Minimum mapping efficiency threshold: <code>{MIN_MAPPING_EFFICIENCY}%</code></li>
    <li>Maximum duplicate fraction threshold: <code>{MAX_DUPLICATE_FRACTION}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/mapping_efficiency.svg">Mapping efficiency</a></li>
    <li><a href="plots/duplicate_fraction.svg">Duplicate fraction</a></li>
    <li><a href="plots/deduplicated_mapped_retained_fraction.svg">Mapped reads retained after deduplication</a></li>
  </ul>

  <h2>Sample QC</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Condition</th>
        <th>Bismark mapping efficiency</th>
        <th>Raw mapped fraction</th>
        <th>Raw properly paired fraction</th>
        <th>Duplicate fraction</th>
        <th>Dedup mapped fraction</th>
        <th>Dedup mapped retained fraction</th>
      </tr>
    </thead>
    <tbody>
      {''.join(qc_table_rows)}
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
    <li><a href="alignment_qc_summary.tsv">alignment_qc_summary.tsv</a></li>
    <li><a href="flagstat_metrics.tsv">flagstat_metrics.tsv</a></li>
    <li><a href="idxstats_metrics.tsv">idxstats_metrics.tsv</a></li>
    <li><a href="alignment_qc_issues.csv">alignment_qc_issues.csv</a></li>
    <li><a href="alignment_qc_manifest.json">alignment_qc_manifest.json</a></li>
    <li><a href="plots/">plots/</a></li>
    <li><a href="logs/">logs/</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq alignment QC complete.")
print(f"Status: {status}")
print(f"Samples: {len(alignment_rows)}")
print(f"QC-complete samples: {len(qc_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"BS-seq alignment QC failed. See {OUTDIR / 'alignment_qc_issues.csv'}")