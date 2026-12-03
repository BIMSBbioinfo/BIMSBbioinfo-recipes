#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path


OUTDIR = Path("assess_alignment_qc")
LOGS_DIR = OUTDIR / "logs"
PLOTS_DIR = OUTDIR / "plots"

OUTDIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_MIN_MAPPED_PERCENT = 50.0
DEFAULT_MIN_PRIMARY_MAPPED_READS = 1


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def parse_float(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except Exception:
        return default


def parse_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(value)
    except Exception:
        return default


def safe_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = value.strip("_")
    return value or "sample"


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"Required table does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"Table has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with Path(log_path).open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}. See {log_path}")

    return result.stdout


def parse_flagstat(text):
    metrics = {
        "total_reads": 0,
        "mapped_reads": 0,
        "mapped_percent": 0.0,
        "primary_mapped_reads": 0,
        "primary_mapped_percent": 0.0,
        "secondary_reads": 0,
        "supplementary_reads": 0,
        "duplicate_reads": 0,
    }

    for line in text.splitlines():
        line = line.strip()

        if " in total " in line:
            metrics["total_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)

        elif " secondary" in line:
            metrics["secondary_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)

        elif " supplementary" in line:
            metrics["supplementary_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)

        elif " duplicates" in line and "primary" not in line:
            metrics["duplicate_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)

        elif " primary mapped " in line:
            metrics["primary_mapped_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)
            match = re.search(r"\(([^%]+)%", line)
            if match:
                metrics["primary_mapped_percent"] = parse_float(match.group(1), 0.0)

        elif " mapped (" in line and "primary" not in line:
            metrics["mapped_reads"] = parse_int(line.split("+", 1)[0].strip(), 0)
            match = re.search(r"\(([^%]+)%", line)
            if match:
                metrics["mapped_percent"] = parse_float(match.group(1), 0.0)

    return metrics


def parse_samtools_stats(text):
    metrics = {}

    for line in text.splitlines():
        if not line.startswith("SN\t"):
            continue

        parts = line.split("\t")
        if len(parts) < 3:
            continue

        key = parts[1].rstrip(":")
        value = parts[2].strip()

        normalized_key = key.lower()
        normalized_key = re.sub(r"[^a-z0-9]+", "_", normalized_key).strip("_")

        metrics[normalized_key] = value

    return metrics


def parse_idxstats(text, sample):
    rows = []

    for line in text.splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            continue

        contig = parts[0]
        length = parse_int(parts[1], 0)
        mapped = parse_int(parts[2], 0)
        unmapped = parse_int(parts[3], 0)

        rows.append({
            "sample": sample,
            "contig": contig,
            "contig_length": length,
            "mapped_reads": mapped,
            "unmapped_reads": unmapped,
        })

    return rows


def svg_barplot(path, rows, label_col, value_col, title, y_label, color):
    width = 1000
    height = 520
    margin_left = 110
    margin_right = 40
    margin_top = 60
    margin_bottom = 120
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    values = []
    for row in rows:
        try:
            values.append(float(row.get(value_col, 0)))
        except Exception:
            values.append(0.0)

    max_value = max(values + [1.0])
    bar_count = max(1, len(rows))
    slot = plot_width / bar_count
    bar_width = max(12, min(70, slot * 0.65))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="20">{html.escape(title)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<text x="28" y="{margin_top + plot_height / 2}" text-anchor="middle" transform="rotate(-90 28 {margin_top + plot_height / 2})" font-family="Arial" font-size="14">{html.escape(y_label)}</text>',
    ]

    for tick in range(0, 6):
        value = max_value * tick / 5
        y = margin_top + plot_height - (value / max_value * plot_height)
        parts.append(f'<line x1="{margin_left - 5}" y1="{y:.2f}" x2="{margin_left}" y2="{y:.2f}" stroke="#333"/>')
        parts.append(f'<text x="{margin_left - 10}" y="{y + 4:.2f}" text-anchor="end" font-family="Arial" font-size="11">{value:.1f}</text>')
        parts.append(f'<line x1="{margin_left}" y1="{y:.2f}" x2="{margin_left + plot_width}" y2="{y:.2f}" stroke="#e6e6e6"/>')

    for i, row in enumerate(rows):
        label = str(row.get(label_col, ""))
        try:
            value = float(row.get(value_col, 0))
        except Exception:
            value = 0.0

        x = margin_left + i * slot + (slot - bar_width) / 2
        bar_height = value / max_value * plot_height if max_value else 0
        y = margin_top + plot_height - bar_height

        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{bar_height:.2f}" fill="{color}"/>')
        parts.append(f'<text x="{x + bar_width / 2:.2f}" y="{y - 6:.2f}" text-anchor="middle" font-family="Arial" font-size="11">{value:.1f}</text>')
        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f} {margin_top + plot_height + 18})" '
            f'font-family="Arial" font-size="12">{html.escape(label)}</text>'
        )

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


def svg_stacked_contig_plot(path, rows):
    width = 1000
    height = 560
    margin_left = 130
    margin_right = 40
    margin_top = 60
    margin_bottom = 120
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    by_sample = defaultdict(dict)
    contigs = []

    for row in rows:
        sample = row["sample"]
        contig = row["contig"]
        mapped = parse_int(row["mapped_reads"], 0)

        if contig == "*":
            continue

        by_sample[sample][contig] = by_sample[sample].get(contig, 0) + mapped
        if contig not in contigs:
            contigs.append(contig)

    samples = sorted(by_sample)
    contig_totals = {
        contig: sum(by_sample[sample].get(contig, 0) for sample in samples)
        for contig in contigs
    }
    contigs = [contig for contig, total in sorted(contig_totals.items(), key=lambda x: (-x[1], x[0])) if total > 0]
    contigs = contigs[:8]

    palette = [
        "#4C78A8",
        "#F58518",
        "#54A24B",
        "#E45756",
        "#72B7B2",
        "#B279A2",
        "#FF9DA6",
        "#9D755D",
    ]

    max_total = max([sum(by_sample[sample].get(contig, 0) for contig in contigs) for sample in samples] + [1])
    slot = plot_width / max(1, len(samples))
    bar_width = max(14, min(80, slot * 0.65))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="20">Mapped reads by reference sequence</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for i, sample in enumerate(samples):
        x = margin_left + i * slot + (slot - bar_width) / 2
        cumulative = 0

        for j, contig in enumerate(contigs):
            value = by_sample[sample].get(contig, 0)
            segment_height = value / max_total * plot_height if max_total else 0
            y = margin_top + plot_height - cumulative - segment_height
            parts.append(
                f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" '
                f'height="{segment_height:.2f}" fill="{palette[j % len(palette)]}"/>'
            )
            cumulative += segment_height

        parts.append(
            f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 18}" '
            f'text-anchor="end" transform="rotate(-45 {x + bar_width / 2:.2f} {margin_top + plot_height + 18})" '
            f'font-family="Arial" font-size="12">{html.escape(sample)}</text>'
        )

    legend_x = margin_left
    legend_y = height - 40

    for j, contig in enumerate(contigs):
        x = legend_x + j * 110
        parts.append(f'<rect x="{x}" y="{legend_y}" width="14" height="14" fill="{palette[j % len(palette)]}"/>')
        parts.append(f'<text x="{x + 20}" y="{legend_y + 12}" font-family="Arial" font-size="12">{html.escape(contig)}</text>')

    parts.append("</svg>")
    Path(path).write_text("\n".join(parts), encoding="utf-8")


input_json = read_json("input.json")

min_mapped_percent = parse_float(
    get_input_value(input_json, "MIN_ALIGNMENT_MAPPED_PERCENT", DEFAULT_MIN_MAPPED_PERCENT),
    DEFAULT_MIN_MAPPED_PERCENT,
)

min_primary_mapped_reads = parse_int(
    get_input_value(input_json, "MIN_PRIMARY_MAPPED_READS", DEFAULT_MIN_PRIMARY_MAPPED_READS),
    DEFAULT_MIN_PRIMARY_MAPPED_READS,
)

samtools = shutil.which("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

_, bam_rows = read_tsv("align_long_reads/bam_manifest.tsv")

if not bam_rows:
    raise SystemExit("BAM manifest contains no samples: align_long_reads/bam_manifest.tsv")

required_cols = {"sample", "bam"}
missing_cols = required_cols - set(bam_rows[0].keys())
if missing_cols:
    raise SystemExit("BAM manifest missing columns: " + ", ".join(sorted(missing_cols)))

qc_rows = []
stats_rows = []
idxstats_rows = []
issue_rows = []

for row in bam_rows:
    sample = row["sample"].strip()
    bam_path = Path(row["bam"].strip())

    if not sample:
        issue_rows.append({
            "severity": "ERROR",
            "sample": "",
            "issue": "BAM manifest contains a row without sample ID",
        })
        continue

    if not bam_path.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"BAM file does not exist: {bam_path}",
        })
        continue

    sample_slug = safe_name(sample)

    try:
        flagstat_log = LOGS_DIR / f"{sample_slug}.flagstat.log"
        stats_log = LOGS_DIR / f"{sample_slug}.stats.log"
        idxstats_log = LOGS_DIR / f"{sample_slug}.idxstats.log"

        flagstat_text = run_command(
            [samtools, "flagstat", str(bam_path)],
            flagstat_log,
        )

        stats_text = run_command(
            [samtools, "stats", str(bam_path)],
            stats_log,
        )

        idxstats_text = run_command(
            [samtools, "idxstats", str(bam_path)],
            idxstats_log,
        )

        flagstat_metrics = parse_flagstat(flagstat_text)
        stats_metrics = parse_samtools_stats(stats_text)
        sample_idxstats_rows = parse_idxstats(idxstats_text, sample)
        idxstats_rows.extend(sample_idxstats_rows)

        raw_total_sequences = parse_int(
            stats_metrics.get("raw_total_sequences", flagstat_metrics["total_reads"]),
            flagstat_metrics["total_reads"],
        )

        reads_mapped = parse_int(
            stats_metrics.get("reads_mapped", flagstat_metrics["mapped_reads"]),
            flagstat_metrics["mapped_reads"],
        )

        bases_mapped = parse_int(stats_metrics.get("bases_mapped", 0), 0)
        average_length = parse_float(stats_metrics.get("average_length", 0), 0.0)
        average_quality = parse_float(stats_metrics.get("average_quality", 0), 0.0)
        error_rate = parse_float(stats_metrics.get("error_rate", 0), 0.0)

        mapped_percent = flagstat_metrics["mapped_percent"]
        primary_mapped_percent = flagstat_metrics["primary_mapped_percent"]

        status = "PASS"

        if primary_mapped_percent < min_mapped_percent:
            status = "WARNING"
            issue_rows.append({
                "severity": "WARNING",
                "sample": sample,
                "issue": f"Primary mapped percentage below threshold: {primary_mapped_percent:.2f}",
            })

        if flagstat_metrics["primary_mapped_reads"] < min_primary_mapped_reads:
            status = "WARNING"
            issue_rows.append({
                "severity": "WARNING",
                "sample": sample,
                "issue": f"Primary mapped reads below threshold: {flagstat_metrics['primary_mapped_reads']}",
            })

        qc_rows.append({
            "sample": sample,
            "bam": str(bam_path),
            "status": status,
            "total_reads": flagstat_metrics["total_reads"],
            "mapped_reads": flagstat_metrics["mapped_reads"],
            "mapped_percent": f"{mapped_percent:.4f}",
            "primary_mapped_reads": flagstat_metrics["primary_mapped_reads"],
            "primary_mapped_percent": f"{primary_mapped_percent:.4f}",
            "secondary_reads": flagstat_metrics["secondary_reads"],
            "supplementary_reads": flagstat_metrics["supplementary_reads"],
            "duplicate_reads": flagstat_metrics["duplicate_reads"],
            "raw_total_sequences": raw_total_sequences,
            "reads_mapped_samtools_stats": reads_mapped,
            "bases_mapped": bases_mapped,
            "average_read_length": f"{average_length:.2f}",
            "average_quality": f"{average_quality:.2f}",
            "error_rate": f"{error_rate:.8f}",
            "flagstat_log": str(flagstat_log),
            "stats_log": str(stats_log),
            "idxstats_log": str(idxstats_log),
        })

        stats_rows.append({
            "sample": sample,
            "raw_total_sequences": raw_total_sequences,
            "reads_mapped": reads_mapped,
            "bases_mapped": bases_mapped,
            "average_length": f"{average_length:.2f}",
            "average_quality": f"{average_quality:.2f}",
            "error_rate": f"{error_rate:.8f}",
        })

    except Exception as exc:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": str(exc),
        })

        qc_rows.append({
            "sample": sample,
            "bam": str(bam_path),
            "status": "ERROR",
            "total_reads": "",
            "mapped_reads": "",
            "mapped_percent": "",
            "primary_mapped_reads": "",
            "primary_mapped_percent": "",
            "secondary_reads": "",
            "supplementary_reads": "",
            "duplicate_reads": "",
            "raw_total_sequences": "",
            "reads_mapped_samtools_stats": "",
            "bases_mapped": "",
            "average_read_length": "",
            "average_quality": "",
            "error_rate": "",
            "flagstat_log": "",
            "stats_log": "",
            "idxstats_log": "",
        })

qc_fields = [
    "sample",
    "bam",
    "status",
    "total_reads",
    "mapped_reads",
    "mapped_percent",
    "primary_mapped_reads",
    "primary_mapped_percent",
    "secondary_reads",
    "supplementary_reads",
    "duplicate_reads",
    "raw_total_sequences",
    "reads_mapped_samtools_stats",
    "bases_mapped",
    "average_read_length",
    "average_quality",
    "error_rate",
    "flagstat_log",
    "stats_log",
    "idxstats_log",
]

stats_fields = [
    "sample",
    "raw_total_sequences",
    "reads_mapped",
    "bases_mapped",
    "average_length",
    "average_quality",
    "error_rate",
]

idxstats_fields = [
    "sample",
    "contig",
    "contig_length",
    "mapped_reads",
    "unmapped_reads",
]

write_tsv(OUTDIR / "alignment_qc_summary.tsv", qc_rows, qc_fields)
write_tsv(OUTDIR / "samtools_stats_summary.tsv", stats_rows, stats_fields)
write_tsv(OUTDIR / "per_contig_alignment.tsv", idxstats_rows, idxstats_fields)
write_tsv(OUTDIR / "alignment_qc_issues.tsv", issue_rows, ["severity", "sample", "issue"])

write_tsv(
    OUTDIR / "alignment_qc_parameters.tsv",
    [
        {"setting": "samtools_path", "value": samtools},
        {"setting": "min_alignment_mapped_percent", "value": min_mapped_percent},
        {"setting": "min_primary_mapped_reads", "value": min_primary_mapped_reads},
    ],
    ["setting", "value"],
)

mapped_percent_plot = PLOTS_DIR / "primary_mapped_percent.svg"
mapped_reads_plot = PLOTS_DIR / "primary_mapped_reads.svg"
contig_plot = PLOTS_DIR / "mapped_reads_by_reference_sequence.svg"

svg_barplot(
    mapped_percent_plot,
    qc_rows,
    "sample",
    "primary_mapped_percent",
    "Primary mapped percentage",
    "Primary mapped reads (%)",
    "#4C78A8",
)

svg_barplot(
    mapped_reads_plot,
    qc_rows,
    "sample",
    "primary_mapped_reads",
    "Primary mapped read counts",
    "Primary mapped reads",
    "#54A24B",
)

svg_stacked_contig_plot(contig_plot, idxstats_rows)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")

status = "ERROR" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "sample_count": len(qc_rows),
    "error_count": error_count,
    "warning_count": warning_count,
    "min_alignment_mapped_percent": min_mapped_percent,
    "min_primary_mapped_reads": min_primary_mapped_reads,
    "outputs": {
        "alignment_qc_summary": str(OUTDIR / "alignment_qc_summary.tsv"),
        "samtools_stats_summary": str(OUTDIR / "samtools_stats_summary.tsv"),
        "per_contig_alignment": str(OUTDIR / "per_contig_alignment.tsv"),
        "alignment_qc_issues": str(OUTDIR / "alignment_qc_issues.tsv"),
        "alignment_qc_parameters": str(OUTDIR / "alignment_qc_parameters.tsv"),
        "primary_mapped_percent_plot": str(mapped_percent_plot),
        "primary_mapped_reads_plot": str(mapped_reads_plot),
        "mapped_reads_by_reference_sequence_plot": str(contig_plot),
    },
}

with (OUTDIR / "alignment_qc_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

rows_html = []
for row in qc_rows:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['status']))}</td>"
        f"<td>{html.escape(str(row['total_reads']))}</td>"
        f"<td>{html.escape(str(row['primary_mapped_reads']))}</td>"
        f"<td>{html.escape(str(row['primary_mapped_percent']))}</td>"
        f"<td>{html.escape(str(row['average_read_length']))}</td>"
        f"<td>{html.escape(str(row['average_quality']))}</td>"
        f"<td>{html.escape(str(row['error_rate']))}</td>"
        "</tr>"
    )

issue_html = []
for row in issue_rows:
    issue_html.append(
        "<tr>"
        f"<td>{html.escape(str(row['severity']))}</td>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['issue']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read alignment QC</title>
</head>
<body>
  <h1>Long-read alignment QC</h1>
  <ul>
    <li>Status: <code>{html.escape(status)}</code></li>
    <li>Samples: <code>{len(qc_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>Minimum primary mapped percentage threshold: <code>{min_mapped_percent}</code></li>
  </ul>

  <h2>Plots</h2>
  <ul>
    <li><a href="plots/primary_mapped_percent.svg">Primary mapped percentage</a></li>
    <li><a href="plots/primary_mapped_reads.svg">Primary mapped reads</a></li>
    <li><a href="plots/mapped_reads_by_reference_sequence.svg">Mapped reads by reference sequence</a></li>
  </ul>

  <h2>Per-sample QC</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Status</th>
        <th>Total reads</th>
        <th>Primary mapped reads</th>
        <th>Primary mapped percent</th>
        <th>Average read length</th>
        <th>Average quality</th>
        <th>Error rate</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Severity</th>
        <th>Sample</th>
        <th>Issue</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_html)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="alignment_qc_summary.tsv">alignment_qc_summary.tsv</a></li>
    <li><a href="samtools_stats_summary.tsv">samtools_stats_summary.tsv</a></li>
    <li><a href="per_contig_alignment.tsv">per_contig_alignment.tsv</a></li>
    <li><a href="alignment_qc_issues.tsv">alignment_qc_issues.tsv</a></li>
    <li><a href="alignment_qc_summary.json">alignment_qc_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html_report, encoding="utf-8")

print("Long-read alignment QC complete.")
print(f"Status: {status}")
print(f"Samples: {len(qc_rows)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"Alignment QC found {error_count} error(s). See {OUTDIR / 'alignment_qc_issues.tsv'}"
    )