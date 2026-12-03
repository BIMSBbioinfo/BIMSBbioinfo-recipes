#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("align_ripseq_reads")
SAM_DIR = OUTDIR / "sam"
BAM_DIR = OUTDIR / "bam"
LOG_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
SAM_DIR.mkdir(parents=True, exist_ok=True)
BAM_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)

DEPLETED_MANIFEST = Path("deplete_rrna_trna_reads/depleted_reads_manifest.tsv")
GENOME_INDEX_MANIFEST = Path("build_genome_index/genome_index_manifest.json")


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
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def find_col(fieldnames, candidates):
    lower = {field.lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate.lower() in lower:
            return lower[candidate.lower()]
    return None


def resolve_path(value, base_dir):
    if value is None:
        return None

    value = str(value).strip()
    if not value:
        return None

    path = Path(value)
    if path.exists():
        return path

    alt = base_dir / path
    if alt.exists():
        return alt

    return path


def safe_name(value):
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in value)


def read_manifest(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"Manifest has no header: {path}")

        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return list(reader.fieldnames), rows


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as fh:
        fh.write("COMMAND:\n")
        fh.write(" ".join(cmd))
        fh.write("\n\nSTDOUT:\n")
        fh.write(result.stdout)
        fh.write("\n\nSTDERR:\n")
        fh.write(result.stderr)

    return result


def parse_hisat2_summary(stderr_text):
    summary = {
        "total_reads_or_pairs": "",
        "overall_alignment_rate": "",
        "concordantly_0_times": "",
        "concordantly_exactly_1_time": "",
        "concordantly_gt_1_times": "",
        "aligned_0_times": "",
        "aligned_exactly_1_time": "",
        "aligned_gt_1_times": "",
    }

    for line in stderr_text.splitlines():
        stripped = line.strip()

        if re.match(r"^\d+ reads;", stripped) or re.match(r"^\d+ pairs;", stripped):
            summary["total_reads_or_pairs"] = stripped.split()[0]

        match = re.search(r"([0-9.]+)% overall alignment rate", stripped)
        if match:
            summary["overall_alignment_rate"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned concordantly 0 times", stripped)
        if match:
            summary["concordantly_0_times"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned concordantly exactly 1 time", stripped)
        if match:
            summary["concordantly_exactly_1_time"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned concordantly >1 times", stripped)
        if match:
            summary["concordantly_gt_1_times"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned 0 times", stripped)
        if match:
            summary["aligned_0_times"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned exactly 1 time", stripped)
        if match:
            summary["aligned_exactly_1_time"] = match.group(1)

        match = re.search(r"\(([^)]+)%\) aligned >1 times", stripped)
        if match:
            summary["aligned_gt_1_times"] = match.group(1)

    return summary


def run_samtools_flagstat(samtools, bam_path, output_path, log_path):
    cmd = [samtools, "flagstat", str(bam_path)]
    result = run_command(cmd, log_path)

    output_path.write_text(result.stdout, encoding="utf-8")

    if result.returncode != 0:
        raise RuntimeError(f"samtools flagstat failed for {bam_path}. See {log_path}")

    return result.stdout


def parse_flagstat(text):
    metrics = {
        "total": "",
        "primary": "",
        "mapped": "",
        "mapped_percent": "",
        "properly_paired": "",
        "properly_paired_percent": "",
    }

    for line in text.splitlines():
        stripped = line.strip()

        if " in total " in stripped:
            metrics["total"] = stripped.split()[0]

        if " primary" in stripped and "primary duplicates" not in stripped and "primary mapped" not in stripped:
            metrics["primary"] = stripped.split()[0]

        if " mapped (" in stripped and "primary mapped" not in stripped:
            metrics["mapped"] = stripped.split()[0]
            match = re.search(r"\(([^%]+)%", stripped)
            if match:
                metrics["mapped_percent"] = match.group(1)

        if " properly paired (" in stripped:
            metrics["properly_paired"] = stripped.split()[0]
            match = re.search(r"\(([^%]+)%", stripped)
            if match:
                metrics["properly_paired_percent"] = match.group(1)

    return metrics


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


inputs = read_input_json()

mapper = str(get_input_value(inputs, "MAPPER", "hisat2")).strip().lower()
threads = int(get_input_value(inputs, "THREADS", 2) or 2)

if mapper != "hisat2":
    raise SystemExit("This node currently supports only MAPPER=hisat2.")

hisat2 = shutil.which("hisat2")
samtools = shutil.which("samtools")

if hisat2 is None:
    raise SystemExit("Required executable not found: hisat2")

if samtools is None:
    raise SystemExit("Required executable not found: samtools")

if not DEPLETED_MANIFEST.exists():
    raise SystemExit(f"Depleted read manifest does not exist: {DEPLETED_MANIFEST}")

if not GENOME_INDEX_MANIFEST.exists():
    raise SystemExit(f"Genome index manifest does not exist: {GENOME_INDEX_MANIFEST}")

with GENOME_INDEX_MANIFEST.open("r", encoding="utf-8") as fh:
    index_manifest = json.load(fh)

index_prefix = Path(index_manifest.get("index_prefix", "build_genome_index/hisat2_index/genome"))
index_files = sorted(index_prefix.parent.glob(index_prefix.name + "*.ht2")) + sorted(index_prefix.parent.glob(index_prefix.name + "*.ht2l"))

if not index_files:
    raise SystemExit(f"No HISAT2 index files found for prefix: {index_prefix}")

fieldnames, rows = read_manifest(DEPLETED_MANIFEST)
if not rows:
    raise SystemExit("Depleted read manifest contains no samples.")

sample_col = find_col(fieldnames, ["sample", "sample_id", "name"])
layout_col = find_col(fieldnames, ["read_layout", "layout", "library_layout"])

r1_col = find_col(
    fieldnames,
    [
        "depleted_fastq_1",
        "fastq_1",
        "read1",
        "r1",
        "read1_fastq",
        "r1_fastq",
        "fastq",
        "depleted_fastq",
    ],
)

r2_col = find_col(
    fieldnames,
    [
        "depleted_fastq_2",
        "fastq_2",
        "read2",
        "r2",
        "read2_fastq",
        "r2_fastq",
    ],
)

if sample_col is None:
    raise SystemExit("Depleted read manifest must contain a sample column.")

if r1_col is None:
    raise SystemExit("Depleted read manifest must contain a depleted FASTQ R1/single-end column.")

manifest_base = DEPLETED_MANIFEST.parent

bam_manifest_rows = []
summary_rows = []
issues = []
failed_samples = []

for row in rows:
    sample = row.get(sample_col, "").strip()
    if not sample:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": "Manifest row has empty sample name",
        })
        failed_samples.append("unknown_sample")
        continue

    layout = row.get(layout_col, "").strip().lower() if layout_col else ""
    fastq_1 = resolve_path(row.get(r1_col), manifest_base)
    fastq_2 = resolve_path(row.get(r2_col), manifest_base) if r2_col else None

    paired = False
    if fastq_2 is not None and str(fastq_2).strip():
        paired = True
    if layout in {"paired", "paired_end", "paired-end", "pe"}:
        paired = True
    if layout in {"single", "single_end", "single-end", "se"}:
        paired = False

    if fastq_1 is None or not fastq_1.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Depleted R1/single FASTQ does not exist: {fastq_1}",
        })
        failed_samples.append(sample)
        continue

    if paired and (fastq_2 is None or not fastq_2.exists()):
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Depleted R2 FASTQ does not exist for paired-end sample: {fastq_2}",
        })
        failed_samples.append(sample)
        continue

    safe_sample = safe_name(sample)

    sam_path = SAM_DIR / f"{safe_sample}.sam"
    unsorted_bam_path = BAM_DIR / f"{safe_sample}.unsorted.bam"
    sorted_bam_path = BAM_DIR / f"{safe_sample}.sorted.bam"
    flagstat_path = BAM_DIR / f"{safe_sample}.flagstat.txt"

    hisat2_log = LOG_DIR / f"{safe_sample}.hisat2.log"
    view_log = LOG_DIR / f"{safe_sample}.samtools_view.log"
    sort_log = LOG_DIR / f"{safe_sample}.samtools_sort.log"
    index_log = LOG_DIR / f"{safe_sample}.samtools_index.log"
    flagstat_log = LOG_DIR / f"{safe_sample}.samtools_flagstat.log"

    try:
        if paired:
            hisat2_cmd = [
                hisat2,
                "-p", str(threads),
                "-x", str(index_prefix),
                "-1", str(fastq_1),
                "-2", str(fastq_2),
                "-S", str(sam_path),
            ]
            read_layout = "paired_end"
        else:
            hisat2_cmd = [
                hisat2,
                "-p", str(threads),
                "-x", str(index_prefix),
                "-U", str(fastq_1),
                "-S", str(sam_path),
            ]
            read_layout = "single_end"

        hisat2_result = run_command(hisat2_cmd, hisat2_log)

        if hisat2_result.returncode != 0:
            raise RuntimeError(f"HISAT2 alignment failed for {sample}. See {hisat2_log}")

        hisat2_metrics = parse_hisat2_summary(hisat2_result.stderr)

        view_cmd = [
            samtools,
            "view",
            "-@", str(threads),
            "-bS",
            str(sam_path),
            "-o", str(unsorted_bam_path),
        ]

        view_result = run_command(view_cmd, view_log)

        if view_result.returncode != 0:
            raise RuntimeError(f"samtools view failed for {sample}. See {view_log}")

        sort_cmd = [
            samtools,
            "sort",
            "-@", str(threads),
            "-o", str(sorted_bam_path),
            str(unsorted_bam_path),
        ]

        sort_result = run_command(sort_cmd, sort_log)

        if sort_result.returncode != 0:
            raise RuntimeError(f"samtools sort failed for {sample}. See {sort_log}")

        index_cmd = [
            samtools,
            "index",
            str(sorted_bam_path),
        ]

        index_result = run_command(index_cmd, index_log)

        if index_result.returncode != 0:
            raise RuntimeError(f"samtools index failed for {sample}. See {index_log}")

        flagstat_text = run_samtools_flagstat(
            samtools,
            sorted_bam_path,
            flagstat_path,
            flagstat_log,
        )
        flagstat_metrics = parse_flagstat(flagstat_text)

        if not sorted_bam_path.exists():
            raise RuntimeError(f"Sorted BAM was not created for sample {sample}")

        if not Path(str(sorted_bam_path) + ".bai").exists():
            raise RuntimeError(f"BAM index was not created for sample {sample}")

        try:
            sam_path.unlink()
        except OSError:
            pass

        try:
            unsorted_bam_path.unlink()
        except OSError:
            pass

        bam_manifest_rows.append({
            "sample": sample,
            "read_layout": read_layout,
            "paired_end": "yes" if paired else "no",
            "fastq_1": str(fastq_1),
            "fastq_2": str(fastq_2) if paired else "",
            "bam": str(sorted_bam_path),
            "bai": str(sorted_bam_path) + ".bai",
            "flagstat": str(flagstat_path),
            "hisat2_log": str(hisat2_log),
        })

        summary_row = {
            "sample": sample,
            "read_layout": read_layout,
            "paired_end": "yes" if paired else "no",
            "total_reads_or_pairs": hisat2_metrics.get("total_reads_or_pairs", ""),
            "overall_alignment_rate": hisat2_metrics.get("overall_alignment_rate", ""),
            "samtools_total": flagstat_metrics.get("total", ""),
            "samtools_mapped": flagstat_metrics.get("mapped", ""),
            "samtools_mapped_percent": flagstat_metrics.get("mapped_percent", ""),
            "properly_paired": flagstat_metrics.get("properly_paired", ""),
            "properly_paired_percent": flagstat_metrics.get("properly_paired_percent", ""),
            "bam": str(sorted_bam_path),
        }

        summary_rows.append(summary_row)

    except Exception as exc:
        failed_samples.append(sample)
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": str(exc),
        })

if not bam_manifest_rows:
    write_csv(
        OUTDIR / "alignment_issues.csv",
        issues,
        ["severity", "sample", "issue"],
    )
    raise SystemExit("No samples were successfully aligned. See align_ripseq_reads/alignment_issues.csv")

bam_manifest_path = OUTDIR / "bam_manifest.tsv"
write_tsv(
    bam_manifest_path,
    bam_manifest_rows,
    [
        "sample",
        "read_layout",
        "paired_end",
        "fastq_1",
        "fastq_2",
        "bam",
        "bai",
        "flagstat",
        "hisat2_log",
    ],
)

alignment_summary_path = OUTDIR / "alignment_summary.tsv"
write_tsv(
    alignment_summary_path,
    summary_rows,
    [
        "sample",
        "read_layout",
        "paired_end",
        "total_reads_or_pairs",
        "overall_alignment_rate",
        "samtools_total",
        "samtools_mapped",
        "samtools_mapped_percent",
        "properly_paired",
        "properly_paired_percent",
        "bam",
    ],
)

if not issues:
    issues_to_write = [{
        "severity": "INFO",
        "sample": "",
        "issue": "No issues found",
    }]
else:
    issues_to_write = issues

issues_path = OUTDIR / "alignment_issues.csv"
write_csv(
    issues_path,
    issues_to_write,
    ["severity", "sample", "issue"],
)

alignment_rates = []
for row in summary_rows:
    try:
        alignment_rates.append(float(row["overall_alignment_rate"]))
    except (ValueError, TypeError):
        pass

mean_alignment_rate = sum(alignment_rates) / len(alignment_rates) if alignment_rates else None

summary_json = {
    "status": "PASS" if not failed_samples else "FAIL",
    "sample_count": len(bam_manifest_rows),
    "failed_samples": failed_samples,
    "mapper": mapper,
    "hisat2": hisat2,
    "samtools": samtools,
    "threads": threads,
    "index_prefix": str(index_prefix),
    "mean_alignment_rate": mean_alignment_rate,
    "outputs": {
        "bam_manifest": str(bam_manifest_path),
        "alignment_summary": str(alignment_summary_path),
        "issues": str(issues_path),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "alignment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

rows_html = []
for row in summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['read_layout'])}</td>"
        f"<td>{html.escape(row['overall_alignment_rate'])}</td>"
        f"<td>{html.escape(row['samtools_mapped_percent'])}</td>"
        f"<td>{html.escape(row['properly_paired_percent'])}</td>"
        f"<td><code>{html.escape(row['bam'])}</code></td>"
        "</tr>"
    )

issue_rows_html = []
for issue in issues_to_write:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['sample'])}</td>"
        f"<td>{html.escape(issue['issue'])}</td>"
        "</tr>"
    )

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq read alignment</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>RIP-seq read alignment</h1>
  <p>Status: <strong>{html.escape(summary_json["status"])}</strong></p>
  <p>HISAT2 index prefix: <code>{html.escape(str(index_prefix))}</code></p>

  <h2>Summary</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Samples aligned</td><td>{len(bam_manifest_rows)}</td></tr>
    <tr><td>Mean HISAT2 alignment rate</td><td>{"" if mean_alignment_rate is None else f"{mean_alignment_rate:.2f}%"}</td></tr>
    <tr><td>Failed samples</td><td>{len(failed_samples)}</td></tr>
  </table>

  <h2>Per-sample alignment</h2>
  <table>
    <tr>
      <th>Sample</th>
      <th>Layout</th>
      <th>HISAT2 overall alignment rate</th>
      <th>samtools mapped %</th>
      <th>Properly paired %</th>
      <th>BAM</th>
    </tr>
    {''.join(rows_html)}
  </table>

  <h2>Issues</h2>
  <table>
    <tr><th>Severity</th><th>Sample</th><th>Issue</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="bam_manifest.tsv">bam_manifest.tsv</a></li>
    <li><a href="alignment_summary.tsv">alignment_summary.tsv</a></li>
    <li><a href="alignment_issues.csv">alignment_issues.csv</a></li>
    <li><a href="alignment_summary.json">alignment_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("RIP-seq read alignment complete.")
print(f"Status: {summary_json['status']}")
print(f"Samples aligned: {len(bam_manifest_rows)}")
print(f"Failed samples: {len(failed_samples)}")
print(f"Outputs written to: {OUTDIR}")

if failed_samples:
    raise SystemExit(
        "Alignment failed for samples: "
        + ", ".join(failed_samples)
        + ". See align_ripseq_reads/alignment_issues.csv"
    )