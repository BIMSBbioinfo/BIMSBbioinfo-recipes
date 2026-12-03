#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path


OUTDIR = Path("filter_aligned_reads")
ALIGN_DIR = Path("align_riboseq_reads")

BAM_DIR = OUTDIR / "bam"
RIBO_BAM_DIR = BAM_DIR / "riboseq"
RNASEQ_BAM_DIR = BAM_DIR / "rnaseq"
IDXSTATS_DIR = OUTDIR / "idxstats"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, BAM_DIR, RIBO_BAM_DIR, RNASEQ_BAM_DIR, IDXSTATS_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_BAM_MANIFEST = ALIGN_DIR / "riboseq_bam_manifest.tsv"
RNASEQ_BAM_MANIFEST = ALIGN_DIR / "rnaseq_bam_manifest.tsv"

RIBO_FILTERED_MANIFEST = OUTDIR / "riboseq_filtered_bam_manifest.tsv"
RNASEQ_FILTERED_MANIFEST = OUTDIR / "rnaseq_filtered_bam_manifest.tsv"
FILTER_SUMMARY_TSV = OUTDIR / "filter_summary.tsv"
READ_LENGTH_DISTRIBUTION = OUTDIR / "aligned_read_length_distribution.tsv"
STRAND_SUMMARY = OUTDIR / "strand_summary.tsv"
SUMMARY_JSON = OUTDIR / "filter_aligned_reads_summary.json"
REPORT_HTML = OUTDIR / "filter_aligned_reads_report.html"

DEFAULT_MIN_MAPQ = 0
DEFAULT_EXCLUDE_FLAGS = 2308
DEFAULT_MAX_QC_RECORDS = 2000000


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


def find_executable(name):
    found = shutil.which(name)
    if found:
        return found

    executable_dir = Path(sys.executable).parent
    candidate = executable_dir / name
    if candidate.exists() and candidate.is_file():
        return str(candidate)

    return None


def safe_name(value):
    safe = []
    for char in str(value):
        if char.isalnum() or char in ("_", "-", "."):
            safe.append(char)
        else:
            safe.append("_")
    return "".join(safe)


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required manifest not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"Manifest has no header: {path}")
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


def run_command(cmd, log_path, append=False):
    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    mode = "a" if append else "w"
    with log_path.open(mode, encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(str(part) for part in cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)
        log.write("\n\nRETURN_CODE:\n")
        log.write(str(result.returncode))
        log.write("\n\n")

    if result.returncode != 0:
        raise SystemExit(f"Command failed. See {log_path}")

    return result


def parse_flagstat(text):
    total = ""
    mapped = ""
    mapped_percent = ""

    for line in text.splitlines():
        total_match = re.match(r"^(\d+)\s+\+\s+\d+\s+in total", line)
        if total_match:
            total = int(total_match.group(1))

        mapped_match = re.match(r"^(\d+)\s+\+\s+\d+\s+mapped\s+\(([^%]+)%", line)
        if mapped_match:
            mapped = int(mapped_match.group(1))
            mapped_percent = float(mapped_match.group(2))

    return total, mapped, mapped_percent


def run_flagstat(samtools, bam_path, log_path, label):
    result = run_command(
        [samtools, "flagstat", str(bam_path)],
        log_path,
        append=True
    )

    flagstat_path = LOGS_DIR / f"{safe_name(label)}.flagstat.txt"
    flagstat_path.write_text(result.stdout, encoding="utf-8")

    return parse_flagstat(result.stdout), flagstat_path


def write_idxstats(samtools, bam_path, sample, assay, log_path):
    result = run_command(
        [samtools, "idxstats", str(bam_path)],
        log_path,
        append=True
    )

    idxstats_path = IDXSTATS_DIR / f"{safe_name(sample)}.{assay}.idxstats.tsv"
    idxstats_path.write_text(result.stdout, encoding="utf-8")

    return idxstats_path


def collect_bam_qc(samtools, bam_path, sample, assay, max_records):
    length_counts = Counter()
    strand_counts = Counter()
    inspected_records = 0

    cmd = [samtools, "view", str(bam_path)]

    proc = subprocess.Popen(
        cmd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )

    assert proc.stdout is not None

    for line in proc.stdout:
        if inspected_records >= max_records:
            break

        parts = line.rstrip("\n\r").split("\t")
        if len(parts) < 11:
            continue

        try:
            flag = int(parts[1])
        except ValueError:
            continue

        sequence = parts[9]
        if sequence == "*":
            continue

        inspected_records += 1
        length_counts[len(sequence)] += 1

        if flag & 16:
            strand_counts["reverse"] += 1
        else:
            strand_counts["forward"] += 1

    if proc.stdout:
        proc.stdout.close()

    stderr = proc.stderr.read() if proc.stderr else ""
    return_code = proc.wait()

    if return_code != 0:
        raise SystemExit(f"samtools view failed while collecting QC for {sample}: {stderr}")

    length_rows = []
    for read_length, count in sorted(length_counts.items()):
        length_rows.append({
            "assay": assay,
            "sample": sample,
            "read_length": read_length,
            "count": count
        })

    total_strand = sum(strand_counts.values())
    strand_rows = []
    for strand in ("forward", "reverse"):
        count = strand_counts.get(strand, 0)
        strand_rows.append({
            "assay": assay,
            "sample": sample,
            "strand": strand,
            "count": count,
            "fraction": round(count / total_strand, 6) if total_strand else 0
        })

    return length_rows, strand_rows, inspected_records


def filter_one_bam(entry, assay, samtools, min_mapq, exclude_flags, threads, max_qc_records):
    sample = entry["sample"]
    input_bam = Path(entry["bam"])

    if not input_bam.exists():
        raise SystemExit(f"Input BAM for sample {sample} does not exist: {input_bam}")

    assay_bam_dir = RIBO_BAM_DIR if assay == "riboseq" else RNASEQ_BAM_DIR
    sample_safe = safe_name(sample)

    temporary_bam = assay_bam_dir / f"{sample_safe}.filtered.unsorted.bam"
    filtered_bam = assay_bam_dir / f"{sample_safe}.filtered.sorted.bam"
    filtered_bai = Path(str(filtered_bam) + ".bai")
    log_path = LOGS_DIR / f"{sample_safe}.{assay}.filter.log"

    input_flagstat, input_flagstat_path = run_flagstat(
        samtools,
        input_bam,
        log_path,
        f"{sample_safe}.{assay}.input"
    )

    view_cmd = [
        samtools,
        "view",
        "-b",
        "-F",
        str(exclude_flags),
        "-q",
        str(min_mapq),
        "-o",
        str(temporary_bam),
        str(input_bam)
    ]

    run_command(view_cmd, log_path, append=True)

    sort_cmd = [
        samtools,
        "sort",
        "-@",
        str(threads),
        "-o",
        str(filtered_bam),
        str(temporary_bam)
    ]

    run_command(sort_cmd, log_path, append=True)

    index_cmd = [
        samtools,
        "index",
        str(filtered_bam)
    ]

    run_command(index_cmd, log_path, append=True)

    if temporary_bam.exists():
        temporary_bam.unlink()

    if not filtered_bam.exists():
        raise SystemExit(f"Filtered BAM was not created for sample {sample}: {filtered_bam}")

    if not filtered_bai.exists():
        raise SystemExit(f"Filtered BAM index was not created for sample {sample}: {filtered_bai}")

    filtered_flagstat, filtered_flagstat_path = run_flagstat(
        samtools,
        filtered_bam,
        log_path,
        f"{sample_safe}.{assay}.filtered"
    )

    idxstats_path = write_idxstats(
        samtools,
        filtered_bam,
        sample,
        assay,
        log_path
    )

    length_rows, strand_rows, inspected_records = collect_bam_qc(
        samtools,
        filtered_bam,
        sample,
        assay,
        max_qc_records
    )

    input_total, input_mapped, input_mapped_percent = input_flagstat
    filtered_total, filtered_mapped, filtered_mapped_percent = filtered_flagstat

    retained_fraction = ""
    if input_mapped not in ("", 0) and filtered_mapped != "":
        retained_fraction = round(filtered_mapped / input_mapped, 6)

    summary_row = {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "input_bam": str(input_bam),
        "filtered_bam": str(filtered_bam),
        "filtered_bai": str(filtered_bai),
        "aligner": entry.get("aligner", ""),
        "min_mapq": min_mapq,
        "exclude_flags": exclude_flags,
        "input_total_records": input_total,
        "input_mapped_records": input_mapped,
        "input_mapped_percent": input_mapped_percent,
        "filtered_total_records": filtered_total,
        "filtered_mapped_records": filtered_mapped,
        "filtered_mapped_percent": filtered_mapped_percent,
        "retained_mapped_fraction": retained_fraction,
        "qc_records_inspected": inspected_records,
        "idxstats": str(idxstats_path),
        "input_flagstat": str(input_flagstat_path),
        "filtered_flagstat": str(filtered_flagstat_path),
        "log": str(log_path)
    }

    manifest_row = {
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "bam": str(filtered_bam),
        "bai": str(filtered_bai),
        "aligner": entry.get("aligner", "")
    }

    return summary_row, manifest_row, length_rows, strand_rows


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


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

threads = as_int(get_input_value(inputs, "THREADS", 2), 2)
min_mapq = as_int(get_input_value(inputs, "MIN_MAPQ", DEFAULT_MIN_MAPQ), DEFAULT_MIN_MAPQ)
exclude_flags = as_int(get_input_value(inputs, "SAMTOOLS_EXCLUDE_FLAGS", DEFAULT_EXCLUDE_FLAGS), DEFAULT_EXCLUDE_FLAGS)
max_qc_records = as_int(get_input_value(inputs, "MAX_BAM_QC_RECORDS", DEFAULT_MAX_QC_RECORDS), DEFAULT_MAX_QC_RECORDS)

if threads < 1:
    threads = 1

if min_mapq < 0:
    min_mapq = 0

if exclude_flags < 0:
    exclude_flags = DEFAULT_EXCLUDE_FLAGS

if max_qc_records < 1:
    max_qc_records = DEFAULT_MAX_QC_RECORDS

samtools = find_executable("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

ribo_entries = read_tsv(RIBO_BAM_MANIFEST, required=True)
rnaseq_entries = read_tsv(RNASEQ_BAM_MANIFEST, required=False)

if not ribo_entries:
    raise SystemExit("No Ribo-seq BAM entries found for filtering.")

summary_rows = []
ribo_manifest_rows = []
rnaseq_manifest_rows = []
length_rows = []
strand_rows = []

for entry in ribo_entries:
    summary_row, manifest_row, sample_length_rows, sample_strand_rows = filter_one_bam(
        entry=entry,
        assay="riboseq",
        samtools=samtools,
        min_mapq=min_mapq,
        exclude_flags=exclude_flags,
        threads=threads,
        max_qc_records=max_qc_records
    )
    summary_rows.append(summary_row)
    ribo_manifest_rows.append(manifest_row)
    length_rows.extend(sample_length_rows)
    strand_rows.extend(sample_strand_rows)

for entry in rnaseq_entries:
    summary_row, manifest_row, sample_length_rows, sample_strand_rows = filter_one_bam(
        entry=entry,
        assay="rnaseq",
        samtools=samtools,
        min_mapq=min_mapq,
        exclude_flags=exclude_flags,
        threads=threads,
        max_qc_records=max_qc_records
    )
    summary_rows.append(summary_row)
    rnaseq_manifest_rows.append(manifest_row)
    length_rows.extend(sample_length_rows)
    strand_rows.extend(sample_strand_rows)

manifest_fields = [
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "bam",
    "bai",
    "aligner"
]

summary_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "input_bam",
    "filtered_bam",
    "filtered_bai",
    "aligner",
    "min_mapq",
    "exclude_flags",
    "input_total_records",
    "input_mapped_records",
    "input_mapped_percent",
    "filtered_total_records",
    "filtered_mapped_records",
    "filtered_mapped_percent",
    "retained_mapped_fraction",
    "qc_records_inspected",
    "idxstats",
    "input_flagstat",
    "filtered_flagstat",
    "log"
]

write_tsv(RIBO_FILTERED_MANIFEST, ribo_manifest_rows, manifest_fields)
write_tsv(RNASEQ_FILTERED_MANIFEST, rnaseq_manifest_rows, manifest_fields)
write_tsv(FILTER_SUMMARY_TSV, summary_rows, summary_fields)
write_tsv(
    READ_LENGTH_DISTRIBUTION,
    length_rows,
    ["assay", "sample", "read_length", "count"]
)
write_tsv(
    STRAND_SUMMARY,
    strand_rows,
    ["assay", "sample", "strand", "count", "fraction"]
)

total_input_mapped = sum(
    int(row["input_mapped_records"])
    for row in summary_rows
    if row["input_mapped_records"] != ""
)

total_filtered_mapped = sum(
    int(row["filtered_mapped_records"])
    for row in summary_rows
    if row["filtered_mapped_records"] != ""
)

ribo_input_mapped = sum(
    int(row["input_mapped_records"])
    for row in summary_rows
    if row["assay"] == "riboseq" and row["input_mapped_records"] != ""
)

ribo_filtered_mapped = sum(
    int(row["filtered_mapped_records"])
    for row in summary_rows
    if row["assay"] == "riboseq" and row["filtered_mapped_records"] != ""
)

rnaseq_input_mapped = sum(
    int(row["input_mapped_records"])
    for row in summary_rows
    if row["assay"] == "rnaseq" and row["input_mapped_records"] != ""
)

rnaseq_filtered_mapped = sum(
    int(row["filtered_mapped_records"])
    for row in summary_rows
    if row["assay"] == "rnaseq" and row["filtered_mapped_records"] != ""
)

summary_json = {
    "status": "PASS",
    "samtools": samtools,
    "threads": threads,
    "min_mapq": min_mapq,
    "exclude_flags": exclude_flags,
    "exclude_flags_description": "unmapped + secondary + supplementary alignments",
    "riboseq_sample_count": len(ribo_manifest_rows),
    "rnaseq_sample_count": len(rnaseq_manifest_rows),
    "rnaseq_branch_available": len(rnaseq_manifest_rows) > 0,
    "total_input_mapped_records": total_input_mapped,
    "total_filtered_mapped_records": total_filtered_mapped,
    "total_retained_mapped_fraction": round(total_filtered_mapped / total_input_mapped, 6) if total_input_mapped else None,
    "riboseq_input_mapped_records": ribo_input_mapped,
    "riboseq_filtered_mapped_records": ribo_filtered_mapped,
    "riboseq_retained_mapped_fraction": round(ribo_filtered_mapped / ribo_input_mapped, 6) if ribo_input_mapped else None,
    "rnaseq_input_mapped_records": rnaseq_input_mapped,
    "rnaseq_filtered_mapped_records": rnaseq_filtered_mapped,
    "rnaseq_retained_mapped_fraction": round(rnaseq_filtered_mapped / rnaseq_input_mapped, 6) if rnaseq_input_mapped else None,
    "outputs": {
        "riboseq_filtered_bam_manifest": str(RIBO_FILTERED_MANIFEST),
        "rnaseq_filtered_bam_manifest": str(RNASEQ_FILTERED_MANIFEST),
        "filter_summary": str(FILTER_SUMMARY_TSV),
        "read_length_distribution": str(READ_LENGTH_DISTRIBUTION),
        "strand_summary": str(STRAND_SUMMARY),
        "bam_dir": str(BAM_DIR),
        "idxstats_dir": str(IDXSTATS_DIR),
        "logs_dir": str(LOGS_DIR)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

report_fields = [
    "assay",
    "sample",
    "input_mapped_records",
    "filtered_mapped_records",
    "retained_mapped_fraction",
    "min_mapq",
    "exclude_flags"
]

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Filtered alignment report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Filtered alignment report</h1>
  <p>BAM files were filtered to primary mapped alignments for Ribo-seq downstream analysis.</p>
  <ul>
    <li>Minimum MAPQ: <code>{min_mapq}</code></li>
    <li>Excluded SAM flags: <code>{exclude_flags}</code></li>
    <li>Ribo-seq samples: <code>{len(ribo_manifest_rows)}</code></li>
    <li>RNA-seq samples: <code>{len(rnaseq_manifest_rows)}</code></li>
    <li>Ribo-seq retained mapped fraction: <code>{summary_json["riboseq_retained_mapped_fraction"]}</code></li>
  </ul>
  <h2>Per-sample Filtering Summary</h2>
  {html_table(summary_rows, report_fields)}
</body>
</html>
"""

REPORT_HTML.write_text(report_html, encoding="utf-8")

print("Aligned-read filtering complete.")
print(f"Ribo-seq samples: {len(ribo_manifest_rows)}")
print(f"RNA-seq samples: {len(rnaseq_manifest_rows)}")
print(f"Ribo-seq retained mapped fraction: {summary_json['riboseq_retained_mapped_fraction']}")
print(f"Outputs written to: {OUTDIR}")