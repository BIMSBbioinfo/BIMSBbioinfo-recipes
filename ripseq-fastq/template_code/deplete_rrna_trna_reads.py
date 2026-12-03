#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("deplete_rrna_trna_reads")
DEPLETED_DIR = OUTDIR / "depleted_reads"
ALIGNMENT_DIR = OUTDIR / "contaminant_alignments"
LOG_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
DEPLETED_DIR.mkdir(parents=True, exist_ok=True)
ALIGNMENT_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)

TRIMMED_MANIFEST = Path("trim_and_qc_reads/trimmed_reads_manifest.tsv")
CONTAMINANT_INDEX_JSON = Path("build_contaminant_index/contaminant_index_manifest.json")
DEFAULT_INDEX_PREFIX = Path("build_contaminant_index/contaminant_index/contaminants")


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


def open_fastq_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def canonical_read_name(header):
    name = header.strip()
    if name.startswith("@"):
        name = name[1:]
    name = name.split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def iter_fastq_records(path):
    with open_fastq_text(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break

            sequence = fh.readline()
            plus = fh.readline()
            quality = fh.readline()

            if not sequence or not plus or not quality:
                raise RuntimeError(f"Malformed FASTQ record in {path}")

            yield header, sequence, plus, quality


def parse_mapped_read_names_from_sam(path):
    mapped = set()

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            if not raw or raw.startswith("@"):
                continue

            parts = raw.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue

            read_name = parts[0]

            try:
                flag = int(parts[1])
            except ValueError:
                flag = 0

            is_unmapped = bool(flag & 4)

            if not is_unmapped:
                mapped.add(canonical_read_name(read_name))

    return mapped


def run_bowtie_contaminant_scan(bowtie, index_prefix, fastq_path, sam_path, log_path, threads):
    cmd = [
        bowtie,
        "-q",
        "-S",
        "-v", "1",
        "-k", "1",
        "--best",
        "-p", str(threads),
        str(index_prefix),
        str(fastq_path),
        str(sam_path),
    ]

    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as fh:
        fh.write("COMMAND:\n")
        fh.write(" ".join(cmd))
        fh.write("\n\nSTDOUT:\n")
        fh.write(result.stdout)
        fh.write("\n\nSTDERR:\n")
        fh.write(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(f"Bowtie contaminant scan failed for {fastq_path}. See {log_path}")

    return parse_mapped_read_names_from_sam(sam_path)


def filter_single_fastq(input_path, output_path, remove_names):
    total = 0
    kept = 0
    removed = 0

    with output_path.open("w", encoding="utf-8", newline="") as out:
        for header, sequence, plus, quality in iter_fastq_records(input_path):
            total += 1
            read_name = canonical_read_name(header)

            if read_name in remove_names:
                removed += 1
                continue

            kept += 1
            out.write(header)
            out.write(sequence)
            out.write(plus)
            out.write(quality)

    return total, kept, removed


def filter_paired_fastq(input_r1, input_r2, output_r1, output_r2, remove_names):
    total_pairs = 0
    kept_pairs = 0
    removed_pairs = 0
    name_mismatches = 0

    with output_r1.open("w", encoding="utf-8", newline="") as out1, \
            output_r2.open("w", encoding="utf-8", newline="") as out2:

        r1_iter = iter_fastq_records(input_r1)
        r2_iter = iter_fastq_records(input_r2)

        while True:
            try:
                r1 = next(r1_iter)
            except StopIteration:
                try:
                    next(r2_iter)
                    raise RuntimeError(f"R2 has more records than R1: {input_r2}")
                except StopIteration:
                    break

            try:
                r2 = next(r2_iter)
            except StopIteration:
                raise RuntimeError(f"R1 has more records than R2: {input_r1}")

            total_pairs += 1

            name1 = canonical_read_name(r1[0])
            name2 = canonical_read_name(r2[0])

            if name1 != name2:
                name_mismatches += 1

            if name1 in remove_names or name2 in remove_names:
                removed_pairs += 1
                continue

            kept_pairs += 1

            for value in r1:
                out1.write(value)
            for value in r2:
                out2.write(value)

    return total_pairs, kept_pairs, removed_pairs, name_mismatches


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


def fraction(numerator, denominator):
    if denominator == 0:
        return 0.0
    return numerator / denominator


inputs = read_input_json()
threads = int(get_input_value(inputs, "THREADS", 2) or 2)

bowtie = shutil.which("bowtie")
if bowtie is None:
    raise SystemExit("Required executable not found: bowtie")

if not TRIMMED_MANIFEST.exists():
    raise SystemExit(f"Trimmed read manifest does not exist: {TRIMMED_MANIFEST}")

if CONTAMINANT_INDEX_JSON.exists():
    with CONTAMINANT_INDEX_JSON.open("r", encoding="utf-8") as fh:
        index_manifest = json.load(fh)
    index_prefix = Path(index_manifest.get("index_prefix", str(DEFAULT_INDEX_PREFIX)))
else:
    index_prefix = DEFAULT_INDEX_PREFIX

index_files = sorted(index_prefix.parent.glob(index_prefix.name + "*.ebwt"))

if not index_files:
    raise SystemExit(
        "No Bowtie contaminant index files found for prefix: "
        + str(index_prefix)
    )

with TRIMMED_MANIFEST.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    if reader.fieldnames is None:
        raise SystemExit(f"Trimmed read manifest has no header: {TRIMMED_MANIFEST}")

    fieldnames = list(reader.fieldnames)
    rows = [
        {key: (value or "").strip() for key, value in row.items()}
        for row in reader
        if any((value or "").strip() for value in row.values())
    ]

if not rows:
    raise SystemExit("Trimmed read manifest contains no samples.")

sample_col = find_col(fieldnames, ["sample", "sample_id", "name"])
layout_col = find_col(fieldnames, ["read_layout", "layout", "library_layout"])

r1_col = find_col(
    fieldnames,
    [
        "trimmed_fastq_1",
        "trimmed_read1",
        "trimmed_r1",
        "trimmed_fastq_r1",
        "fastq_1",
        "read1",
        "r1",
        "read1_fastq",
        "r1_fastq",
        "fastq",
        "trimmed_fastq",
    ],
)

r2_col = find_col(
    fieldnames,
    [
        "trimmed_fastq_2",
        "trimmed_read2",
        "trimmed_r2",
        "trimmed_fastq_r2",
        "fastq_2",
        "read2",
        "r2",
        "read2_fastq",
        "r2_fastq",
    ],
)

if sample_col is None:
    raise SystemExit("Trimmed read manifest must contain a sample column.")

if r1_col is None:
    raise SystemExit("Trimmed read manifest must contain a trimmed FASTQ R1/single-end column.")

manifest_rows = []
summary_rows = []
issues = []
failed_samples = []

manifest_base = TRIMMED_MANIFEST.parent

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
    source_r1 = resolve_path(row.get(r1_col), manifest_base)
    source_r2 = resolve_path(row.get(r2_col), manifest_base) if r2_col else None

    paired = False
    if source_r2 is not None and str(source_r2).strip():
        paired = True
    if layout in {"paired", "paired_end", "paired-end", "pe"}:
        paired = True
    if layout in {"single", "single_end", "single-end", "se"}:
        paired = False

    if source_r1 is None or not source_r1.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Trimmed R1/single FASTQ does not exist: {source_r1}",
        })
        failed_samples.append(sample)
        continue

    if paired and (source_r2 is None or not source_r2.exists()):
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Trimmed R2 FASTQ does not exist for paired-end sample: {source_r2}",
        })
        failed_samples.append(sample)
        continue

    try:
        safe_sample = "".join(c if c.isalnum() or c in "._-" else "_" for c in sample)

        sam_1 = ALIGNMENT_DIR / f"{safe_sample}.R1.contaminants.sam"
        log_1 = LOG_DIR / f"{safe_sample}.R1.bowtie.log"

        mapped_1 = run_bowtie_contaminant_scan(
            bowtie=bowtie,
            index_prefix=index_prefix,
            fastq_path=source_r1,
            sam_path=sam_1,
            log_path=log_1,
            threads=threads,
        )

        sam_2 = ""
        log_2 = ""
        mapped_2 = set()

        if paired:
            sam_2_path = ALIGNMENT_DIR / f"{safe_sample}.R2.contaminants.sam"
            log_2_path = LOG_DIR / f"{safe_sample}.R2.bowtie.log"

            mapped_2 = run_bowtie_contaminant_scan(
                bowtie=bowtie,
                index_prefix=index_prefix,
                fastq_path=source_r2,
                sam_path=sam_2_path,
                log_path=log_2_path,
                threads=threads,
            )

            sam_2 = str(sam_2_path)
            log_2 = str(log_2_path)

        remove_names = mapped_1 | mapped_2

        if paired:
            out_r1 = DEPLETED_DIR / f"{safe_sample}_R1.depleted.fastq"
            out_r2 = DEPLETED_DIR / f"{safe_sample}_R2.depleted.fastq"

            total, kept, removed, mismatches = filter_paired_fastq(
                source_r1,
                source_r2,
                out_r1,
                out_r2,
                remove_names,
            )

            if mismatches > 0:
                issues.append({
                    "severity": "WARNING",
                    "sample": sample,
                    "issue": f"{mismatches} paired FASTQ records had non-matching read names",
                })

            read_layout = "paired_end"
            depleted_r1 = str(out_r1)
            depleted_r2 = str(out_r2)

        else:
            out_r1 = DEPLETED_DIR / f"{safe_sample}.depleted.fastq"

            total, kept, removed = filter_single_fastq(
                source_r1,
                out_r1,
                remove_names,
            )

            read_layout = "single_end"
            depleted_r1 = str(out_r1)
            depleted_r2 = ""

        contaminant_fraction = fraction(removed, total)

        if contaminant_fraction > 0.5:
            issues.append({
                "severity": "WARNING",
                "sample": sample,
                "issue": "More than 50% of reads/pairs were removed as contaminant",
            })

        manifest_rows.append({
            "sample": sample,
            "read_layout": read_layout,
            "source_fastq_1": str(source_r1),
            "source_fastq_2": str(source_r2) if paired else "",
            "depleted_fastq_1": depleted_r1,
            "depleted_fastq_2": depleted_r2,
            "fastq_1": depleted_r1,
            "fastq_2": depleted_r2,
            "input_reads_or_pairs": total,
            "kept_reads_or_pairs": kept,
            "removed_reads_or_pairs": removed,
            "contaminant_mapped_mates": len(mapped_1) + len(mapped_2),
            "contaminant_fraction": f"{contaminant_fraction:.6f}",
            "sam_1": str(sam_1),
            "sam_2": sam_2,
            "log_1": str(log_1),
            "log_2": log_2,
        })

        summary_rows.append({
            "sample": sample,
            "read_layout": read_layout,
            "input_reads_or_pairs": total,
            "kept_reads_or_pairs": kept,
            "removed_reads_or_pairs": removed,
            "contaminant_fraction": f"{contaminant_fraction:.6f}",
            "contaminant_mapped_mates": len(mapped_1) + len(mapped_2),
        })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": str(exc),
        })
        failed_samples.append(sample)

if not manifest_rows:
    write_csv(
        OUTDIR / "depletion_issues.csv",
        issues,
        ["severity", "sample", "issue"],
    )
    raise SystemExit("No samples were successfully depleted. See deplete_rrna_trna_reads/depletion_issues.csv")

manifest_path = OUTDIR / "depleted_reads_manifest.tsv"
write_tsv(
    manifest_path,
    manifest_rows,
    [
        "sample",
        "read_layout",
        "source_fastq_1",
        "source_fastq_2",
        "depleted_fastq_1",
        "depleted_fastq_2",
        "fastq_1",
        "fastq_2",
        "input_reads_or_pairs",
        "kept_reads_or_pairs",
        "removed_reads_or_pairs",
        "contaminant_mapped_mates",
        "contaminant_fraction",
        "sam_1",
        "sam_2",
        "log_1",
        "log_2",
    ],
)

summary_path = OUTDIR / "depletion_summary.tsv"
write_tsv(
    summary_path,
    summary_rows,
    [
        "sample",
        "read_layout",
        "input_reads_or_pairs",
        "kept_reads_or_pairs",
        "removed_reads_or_pairs",
        "contaminant_fraction",
        "contaminant_mapped_mates",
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

issues_path = OUTDIR / "depletion_issues.csv"
write_csv(
    issues_path,
    issues_to_write,
    ["severity", "sample", "issue"],
)

total_input = sum(int(row["input_reads_or_pairs"]) for row in summary_rows)
total_kept = sum(int(row["kept_reads_or_pairs"]) for row in summary_rows)
total_removed = sum(int(row["removed_reads_or_pairs"]) for row in summary_rows)

summary_json = {
    "status": "PASS" if not failed_samples else "FAIL",
    "sample_count": len(manifest_rows),
    "failed_samples": failed_samples,
    "bowtie": bowtie,
    "contaminant_index_prefix": str(index_prefix),
    "threads": threads,
    "total_input_reads_or_pairs": total_input,
    "total_kept_reads_or_pairs": total_kept,
    "total_removed_reads_or_pairs": total_removed,
    "overall_contaminant_fraction": fraction(total_removed, total_input),
    "outputs": {
        "depleted_reads_manifest": str(manifest_path),
        "depletion_summary": str(summary_path),
        "issues": str(issues_path),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "depletion_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

rows_html = []
for row in summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{html.escape(row['read_layout'])}</td>"
        f"<td>{row['input_reads_or_pairs']}</td>"
        f"<td>{row['kept_reads_or_pairs']}</td>"
        f"<td>{row['removed_reads_or_pairs']}</td>"
        f"<td>{row['contaminant_fraction']}</td>"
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
  <title>RIP-seq contaminant depletion</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>RIP-seq rRNA/tRNA contaminant depletion</h1>
  <p>Status: <strong>{html.escape(summary_json["status"])}</strong></p>
  <p>Bowtie index prefix: <code>{html.escape(str(index_prefix))}</code></p>

  <h2>Overall Summary</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Samples processed</td><td>{len(manifest_rows)}</td></tr>
    <tr><td>Total input reads/pairs</td><td>{total_input}</td></tr>
    <tr><td>Total kept reads/pairs</td><td>{total_kept}</td></tr>
    <tr><td>Total removed reads/pairs</td><td>{total_removed}</td></tr>
    <tr><td>Overall contaminant fraction</td><td>{summary_json["overall_contaminant_fraction"]:.6f}</td></tr>
  </table>

  <h2>Per-sample Summary</h2>
  <table>
    <tr>
      <th>Sample</th>
      <th>Layout</th>
      <th>Input</th>
      <th>Kept</th>
      <th>Removed</th>
      <th>Contaminant fraction</th>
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
    <li><a href="depleted_reads_manifest.tsv">depleted_reads_manifest.tsv</a></li>
    <li><a href="depletion_summary.tsv">depletion_summary.tsv</a></li>
    <li><a href="depletion_issues.csv">depletion_issues.csv</a></li>
    <li><a href="depletion_summary.json">depletion_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("rRNA/tRNA contaminant depletion complete.")
print(f"Status: {summary_json['status']}")
print(f"Samples processed: {len(manifest_rows)}")
print(f"Total input reads/pairs: {total_input}")
print(f"Total kept reads/pairs: {total_kept}")
print(f"Total removed reads/pairs: {total_removed}")
print(f"Outputs written to: {OUTDIR}")

if failed_samples:
    raise SystemExit(
        "Contaminant depletion failed for samples: "
        + ", ".join(failed_samples)
        + ". See deplete_rrna_trna_reads/depletion_issues.csv"
    )