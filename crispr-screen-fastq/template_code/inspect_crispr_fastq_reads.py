#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("inspect_crispr_fastq_reads")
OUTDIR.mkdir(parents=True, exist_ok=True)

MAX_READS_PER_SAMPLE = 50000
VALID_DNA = set("ACGTN")


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def parse_int(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return int(value)


def parse_list(value):
    value = clean_text(value)
    if not value:
        return []
    parts = []
    for chunk in value.replace(";", ",").split(","):
        chunk = chunk.strip()
        if chunk:
            parts.append(chunk)
    return parts


def open_fastq(path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def phred33_scores(quality):
    return [max(0, ord(ch) - 33) for ch in quality.rstrip("\n\r")]


def read_fastq_records(path, max_records):
    with open_fastq(path) as fh:
        record_index = 0

        while record_index < max_records:
            header = fh.readline()
            if header == "":
                break

            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()

            if not seq or not plus or not qual:
                raise ValueError(f"Incomplete FASTQ record in {path} at inspected record {record_index + 1}")

            header = header.rstrip("\n\r")
            seq = seq.rstrip("\n\r").upper()
            plus = plus.rstrip("\n\r")
            qual = qual.rstrip("\n\r")

            if not header.startswith("@"):
                raise ValueError(f"FASTQ header does not start with @ in {path} at record {record_index + 1}")

            if not plus.startswith("+"):
                raise ValueError(f"FASTQ separator does not start with + in {path} at record {record_index + 1}")

            if len(seq) != len(qual):
                raise ValueError(f"Sequence and quality lengths differ in {path} at record {record_index + 1}")

            record_index += 1
            yield header, seq, qual


def safe_percent(numerator, denominator):
    if denominator == 0:
        return 0.0
    return round(numerator / denominator * 100.0, 4)


def mean(values):
    if not values:
        return None
    return sum(values) / len(values)


def median(values):
    if not values:
        return None
    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2
    if n % 2 == 1:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2


def fmt(value, digits=3):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if not Path("input.json").exists():
    raise SystemExit("input.json was not found. Connect Data Input to the upstream validation node.")

with Path("input.json").open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

sgrna_length = parse_int(get_input_value(inputs, "SGRNA_LENGTH", 20), 20)
trim_5 = parse_int(get_input_value(inputs, "TRIM_5", 0), 0)

if sgrna_length <= 0:
    raise SystemExit("SGRNA_LENGTH must be positive")

if trim_5 < 0:
    raise SystemExit("TRIM_5 must be non-negative")

validated_fastq_manifest = Path("validate_crispr_fastq_inputs/fastq_manifest.tsv")
validated_library_manifest = Path("validate_crispr_fastq_inputs/guide_library_manifest.tsv")

if not validated_fastq_manifest.exists():
    raise SystemExit(f"Validated FASTQ manifest not found: {validated_fastq_manifest}")

if not validated_library_manifest.exists():
    raise SystemExit(f"Validated guide library manifest not found: {validated_library_manifest}")

library_sequences = {}
library_by_sequence = {}

with validated_library_manifest.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    required = {"sgRNA", "Gene", "sequence"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(
            "guide_library_manifest.tsv missing columns: " + ", ".join(sorted(missing))
        )

    for row in reader:
        guide = clean_text(row.get("sgRNA"))
        gene = clean_text(row.get("Gene"))
        sequence = clean_text(row.get("sequence")).upper()

        if not guide or not sequence:
            continue

        library_sequences[guide] = sequence
        library_by_sequence[sequence] = {
            "sgRNA": guide,
            "Gene": gene,
            "category": clean_text(row.get("category"))
        }

if not library_by_sequence:
    raise SystemExit("No guide sequences found in validated guide library manifest.")

fastq_rows = []
with validated_fastq_manifest.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    required = {"sample", "fastq"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(
            "fastq_manifest.tsv missing columns: " + ", ".join(sorted(missing))
        )

    for row in reader:
        sample = clean_text(row.get("sample"))
        fastqs = parse_list(row.get("fastq"))
        if sample and fastqs:
            fastq_rows.append({
                "sample": sample,
                "fastqs": fastqs
            })

if not fastq_rows:
    raise SystemExit("Validated FASTQ manifest contains no samples.")

sample_qc_rows = []
position_base_rows = []
guide_match_rows = []
top_unmatched_rows = []
errors = []

for sample_entry in fastq_rows:
    sample = sample_entry["sample"]
    fastq_paths = [Path(path) for path in sample_entry["fastqs"]]

    total_reads = 0
    inspected_reads = 0
    matched_guides = 0
    exact_library_guides = Counter()
    unmatched_guides = Counter()
    read_lengths = []
    mean_qualities = []
    guide_gc_values = []
    low_quality_reads = 0
    n_in_guide_reads = 0
    invalid_guide_reads = 0
    short_for_guide_reads = 0
    base_by_position = defaultdict(Counter)

    for fastq_path in fastq_paths:
        if not fastq_path.exists():
            errors.append({
                "sample": sample,
                "fastq": str(fastq_path),
                "error": "FASTQ file does not exist"
            })
            continue

        try:
            for header, seq, qual in read_fastq_records(
                fastq_path,
                max(0, MAX_READS_PER_SAMPLE - inspected_reads)
            ):
                inspected_reads += 1
                total_reads += 1
                read_lengths.append(len(seq))

                scores = phred33_scores(qual)
                q_mean = mean(scores)
                if q_mean is not None:
                    mean_qualities.append(q_mean)
                    if q_mean < 20:
                        low_quality_reads += 1

                guide_start = trim_5
                guide_end = trim_5 + sgrna_length

                if len(seq) < guide_end:
                    short_for_guide_reads += 1
                    continue

                guide_sequence = seq[guide_start:guide_end]

                for position, base in enumerate(guide_sequence, start=1):
                    base_by_position[position][base] += 1

                if "N" in guide_sequence:
                    n_in_guide_reads += 1

                if any(base not in VALID_DNA for base in guide_sequence):
                    invalid_guide_reads += 1

                gc_count = guide_sequence.count("G") + guide_sequence.count("C")
                guide_gc_values.append(gc_count / len(guide_sequence) * 100.0)

                if guide_sequence in library_by_sequence:
                    matched_guides += 1
                    guide_name = library_by_sequence[guide_sequence]["sgRNA"]
                    exact_library_guides[guide_name] += 1
                else:
                    unmatched_guides[guide_sequence] += 1

                if inspected_reads >= MAX_READS_PER_SAMPLE:
                    break

        except Exception as exc:
            errors.append({
                "sample": sample,
                "fastq": str(fastq_path),
                "error": str(exc)
            })

        if inspected_reads >= MAX_READS_PER_SAMPLE:
            break

    detected_guides = len(exact_library_guides)
    library_size = len(library_by_sequence)

    sample_qc_rows.append({
        "sample": sample,
        "fastq_files": ",".join(str(path) for path in fastq_paths),
        "inspected_reads": inspected_reads,
        "max_reads_per_sample": MAX_READS_PER_SAMPLE,
        "mean_read_length": fmt(mean(read_lengths), 3),
        "median_read_length": fmt(median(read_lengths), 3),
        "min_read_length": min(read_lengths) if read_lengths else "",
        "max_read_length": max(read_lengths) if read_lengths else "",
        "mean_phred33_quality": fmt(mean(mean_qualities), 3),
        "low_mean_quality_reads": low_quality_reads,
        "low_mean_quality_percent": fmt(safe_percent(low_quality_reads, inspected_reads), 3),
        "short_for_guide_reads": short_for_guide_reads,
        "n_in_guide_reads": n_in_guide_reads,
        "invalid_guide_reads": invalid_guide_reads,
        "mean_extracted_guide_gc_percent": fmt(mean(guide_gc_values), 3),
        "library_matched_reads": matched_guides,
        "library_matched_percent": fmt(safe_percent(matched_guides, inspected_reads), 3),
        "detected_guides": detected_guides,
        "library_guides": library_size,
        "detected_library_guides_percent": fmt(safe_percent(detected_guides, library_size), 3),
        "unique_unmatched_guide_sequences": len(unmatched_guides)
    })

    for guide, count in exact_library_guides.most_common():
        guide_info = {
            "sample": sample,
            "sgRNA": guide,
            "Gene": "",
            "category": "",
            "matched_reads": count
        }

        seq = library_sequences.get(guide)
        if seq in library_by_sequence:
            guide_info["Gene"] = library_by_sequence[seq]["Gene"]
            guide_info["category"] = library_by_sequence[seq]["category"]

        guide_match_rows.append(guide_info)

    for guide_sequence, count in unmatched_guides.most_common(25):
        top_unmatched_rows.append({
            "sample": sample,
            "guide_sequence": guide_sequence,
            "read_count": count
        })

    for position in range(1, sgrna_length + 1):
        counts = base_by_position[position]
        total_at_position = sum(counts.values())
        for base in ["A", "C", "G", "T", "N"]:
            position_base_rows.append({
                "sample": sample,
                "guide_position": position,
                "base": base,
                "count": counts.get(base, 0),
                "percent": fmt(safe_percent(counts.get(base, 0), total_at_position), 3)
            })

write_tsv(
    OUTDIR / "sample_fastq_qc.tsv",
    sample_qc_rows,
    [
        "sample",
        "fastq_files",
        "inspected_reads",
        "max_reads_per_sample",
        "mean_read_length",
        "median_read_length",
        "min_read_length",
        "max_read_length",
        "mean_phred33_quality",
        "low_mean_quality_reads",
        "low_mean_quality_percent",
        "short_for_guide_reads",
        "n_in_guide_reads",
        "invalid_guide_reads",
        "mean_extracted_guide_gc_percent",
        "library_matched_reads",
        "library_matched_percent",
        "detected_guides",
        "library_guides",
        "detected_library_guides_percent",
        "unique_unmatched_guide_sequences"
    ]
)

write_tsv(
    OUTDIR / "guide_match_preview.tsv",
    guide_match_rows,
    ["sample", "sgRNA", "Gene", "category", "matched_reads"]
)

write_tsv(
    OUTDIR / "top_unmatched_guide_sequences.tsv",
    top_unmatched_rows,
    ["sample", "guide_sequence", "read_count"]
)

write_tsv(
    OUTDIR / "guide_position_base_composition.tsv",
    position_base_rows,
    ["sample", "guide_position", "base", "count", "percent"]
)

write_tsv(
    OUTDIR / "inspection_errors.tsv",
    errors,
    ["sample", "fastq", "error"]
)

overall = {
    "sample_count": len(sample_qc_rows),
    "library_guides": len(library_by_sequence),
    "max_reads_per_sample": MAX_READS_PER_SAMPLE,
    "sgrna_length": sgrna_length,
    "trim_5": trim_5,
    "total_inspected_reads": sum(int(row["inspected_reads"]) for row in sample_qc_rows),
    "total_library_matched_reads": sum(int(row["library_matched_reads"]) for row in sample_qc_rows),
    "error_count": len(errors),
    "outputs": {
        "sample_fastq_qc": str(OUTDIR / "sample_fastq_qc.tsv"),
        "guide_match_preview": str(OUTDIR / "guide_match_preview.tsv"),
        "top_unmatched_guide_sequences": str(OUTDIR / "top_unmatched_guide_sequences.tsv"),
        "guide_position_base_composition": str(OUTDIR / "guide_position_base_composition.tsv"),
        "inspection_errors": str(OUTDIR / "inspection_errors.tsv"),
        "html_report": str(OUTDIR / "fastq_qc_report.html")
    }
}

overall["overall_library_matched_percent"] = safe_percent(
    overall["total_library_matched_reads"],
    overall["total_inspected_reads"]
)

with (OUTDIR / "fastq_qc_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(overall, fh, indent=2)

rows_html = []
for row in sample_qc_rows:
    rows_html.append(
        "<tr>"
        f"<td>{html.escape(row['sample'])}</td>"
        f"<td>{row['inspected_reads']}</td>"
        f"<td>{row['mean_read_length']}</td>"
        f"<td>{row['mean_phred33_quality']}</td>"
        f"<td>{row['library_matched_percent']}</td>"
        f"<td>{row['detected_guides']}</td>"
        f"<td>{row['detected_library_guides_percent']}</td>"
        f"<td>{row['unique_unmatched_guide_sequences']}</td>"
        "</tr>"
    )

error_html = ""
if errors:
    lis = []
    for error in errors[:50]:
        lis.append(
            "<li>"
            f"{html.escape(error['sample'])}: "
            f"{html.escape(error['fastq'])}: "
            f"{html.escape(error['error'])}"
            "</li>"
        )
    error_html = "<h2>Inspection Errors</h2><ul>" + "\n".join(lis) + "</ul>"

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>CRISPR FASTQ inspection report</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.35;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin-top: 1rem;
    }}
    th, td {{
      border: 1px solid #ddd;
      padding: 0.45rem;
      text-align: right;
      font-size: 0.92rem;
    }}
    th:first-child, td:first-child {{
      text-align: left;
    }}
    th {{
      background: #f3f3f3;
    }}
    code {{
      background: #f6f6f6;
      padding: 0.1rem 0.25rem;
    }}
  </style>
</head>
<body>
  <h1>CRISPR FASTQ inspection report</h1>
  <p>
    Inspected up to <code>{MAX_READS_PER_SAMPLE}</code> reads per sample.
    Guide extraction used <code>TRIM_5={trim_5}</code> and
    <code>SGRNA_LENGTH={sgrna_length}</code>.
  </p>
  <p>
    Total inspected reads: <strong>{overall["total_inspected_reads"]}</strong><br>
    Overall library-matched reads: <strong>{overall["overall_library_matched_percent"]}%</strong><br>
    Errors: <strong>{overall["error_count"]}</strong>
  </p>

  <h2>Per-sample summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Inspected reads</th>
        <th>Mean read length</th>
        <th>Mean Q</th>
        <th>Library matched %</th>
        <th>Detected guides</th>
        <th>Detected library %</th>
        <th>Unique unmatched guides</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="sample_fastq_qc.tsv">sample_fastq_qc.tsv</a></li>
    <li><a href="guide_match_preview.tsv">guide_match_preview.tsv</a></li>
    <li><a href="top_unmatched_guide_sequences.tsv">top_unmatched_guide_sequences.tsv</a></li>
    <li><a href="guide_position_base_composition.tsv">guide_position_base_composition.tsv</a></li>
    <li><a href="fastq_qc_summary.json">fastq_qc_summary.json</a></li>
  </ul>

  {error_html}
</body>
</html>
"""

(OUTDIR / "fastq_qc_report.html").write_text(report, encoding="utf-8")

print(f"Inspected CRISPR FASTQ reads for {len(sample_qc_rows)} sample(s).")
print(f"Total inspected reads: {overall['total_inspected_reads']}")
print(f"Overall library matched reads: {overall['overall_library_matched_percent']}%")
print(f"Errors: {overall['error_count']}")
print(f"Outputs written to: {OUTDIR}")

if errors:
    raise SystemExit(
        f"FASTQ inspection found {len(errors)} error(s). See {OUTDIR / 'inspection_errors.tsv'}"
    )