#!/usr/bin/env python3

import csv
import gzip
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("qc_trimmed_reads")
OUTDIR.mkdir(parents=True, exist_ok=True)

SUMMARY_PATH = OUTDIR / "trimmed_fastq_qc_summary.tsv"
ISSUES_PATH = OUTDIR / "trimmed_fastq_qc_issues.csv"
LENGTH_PATH = OUTDIR / "trimmed_read_length_distribution.tsv"
QUALITY_PATH = OUTDIR / "trimmed_quality_by_position.tsv"
BASE_PATH = OUTDIR / "trimmed_base_composition_by_position.tsv"
REPORT_PATH = OUTDIR / "report.html"
MANIFEST_JSON = OUTDIR / "qc_trimmed_reads_manifest.json"

MANIFEST_CANDIDATES = [
    Path("trim_smallrna_reads/trimmed_fastq_manifest.tsv"),
    Path("trim_smallrna_reads/trimmed_reads_manifest.tsv"),
    Path("trim_smallrna_reads/trimming_summary.tsv"),
]

TRIMMED_DIR_CANDIDATES = [
    Path("trim_smallrna_reads/trimmed_reads"),
    Path("trim_smallrna_reads"),
]


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def load_inputs():
    path = Path("input.json")
    if not path.exists():
        return {}

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def find_column(fieldnames, candidates):
    if not fieldnames:
        return None

    lookup = {name.lower(): name for name in fieldnames}

    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]

    return None


def read_manifest():
    manifest_path = None

    for candidate in MANIFEST_CANDIDATES:
        if candidate.exists():
            manifest_path = candidate
            break

    if manifest_path is None:
        return scan_trimmed_directory()

    rows = []

    with manifest_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        sample_col = find_column(
            reader.fieldnames,
            ["sample", "name", "sample_id"]
        )

        fastq_col = find_column(
            reader.fieldnames,
            [
                "trimmed_fastq",
                "trimmed_fastq_1",
                "trimmed_read",
                "trimmed_reads",
                "fastq",
                "fastq_1",
                "path",
            ]
        )

        if sample_col is None or fastq_col is None:
            return scan_trimmed_directory()

        for row in reader:
            sample = (row.get(sample_col) or "").strip()
            fastq = (row.get(fastq_col) or "").strip()

            if sample and fastq:
                rows.append({
                    "sample": sample,
                    "fastq": Path(fastq),
                    "source": str(manifest_path),
                })

    if rows:
        return rows

    return scan_trimmed_directory()


def clean_sample_name(path):
    name = path.name

    for suffix in [
        ".fastq.gz",
        ".fq.gz",
        ".fastq",
        ".fq",
    ]:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break

    for suffix in [
        ".trimmed",
        "_trimmed",
        ".smallrna_trimmed",
        "_smallrna_trimmed",
    ]:
        if name.endswith(suffix):
            name = name[: -len(suffix)]

    return name


def scan_trimmed_directory():
    rows = []

    for directory in TRIMMED_DIR_CANDIDATES:
        if not directory.exists():
            continue

        files = []
        files.extend(directory.glob("*.fastq"))
        files.extend(directory.glob("*.fq"))
        files.extend(directory.glob("*.fastq.gz"))
        files.extend(directory.glob("*.fq.gz"))

        for path in sorted(files):
            rows.append({
                "sample": clean_sample_name(path),
                "fastq": path,
                "source": "directory_scan",
            })

    return rows


def inspect_fastq(sample, fastq_path, adapter, min_len, max_len):
    issues = []
    length_counts = Counter()
    base_counts = defaultdict(Counter)
    quality_sums = defaultdict(int)
    quality_counts = defaultdict(int)

    read_count = 0
    malformed = 0
    adapter_reads = 0
    n_reads = 0
    in_range = 0
    quality_total = 0
    quality_bases = 0
    min_observed = None
    max_observed = None

    adapter_seed = adapter[:8] if adapter else ""

    try:
        fh = open_text(fastq_path)
    except Exception as exc:
        issues.append({
            "sample": sample,
            "severity": "ERROR",
            "issue": f"Could not open FASTQ: {exc}",
        })
        return None, [], [], [], issues

    with fh:
        while True:
            header = fh.readline()

            if not header:
                break

            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()

            if not seq or not plus or not qual:
                malformed += 1
                break

            header = header.rstrip("\n\r")
            seq = seq.rstrip("\n\r").upper()
            plus = plus.rstrip("\n\r")
            qual = qual.rstrip("\n\r")

            if not header.startswith("@"):
                malformed += 1
                continue

            if not plus.startswith("+"):
                malformed += 1
                continue

            if len(seq) != len(qual):
                malformed += 1
                continue

            read_count += 1
            length = len(seq)
            length_counts[length] += 1

            if min_observed is None or length < min_observed:
                min_observed = length

            if max_observed is None or length > max_observed:
                max_observed = length

            if min_len <= length <= max_len:
                in_range += 1

            if adapter_seed and adapter_seed in seq:
                adapter_reads += 1

            if "N" in seq:
                n_reads += 1

            for pos, base in enumerate(seq, start=1):
                base_counts[pos][base] += 1

            for pos, char in enumerate(qual, start=1):
                score = ord(char) - 33
                quality_sums[pos] += score
                quality_counts[pos] += 1
                quality_total += score
                quality_bases += 1

    if malformed > 0:
        issues.append({
            "sample": sample,
            "severity": "ERROR",
            "issue": f"Malformed FASTQ records: {malformed}",
        })

    if read_count == 0:
        issues.append({
            "sample": sample,
            "severity": "ERROR",
            "issue": "No reads found after trimming",
        })

    mean_quality = ""
    if quality_bases > 0:
        mean_quality = quality_total / quality_bases

    pct_in_range = 0.0
    pct_adapter = 0.0
    pct_n = 0.0

    if read_count > 0:
        pct_in_range = 100.0 * in_range / read_count
        pct_adapter = 100.0 * adapter_reads / read_count
        pct_n = 100.0 * n_reads / read_count

    if read_count > 0 and pct_in_range < 70.0:
        issues.append({
            "sample": sample,
            "severity": "WARNING",
            "issue": "Less than 70 percent of trimmed reads are in range",
        })

    if read_count > 0 and pct_adapter > 5.0:
        issues.append({
            "sample": sample,
            "severity": "WARNING",
            "issue": "Residual adapter seed detected in more than 5 percent of reads",
        })

    if mean_quality != "" and mean_quality < 20.0:
        issues.append({
            "sample": sample,
            "severity": "WARNING",
            "issue": "Mean Phred quality is below 20",
        })

    summary = {
        "sample": sample,
        "fastq": str(fastq_path),
        "read_count": read_count,
        "min_length": min_observed if min_observed is not None else "",
        "max_length": max_observed if max_observed is not None else "",
        "mean_quality": f"{mean_quality:.3f}" if mean_quality != "" else "",
        "reads_in_length_range": in_range,
        "pct_reads_in_length_range": f"{pct_in_range:.3f}",
        "reads_with_residual_adapter_seed": adapter_reads,
        "pct_reads_with_residual_adapter_seed": f"{pct_adapter:.3f}",
        "reads_with_n": n_reads,
        "pct_reads_with_n": f"{pct_n:.3f}",
        "malformed_records": malformed,
    }

    length_rows = []
    for length, count in sorted(length_counts.items()):
        length_rows.append({
            "sample": sample,
            "length": length,
            "read_count": count,
        })

    quality_rows = []
    for pos in sorted(quality_counts):
        mean_q = quality_sums[pos] / quality_counts[pos]
        quality_rows.append({
            "sample": sample,
            "position": pos,
            "mean_quality": f"{mean_q:.3f}",
            "base_count": quality_counts[pos],
        })

    base_rows = []
    for pos in sorted(base_counts):
        total = sum(base_counts[pos].values())

        for base in ["A", "C", "G", "T", "N"]:
            count = base_counts[pos].get(base, 0)
            percent = 0.0
            if total > 0:
                percent = 100.0 * count / total

            base_rows.append({
                "sample": sample,
                "position": pos,
                "base": base,
                "count": count,
                "percent": f"{percent:.3f}",
            })

    return summary, length_rows, quality_rows, base_rows, issues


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


def build_report(summary_rows, issue_rows, min_len, max_len):
    table_rows = []

    for row in summary_rows:
        table_rows.append(
            "<tr>"
            f"<td>{html.escape(str(row['sample']))}</td>"
            f"<td>{html.escape(str(row['read_count']))}</td>"
            f"<td>{html.escape(str(row['min_length']))}</td>"
            f"<td>{html.escape(str(row['max_length']))}</td>"
            f"<td>{html.escape(str(row['pct_reads_in_length_range']))}</td>"
            f"<td>{html.escape(str(row['pct_reads_with_residual_adapter_seed']))}</td>"
            f"<td>{html.escape(str(row['mean_quality']))}</td>"
            f"<td>{html.escape(str(row['malformed_records']))}</td>"
            "</tr>"
        )

    issue_items = []

    for issue in issue_rows:
        issue_items.append(
            "<li>"
            f"{html.escape(issue['severity'])}: "
            f"{html.escape(issue['sample'])} - "
            f"{html.escape(issue['issue'])}"
            "</li>"
        )

    if not issue_items:
        issue_items.append("<li>No QC issues detected.</li>")

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Trimmed small RNA FASTQ QC</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.4;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      margin-top: 1rem;
    }}
    th, td {{
      border: 1px solid #cccccc;
      padding: 0.4rem;
      text-align: left;
    }}
    th {{
      background: #f2f2f2;
    }}
    code {{
      background: #f6f6f6;
      padding: 0.1rem 0.25rem;
    }}
  </style>
</head>
<body>
  <h1>Trimmed small RNA FASTQ QC</h1>
  <p>Expected retained read length range:
  <code>{min_len}</code> to <code>{max_len}</code> nt.</p>

  <h2>Summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Reads</th>
        <th>Min length</th>
        <th>Max length</th>
        <th>% in range</th>
        <th>% residual adapter seed</th>
        <th>Mean quality</th>
        <th>Malformed records</th>
      </tr>
    </thead>
    <tbody>
      {''.join(table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <ul>
    {''.join(issue_items)}
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="trimmed_fastq_qc_summary.tsv">QC summary</a></li>
    <li><a href="trimmed_read_length_distribution.tsv">Length distribution</a></li>
    <li><a href="trimmed_quality_by_position.tsv">Quality by position</a></li>
    <li><a href="trimmed_base_composition_by_position.tsv">Base composition</a></li>
    <li><a href="trimmed_fastq_qc_issues.csv">QC issues</a></li>
  </ul>
</body>
</html>
"""

    REPORT_PATH.write_text(html_text, encoding="utf-8")


def main():
    inputs = load_inputs()

    adapter = str(
        get_input_value(
            inputs,
            "ADAPTER_SEQUENCE",
            "TGGAATTCTCGGGTGCCAAGG"
        )
    ).strip().upper()

    min_len = int(get_input_value(inputs, "MIN_LENGTH", 15))
    max_len = int(get_input_value(inputs, "MAX_LENGTH", 30))

    manifest_rows = read_manifest()

    if not manifest_rows:
        raise SystemExit(
            "No trimmed FASTQ files found. Expected "
            "trim_smallrna_reads/trimmed_fastq_manifest.tsv "
            "or FASTQ files in trim_smallrna_reads/trimmed_reads."
        )

    summary_rows = []
    all_length_rows = []
    all_quality_rows = []
    all_base_rows = []
    all_issue_rows = []

    for row in manifest_rows:
        sample = row["sample"]
        fastq = row["fastq"]

        if not fastq.exists():
            all_issue_rows.append({
                "sample": sample,
                "severity": "ERROR",
                "issue": f"Trimmed FASTQ does not exist: {fastq}",
            })
            continue

        summary, length_rows, quality_rows, base_rows, issues = inspect_fastq(
            sample=sample,
            fastq_path=fastq,
            adapter=adapter,
            min_len=min_len,
            max_len=max_len,
        )

        if summary is not None:
            summary_rows.append(summary)
            all_length_rows.extend(length_rows)
            all_quality_rows.extend(quality_rows)
            all_base_rows.extend(base_rows)

        all_issue_rows.extend(issues)

    if not summary_rows:
        write_csv(
            ISSUES_PATH,
            all_issue_rows,
            ["sample", "severity", "issue"]
        )
        raise SystemExit("No trimmed FASTQ files could be inspected.")

    write_tsv(
        SUMMARY_PATH,
        summary_rows,
        [
            "sample",
            "fastq",
            "read_count",
            "min_length",
            "max_length",
            "mean_quality",
            "reads_in_length_range",
            "pct_reads_in_length_range",
            "reads_with_residual_adapter_seed",
            "pct_reads_with_residual_adapter_seed",
            "reads_with_n",
            "pct_reads_with_n",
            "malformed_records",
        ]
    )

    write_tsv(
        LENGTH_PATH,
        all_length_rows,
        ["sample", "length", "read_count"]
    )

    write_tsv(
        QUALITY_PATH,
        all_quality_rows,
        ["sample", "position", "mean_quality", "base_count"]
    )

    write_tsv(
        BASE_PATH,
        all_base_rows,
        ["sample", "position", "base", "count", "percent"]
    )

    write_csv(
        ISSUES_PATH,
        all_issue_rows,
        ["sample", "severity", "issue"]
    )

    build_report(
        summary_rows=summary_rows,
        issue_rows=all_issue_rows,
        min_len=min_len,
        max_len=max_len,
    )

    manifest = {
        "input_manifest_rows": manifest_rows,
        "outputs": {
            "summary": str(SUMMARY_PATH),
            "issues": str(ISSUES_PATH),
            "length_distribution": str(LENGTH_PATH),
            "quality_by_position": str(QUALITY_PATH),
            "base_composition_by_position": str(BASE_PATH),
            "html_report": str(REPORT_PATH),
        },
    }

    serializable_rows = []
    for row in manifest_rows:
        serializable_rows.append({
            "sample": row["sample"],
            "fastq": str(row["fastq"]),
            "source": row["source"],
        })

    manifest["input_manifest_rows"] = serializable_rows

    with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    error_count = sum(
        1 for issue in all_issue_rows
        if issue["severity"] == "ERROR"
    )

    print(f"QC inspected {len(summary_rows)} trimmed FASTQ file(s).")
    print(f"Errors: {error_count}")
    print(f"Outputs written to: {OUTDIR}")


if __name__ == "__main__":
    main()