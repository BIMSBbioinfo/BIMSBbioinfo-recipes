#!/usr/bin/env python3

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("smallrna_length_and_isomir_qc")
OUTDIR.mkdir(parents=True, exist_ok=True)

ALIGNMENT_MANIFESTS = [
    Path("align_reads_to_mirna_reference/mirna_alignment_manifest.tsv"),
    Path("align_reads_to_mirna_reference/alignment_manifest.tsv"),
]

REFERENCE_FASTAS = [
    Path("prepare_mirna_reference/mature_mirna_filtered.fa"),
    Path("input/reference/mature.fa"),
]

SUMMARY_PATH = OUTDIR / "sample_qc_summary.tsv"
LENGTH_PATH = OUTDIR / "aligned_read_length_distribution.tsv"
CLASS_PATH = OUTDIR / "isomir_class_summary.tsv"
DETAIL_PATH = OUTDIR / "mirna_isomir_detail.tsv"
TOP_PATH = OUTDIR / "top_isomirs.tsv"
ISSUES_PATH = OUTDIR / "smallrna_length_isomir_qc_issues.csv"
REPORT_PATH = OUTDIR / "report.html"
MANIFEST_PATH = OUTDIR / "smallrna_length_isomir_qc_manifest.json"


def first_existing(paths, label):
    for path in paths:
        if path.exists():
            return path

    raise SystemExit(
        f"{label} not found. Tried: " +
        ", ".join(str(path) for path in paths)
    )


def find_col(fieldnames, candidates):
    if not fieldnames:
        return None

    lookup = {name.lower(): name for name in fieldnames}

    for candidate in candidates:
        hit = lookup.get(candidate.lower())
        if hit:
            return hit

    return None


def read_fasta(path):
    records = {}
    name = None
    chunks = []

    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks).upper()

                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)

    if name is not None:
        records[name] = "".join(chunks).upper()

    if not records:
        raise SystemExit(f"No FASTA records found in {path}")

    return records


def sample_from_sam_name(path):
    name = path.name

    for suffix in [
        ".mirna.sam",
        ".aligned.sam",
        ".sam",
    ]:
        if name.endswith(suffix):
            return name[: -len(suffix)]

    return path.stem


def scan_sam_files():
    rows = []

    search_dirs = [
        Path("align_reads_to_mirna_reference/sam"),
        Path("align_reads_to_mirna_reference/mirna_alignments"),
        Path("align_reads_to_mirna_reference/alignments"),
        Path("align_reads_to_mirna_reference"),
    ]

    for directory in search_dirs:
        if not directory.exists():
            continue

        for sam_path in sorted(directory.glob("*.sam")):
            rows.append({
                "sample": sample_from_sam_name(sam_path),
                "sam": sam_path,
                "source": "directory_scan",
            })

    return rows


def read_alignment_manifest():
    manifest = None

    for path in ALIGNMENT_MANIFESTS:
        if path.exists():
            manifest = path
            break

    if manifest is None:
        return scan_sam_files()

    rows = []

    with manifest.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        sample_col = find_col(
            reader.fieldnames,
            ["sample", "name", "sample_id"]
        )

        sam_col = find_col(
            reader.fieldnames,
            [
                "alignment_file",
                "sam",
                "sam_file",
                "alignment_sam",
                "mirna_sam",
                "alignment",
                "path",
            ]
        )

        if sample_col is None or sam_col is None:
            return scan_sam_files()

        for row in reader:
            sample = (row.get(sample_col) or "").strip()
            sam = (row.get(sam_col) or "").strip()

            if sample and sam:
                rows.append({
                    "sample": sample,
                    "sam": Path(sam),
                    "source": str(manifest),
                })

    if rows:
        return rows

    return scan_sam_files()


def parse_cigar(cigar):
    if cigar == "*":
        return []

    return [
        (int(length), op)
        for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)
    ]


def reference_span(cigar_parts):
    span = 0

    for length, op in cigar_parts:
        if op in ("M", "D", "N", "=", "X"):
            span += length

    return span


def has_indel_or_clip(cigar_parts):
    for _, op in cigar_parts:
        if op in ("I", "D", "N", "S", "H", "P"):
            return True

    return False


def nm_tag(fields):
    for tag in fields[11:]:
        if tag.startswith("NM:i:"):
            try:
                return int(tag.rsplit(":", 1)[1])
            except ValueError:
                return None

    return None


def classify_isomir(pos, end, read_len, ref_len, nm, cigar_parts):
    labels = []

    if pos != 1:
        labels.append("five_prime_shift")

    if read_len < ref_len and pos == 1:
        labels.append("three_prime_truncated")

    if end > ref_len or read_len > ref_len:
        labels.append("three_prime_extended")

    if nm is not None and nm > 0:
        labels.append("mismatch")

    if has_indel_or_clip(cigar_parts):
        labels.append("indel_or_clipped")

    if not labels:
        return "canonical"

    return "+".join(labels)


def inspect_sam(sample, sam_path, reference):
    issues = []
    ref_lengths = {name: len(seq) for name, seq in reference.items()}

    total = 0
    mapped = 0
    unmapped = 0
    unknown_reference = 0

    length_counts = Counter()
    class_counts = Counter()
    detail_counts = Counter()

    with sam_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")

            if not line or line.startswith("@"):
                continue

            total += 1
            fields = line.split("\t")

            if len(fields) < 11:
                issues.append({
                    "sample": sample,
                    "severity": "ERROR",
                    "issue": "Malformed SAM record",
                })
                continue

            try:
                flag = int(fields[1])
                pos = int(fields[3])
            except ValueError:
                issues.append({
                    "sample": sample,
                    "severity": "ERROR",
                    "issue": "Invalid SAM flag or position",
                })
                continue

            if flag & 4:
                unmapped += 1
                continue

            mirna = fields[2]
            cigar = fields[5]
            seq = fields[9].upper()

            if mirna not in ref_lengths:
                unknown_reference += 1
                continue

            cigar_parts = parse_cigar(cigar)
            span = reference_span(cigar_parts)

            if span == 0:
                span = len(seq)

            read_len = len(seq)
            ref_len = ref_lengths[mirna]
            end = pos + span - 1
            nm = nm_tag(fields)

            cls = classify_isomir(
                pos=pos,
                end=end,
                read_len=read_len,
                ref_len=ref_len,
                nm=nm,
                cigar_parts=cigar_parts,
            )

            mapped += 1
            length_counts[read_len] += 1
            class_counts[cls] += 1

            detail_counts[
                (
                    mirna,
                    cls,
                    pos,
                    end,
                    read_len,
                    ref_len,
                    cigar,
                    "" if nm is None else nm,
                )
            ] += 1

    if mapped == 0:
        issues.append({
            "sample": sample,
            "severity": "ERROR",
            "issue": "No mapped miRNA alignments found",
        })

    if unknown_reference > 0:
        issues.append({
            "sample": sample,
            "severity": "WARNING",
            "issue": (
                f"{unknown_reference} alignments used reference names "
                "not present in the mature miRNA FASTA"
            ),
        })

    canonical = class_counts.get("canonical", 0)
    canonical_pct = 0.0

    if mapped > 0:
        canonical_pct = 100.0 * canonical / mapped

    summary = {
        "sample": sample,
        "sam": str(sam_path),
        "sam_records": total,
        "mapped_mirna_reads": mapped,
        "unmapped_records": unmapped,
        "unknown_reference_records": unknown_reference,
        "canonical_reads": canonical,
        "canonical_percent": f"{canonical_pct:.3f}",
        "isomir_reads": mapped - canonical,
        "isomir_percent": f"{100.0 - canonical_pct:.3f}",
    }

    length_rows = []
    for read_len, count in sorted(length_counts.items()):
        pct = 0.0
        if mapped > 0:
            pct = 100.0 * count / mapped

        length_rows.append({
            "sample": sample,
            "read_length": read_len,
            "aligned_read_count": count,
            "percent": f"{pct:.3f}",
        })

    class_rows = []
    for cls, count in sorted(class_counts.items()):
        pct = 0.0
        if mapped > 0:
            pct = 100.0 * count / mapped

        class_rows.append({
            "sample": sample,
            "isomir_class": cls,
            "read_count": count,
            "percent": f"{pct:.3f}",
        })

    detail_rows = []
    top_rows = []

    sorted_details = sorted(
        detail_counts.items(),
        key=lambda item: item[1],
        reverse=True,
    )

    for key, count in sorted_details:
        (
            mirna,
            cls,
            start,
            end,
            read_len,
            ref_len,
            cigar,
            nm,
        ) = key

        row = {
            "sample": sample,
            "mirna": mirna,
            "isomir_class": cls,
            "start_on_mirna": start,
            "end_on_mirna": end,
            "read_length": read_len,
            "reference_length": ref_len,
            "cigar": cigar,
            "nm": nm,
            "read_count": count,
        }

        detail_rows.append(row)

        if len(top_rows) < 50:
            top_rows.append(row)

    return summary, length_rows, class_rows, detail_rows, top_rows, issues


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def make_report(summary_rows, issue_rows):
    trs = []

    for row in summary_rows:
        trs.append(
            "<tr>"
            f"<td>{html.escape(str(row['sample']))}</td>"
            f"<td>{html.escape(str(row['mapped_mirna_reads']))}</td>"
            f"<td>{html.escape(str(row['canonical_percent']))}</td>"
            f"<td>{html.escape(str(row['isomir_percent']))}</td>"
            f"<td>{html.escape(str(row['unknown_reference_records']))}</td>"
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
  <title>Small RNA length and isomiR QC</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 2rem;
      line-height: 1.4;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
    }}
    th, td {{
      border: 1px solid #cccccc;
      padding: 0.4rem;
      text-align: left;
    }}
    th {{
      background: #f2f2f2;
    }}
  </style>
</head>
<body>
  <h1>Small RNA length and isomiR QC</h1>

  <h2>Sample Summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Mapped miRNA reads</th>
        <th>% canonical</th>
        <th>% isomiR-like</th>
        <th>Unknown reference records</th>
      </tr>
    </thead>
    <tbody>
      {''.join(trs)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <ul>
    {''.join(issue_items)}
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="sample_qc_summary.tsv">Sample QC summary</a></li>
    <li><a href="aligned_read_length_distribution.tsv">Length distribution</a></li>
    <li><a href="isomir_class_summary.tsv">IsomiR class summary</a></li>
    <li><a href="mirna_isomir_detail.tsv">miRNA isomiR detail</a></li>
    <li><a href="top_isomirs.tsv">Top isomiR observations</a></li>
    <li><a href="smallrna_length_isomir_qc_issues.csv">Issues</a></li>
  </ul>
</body>
</html>
"""

    REPORT_PATH.write_text(html_text, encoding="utf-8")


def main():
    reference_path = first_existing(
        REFERENCE_FASTAS,
        "Prepared mature miRNA FASTA",
    )

    reference = read_fasta(reference_path)
    alignment_rows = read_alignment_manifest()

    if not alignment_rows:
        raise SystemExit(
            "No miRNA SAM alignments found. Expected "
            "align_reads_to_mirna_reference/mirna_alignment_manifest.tsv "
            "or SAM files in align_reads_to_mirna_reference/sam."
        )

    summary_rows = []
    all_length_rows = []
    all_class_rows = []
    all_detail_rows = []
    all_top_rows = []
    all_issues = []

    for row in alignment_rows:
        sample = row["sample"]
        sam_path = row["sam"]

        if not sam_path.exists():
            all_issues.append({
                "sample": sample,
                "severity": "ERROR",
                "issue": f"SAM file does not exist: {sam_path}",
            })
            continue

        result = inspect_sam(
            sample=sample,
            sam_path=sam_path,
            reference=reference,
        )

        (
            summary,
            length_rows,
            class_rows,
            detail_rows,
            top_rows,
            issues,
        ) = result

        summary_rows.append(summary)
        all_length_rows.extend(length_rows)
        all_class_rows.extend(class_rows)
        all_detail_rows.extend(detail_rows)
        all_top_rows.extend(top_rows)
        all_issues.extend(issues)

    if not summary_rows:
        write_csv(
            ISSUES_PATH,
            all_issues,
            ["sample", "severity", "issue"],
        )
        raise SystemExit("No miRNA SAM files could be inspected.")

    write_tsv(
        SUMMARY_PATH,
        summary_rows,
        [
            "sample",
            "sam",
            "sam_records",
            "mapped_mirna_reads",
            "unmapped_records",
            "unknown_reference_records",
            "canonical_reads",
            "canonical_percent",
            "isomir_reads",
            "isomir_percent",
        ],
    )

    write_tsv(
        LENGTH_PATH,
        all_length_rows,
        [
            "sample",
            "read_length",
            "aligned_read_count",
            "percent",
        ],
    )

    write_tsv(
        CLASS_PATH,
        all_class_rows,
        [
            "sample",
            "isomir_class",
            "read_count",
            "percent",
        ],
    )

    write_tsv(
        DETAIL_PATH,
        all_detail_rows,
        [
            "sample",
            "mirna",
            "isomir_class",
            "start_on_mirna",
            "end_on_mirna",
            "read_length",
            "reference_length",
            "cigar",
            "nm",
            "read_count",
        ],
    )

    write_tsv(
        TOP_PATH,
        all_top_rows,
        [
            "sample",
            "mirna",
            "isomir_class",
            "start_on_mirna",
            "end_on_mirna",
            "read_length",
            "reference_length",
            "cigar",
            "nm",
            "read_count",
        ],
    )

    write_csv(
        ISSUES_PATH,
        all_issues,
        ["sample", "severity", "issue"],
    )

    make_report(summary_rows, all_issues)

    manifest_inputs = []

    for row in alignment_rows:
        manifest_inputs.append({
            "sample": row["sample"],
            "sam": str(row["sam"]),
            "source": row["source"],
        })

    manifest = {
        "reference_fasta": str(reference_path),
        "reference_count": len(reference),
        "alignment_inputs": manifest_inputs,
        "outputs": {
            "sample_summary": str(SUMMARY_PATH),
            "length_distribution": str(LENGTH_PATH),
            "isomir_class_summary": str(CLASS_PATH),
            "mirna_isomir_detail": str(DETAIL_PATH),
            "top_isomirs": str(TOP_PATH),
            "issues": str(ISSUES_PATH),
            "html_report": str(REPORT_PATH),
        },
    }

    with MANIFEST_PATH.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    error_count = sum(
        1 for issue in all_issues
        if issue["severity"] == "ERROR"
    )

    print(
        "Small RNA length and isomiR QC inspected "
        f"{len(summary_rows)} sample(s)."
    )
    print(f"Errors: {error_count}")
    print(f"Outputs written to: {OUTDIR}")


if __name__ == "__main__":
    main()