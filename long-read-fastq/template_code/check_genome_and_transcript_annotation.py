#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from pathlib import Path


OUTDIR = Path("check_genome_and_transcript_annotation")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATED_PATHS = Path("validate_longread_fastq_inputs/validated_paths.tsv")
VALIDATION_SUMMARY = Path("validate_longread_fastq_inputs/input_summary.json")

GENOME_SUMMARY = OUTDIR / "genome_summary.tsv"
TRANSCRIPT_SUMMARY = OUTDIR / "transcript_summary.tsv"
GTF_FEATURE_SUMMARY = OUTDIR / "gtf_feature_summary.tsv"
ISOFORM_SUMMARY = OUTDIR / "isoform_annotation_summary.tsv"
CONSISTENCY_REPORT = OUTDIR / "annotation_consistency.tsv"
ANNOTATION_ISSUES = OUTDIR / "annotation_issues.csv"
ANNOTATION_PATHS = OUTDIR / "annotation_paths.tsv"
SUMMARY_JSON = OUTDIR / "annotation_summary.json"
REPORT_HTML = OUTDIR / "report.html"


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


def clean_row(row, fieldnames):
    return {field: row.get(field, "") for field in fieldnames}


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def add_issue(issues, level, source, item, message):
    issues.append({
        "level": level,
        "source": source,
        "item": item,
        "message": message,
    })


def add_check(checks, check_name, status, value, message):
    checks.append({
        "check": check_name,
        "status": status,
        "value": value,
        "message": message,
    })


def read_validated_paths():
    paths = {}
    if not VALIDATED_PATHS.exists():
        return paths

    with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = (row.get("name") or "").strip()
            path = (row.get("path") or "").strip()
            if name:
                paths[name] = path

    return paths


def read_table(path, label, issues, required=True):
    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, str(path), "File does not exist")
        return [], []

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                add_issue(issues, "ERROR", label, str(path), "Table has no header")
                return [], []

            rows = [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]

            return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "ERROR", label, str(path), f"Could not read table: {exc}")
        return [], []


def read_fasta_lengths(path, label, issues):
    records = {}
    if not path.exists():
        add_issue(issues, "ERROR", label, str(path), "FASTA file does not exist")
        return records

    current_id = None
    current_len = 0

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if current_id is not None:
                        records[current_id] = current_len

                    current_id = line[1:].split()[0]
                    current_len = 0

                    if not current_id:
                        add_issue(issues, "ERROR", label, str(path), "Encountered FASTA header without sequence ID")
                else:
                    if current_id is None:
                        add_issue(issues, "ERROR", label, str(path), "Sequence line encountered before first FASTA header")
                        return records

                    current_len += len(line)

        if current_id is not None:
            records[current_id] = current_len

        if not records:
            add_issue(issues, "ERROR", label, str(path), "No FASTA records found")

        return records

    except Exception as exc:
        add_issue(issues, "ERROR", label, str(path), f"Could not read FASTA: {exc}")
        return records


def parse_gtf_attributes(attr_text):
    attrs = {}

    for match in re.finditer(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', attr_text):
        attrs[match.group(1)] = match.group(2)

    if not attrs:
        for part in attr_text.split(";"):
            part = part.strip()
            if not part:
                continue
            bits = part.split()
            if len(bits) >= 2:
                attrs[bits[0]] = bits[1].strip('"')

    return attrs


def read_gtf(path, issues):
    genes = {}
    transcripts = {}
    exons_by_transcript = {}
    feature_counts = {}
    seqnames = set()
    rows = 0

    if not path.exists():
        add_issue(issues, "ERROR", "ANNOTATION_GTF", str(path), "GTF file does not exist")
        return genes, transcripts, exons_by_transcript, feature_counts, seqnames, rows

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) < 9:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "GTF row has fewer than 9 columns")
                    continue

                seqname, source, feature_type, start_text, end_text, score, strand, frame, attr_text = parts

                try:
                    start = int(start_text)
                    end = int(end_text)
                except ValueError:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Invalid start/end coordinate")
                    continue

                if start <= 0 or end <= 0 or start > end:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Invalid genomic interval")
                    continue

                attrs = parse_gtf_attributes(attr_text)
                gene_id = attrs.get("gene_id", "")
                transcript_id = attrs.get("transcript_id", "")
                gene_name = attrs.get("gene_name", "")

                rows += 1
                seqnames.add(seqname)
                feature_counts[feature_type] = feature_counts.get(feature_type, 0) + 1

                if not gene_id:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Missing gene_id attribute")

                if feature_type == "gene" and gene_id:
                    genes[gene_id] = {
                        "gene_id": gene_id,
                        "gene_name": gene_name,
                        "seqname": seqname,
                        "start": start,
                        "end": end,
                        "strand": strand,
                    }

                if feature_type == "transcript":
                    if not transcript_id:
                        add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Transcript feature missing transcript_id")
                    else:
                        transcripts[transcript_id] = {
                            "transcript_id": transcript_id,
                            "gene_id": gene_id,
                            "gene_name": gene_name,
                            "seqname": seqname,
                            "start": start,
                            "end": end,
                            "strand": strand,
                        }

                if feature_type == "exon":
                    if not transcript_id:
                        add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Exon feature missing transcript_id")
                    else:
                        exons_by_transcript.setdefault(transcript_id, []).append({
                            "seqname": seqname,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "gene_id": gene_id,
                        })

        if rows == 0:
            add_issue(issues, "ERROR", "ANNOTATION_GTF", str(path), "No GTF features found")

        if not transcripts:
            add_issue(issues, "ERROR", "ANNOTATION_GTF", str(path), "No transcript features found")

        if not exons_by_transcript:
            add_issue(issues, "ERROR", "ANNOTATION_GTF", str(path), "No exon features found")

        return genes, transcripts, exons_by_transcript, feature_counts, seqnames, rows

    except Exception as exc:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", str(path), f"Could not read GTF: {exc}")
        return genes, transcripts, exons_by_transcript, feature_counts, seqnames, rows


def exon_length(exons):
    return sum(int(exon["end"]) - int(exon["start"]) + 1 for exon in exons)


inputs = read_input_json()
validated_paths = read_validated_paths()

genome_fasta = Path(validated_paths.get("GENOME_FASTA", get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa")))
annotation_gtf = Path(validated_paths.get("ANNOTATION_GTF", get_input_value(inputs, "ANNOTATION_GTF", "input/reference/annotation.gtf")))
transcript_fasta = Path(validated_paths.get("TRANSCRIPT_FASTA", get_input_value(inputs, "TRANSCRIPT_FASTA", "input/reference/transcripts.fa")))
isoform_annotation = Path(validated_paths.get("ISOFORM_ANNOTATION", get_input_value(inputs, "ISOFORM_ANNOTATION", "input/reference/isoform_annotation.tsv")))

issues = []
checks = []

genome_lengths = read_fasta_lengths(genome_fasta, "GENOME_FASTA", issues)
transcript_lengths = read_fasta_lengths(transcript_fasta, "TRANSCRIPT_FASTA", issues)
genes, transcripts, exons_by_transcript, feature_counts, gtf_seqnames, gtf_rows = read_gtf(annotation_gtf, issues)

isoform_fields, isoform_rows = read_table(isoform_annotation, "ISOFORM_ANNOTATION", issues, required=True)

isoform_ids = set()
isoform_gene_ids = set()
isoform_lengths = {}
isoform_gene_names = {}

required_isoform_cols = {"isoform_id", "gene_id", "gene_name", "length"}
missing_isoform_cols = required_isoform_cols - set(isoform_fields)

if missing_isoform_cols:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_ANNOTATION",
        str(isoform_annotation),
        "Missing required columns: " + ", ".join(sorted(missing_isoform_cols)),
    )

if isoform_rows:
    for row_number, row in enumerate(isoform_rows, start=2):
        isoform_id = row.get("isoform_id", "").strip()
        gene_id = row.get("gene_id", "").strip()
        gene_name = row.get("gene_name", "").strip()
        length_text = row.get("length", "").strip()

        if not isoform_id:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, "Missing isoform_id")
            continue

        if isoform_id in isoform_ids:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Duplicate isoform_id: {isoform_id}")

        isoform_ids.add(isoform_id)

        if gene_id:
            isoform_gene_ids.add(gene_id)
        else:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has no gene_id")

        isoform_gene_names[isoform_id] = gene_name

        try:
            length_value = int(float(length_text))
            if length_value <= 0:
                add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has non-positive length")
            isoform_lengths[isoform_id] = length_value
        except ValueError:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has invalid length")

genome_seqnames = set(genome_lengths)
transcript_fasta_ids = set(transcript_lengths)
gtf_transcript_ids = set(transcripts)
gtf_gene_ids = set(genes)

missing_gtf_seqnames = sorted(gtf_seqnames - genome_seqnames)
if missing_gtf_seqnames:
    add_issue(
        issues,
        "ERROR",
        "GENOME_GTF_CONSISTENCY",
        "seqnames",
        "GTF contains sequence names missing from genome FASTA: " + ", ".join(missing_gtf_seqnames),
    )

if gtf_seqnames and genome_seqnames:
    add_check(
        checks,
        "gtf_seqnames_in_genome",
        "FAIL" if missing_gtf_seqnames else "PASS",
        len(gtf_seqnames) - len(missing_gtf_seqnames),
        f"{len(gtf_seqnames) - len(missing_gtf_seqnames)} of {len(gtf_seqnames)} GTF sequence names found in genome FASTA",
    )

for transcript_id, exons in exons_by_transcript.items():
    for exon in exons:
        seqname = exon["seqname"]
        if seqname not in genome_lengths:
            continue

        if int(exon["end"]) > genome_lengths[seqname]:
            add_issue(
                issues,
                "ERROR",
                "GTF_COORDINATES",
                transcript_id,
                f"Exon ends beyond chromosome length for {seqname}",
            )

missing_isoforms_in_fasta = sorted(isoform_ids - transcript_fasta_ids)
missing_fasta_in_isoforms = sorted(transcript_fasta_ids - isoform_ids)

if missing_isoforms_in_fasta:
    add_issue(
        issues,
        "ERROR",
        "ISOFORM_TRANSCRIPT_FASTA_CONSISTENCY",
        "isoform_id",
        "Isoforms missing from transcript FASTA: " + ", ".join(missing_isoforms_in_fasta[:20]),
    )

if missing_fasta_in_isoforms:
    add_issue(
        issues,
        "WARNING",
        "ISOFORM_TRANSCRIPT_FASTA_CONSISTENCY",
        "transcript_fasta",
        "Transcript FASTA entries missing from isoform annotation: " + ", ".join(missing_fasta_in_isoforms[:20]),
    )

add_check(
    checks,
    "isoforms_in_transcript_fasta",
    "FAIL" if missing_isoforms_in_fasta else "PASS",
    len(isoform_ids) - len(missing_isoforms_in_fasta),
    f"{len(isoform_ids) - len(missing_isoforms_in_fasta)} of {len(isoform_ids)} isoforms found in transcript FASTA",
)

missing_isoforms_in_gtf = sorted(isoform_ids - gtf_transcript_ids)
missing_gtf_in_isoforms = sorted(gtf_transcript_ids - isoform_ids)

if missing_isoforms_in_gtf:
    add_issue(
        issues,
        "WARNING",
        "ISOFORM_GTF_CONSISTENCY",
        "isoform_id",
        "Isoforms missing as transcript features in GTF: " + ", ".join(missing_isoforms_in_gtf[:20]),
    )

if missing_gtf_in_isoforms:
    add_issue(
        issues,
        "WARNING",
        "ISOFORM_GTF_CONSISTENCY",
        "transcript_id",
        "GTF transcript IDs missing from isoform annotation: " + ", ".join(missing_gtf_in_isoforms[:20]),
    )

add_check(
    checks,
    "isoforms_in_gtf",
    "WARNING" if missing_isoforms_in_gtf else "PASS",
    len(isoform_ids) - len(missing_isoforms_in_gtf),
    f"{len(isoform_ids) - len(missing_isoforms_in_gtf)} of {len(isoform_ids)} isoforms found as transcript features in GTF",
)

missing_isoform_genes_in_gtf = sorted(isoform_gene_ids - gtf_gene_ids)
if missing_isoform_genes_in_gtf:
    add_issue(
        issues,
        "WARNING",
        "GENE_CONSISTENCY",
        "gene_id",
        "Isoform annotation gene IDs missing from GTF gene features: " + ", ".join(missing_isoform_genes_in_gtf[:20]),
    )

length_mismatch_rows = []
for isoform_id in sorted(isoform_ids):
    annotated_length = isoform_lengths.get(isoform_id)
    fasta_length = transcript_lengths.get(isoform_id)
    gtf_length = exon_length(exons_by_transcript.get(isoform_id, [])) if isoform_id in exons_by_transcript else ""

    mismatch = False
    messages = []

    if annotated_length and fasta_length and abs(annotated_length - fasta_length) > 5:
        mismatch = True
        messages.append(f"annotation length {annotated_length} differs from FASTA length {fasta_length}")

    if annotated_length and gtf_length and abs(annotated_length - gtf_length) > 5:
        mismatch = True
        messages.append(f"annotation length {annotated_length} differs from GTF exon length {gtf_length}")

    if mismatch:
        add_issue(
            issues,
            "WARNING",
            "TRANSCRIPT_LENGTH_CONSISTENCY",
            isoform_id,
            "; ".join(messages),
        )

    length_mismatch_rows.append({
        "check": "transcript_length_consistency",
        "status": "WARNING" if mismatch else "PASS",
        "value": isoform_id,
        "message": "; ".join(messages) if messages else "Lengths are consistent",
    })

checks.extend(length_mismatch_rows)

genome_summary_rows = []
for seqname, length in sorted(genome_lengths.items()):
    genome_summary_rows.append({
        "seqname": seqname,
        "length": length,
    })

transcript_summary_rows = []
for transcript_id, length in sorted(transcript_lengths.items()):
    transcript_summary_rows.append({
        "isoform_id": transcript_id,
        "length": length,
        "in_isoform_annotation": transcript_id in isoform_ids,
        "in_gtf": transcript_id in gtf_transcript_ids,
        "gene_id": transcripts.get(transcript_id, {}).get("gene_id", ""),
        "gene_name": transcripts.get(transcript_id, {}).get("gene_name", isoform_gene_names.get(transcript_id, "")),
    })

gtf_feature_rows = []
for feature_type, count in sorted(feature_counts.items()):
    gtf_feature_rows.append({
        "feature_type": feature_type,
        "count": count,
    })

isoform_summary_rows = []
for row in isoform_rows:
    isoform_id = row.get("isoform_id", "")
    isoform_summary_rows.append({
        "isoform_id": isoform_id,
        "gene_id": row.get("gene_id", ""),
        "gene_name": row.get("gene_name", ""),
        "length": row.get("length", ""),
        "in_transcript_fasta": isoform_id in transcript_fasta_ids,
        "in_gtf": isoform_id in gtf_transcript_ids,
    })

write_tsv(GENOME_SUMMARY, genome_summary_rows, ["seqname", "length"])
write_tsv(
    TRANSCRIPT_SUMMARY,
    transcript_summary_rows,
    ["isoform_id", "length", "in_isoform_annotation", "in_gtf", "gene_id", "gene_name"],
)
write_tsv(GTF_FEATURE_SUMMARY, gtf_feature_rows, ["feature_type", "count"])
write_tsv(
    ISOFORM_SUMMARY,
    isoform_summary_rows,
    ["isoform_id", "gene_id", "gene_name", "length", "in_transcript_fasta", "in_gtf"],
)
write_tsv(CONSISTENCY_REPORT, checks, ["check", "status", "value", "message"])

with ANNOTATION_PATHS.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["GENOME_FASTA", str(genome_fasta)])
    writer.writerow(["ANNOTATION_GTF", str(annotation_gtf)])
    writer.writerow(["TRANSCRIPT_FASTA", str(transcript_fasta)])
    writer.writerow(["ISOFORM_ANNOTATION", str(isoform_annotation)])
    writer.writerow(["GENOME_SUMMARY", str(GENOME_SUMMARY)])
    writer.writerow(["TRANSCRIPT_SUMMARY", str(TRANSCRIPT_SUMMARY)])
    writer.writerow(["ISOFORM_SUMMARY", str(ISOFORM_SUMMARY)])
    writer.writerow(["CONSISTENCY_REPORT", str(CONSISTENCY_REPORT)])

if not issues:
    issues.append({
        "level": "PASS",
        "source": "ALL",
        "item": "",
        "message": "No annotation issues found",
    })

write_csv(ANNOTATION_ISSUES, issues, ["level", "source", "item", "message"])

error_count = sum(1 for issue in issues if issue["level"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["level"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

validation_status = ""
if VALIDATION_SUMMARY.exists():
    with VALIDATION_SUMMARY.open("r", encoding="utf-8") as fh:
        validation_status = json.load(fh).get("status", "")

summary = {
    "status": status,
    "upstream_validation_status": validation_status,
    "genome_sequence_count": len(genome_lengths),
    "genome_total_bases": sum(genome_lengths.values()) if genome_lengths else 0,
    "transcript_fasta_count": len(transcript_lengths),
    "gtf_feature_count": gtf_rows,
    "gtf_gene_count": len(genes),
    "gtf_transcript_count": len(transcripts),
    "isoform_annotation_count": len(isoform_ids),
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "genome_summary": str(GENOME_SUMMARY),
        "transcript_summary": str(TRANSCRIPT_SUMMARY),
        "gtf_feature_summary": str(GTF_FEATURE_SUMMARY),
        "isoform_annotation_summary": str(ISOFORM_SUMMARY),
        "annotation_consistency": str(CONSISTENCY_REPORT),
        "annotation_issues": str(ANNOTATION_ISSUES),
        "annotation_paths": str(ANNOTATION_PATHS),
        "summary": str(SUMMARY_JSON),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows_html = []
for issue in issues:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(issue['level']))}</td>"
        f"<td>{html.escape(str(issue['source']))}</td>"
        f"<td>{html.escape(str(issue['item']))}</td>"
        f"<td>{html.escape(str(issue['message']))}</td>"
        "</tr>"
    )

check_rows_html = []
for check in checks:
    check_rows_html.append(
        "<tr>"
        f"<td>{html.escape(str(check['check']))}</td>"
        f"<td>{html.escape(str(check['status']))}</td>"
        f"<td>{html.escape(str(check['value']))}</td>"
        f"<td>{html.escape(str(check['message']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Genome and transcript annotation check</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>Genome and transcript annotation check</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Genome sequences: <code>{len(genome_lengths)}</code></li>
    <li>Transcript FASTA entries: <code>{len(transcript_lengths)}</code></li>
    <li>GTF genes: <code>{len(genes)}</code></li>
    <li>GTF transcripts: <code>{len(transcripts)}</code></li>
    <li>Isoform annotation rows: <code>{len(isoform_ids)}</code></li>
    <li>Errors: <code>{error_count}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
  </ul>

  <h2>Consistency checks</h2>
  <table>
    <tr><th>Check</th><th>Status</th><th>Value</th><th>Message</th></tr>
    {''.join(check_rows_html)}
  </table>

  <h2>Issues</h2>
  <table>
    <tr><th>Level</th><th>Source</th><th>Item</th><th>Message</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="genome_summary.tsv">genome_summary.tsv</a></li>
    <li><a href="transcript_summary.tsv">transcript_summary.tsv</a></li>
    <li><a href="gtf_feature_summary.tsv">gtf_feature_summary.tsv</a></li>
    <li><a href="isoform_annotation_summary.tsv">isoform_annotation_summary.tsv</a></li>
    <li><a href="annotation_consistency.tsv">annotation_consistency.tsv</a></li>
    <li><a href="annotation_issues.csv">annotation_issues.csv</a></li>
    <li><a href="annotation_paths.tsv">annotation_paths.tsv</a></li>
    <li><a href="annotation_summary.json">annotation_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Checked genome and transcript annotation.")
print(f"Status: {status}")
print(f"Genome sequences: {len(genome_lengths)}")
print(f"Transcript FASTA entries: {len(transcript_lengths)}")
print(f"GTF transcripts: {len(transcripts)}")
print(f"Isoforms: {len(isoform_ids)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Genome and transcript annotation check failed. "
        "See check_genome_and_transcript_annotation/annotation_issues.csv"
    )