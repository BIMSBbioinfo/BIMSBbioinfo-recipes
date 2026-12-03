#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import re
from pathlib import Path


OUTDIR = Path("check_genome_annotation")
OUTDIR.mkdir(parents=True, exist_ok=True)

ISSUE_LIMIT_PER_TYPE = 50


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
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def add_issue(issues, severity, source, row, issue):
    same_type = sum(
        1 for item in issues
        if item["severity"] == severity and item["source"] == source and item["issue"] == issue
    )

    if same_type < ISSUE_LIMIT_PER_TYPE:
        issues.append({
            "severity": severity,
            "source": source,
            "row": row,
            "issue": issue,
        })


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


def parse_fasta(path, label, issues):
    seq_lengths = {}
    seq_n_counts = {}
    current = None
    current_len = 0
    current_n = 0
    total_lines = 0

    if not path.exists():
        add_issue(issues, "ERROR", label, "", f"FASTA file does not exist: {path}")
        return {
            "path": str(path),
            "sequence_count": 0,
            "total_bases": 0,
            "seq_lengths": {},
            "seq_n_counts": {},
        }

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                total_lines += 1
                line = raw.strip()

                if not line:
                    continue

                if line.startswith(">"):
                    if current is not None:
                        seq_lengths[current] = current_len
                        seq_n_counts[current] = current_n

                    current = line[1:].split()[0].strip()
                    current_len = 0
                    current_n = 0

                    if not current:
                        add_issue(issues, "ERROR", label, line_number, "FASTA header has empty sequence name")
                        current = f"unnamed_sequence_{line_number}"

                    if current in seq_lengths:
                        add_issue(issues, "ERROR", label, line_number, f"Duplicate FASTA sequence name: {current}")

                    continue

                if current is None:
                    add_issue(issues, "ERROR", label, line_number, "FASTA sequence found before first header")
                    continue

                seq = line.upper()
                invalid = re.sub(r"[ACGTRYSWKMBDHVN.-]", "", seq)
                if invalid:
                    add_issue(
                        issues,
                        "WARNING",
                        label,
                        line_number,
                        f"Sequence {current} contains non-IUPAC characters"
                    )

                current_len += len(seq.replace(" ", ""))
                current_n += seq.count("N")

        if current is not None:
            seq_lengths[current] = current_len
            seq_n_counts[current] = current_n

    except Exception as exc:
        add_issue(issues, "ERROR", label, "", f"Could not read FASTA file: {exc}")

    if total_lines == 0:
        add_issue(issues, "ERROR", label, "", "FASTA file is empty")

    if not seq_lengths:
        add_issue(issues, "ERROR", label, "", "No FASTA sequences were detected")

    return {
        "path": str(path),
        "sequence_count": len(seq_lengths),
        "total_bases": sum(seq_lengths.values()),
        "seq_lengths": seq_lengths,
        "seq_n_counts": seq_n_counts,
    }


def parse_gtf_attributes(attr_text):
    attributes = {}

    for chunk in attr_text.strip().rstrip(";").split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue

        match = re.match(r'([^"\s]+)\s+"([^"]*)"', chunk)
        if match:
            attributes[match.group(1)] = match.group(2)
            continue

        parts = chunk.split(None, 1)
        if len(parts) == 2:
            attributes[parts[0]] = parts[1].strip().strip('"')

    return attributes


def parse_gtf(path, genome_seqnames, genome_lengths, issues):
    feature_counts = {}
    seqname_counts = {}
    gene_ids = set()
    transcript_ids = set()
    exon_gene_ids = set()
    genes = {}
    exon_count = 0
    exon_bases = 0
    valid_rows = 0
    malformed_rows = 0

    if not path.exists():
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "", f"GTF file does not exist: {path}")
        return {
            "feature_counts": {},
            "seqname_counts": {},
            "gene_ids": set(),
            "transcript_ids": set(),
            "exon_gene_ids": set(),
            "genes": {},
            "exon_count": 0,
            "exon_bases": 0,
            "valid_rows": 0,
            "malformed_rows": 0,
        }

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n")

                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) != 9:
                    malformed_rows += 1
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "GTF row does not contain 9 tab-separated columns")
                    continue

                seqname, source, feature, start_text, end_text, score, strand, frame, attrs_text = parts

                try:
                    start = int(start_text)
                    end = int(end_text)
                except ValueError:
                    malformed_rows += 1
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "GTF start/end coordinates are not integers")
                    continue

                if start < 1:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "GTF start coordinate is < 1")

                if end < start:
                    add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "GTF end coordinate is smaller than start")

                if strand not in {"+", "-", "."}:
                    add_issue(issues, "WARNING", "ANNOTATION_GTF", line_number, f"Unexpected strand value: {strand}")

                if genome_seqnames and seqname not in genome_seqnames:
                    add_issue(issues, "WARNING", "ANNOTATION_GTF", line_number, f"GTF seqname not present in genome FASTA: {seqname}")

                if seqname in genome_lengths and end > genome_lengths[seqname]:
                    add_issue(issues, "WARNING", "ANNOTATION_GTF", line_number, f"GTF feature extends beyond FASTA sequence length: {seqname}")

                attrs = parse_gtf_attributes(attrs_text)
                gene_id = attrs.get("gene_id", "").strip()
                transcript_id = attrs.get("transcript_id", "").strip()
                gene_name = attrs.get("gene_name", "").strip()

                feature_counts[feature] = feature_counts.get(feature, 0) + 1
                seqname_counts[seqname] = seqname_counts.get(seqname, 0) + 1
                valid_rows += 1

                if gene_id:
                    gene_ids.add(gene_id)
                    if gene_id not in genes:
                        genes[gene_id] = {
                            "gene_id": gene_id,
                            "gene_name": gene_name,
                            "seqnames": set(),
                            "feature_count": 0,
                            "exon_count": 0,
                            "exon_bases": 0,
                        }

                    genes[gene_id]["seqnames"].add(seqname)
                    genes[gene_id]["feature_count"] += 1

                    if gene_name and not genes[gene_id]["gene_name"]:
                        genes[gene_id]["gene_name"] = gene_name

                if transcript_id:
                    transcript_ids.add(transcript_id)

                if feature == "exon":
                    exon_count += 1
                    exon_bases += max(0, end - start + 1)

                    if not gene_id:
                        add_issue(issues, "ERROR", "ANNOTATION_GTF", line_number, "Exon feature is missing gene_id")
                    else:
                        exon_gene_ids.add(gene_id)
                        genes[gene_id]["exon_count"] += 1
                        genes[gene_id]["exon_bases"] += max(0, end - start + 1)

    except Exception as exc:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "", f"Could not read GTF file: {exc}")

    if valid_rows == 0:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "", "No valid GTF rows were detected")

    if exon_count == 0:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "", "No exon features were detected; read counting requires exon annotations")

    if not gene_ids:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "", "No gene_id attributes were detected")

    return {
        "feature_counts": feature_counts,
        "seqname_counts": seqname_counts,
        "gene_ids": gene_ids,
        "transcript_ids": transcript_ids,
        "exon_gene_ids": exon_gene_ids,
        "genes": genes,
        "exon_count": exon_count,
        "exon_bases": exon_bases,
        "valid_rows": valid_rows,
        "malformed_rows": malformed_rows,
    }


def read_delimited_table(path, label, issues):
    if not path or not path.exists():
        return [], []

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if reader.fieldnames is None:
                add_issue(issues, "WARNING", label, "", f"Table has no header: {path}")
                return [], []

            rows = [
                {key: (value or "").strip() for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]

            return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "WARNING", label, "", f"Could not read table {path}: {exc}")
        return [], []


def parse_gene_sets(path, annotation_gene_ids, issues):
    rows = []

    if not path or not path.exists():
        return rows

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n")
                if not line:
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    add_issue(issues, "WARNING", "GENE_SETS", line_number, "GMT row has fewer than 3 columns")
                    continue

                set_name = parts[0]
                description = parts[1]
                genes = [gene for gene in parts[2:] if gene]
                unique_genes = set(genes)
                matched = unique_genes & annotation_gene_ids

                rows.append({
                    "gene_set": set_name,
                    "description": description,
                    "gene_count": len(unique_genes),
                    "genes_in_annotation": len(matched),
                    "missing_from_annotation": len(unique_genes - annotation_gene_ids),
                })

    except Exception as exc:
        add_issue(issues, "WARNING", "GENE_SETS", "", f"Could not read gene sets file {path}: {exc}")

    return rows


inputs = read_input_json()

genome_fasta = Path(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"))
annotation_gtf = Path(get_input_value(inputs, "ANNOTATION_GTF", "input/reference/annotation.gtf"))
contaminant_fasta = Path(get_input_value(inputs, "CONTAMINANT_FASTA", "input/reference/contaminants.fa"))
gene_annotation_value = get_input_value(inputs, "GENE_ANNOTATION", "input/reference/gene_annotation.tsv")
gene_sets_value = get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt")

gene_annotation_path = Path(gene_annotation_value) if gene_annotation_value else None
gene_sets_path = Path(gene_sets_value) if gene_sets_value else None

issues = []

genome = parse_fasta(genome_fasta, "GENOME_FASTA", issues)
contaminants = parse_fasta(contaminant_fasta, "CONTAMINANT_FASTA", issues)

gtf = parse_gtf(
    annotation_gtf,
    set(genome["seq_lengths"].keys()),
    genome["seq_lengths"],
    issues,
)

gtf_seqnames = set(gtf["seqname_counts"].keys())
genome_seqnames = set(genome["seq_lengths"].keys())

missing_gtf_seqnames = sorted(gtf_seqnames - genome_seqnames)
unused_genome_seqnames = sorted(genome_seqnames - gtf_seqnames)

if gtf_seqnames and genome_seqnames and not (gtf_seqnames & genome_seqnames):
    add_issue(
        issues,
        "ERROR",
        "REFERENCE_COMPATIBILITY",
        "",
        "Genome FASTA and GTF share no sequence names"
    )

gene_annotation_fields, gene_annotation_rows = read_delimited_table(
    gene_annotation_path,
    "GENE_ANNOTATION",
    issues,
) if gene_annotation_path else ([], [])

gene_annotation_gene_ids = set()
if gene_annotation_rows:
    gene_col = "gene_id" if "gene_id" in gene_annotation_fields else gene_annotation_fields[0]
    gene_annotation_gene_ids = {
        row.get(gene_col, "").strip()
        for row in gene_annotation_rows
        if row.get(gene_col, "").strip()
    }

    if "gene_id" not in gene_annotation_fields:
        add_issue(
            issues,
            "WARNING",
            "GENE_ANNOTATION",
            "",
            f"No gene_id column found; using first column as gene identifier: {gene_col}"
        )

gene_set_rows = parse_gene_sets(
    gene_sets_path,
    gtf["gene_ids"],
    issues,
) if gene_sets_path else []

genome_summary_rows = []
for seqname, length in sorted(genome["seq_lengths"].items()):
    genome_summary_rows.append({
        "seqname": seqname,
        "length": length,
        "n_bases": genome["seq_n_counts"].get(seqname, 0),
        "gtf_feature_count": gtf["seqname_counts"].get(seqname, 0),
    })

write_tsv(
    OUTDIR / "genome_summary.tsv",
    genome_summary_rows,
    ["seqname", "length", "n_bases", "gtf_feature_count"],
)

contaminant_rows = []
for seqname, length in sorted(contaminants["seq_lengths"].items()):
    contaminant_rows.append({
        "contaminant": seqname,
        "length": length,
        "n_bases": contaminants["seq_n_counts"].get(seqname, 0),
    })

write_tsv(
    OUTDIR / "contaminant_reference_summary.tsv",
    contaminant_rows,
    ["contaminant", "length", "n_bases"],
)

feature_rows = [
    {"feature": feature, "count": count}
    for feature, count in sorted(gtf["feature_counts"].items())
]

write_tsv(
    OUTDIR / "annotation_feature_summary.tsv",
    feature_rows,
    ["feature", "count"],
)

gene_rows = []
for gene_id, info in sorted(gtf["genes"].items()):
    gene_rows.append({
        "gene_id": gene_id,
        "gene_name": info["gene_name"],
        "seqnames": ",".join(sorted(info["seqnames"])),
        "feature_count": info["feature_count"],
        "exon_count": info["exon_count"],
        "exon_bases": info["exon_bases"],
        "in_gene_annotation": "yes" if gene_id in gene_annotation_gene_ids else "no",
    })

write_tsv(
    OUTDIR / "annotation_gene_summary.tsv",
    gene_rows,
    [
        "gene_id",
        "gene_name",
        "seqnames",
        "feature_count",
        "exon_count",
        "exon_bases",
        "in_gene_annotation",
    ],
)

compatibility_rows = [
    {
        "metric": "genome_sequences",
        "value": len(genome_seqnames),
    },
    {
        "metric": "gtf_seqnames",
        "value": len(gtf_seqnames),
    },
    {
        "metric": "shared_seqnames",
        "value": len(genome_seqnames & gtf_seqnames),
    },
    {
        "metric": "gtf_seqnames_missing_from_genome",
        "value": len(missing_gtf_seqnames),
    },
    {
        "metric": "genome_seqnames_without_gtf_features",
        "value": len(unused_genome_seqnames),
    },
]

write_tsv(
    OUTDIR / "reference_compatibility.tsv",
    compatibility_rows,
    ["metric", "value"],
)

if gene_annotation_rows:
    gene_annotation_summary_rows = [
        {"metric": "rows", "value": len(gene_annotation_rows)},
        {"metric": "unique_gene_ids", "value": len(gene_annotation_gene_ids)},
        {"metric": "genes_in_gtf", "value": len(gene_annotation_gene_ids & gtf["gene_ids"])},
        {"metric": "genes_not_in_gtf", "value": len(gene_annotation_gene_ids - gtf["gene_ids"])},
    ]
else:
    gene_annotation_summary_rows = [
        {"metric": "rows", "value": 0},
        {"metric": "unique_gene_ids", "value": 0},
        {"metric": "genes_in_gtf", "value": 0},
        {"metric": "genes_not_in_gtf", "value": 0},
    ]

write_tsv(
    OUTDIR / "gene_annotation_summary.tsv",
    gene_annotation_summary_rows,
    ["metric", "value"],
)

write_tsv(
    OUTDIR / "gene_sets_summary.tsv",
    gene_set_rows,
    ["gene_set", "description", "gene_count", "genes_in_annotation", "missing_from_annotation"],
)

write_csv(
    OUTDIR / "genome_annotation_issues.csv",
    issues if issues else [{"severity": "INFO", "source": "check_genome_annotation", "row": "", "issue": "No issues found"}],
    ["severity", "source", "row", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "PASS" if error_count == 0 else "FAIL"

summary = {
    "status": status,
    "genome_fasta": str(genome_fasta),
    "annotation_gtf": str(annotation_gtf),
    "contaminant_fasta": str(contaminant_fasta),
    "gene_annotation": str(gene_annotation_path) if gene_annotation_path else "",
    "gene_sets": str(gene_sets_path) if gene_sets_path else "",
    "genome_sequence_count": genome["sequence_count"],
    "genome_total_bases": genome["total_bases"],
    "contaminant_sequence_count": contaminants["sequence_count"],
    "gtf_valid_rows": gtf["valid_rows"],
    "gtf_malformed_rows": gtf["malformed_rows"],
    "gene_count": len(gtf["gene_ids"]),
    "transcript_count": len(gtf["transcript_ids"]),
    "exon_count": gtf["exon_count"],
    "exon_gene_count": len(gtf["exon_gene_ids"]),
    "shared_seqnames": len(genome_seqnames & gtf_seqnames),
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "genome_summary": str(OUTDIR / "genome_summary.tsv"),
        "contaminant_reference_summary": str(OUTDIR / "contaminant_reference_summary.tsv"),
        "annotation_feature_summary": str(OUTDIR / "annotation_feature_summary.tsv"),
        "annotation_gene_summary": str(OUTDIR / "annotation_gene_summary.tsv"),
        "reference_compatibility": str(OUTDIR / "reference_compatibility.tsv"),
        "gene_annotation_summary": str(OUTDIR / "gene_annotation_summary.tsv"),
        "gene_sets_summary": str(OUTDIR / "gene_sets_summary.tsv"),
        "issues": str(OUTDIR / "genome_annotation_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "genome_annotation_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows_html = []
for issue in issues[:200]:
    issue_rows_html.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['source'])}</td>"
        f"<td>{html.escape(str(issue['row']))}</td>"
        f"<td>{html.escape(issue['issue'])}</td>"
        "</tr>"
    )

if not issue_rows_html:
    issue_rows_html.append("<tr><td>INFO</td><td>check_genome_annotation</td><td></td><td>No issues found</td></tr>")

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>RIP-seq genome annotation check</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>RIP-seq genome annotation check</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Input resources</h2>
  <ul>
    <li>Genome FASTA: <code>{html.escape(str(genome_fasta))}</code></li>
    <li>Annotation GTF: <code>{html.escape(str(annotation_gtf))}</code></li>
    <li>Contaminant FASTA: <code>{html.escape(str(contaminant_fasta))}</code></li>
    <li>Gene annotation: <code>{html.escape(str(gene_annotation_path) if gene_annotation_path else "")}</code></li>
    <li>Gene sets: <code>{html.escape(str(gene_sets_path) if gene_sets_path else "")}</code></li>
  </ul>

  <h2>Summary</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Genome sequences</td><td>{summary["genome_sequence_count"]}</td></tr>
    <tr><td>Genome total bases</td><td>{summary["genome_total_bases"]}</td></tr>
    <tr><td>Contaminant sequences</td><td>{summary["contaminant_sequence_count"]}</td></tr>
    <tr><td>GTF valid rows</td><td>{summary["gtf_valid_rows"]}</td></tr>
    <tr><td>Genes</td><td>{summary["gene_count"]}</td></tr>
    <tr><td>Transcripts</td><td>{summary["transcript_count"]}</td></tr>
    <tr><td>Exons</td><td>{summary["exon_count"]}</td></tr>
    <tr><td>Shared FASTA/GTF seqnames</td><td>{summary["shared_seqnames"]}</td></tr>
    <tr><td>Errors</td><td>{summary["error_count"]}</td></tr>
    <tr><td>Warnings</td><td>{summary["warning_count"]}</td></tr>
  </table>

  <h2>Issues</h2>
  <table>
    <tr><th>Severity</th><th>Source</th><th>Row</th><th>Issue</th></tr>
    {''.join(issue_rows_html)}
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="genome_summary.tsv">genome_summary.tsv</a></li>
    <li><a href="contaminant_reference_summary.tsv">contaminant_reference_summary.tsv</a></li>
    <li><a href="annotation_feature_summary.tsv">annotation_feature_summary.tsv</a></li>
    <li><a href="annotation_gene_summary.tsv">annotation_gene_summary.tsv</a></li>
    <li><a href="reference_compatibility.tsv">reference_compatibility.tsv</a></li>
    <li><a href="gene_annotation_summary.tsv">gene_annotation_summary.tsv</a></li>
    <li><a href="gene_sets_summary.tsv">gene_sets_summary.tsv</a></li>
    <li><a href="genome_annotation_issues.csv">genome_annotation_issues.csv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html_report, encoding="utf-8")

print("Genome annotation check complete.")
print(f"Status: {status}")
print(f"Genes: {len(gtf['gene_ids'])}")
print(f"Exons: {gtf['exon_count']}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit("Genome annotation check failed. See check_genome_annotation/genome_annotation_issues.csv")