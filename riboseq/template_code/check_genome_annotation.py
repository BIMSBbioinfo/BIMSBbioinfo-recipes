#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("check_genome_annotation")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

GENOME_SUMMARY_TSV = OUTDIR / "genome_fasta_summary.tsv"
GTF_FEATURE_SUMMARY_TSV = OUTDIR / "gtf_feature_summary.tsv"
GTF_SEQUENCE_SUMMARY_TSV = OUTDIR / "gtf_sequence_summary.tsv"
GENE_SUMMARY_TSV = OUTDIR / "gene_summary.tsv"
TRANSCRIPT_SUMMARY_TSV = OUTDIR / "transcript_summary.tsv"
CODING_SUMMARY_TSV = OUTDIR / "coding_annotation_summary.tsv"
ISSUES_CSV = OUTDIR / "annotation_issues.csv"
REFERENCE_PATHS_TSV = OUTDIR / "reference_paths.tsv"
SUMMARY_JSON = OUTDIR / "genome_annotation_summary.json"
REPORT_HTML = OUTDIR / "genome_annotation_report.html"


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def open_text(path):
    return path.open("r", encoding="utf-8", errors="replace")


def parse_fasta_summary(path, label):
    records = []
    current_id = None
    current_description = ""
    current_length = 0
    current_gc = 0
    current_n = 0

    with open_text(path) as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    records.append({
                        "source": label,
                        "sequence_id": current_id,
                        "description": current_description,
                        "length": current_length,
                        "gc_fraction": round(current_gc / current_length, 6) if current_length else 0,
                        "n_count": current_n
                    })

                header = line[1:].strip()
                current_id = header.split()[0] if header else f"unnamed_sequence_{line_number}"
                current_description = header
                current_length = 0
                current_gc = 0
                current_n = 0
                continue

            if current_id is None:
                raise ValueError(f"Sequence data before first FASTA header at line {line_number}")

            sequence = re.sub(r"\s+", "", line).upper()
            if not re.fullmatch(r"[A-Z*.-]+", sequence):
                raise ValueError(f"Unexpected FASTA character at line {line_number}")

            sequence = sequence.replace(".", "").replace("-", "")
            current_length += len(sequence)
            current_gc += sequence.count("G") + sequence.count("C")
            current_n += sequence.count("N")

    if current_id is not None:
        records.append({
            "source": label,
            "sequence_id": current_id,
            "description": current_description,
            "length": current_length,
            "gc_fraction": round(current_gc / current_length, 6) if current_length else 0,
            "n_count": current_n
        })

    return records


def parse_gtf_attributes(attribute_text):
    attributes = {}

    for match in re.finditer(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', attribute_text):
        attributes[match.group(1)] = match.group(2)

    if attributes:
        return attributes

    for item in attribute_text.split(";"):
        item = item.strip()
        if not item:
            continue

        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(" ", 1)
        else:
            continue

        attributes[key.strip()] = value.strip().strip('"')

    return attributes


def parse_gtf(path):
    feature_counts = Counter()
    seqname_counts = Counter()
    seqname_feature_counts = defaultdict(Counter)
    gene_features = defaultdict(Counter)
    transcript_features = defaultdict(Counter)
    gene_seqnames = {}
    transcript_seqnames = {}
    gene_names = {}
    transcript_gene = {}
    issues = []

    total_features = 0
    exon_count = 0
    cds_count = 0
    utr_count = 0
    start_codon_count = 0
    stop_codon_count = 0
    missing_gene_id = 0
    missing_transcript_id = 0
    invalid_coordinate_count = 0

    with open_text(path) as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                issues.append({
                    "severity": "ERROR",
                    "line": line_number,
                    "issue": f"GTF line has {len(parts)} columns instead of 9"
                })
                continue

            seqname, source, feature_type, start_text, end_text, score, strand, frame, attributes_text = parts

            try:
                start = int(start_text)
                end = int(end_text)
                if start < 1 or end < start:
                    invalid_coordinate_count += 1
                    issues.append({
                        "severity": "ERROR",
                        "line": line_number,
                        "issue": f"Invalid coordinates: start={start_text}, end={end_text}"
                    })
                    continue
            except ValueError:
                invalid_coordinate_count += 1
                issues.append({
                    "severity": "ERROR",
                    "line": line_number,
                    "issue": f"Non-integer coordinates: start={start_text}, end={end_text}"
                })
                continue

            attributes = parse_gtf_attributes(attributes_text)
            gene_id = attributes.get("gene_id", "").strip()
            transcript_id = attributes.get("transcript_id", "").strip()
            gene_name = attributes.get("gene_name", "").strip()

            total_features += 1
            feature_counts[feature_type] += 1
            seqname_counts[seqname] += 1
            seqname_feature_counts[seqname][feature_type] += 1

            if feature_type == "exon":
                exon_count += 1
            if feature_type == "CDS":
                cds_count += 1
            if feature_type in ("UTR", "five_prime_utr", "three_prime_utr", "5UTR", "3UTR"):
                utr_count += 1
            if feature_type == "start_codon":
                start_codon_count += 1
            if feature_type == "stop_codon":
                stop_codon_count += 1

            if not gene_id:
                missing_gene_id += 1
                if missing_gene_id <= 10:
                    issues.append({
                        "severity": "ERROR",
                        "line": line_number,
                        "issue": f"Missing gene_id attribute for {feature_type}"
                    })
                continue

            gene_features[gene_id][feature_type] += 1
            gene_seqnames.setdefault(gene_id, seqname)

            if gene_name:
                gene_names.setdefault(gene_id, gene_name)

            if feature_type in ("transcript", "exon", "CDS", "UTR", "five_prime_utr", "three_prime_utr"):
                if not transcript_id:
                    missing_transcript_id += 1
                    if missing_transcript_id <= 10:
                        issues.append({
                            "severity": "WARN",
                            "line": line_number,
                            "issue": f"Missing transcript_id attribute for {feature_type}"
                        })
                else:
                    transcript_features[transcript_id][feature_type] += 1
                    transcript_seqnames.setdefault(transcript_id, seqname)
                    transcript_gene.setdefault(transcript_id, gene_id)

    stats = {
        "total_features": total_features,
        "feature_counts": feature_counts,
        "seqname_counts": seqname_counts,
        "seqname_feature_counts": seqname_feature_counts,
        "gene_features": gene_features,
        "transcript_features": transcript_features,
        "gene_seqnames": gene_seqnames,
        "transcript_seqnames": transcript_seqnames,
        "gene_names": gene_names,
        "transcript_gene": transcript_gene,
        "exon_count": exon_count,
        "cds_count": cds_count,
        "utr_count": utr_count,
        "start_codon_count": start_codon_count,
        "stop_codon_count": stop_codon_count,
        "missing_gene_id": missing_gene_id,
        "missing_transcript_id": missing_transcript_id,
        "invalid_coordinate_count": invalid_coordinate_count,
        "issues": issues
    }

    return stats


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


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

genome_fasta = Path(get_input_value(inputs, "GENOME_FASTA", "input/reference/toy_genome.fa"))
annotation_gtf = Path(get_input_value(inputs, "ANNOTATION_GTF", "input/reference/toy_annotation.gtf"))
transcript_fasta_value = get_input_value(inputs, "TRANSCRIPT_FASTA", "")
transcript_fasta = Path(transcript_fasta_value) if str(transcript_fasta_value).strip() else None

issues = []

if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

if not annotation_gtf.exists():
    raise SystemExit(f"Annotation GTF does not exist: {annotation_gtf}")

try:
    genome_records = parse_fasta_summary(genome_fasta, "genome")
except Exception as exc:
    raise SystemExit(f"Could not parse genome FASTA {genome_fasta}: {exc}")

if not genome_records:
    raise SystemExit(f"Genome FASTA contains no sequences: {genome_fasta}")

transcript_records = []
if transcript_fasta is not None:
    if transcript_fasta.exists():
        try:
            transcript_records = parse_fasta_summary(transcript_fasta, "transcript")
        except Exception as exc:
            issues.append({
                "severity": "WARN",
                "line": "",
                "issue": f"Could not parse transcript FASTA {transcript_fasta}: {exc}"
            })
    else:
        issues.append({
            "severity": "WARN",
            "line": "",
            "issue": f"Transcript FASTA was provided but does not exist: {transcript_fasta}"
        })

gtf_stats = parse_gtf(annotation_gtf)
issues.extend(gtf_stats["issues"])

genome_sequence_ids = {row["sequence_id"] for row in genome_records}
gtf_sequence_ids = set(gtf_stats["seqname_counts"].keys())

gtf_not_in_genome = sorted(gtf_sequence_ids - genome_sequence_ids)
genome_not_in_gtf = sorted(genome_sequence_ids - gtf_sequence_ids)

for seqname in gtf_not_in_genome:
    issues.append({
        "severity": "ERROR",
        "line": "",
        "issue": f"GTF sequence not found in genome FASTA: {seqname}"
    })

if genome_not_in_gtf:
    issues.append({
        "severity": "WARN",
        "line": "",
        "issue": "Genome FASTA contains sequences absent from GTF: " + ", ".join(genome_not_in_gtf[:20])
    })

if gtf_stats["total_features"] == 0:
    issues.append({
        "severity": "ERROR",
        "line": "",
        "issue": "GTF contains no annotation features"
    })

if gtf_stats["exon_count"] == 0:
    issues.append({
        "severity": "ERROR",
        "line": "",
        "issue": "GTF contains no exon features"
    })

if gtf_stats["cds_count"] == 0:
    issues.append({
        "severity": "WARN",
        "line": "",
        "issue": "GTF contains no CDS features; Ribo-seq coding-region interpretation will be limited"
    })

if gtf_stats["start_codon_count"] == 0:
    issues.append({
        "severity": "WARN",
        "line": "",
        "issue": "GTF contains no start_codon features; start-site metagene plots may be limited"
    })

if gtf_stats["stop_codon_count"] == 0:
    issues.append({
        "severity": "WARN",
        "line": "",
        "issue": "GTF contains no stop_codon features; stop-site metagene plots may be limited"
    })

feature_rows = []
for feature_type, count in sorted(gtf_stats["feature_counts"].items()):
    feature_rows.append({
        "feature_type": feature_type,
        "count": count
    })

sequence_rows = []
for seqname in sorted(gtf_stats["seqname_counts"]):
    row = {
        "seqname": seqname,
        "total_features": gtf_stats["seqname_counts"][seqname],
        "in_genome_fasta": "yes" if seqname in genome_sequence_ids else "no",
        "gene": gtf_stats["seqname_feature_counts"][seqname].get("gene", 0),
        "transcript": gtf_stats["seqname_feature_counts"][seqname].get("transcript", 0),
        "exon": gtf_stats["seqname_feature_counts"][seqname].get("exon", 0),
        "CDS": gtf_stats["seqname_feature_counts"][seqname].get("CDS", 0),
        "start_codon": gtf_stats["seqname_feature_counts"][seqname].get("start_codon", 0),
        "stop_codon": gtf_stats["seqname_feature_counts"][seqname].get("stop_codon", 0)
    }
    sequence_rows.append(row)

gene_rows = []
for gene_id in sorted(gtf_stats["gene_features"]):
    feature_counts = gtf_stats["gene_features"][gene_id]
    gene_rows.append({
        "gene_id": gene_id,
        "gene_name": gtf_stats["gene_names"].get(gene_id, ""),
        "seqname": gtf_stats["gene_seqnames"].get(gene_id, ""),
        "gene_features": feature_counts.get("gene", 0),
        "transcript_features": feature_counts.get("transcript", 0),
        "exon_features": feature_counts.get("exon", 0),
        "cds_features": feature_counts.get("CDS", 0),
        "start_codon_features": feature_counts.get("start_codon", 0),
        "stop_codon_features": feature_counts.get("stop_codon", 0),
        "is_coding": "yes" if feature_counts.get("CDS", 0) > 0 else "no"
    })

transcript_rows = []
for transcript_id in sorted(gtf_stats["transcript_features"]):
    feature_counts = gtf_stats["transcript_features"][transcript_id]
    transcript_rows.append({
        "transcript_id": transcript_id,
        "gene_id": gtf_stats["transcript_gene"].get(transcript_id, ""),
        "seqname": gtf_stats["transcript_seqnames"].get(transcript_id, ""),
        "transcript_features": feature_counts.get("transcript", 0),
        "exon_features": feature_counts.get("exon", 0),
        "cds_features": feature_counts.get("CDS", 0),
        "utr_features": (
            feature_counts.get("UTR", 0)
            + feature_counts.get("five_prime_utr", 0)
            + feature_counts.get("three_prime_utr", 0)
        ),
        "is_coding": "yes" if feature_counts.get("CDS", 0) > 0 else "no"
    })

coding_genes = sum(1 for row in gene_rows if row["is_coding"] == "yes")
noncoding_genes = sum(1 for row in gene_rows if row["is_coding"] == "no")
coding_transcripts = sum(1 for row in transcript_rows if row["is_coding"] == "yes")
noncoding_transcripts = sum(1 for row in transcript_rows if row["is_coding"] == "no")

coding_rows = [
    {"metric": "gene_count", "value": len(gene_rows)},
    {"metric": "coding_gene_count", "value": coding_genes},
    {"metric": "noncoding_gene_count", "value": noncoding_genes},
    {"metric": "transcript_count", "value": len(transcript_rows)},
    {"metric": "coding_transcript_count", "value": coding_transcripts},
    {"metric": "noncoding_transcript_count", "value": noncoding_transcripts},
    {"metric": "exon_feature_count", "value": gtf_stats["exon_count"]},
    {"metric": "cds_feature_count", "value": gtf_stats["cds_count"]},
    {"metric": "utr_feature_count", "value": gtf_stats["utr_count"]},
    {"metric": "start_codon_feature_count", "value": gtf_stats["start_codon_count"]},
    {"metric": "stop_codon_feature_count", "value": gtf_stats["stop_codon_count"]},
    {"metric": "gtf_sequences_not_in_genome", "value": len(gtf_not_in_genome)},
    {"metric": "genome_sequences_not_in_gtf", "value": len(genome_not_in_gtf)}
]

reference_rows = [
    {"name": "GENOME_FASTA", "path": str(genome_fasta), "exists": genome_fasta.exists()},
    {"name": "ANNOTATION_GTF", "path": str(annotation_gtf), "exists": annotation_gtf.exists()},
    {
        "name": "TRANSCRIPT_FASTA",
        "path": str(transcript_fasta) if transcript_fasta is not None else "",
        "exists": transcript_fasta.exists() if transcript_fasta is not None else False
    }
]

write_tsv(
    GENOME_SUMMARY_TSV,
    genome_records,
    ["source", "sequence_id", "description", "length", "gc_fraction", "n_count"]
)

write_tsv(
    GTF_FEATURE_SUMMARY_TSV,
    feature_rows,
    ["feature_type", "count"]
)

write_tsv(
    GTF_SEQUENCE_SUMMARY_TSV,
    sequence_rows,
    ["seqname", "total_features", "in_genome_fasta", "gene", "transcript", "exon", "CDS", "start_codon", "stop_codon"]
)

write_tsv(
    GENE_SUMMARY_TSV,
    gene_rows,
    [
        "gene_id",
        "gene_name",
        "seqname",
        "gene_features",
        "transcript_features",
        "exon_features",
        "cds_features",
        "start_codon_features",
        "stop_codon_features",
        "is_coding"
    ]
)

write_tsv(
    TRANSCRIPT_SUMMARY_TSV,
    transcript_rows,
    [
        "transcript_id",
        "gene_id",
        "seqname",
        "transcript_features",
        "exon_features",
        "cds_features",
        "utr_features",
        "is_coding"
    ]
)

write_tsv(
    CODING_SUMMARY_TSV,
    coding_rows,
    ["metric", "value"]
)

write_tsv(
    REFERENCE_PATHS_TSV,
    reference_rows,
    ["name", "path", "exists"]
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "line", "issue"]
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARN")

summary = {
    "genome_fasta": str(genome_fasta),
    "annotation_gtf": str(annotation_gtf),
    "transcript_fasta": str(transcript_fasta) if transcript_fasta is not None else "",
    "genome_sequence_count": len(genome_records),
    "genome_total_bases": sum(int(row["length"]) for row in genome_records),
    "gtf_feature_count": gtf_stats["total_features"],
    "gtf_sequence_count": len(gtf_sequence_ids),
    "gene_count": len(gene_rows),
    "transcript_count": len(transcript_rows),
    "coding_gene_count": coding_genes,
    "coding_transcript_count": coding_transcripts,
    "exon_feature_count": gtf_stats["exon_count"],
    "cds_feature_count": gtf_stats["cds_count"],
    "start_codon_feature_count": gtf_stats["start_codon_count"],
    "stop_codon_feature_count": gtf_stats["stop_codon_count"],
    "gtf_sequences_not_in_genome": gtf_not_in_genome,
    "genome_sequences_not_in_gtf": genome_not_in_gtf,
    "error_count": error_count,
    "warning_count": warning_count,
    "status": "PASS" if error_count == 0 else "ERROR",
    "outputs": {
        "genome_summary": str(GENOME_SUMMARY_TSV),
        "gtf_feature_summary": str(GTF_FEATURE_SUMMARY_TSV),
        "gtf_sequence_summary": str(GTF_SEQUENCE_SUMMARY_TSV),
        "gene_summary": str(GENE_SUMMARY_TSV),
        "transcript_summary": str(TRANSCRIPT_SUMMARY_TSV),
        "coding_annotation_summary": str(CODING_SUMMARY_TSV),
        "reference_paths": str(REFERENCE_PATHS_TSV),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_fields = ["metric", "value"]
report_rows = [
    {"metric": "Genome sequences", "value": len(genome_records)},
    {"metric": "Genome total bases", "value": summary["genome_total_bases"]},
    {"metric": "GTF features", "value": gtf_stats["total_features"]},
    {"metric": "Genes", "value": len(gene_rows)},
    {"metric": "Coding genes", "value": coding_genes},
    {"metric": "Transcripts", "value": len(transcript_rows)},
    {"metric": "Coding transcripts", "value": coding_transcripts},
    {"metric": "Exon features", "value": gtf_stats["exon_count"]},
    {"metric": "CDS features", "value": gtf_stats["cds_count"]},
    {"metric": "Start codon features", "value": gtf_stats["start_codon_count"]},
    {"metric": "Stop codon features", "value": gtf_stats["stop_codon_count"]},
    {"metric": "Errors", "value": error_count},
    {"metric": "Warnings", "value": warning_count}
]

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Genome annotation check report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Genome annotation check report</h1>
  <p>Reference files were checked for Ribo-seq genome alignment and coding-feature interpretation.</p>
  <ul>
    <li>Genome FASTA: <code>{html.escape(str(genome_fasta))}</code></li>
    <li>Annotation GTF: <code>{html.escape(str(annotation_gtf))}</code></li>
    <li>Transcript FASTA: <code>{html.escape(str(transcript_fasta) if transcript_fasta is not None else "")}</code></li>
    <li>Status: <code>{summary["status"]}</code></li>
  </ul>
  <h2>Summary</h2>
  {html_table(report_rows, report_fields)}
  <h2>Feature Counts</h2>
  {html_table(feature_rows, ["feature_type", "count"])}
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Genome annotation check complete.")
print(f"Status: {summary['status']}")
print(f"Genes: {len(gene_rows)}")
print(f"Coding genes: {coding_genes}")
print(f"Transcripts: {len(transcript_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"Genome annotation check found {error_count} error(s). See {ISSUES_CSV}")