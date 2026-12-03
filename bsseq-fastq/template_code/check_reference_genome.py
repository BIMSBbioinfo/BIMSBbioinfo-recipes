#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


INPUT_JSON = Path("input.json")
OUTDIR = Path("check_reference_genome")

OUTDIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    if not INPUT_JSON.exists():
        return {}
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_text(path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def add_issue(issues, severity, section, item, message):
    issues.append({
        "severity": severity,
        "section": section,
        "item": item,
        "message": message,
    })


def parse_fasta(path, issues):
    contigs = []
    sequences = {}

    if not path.exists():
        add_issue(issues, "ERROR", "genome_fasta", str(path), "Genome FASTA file does not exist")
        return contigs, sequences

    current_name = None
    current_desc = ""
    seq_chunks = []

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()

                if not line:
                    continue

                if line.startswith(">"):
                    if current_name is not None:
                        sequence = "".join(seq_chunks).upper()
                        sequences[current_name] = sequence
                        contigs.append(summarize_contig(current_name, current_desc, sequence))

                    header = line[1:].strip()
                    current_name = header.split()[0]
                    current_desc = header
                    seq_chunks = []

                    if not current_name:
                        add_issue(
                            issues,
                            "ERROR",
                            "genome_fasta",
                            f"line_{line_number}",
                            "FASTA header has no contig name",
                        )
                else:
                    if current_name is None:
                        add_issue(
                            issues,
                            "ERROR",
                            "genome_fasta",
                            f"line_{line_number}",
                            "Sequence appears before the first FASTA header",
                        )
                        continue

                    invalid = sorted(set(line.upper()) - set("ACGTNRYKMSWBDHV.-"))
                    if invalid:
                        add_issue(
                            issues,
                            "WARNING",
                            "genome_fasta",
                            current_name,
                            "Unexpected FASTA characters: " + "".join(invalid),
                        )

                    seq_chunks.append(line)

        if current_name is not None:
            sequence = "".join(seq_chunks).upper()
            sequences[current_name] = sequence
            contigs.append(summarize_contig(current_name, current_desc, sequence))

    except Exception as exc:
        add_issue(issues, "ERROR", "genome_fasta", str(path), f"Could not read FASTA: {exc}")

    if not contigs:
        add_issue(issues, "ERROR", "genome_fasta", str(path), "No FASTA contigs found")

    duplicated = [name for name, count in Counter(row["contig"] for row in contigs).items() if count > 1]
    for name in duplicated:
        add_issue(issues, "ERROR", "genome_fasta", name, "Duplicate contig name")

    return contigs, sequences


def classify_forward_c_context(seq, idx):
    b1 = seq[idx + 1] if idx + 1 < len(seq) else "N"
    b2 = seq[idx + 2] if idx + 2 < len(seq) else "N"

    if b1 == "G":
        return "CpG"
    if b2 == "G" and b1 in {"A", "C", "T"}:
        return "CHG"
    if b1 in {"A", "C", "T"} and b2 in {"A", "C", "T"}:
        return "CHH"
    return "ambiguous"


def classify_reverse_g_context(seq, idx):
    b1 = seq[idx - 1] if idx - 1 >= 0 else "N"
    b2 = seq[idx - 2] if idx - 2 >= 0 else "N"

    if b1 == "C":
        return "CpG"
    if b2 == "C" and b1 in {"A", "G", "T"}:
        return "CHG"
    if b1 in {"A", "G", "T"} and b2 in {"A", "G", "T"}:
        return "CHH"
    return "ambiguous"


def summarize_contig(name, description, sequence):
    length = len(sequence)
    counts = Counter(sequence)
    gc = counts.get("G", 0) + counts.get("C", 0)
    n_count = counts.get("N", 0)

    cpg = 0
    chg = 0
    chh = 0
    ambiguous_context = 0

    for idx, base in enumerate(sequence):
        if base == "C":
            context = classify_forward_c_context(sequence, idx)
        elif base == "G":
            context = classify_reverse_g_context(sequence, idx)
        else:
            continue

        if context == "CpG":
            cpg += 1
        elif context == "CHG":
            chg += 1
        elif context == "CHH":
            chh += 1
        else:
            ambiguous_context += 1

    return {
        "contig": name,
        "description": description,
        "length": length,
        "A": counts.get("A", 0),
        "C": counts.get("C", 0),
        "G": counts.get("G", 0),
        "T": counts.get("T", 0),
        "N": n_count,
        "other_bases": length - sum(counts.get(base, 0) for base in "ACGTN"),
        "gc_fraction": round(gc / length, 6) if length else "",
        "n_fraction": round(n_count / length, 6) if length else "",
        "cpg_cytosines": cpg,
        "chg_cytosines": chg,
        "chh_cytosines": chh,
        "ambiguous_cytosine_contexts": ambiguous_context,
    }


def parse_gtf_attributes(attr_text):
    attrs = {}

    for match in re.finditer(r'(\S+)\s+"([^"]*)"', attr_text):
        attrs[match.group(1)] = match.group(2)

    if not attrs:
        for field in attr_text.split(";"):
            field = field.strip()
            if not field:
                continue
            if "=" in field:
                key, value = field.split("=", 1)
                attrs[key.strip()] = value.strip().strip('"')
            elif " " in field:
                key, value = field.split(" ", 1)
                attrs[key.strip()] = value.strip().strip('"')

    return attrs


def parse_gtf(path, contig_lengths, issues):
    feature_rows = []
    feature_counts = Counter()
    gene_spans = {}
    genes_from_gene_features = set()

    if not path.exists():
        add_issue(issues, "ERROR", "gene_annotation", str(path), "Gene annotation GTF file does not exist")
        return feature_rows, [], feature_counts

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n")

                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) != 9:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_annotation",
                        f"line_{line_number}",
                        "GTF row does not have 9 columns",
                    )
                    continue

                seqname, source, feature, start, end, score, strand, frame, attributes = parts

                try:
                    start_i = int(start)
                    end_i = int(end)
                except ValueError:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_annotation",
                        f"line_{line_number}",
                        "GTF start/end coordinates are not integers",
                    )
                    continue

                attrs = parse_gtf_attributes(attributes)
                gene_id = attrs.get("gene_id", attrs.get("gene", attrs.get("ID", "")))
                gene_name = attrs.get("gene_name", attrs.get("Name", gene_id))
                transcript_id = attrs.get("transcript_id", attrs.get("transcript", ""))

                if seqname not in contig_lengths:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_annotation",
                        f"line_{line_number}",
                        f"Annotation contig '{seqname}' is not present in the genome FASTA",
                    )
                else:
                    if start_i < 1 or end_i > contig_lengths[seqname] or start_i > end_i:
                        add_issue(
                            issues,
                            "WARNING",
                            "gene_annotation",
                            f"line_{line_number}",
                            "Annotation coordinates are outside the FASTA contig bounds",
                        )

                if feature in {"gene", "transcript", "exon", "CDS"} and not gene_id:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_annotation",
                        f"line_{line_number}",
                        f"{feature} feature has no gene_id attribute",
                    )

                feature_counts[feature] += 1

                feature_rows.append({
                    "contig": seqname,
                    "source": source,
                    "feature": feature,
                    "start": start_i,
                    "end": end_i,
                    "strand": strand,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "transcript_id": transcript_id,
                })

                if gene_id:
                    if gene_id not in gene_spans:
                        gene_spans[gene_id] = {
                            "gene_id": gene_id,
                            "gene_name": gene_name,
                            "contig": seqname,
                            "start": start_i,
                            "end": end_i,
                            "strand": strand,
                            "feature_sources": set([feature]),
                            "transcript_count": set(),
                            "exon_count": 0,
                        }
                    else:
                        gene_spans[gene_id]["start"] = min(gene_spans[gene_id]["start"], start_i)
                        gene_spans[gene_id]["end"] = max(gene_spans[gene_id]["end"], end_i)
                        gene_spans[gene_id]["feature_sources"].add(feature)

                    if gene_name:
                        gene_spans[gene_id]["gene_name"] = gene_name

                    if transcript_id:
                        gene_spans[gene_id]["transcript_count"].add(transcript_id)

                    if feature == "exon":
                        gene_spans[gene_id]["exon_count"] += 1

                    if feature == "gene":
                        genes_from_gene_features.add(gene_id)

    except Exception as exc:
        add_issue(issues, "ERROR", "gene_annotation", str(path), f"Could not read GTF: {exc}")

    gene_rows = []
    for gene_id, row in gene_spans.items():
        gene_rows.append({
            "gene_id": gene_id,
            "gene_name": row["gene_name"],
            "contig": row["contig"],
            "start": row["start"],
            "end": row["end"],
            "strand": row["strand"],
            "length": row["end"] - row["start"] + 1,
            "transcript_count": len(row["transcript_count"]),
            "exon_count": row["exon_count"],
            "derived_from_features": ",".join(sorted(row["feature_sources"])),
        })

    gene_rows.sort(key=lambda row: (row["contig"], int(row["start"]), row["gene_id"]))

    if not feature_rows:
        add_issue(issues, "ERROR", "gene_annotation", str(path), "No annotation features found")

    if not gene_rows:
        add_issue(issues, "ERROR", "gene_annotation", str(path), "No genes could be derived from the annotation")

    if feature_rows and not genes_from_gene_features:
        add_issue(
            issues,
            "WARNING",
            "gene_annotation",
            str(path),
            "No explicit gene features found; gene spans were derived from transcript/exon features",
        )

    return feature_rows, gene_rows, feature_counts


def parse_gmt(path, annotated_gene_ids, annotated_gene_names, issues):
    gene_set_rows = []
    membership_rows = []

    if not path.exists():
        add_issue(issues, "WARNING", "gene_sets", str(path), "Gene-set file does not exist")
        return gene_set_rows, membership_rows

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n")
                if not line:
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_sets",
                        f"line_{line_number}",
                        "GMT row has fewer than three columns",
                    )
                    continue

                gene_set = parts[0].strip()
                description = parts[1].strip()
                members = [member.strip() for member in parts[2:] if member.strip()]
                unique_members = sorted(set(members))

                overlap_ids = sorted(set(unique_members) & annotated_gene_ids)
                overlap_names = sorted(set(unique_members) & annotated_gene_names)
                overlap_total = sorted(set(overlap_ids + overlap_names))

                gene_set_rows.append({
                    "gene_set": gene_set,
                    "description": description,
                    "member_count": len(unique_members),
                    "overlap_with_annotation": len(overlap_total),
                    "overlap_fraction": round(len(overlap_total) / len(unique_members), 6) if unique_members else "",
                })

                for member in unique_members:
                    membership_rows.append({
                        "gene_set": gene_set,
                        "gene": member,
                        "present_in_annotation": "yes" if member in annotated_gene_ids or member in annotated_gene_names else "no",
                    })

                if len(overlap_total) == 0:
                    add_issue(
                        issues,
                        "WARNING",
                        "gene_sets",
                        gene_set,
                        "Gene set has no overlap with annotation gene IDs or names",
                    )

    except Exception as exc:
        add_issue(issues, "ERROR", "gene_sets", str(path), f"Could not read GMT file: {exc}")

    return gene_set_rows, membership_rows


inputs = read_input_json()

genome_fasta = Path(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"))
gene_annotation = Path(get_input_value(inputs, "GENE_ANNOTATION", "input/reference/annotation.gtf"))
gene_sets = Path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))

issues = []

contig_rows, genome_sequences = parse_fasta(genome_fasta, issues)
contig_lengths = {row["contig"]: int(row["length"]) for row in contig_rows}

feature_rows, gene_rows, feature_counts = parse_gtf(gene_annotation, contig_lengths, issues)

annotated_gene_ids = {row["gene_id"] for row in gene_rows if row.get("gene_id")}
annotated_gene_names = {row["gene_name"] for row in gene_rows if row.get("gene_name")}
gene_set_rows, membership_rows = parse_gmt(gene_sets, annotated_gene_ids, annotated_gene_names, issues)

total_bases = sum(int(row["length"]) for row in contig_rows)
total_gc = sum(int(row["G"]) + int(row["C"]) for row in contig_rows)
total_n = sum(int(row["N"]) for row in contig_rows)
total_cpg = sum(int(row["cpg_cytosines"]) for row in contig_rows)
total_chg = sum(int(row["chg_cytosines"]) for row in contig_rows)
total_chh = sum(int(row["chh_cytosines"]) for row in contig_rows)
total_ambiguous_context = sum(int(row["ambiguous_cytosine_contexts"]) for row in contig_rows)

feature_summary_rows = [
    {"feature": feature, "count": count}
    for feature, count in sorted(feature_counts.items())
]

context_summary_rows = [
    {"context": "CpG", "cytosine_count": total_cpg},
    {"context": "CHG", "cytosine_count": total_chg},
    {"context": "CHH", "cytosine_count": total_chh},
    {"context": "ambiguous", "cytosine_count": total_ambiguous_context},
]

if total_bases > 0:
    if total_cpg == 0:
        add_issue(issues, "WARNING", "genome_fasta", str(genome_fasta), "No CpG contexts detected")
    if (total_chg + total_chh) == 0:
        add_issue(issues, "WARNING", "genome_fasta", str(genome_fasta), "No non-CpG cytosine contexts detected")

annotation_contigs = {row["contig"] for row in feature_rows}
fasta_contigs = set(contig_lengths)

missing_annotation_contigs = sorted(annotation_contigs - fasta_contigs)
unused_fasta_contigs = sorted(fasta_contigs - annotation_contigs)

if missing_annotation_contigs:
    add_issue(
        issues,
        "WARNING",
        "reference_compatibility",
        "annotation_vs_fasta",
        "Annotation contains contigs absent from FASTA: " + ", ".join(missing_annotation_contigs[:20]),
    )

if unused_fasta_contigs:
    add_issue(
        issues,
        "WARNING",
        "reference_compatibility",
        "annotation_vs_fasta",
        "FASTA contains contigs without annotation: " + ", ".join(unused_fasta_contigs[:20]),
    )

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else "WARNING" if warning_count else "PASS"

write_tsv(
    OUTDIR / "contig_summary.tsv",
    contig_rows,
    [
        "contig",
        "description",
        "length",
        "A",
        "C",
        "G",
        "T",
        "N",
        "other_bases",
        "gc_fraction",
        "n_fraction",
        "cpg_cytosines",
        "chg_cytosines",
        "chh_cytosines",
        "ambiguous_cytosine_contexts",
    ],
)

write_tsv(
    OUTDIR / "cytosine_context_summary.tsv",
    context_summary_rows,
    ["context", "cytosine_count"],
)

write_tsv(
    OUTDIR / "annotation_feature_summary.tsv",
    feature_summary_rows,
    ["feature", "count"],
)

write_tsv(
    OUTDIR / "gene_annotation.tsv",
    gene_rows,
    [
        "gene_id",
        "gene_name",
        "contig",
        "start",
        "end",
        "strand",
        "length",
        "transcript_count",
        "exon_count",
        "derived_from_features",
    ],
)

write_tsv(
    OUTDIR / "gene_sets_summary.tsv",
    gene_set_rows,
    ["gene_set", "description", "member_count", "overlap_with_annotation", "overlap_fraction"],
)

write_tsv(
    OUTDIR / "gene_set_membership.tsv",
    membership_rows,
    ["gene_set", "gene", "present_in_annotation"],
)

write_csv(
    OUTDIR / "reference_issues.csv",
    issues,
    ["severity", "section", "item", "message"],
)

reference_summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "genome_fasta", "value": str(genome_fasta)},
    {"metric": "gene_annotation", "value": str(gene_annotation)},
    {"metric": "gene_sets", "value": str(gene_sets)},
    {"metric": "contigs", "value": len(contig_rows)},
    {"metric": "total_bases", "value": total_bases},
    {"metric": "gc_fraction", "value": round(total_gc / total_bases, 6) if total_bases else ""},
    {"metric": "n_fraction", "value": round(total_n / total_bases, 6) if total_bases else ""},
    {"metric": "cpg_cytosines", "value": total_cpg},
    {"metric": "chg_cytosines", "value": total_chg},
    {"metric": "chh_cytosines", "value": total_chh},
    {"metric": "annotation_features", "value": len(feature_rows)},
    {"metric": "genes", "value": len(gene_rows)},
    {"metric": "gene_sets", "value": len(gene_set_rows)},
    {"metric": "warnings", "value": warning_count},
    {"metric": "errors", "value": error_count},
]

write_tsv(
    OUTDIR / "reference_summary.tsv",
    reference_summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": status,
    "genome_fasta": str(genome_fasta),
    "gene_annotation": str(gene_annotation),
    "gene_sets": str(gene_sets),
    "contig_count": len(contig_rows),
    "total_bases": total_bases,
    "gc_fraction": round(total_gc / total_bases, 6) if total_bases else None,
    "gene_count": len(gene_rows),
    "feature_count": len(feature_rows),
    "gene_set_count": len(gene_set_rows),
    "cytosine_contexts": {
        "CpG": total_cpg,
        "CHG": total_chg,
        "CHH": total_chh,
        "ambiguous": total_ambiguous_context,
    },
    "outputs": {
        "reference_summary": str(OUTDIR / "reference_summary.tsv"),
        "contig_summary": str(OUTDIR / "contig_summary.tsv"),
        "cytosine_context_summary": str(OUTDIR / "cytosine_context_summary.tsv"),
        "annotation_feature_summary": str(OUTDIR / "annotation_feature_summary.tsv"),
        "gene_annotation": str(OUTDIR / "gene_annotation.tsv"),
        "gene_sets_summary": str(OUTDIR / "gene_sets_summary.tsv"),
        "gene_set_membership": str(OUTDIR / "gene_set_membership.tsv"),
        "issues": str(OUTDIR / "reference_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "reference_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

contig_table_rows = []
for row in contig_rows:
    contig_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['contig']))}</td>"
        f"<td>{html.escape(str(row['length']))}</td>"
        f"<td>{html.escape(str(row['gc_fraction']))}</td>"
        f"<td>{html.escape(str(row['n_fraction']))}</td>"
        f"<td>{html.escape(str(row['cpg_cytosines']))}</td>"
        f"<td>{html.escape(str(row['chg_cytosines']))}</td>"
        f"<td>{html.escape(str(row['chh_cytosines']))}</td>"
        "</tr>"
    )

feature_table_rows = []
for row in feature_summary_rows:
    feature_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['feature']))}</td>"
        f"<td>{html.escape(str(row['count']))}</td>"
        "</tr>"
    )

if not feature_table_rows:
    feature_table_rows.append("<tr><td colspan=\"2\">No annotation features available.</td></tr>")

gene_set_table_rows = []
for row in gene_set_rows:
    gene_set_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['gene_set']))}</td>"
        f"<td>{html.escape(str(row['member_count']))}</td>"
        f"<td>{html.escape(str(row['overlap_with_annotation']))}</td>"
        f"<td>{html.escape(str(row['overlap_fraction']))}</td>"
        "</tr>"
    )

if not gene_set_table_rows:
    gene_set_table_rows.append("<tr><td colspan=\"4\">No gene sets available.</td></tr>")

issue_table_rows = []
for issue in issues:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(issue['severity'])}</td>"
        f"<td>{html.escape(issue['section'])}</td>"
        f"<td>{html.escape(issue['item'])}</td>"
        f"<td>{html.escape(issue['message'])}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"4\">No reference issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq reference genome check</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; width: 100%; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>BS-seq reference genome check</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Genome FASTA: <code>{html.escape(str(genome_fasta))}</code></li>
    <li>Gene annotation: <code>{html.escape(str(gene_annotation))}</code></li>
    <li>Gene sets: <code>{html.escape(str(gene_sets))}</code></li>
    <li>Contigs: <code>{len(contig_rows)}</code></li>
    <li>Total bases: <code>{total_bases}</code></li>
    <li>Genes: <code>{len(gene_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Contigs</h2>
  <table>
    <thead>
      <tr>
        <th>Contig</th>
        <th>Length</th>
        <th>GC fraction</th>
        <th>N fraction</th>
        <th>CpG cytosines</th>
        <th>CHG cytosines</th>
        <th>CHH cytosines</th>
      </tr>
    </thead>
    <tbody>
      {''.join(contig_table_rows)}
    </tbody>
  </table>

  <h2>Annotation features</h2>
  <table>
    <thead>
      <tr>
        <th>Feature</th>
        <th>Count</th>
      </tr>
    </thead>
    <tbody>
      {''.join(feature_table_rows)}
    </tbody>
  </table>

  <h2>Gene sets</h2>
  <table>
    <thead>
      <tr>
        <th>Gene set</th>
        <th>Members</th>
        <th>Overlap with annotation</th>
        <th>Overlap fraction</th>
      </tr>
    </thead>
    <tbody>
      {''.join(gene_set_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Section</th>
        <th>Item</th>
        <th>Message</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output files</h2>
  <ul>
    <li><a href="reference_manifest.json">reference_manifest.json</a></li>
    <li><a href="reference_summary.tsv">reference_summary.tsv</a></li>
    <li><a href="contig_summary.tsv">contig_summary.tsv</a></li>
    <li><a href="cytosine_context_summary.tsv">cytosine_context_summary.tsv</a></li>
    <li><a href="annotation_feature_summary.tsv">annotation_feature_summary.tsv</a></li>
    <li><a href="gene_annotation.tsv">gene_annotation.tsv</a></li>
    <li><a href="gene_sets_summary.tsv">gene_sets_summary.tsv</a></li>
    <li><a href="gene_set_membership.tsv">gene_set_membership.tsv</a></li>
    <li><a href="reference_issues.csv">reference_issues.csv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq reference genome check complete.")
print(f"Status: {status}")
print(f"Contigs: {len(contig_rows)}")
print(f"Total bases: {total_bases}")
print(f"Genes: {len(gene_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Reference genome check failed. See {OUTDIR / 'reference_issues.csv'}")