#!/usr/bin/env python3
# language: python

import csv
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("check_sarscov2_reference_resources")
OUTDIR.mkdir(parents=True, exist_ok=True)

REFERENCE_FASTA_SUMMARY = OUTDIR / "reference_fasta_summary.tsv"
ANNOTATION_FEATURES = OUTDIR / "annotation_features.tsv"
GENE_MODEL_SUMMARY = OUTDIR / "gene_model_summary.tsv"
PRIMER_MANIFEST = OUTDIR / "primer_manifest.tsv"
PRIMER_POOL_SUMMARY = OUTDIR / "primer_pool_summary.tsv"
TRACKED_MUTATION_SITES = OUTDIR / "tracked_mutation_sites.tsv"
SIGNATURE_MUTATIONS_OUT = OUTDIR / "signature_mutations.tsv"
LINEAGE_SIGNATURE_SUMMARY = OUTDIR / "lineage_signature_summary.tsv"
TAXONOMY_MARKER_SUMMARY = OUTDIR / "taxonomy_marker_summary.tsv"
RESOURCE_ISSUES = OUTDIR / "resource_issues.csv"
RESOURCE_MANIFEST = OUTDIR / "resource_manifest.json"
REPORT_HTML = OUTDIR / "report.html"


def input_value(inputs, keys, default=None):
    for key in keys:
        if key in inputs:
            value = inputs[key]
            if isinstance(value, dict):
                for nested in ("value", "path", "input", "default"):
                    if nested in value:
                        return value[nested]
                return default
            return value
    return default


def load_inputs():
    for path in [Path("validate_sarscov2_inputs/resolved_inputs.json"), Path("input.json")]:
        if path.exists():
            with path.open("r", encoding="utf-8") as fh:
                data = json.load(fh)

            if isinstance(data, dict):
                for wrapper in ("inputs", "resolved_inputs", "input"):
                    if isinstance(data.get(wrapper), dict):
                        return data[wrapper]
                return data

    raise SystemExit("No input configuration found. Expected input.json or validate_sarscov2_inputs/resolved_inputs.json")


def resolve_path(value):
    path = Path(str(value))
    return path


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_fasta(path):
    records = []
    current_name = None
    current_desc = ""
    seq_parts = []

    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current_name is not None:
                    records.append({
                        "name": current_name,
                        "description": current_desc,
                        "sequence": "".join(seq_parts).upper(),
                    })

                header = line[1:].strip()
                parts = header.split(None, 1)
                current_name = parts[0]
                current_desc = parts[1] if len(parts) > 1 else ""
                seq_parts = []
            else:
                if current_name is None:
                    raise ValueError(f"Sequence data found before FASTA header at line {line_number}")
                seq_parts.append(line)

    if current_name is not None:
        records.append({
            "name": current_name,
            "description": current_desc,
            "sequence": "".join(seq_parts).upper(),
        })

    return records


def parse_gff_attributes(value):
    attrs = {}
    for item in value.split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            attrs[key] = val
        elif " " in item:
            key, val = item.split(" ", 1)
            attrs[key] = val.strip('"')
    return attrs


def read_gff3(path):
    rows = []
    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                raise ValueError(f"GFF3 line {line_number} does not have 9 columns")

            attrs = parse_gff_attributes(parts[8])
            start = int(parts[3])
            end = int(parts[4])

            rows.append({
                "seqid": parts[0],
                "source": parts[1],
                "type": parts[2],
                "start": start,
                "end": end,
                "score": parts[5],
                "strand": parts[6],
                "phase": parts[7],
                "id": attrs.get("ID", ""),
                "parent": attrs.get("Parent", ""),
                "gene": attrs.get("gene", attrs.get("Name", "")),
                "name": attrs.get("Name", attrs.get("gene", "")),
                "product": attrs.get("product", ""),
                "attributes": parts[8],
            })

    return rows


def read_bed(path, expected_min_cols=3):
    rows = []
    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue

            parts = line.split("\t")
            if len(parts) < expected_min_cols:
                parts = line.split()

            if len(parts) < expected_min_cols:
                raise ValueError(f"BED line {line_number} has fewer than {expected_min_cols} columns")

            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])

            rows.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "name": parts[3] if len(parts) > 3 else "",
                "score": parts[4] if len(parts) > 4 else "",
                "strand": parts[5] if len(parts) > 5 else "",
                "source_line": line_number,
            })

    return rows


def read_delimited(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        delimiter = "\t" if "\t" in sample and sample.count("\t") >= sample.count(",") else ","
        reader = csv.DictReader(fh, delimiter=delimiter)
        rows = [dict(row) for row in reader if any((value or "").strip() for value in row.values())]
        return rows, reader.fieldnames or []


def gc_fraction(seq):
    if not seq:
        return ""
    gc = seq.count("G") + seq.count("C")
    return round(gc / len(seq), 5)


def write_report(status, summary_rows, issues):
    issue_rows = []
    for issue in issues[:300]:
        issue_rows.append(
            "<tr>"
            f"<td>{html.escape(issue['severity'])}</td>"
            f"<td>{html.escape(issue['resource'])}</td>"
            f"<td>{html.escape(issue['record'])}</td>"
            f"<td>{html.escape(issue['issue'])}</td>"
            "</tr>"
        )

    summary_html = []
    for row in summary_rows:
        summary_html.append(
            "<tr>"
            f"<td>{html.escape(str(row['resource']))}</td>"
            f"<td>{html.escape(str(row['metric']))}</td>"
            f"<td>{html.escape(str(row['value']))}</td>"
            "</tr>"
        )

    html_text = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 reference resource check</title>
</head>
<body>
  <h1>SARS-CoV-2 reference resource check</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr><th>Resource</th><th>Metric</th><th>Value</th></tr>
    {''.join(summary_html)}
  </table>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <tr><th>Severity</th><th>Resource</th><th>Record</th><th>Issue</th></tr>
    {''.join(issue_rows)}
  </table>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="reference_fasta_summary.tsv">reference_fasta_summary.tsv</a></li>
    <li><a href="annotation_features.tsv">annotation_features.tsv</a></li>
    <li><a href="gene_model_summary.tsv">gene_model_summary.tsv</a></li>
    <li><a href="primer_manifest.tsv">primer_manifest.tsv</a></li>
    <li><a href="primer_pool_summary.tsv">primer_pool_summary.tsv</a></li>
    <li><a href="tracked_mutation_sites.tsv">tracked_mutation_sites.tsv</a></li>
    <li><a href="signature_mutations.tsv">signature_mutations.tsv</a></li>
    <li><a href="lineage_signature_summary.tsv">lineage_signature_summary.tsv</a></li>
    <li><a href="taxonomy_marker_summary.tsv">taxonomy_marker_summary.tsv</a></li>
    <li><a href="resource_issues.csv">resource_issues.csv</a></li>
    <li><a href="resource_manifest.json">resource_manifest.json</a></li>
  </ul>
</body>
</html>
"""
    REPORT_HTML.write_text(html_text, encoding="utf-8")


inputs = load_inputs()

reference_fasta = resolve_path(input_value(inputs, ["REFERENCE_FASTA"], "input/reference/NC_045512.2.fasta"))
annotation_gff = resolve_path(input_value(inputs, ["GENOME_ANNOTATION_GFF", "ANNOTATION_GFF"], "input/reference/NC_045512.2.annotation.gff3"))
primer_bed = resolve_path(input_value(inputs, ["ARTIC_PRIMER_BED", "PRIMER_BED"], "input/reference/nCoV-2019_NCref.bed"))
tracked_mutation_bed = resolve_path(input_value(inputs, ["TRACKED_MUTATION_BED"], "input/reference/tracked_mutation_sites.bed"))
signature_mutations = resolve_path(input_value(inputs, ["SIGNATURE_MUTATIONS"], "input/reference/signature_mutations.tsv"))
lineage_definitions = resolve_path(input_value(inputs, ["LINEAGE_DEFINITIONS"], "input/reference/lineage_definitions.tsv"))
taxonomy_markers = resolve_path(input_value(inputs, ["TAXONOMY_MARKERS_FASTA"], "input/reference/unaligned_taxonomy_markers.fasta"))

required_paths = {
    "REFERENCE_FASTA": reference_fasta,
    "GENOME_ANNOTATION_GFF": annotation_gff,
    "ARTIC_PRIMER_BED": primer_bed,
    "TRACKED_MUTATION_BED": tracked_mutation_bed,
    "SIGNATURE_MUTATIONS": signature_mutations,
    "LINEAGE_DEFINITIONS": lineage_definitions,
    "TAXONOMY_MARKERS_FASTA": taxonomy_markers,
}

issues = []

for resource_name, path in required_paths.items():
    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "resource": resource_name,
            "record": str(path),
            "issue": "Required resource file does not exist",
        })

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(RESOURCE_ISSUES, issues, ["severity", "resource", "record", "issue"])
    raise SystemExit(f"Required SARS-CoV-2 resource files are missing. See {RESOURCE_ISSUES}")

# FASTA
fasta_records = read_fasta(reference_fasta)
fasta_rows = []
reference_contigs = {}

for record in fasta_records:
    seq = record["sequence"]
    reference_contigs[record["name"]] = len(seq)

    allowed = set("ACGTN")
    invalid = sorted(set(seq) - allowed)
    if invalid:
        issues.append({
            "severity": "WARNING",
            "resource": "REFERENCE_FASTA",
            "record": record["name"],
            "issue": f"Reference contains non-ACGTN bases: {''.join(invalid)}",
        })

    fasta_rows.append({
        "contig": record["name"],
        "description": record["description"],
        "length": len(seq),
        "gc_fraction": gc_fraction(seq),
        "n_count": seq.count("N"),
    })

if len(fasta_rows) != 1:
    issues.append({
        "severity": "WARNING",
        "resource": "REFERENCE_FASTA",
        "record": str(reference_fasta),
        "issue": f"Expected one SARS-CoV-2 reference contig, found {len(fasta_rows)}",
    })

write_tsv(
    REFERENCE_FASTA_SUMMARY,
    fasta_rows,
    ["contig", "description", "length", "gc_fraction", "n_count"],
)

# GFF3
gff_rows = read_gff3(annotation_gff)
feature_rows = []

for row in gff_rows:
    if row["seqid"] not in reference_contigs:
        issues.append({
            "severity": "ERROR",
            "resource": "GENOME_ANNOTATION_GFF",
            "record": row["id"] or row["gene"] or f"{row['seqid']}:{row['start']}-{row['end']}",
            "issue": "Feature contig is not present in reference FASTA",
        })

    elif row["start"] < 1 or row["end"] > reference_contigs[row["seqid"]] or row["start"] > row["end"]:
        issues.append({
            "severity": "ERROR",
            "resource": "GENOME_ANNOTATION_GFF",
            "record": row["id"] or row["gene"] or f"{row['seqid']}:{row['start']}-{row['end']}",
            "issue": "Feature coordinates are outside reference bounds or invalid",
        })

    feature_rows.append({
        "seqid": row["seqid"],
        "type": row["type"],
        "start": row["start"],
        "end": row["end"],
        "strand": row["strand"],
        "id": row["id"],
        "parent": row["parent"],
        "gene": row["gene"],
        "name": row["name"],
        "product": row["product"],
    })

write_tsv(
    ANNOTATION_FEATURES,
    feature_rows,
    ["seqid", "type", "start", "end", "strand", "id", "parent", "gene", "name", "product"],
)

gene_rows = []
features_by_gene = defaultdict(list)

for row in gff_rows:
    gene_name = row["gene"] or row["name"] or row["id"]
    if gene_name:
        features_by_gene[gene_name].append(row)

for gene_name, rows in sorted(features_by_gene.items()):
    gene_rows.append({
        "gene": gene_name,
        "feature_count": len(rows),
        "feature_types": ";".join(sorted(set(row["type"] for row in rows))),
        "start": min(row["start"] for row in rows),
        "end": max(row["end"] for row in rows),
        "length": max(row["end"] for row in rows) - min(row["start"] for row in rows) + 1,
    })

write_tsv(
    GENE_MODEL_SUMMARY,
    gene_rows,
    ["gene", "feature_count", "feature_types", "start", "end", "length"],
)

# Primer BED
primer_rows = read_bed(primer_bed, expected_min_cols=3)
primer_manifest_rows = []
pool_counter = Counter()

for row in primer_rows:
    chrom = row["chrom"]
    start = row["start"]
    end = row["end"]

    if chrom not in reference_contigs:
        issues.append({
            "severity": "ERROR",
            "resource": "ARTIC_PRIMER_BED",
            "record": row["name"] or f"{chrom}:{start}-{end}",
            "issue": "Primer contig is not present in reference FASTA",
        })
    elif start < 0 or end > reference_contigs[chrom] or start >= end:
        issues.append({
            "severity": "ERROR",
            "resource": "ARTIC_PRIMER_BED",
            "record": row["name"] or f"{chrom}:{start}-{end}",
            "issue": "Primer coordinates are outside reference bounds or invalid",
        })

    pool = row["score"] or "unassigned"
    pool_counter[pool] += 1

    primer_manifest_rows.append({
        "contig": chrom,
        "start_0based": start,
        "end_0based": end,
        "primer_name": row["name"],
        "pool": pool,
        "strand": row["strand"],
        "length": end - start,
    })

write_tsv(
    PRIMER_MANIFEST,
    primer_manifest_rows,
    ["contig", "start_0based", "end_0based", "primer_name", "pool", "strand", "length"],
)

primer_pool_rows = [
    {"pool": pool, "primer_count": count}
    for pool, count in sorted(pool_counter.items())
]

write_tsv(PRIMER_POOL_SUMMARY, primer_pool_rows, ["pool", "primer_count"])

# Tracked mutation BED
tracked_rows = read_bed(tracked_mutation_bed, expected_min_cols=3)
tracked_out_rows = []

for row in tracked_rows:
    chrom = row["chrom"]
    start = row["start"]
    end = row["end"]
    mutation_id = row["name"].split("|", 1)[0] if row["name"] else ""

    if chrom not in reference_contigs:
        issues.append({
            "severity": "ERROR",
            "resource": "TRACKED_MUTATION_BED",
            "record": row["name"] or f"{chrom}:{start}-{end}",
            "issue": "Tracked mutation contig is not present in reference FASTA",
        })
    elif start < 0 or end > reference_contigs[chrom] or start >= end:
        issues.append({
            "severity": "ERROR",
            "resource": "TRACKED_MUTATION_BED",
            "record": row["name"] or f"{chrom}:{start}-{end}",
            "issue": "Tracked mutation coordinates are outside reference bounds or invalid",
        })

    tracked_out_rows.append({
        "contig": chrom,
        "start_0based": start,
        "end_0based": end,
        "position_1based": start + 1,
        "mutation_id": mutation_id,
        "label": row["name"],
    })

write_tsv(
    TRACKED_MUTATION_SITES,
    tracked_out_rows,
    ["contig", "start_0based", "end_0based", "position_1based", "mutation_id", "label"],
)

# Signature mutation table
signature_rows, signature_fields = read_delimited(signature_mutations)
required_signature_cols = {
    "lineage",
    "mutation_id",
    "genome_position",
    "ref",
    "alt",
    "gene",
    "protein_change",
    "signature_weight",
}

missing_signature_cols = required_signature_cols - set(signature_fields)
if missing_signature_cols:
    issues.append({
        "severity": "ERROR",
        "resource": "SIGNATURE_MUTATIONS",
        "record": str(signature_mutations),
        "issue": "Missing columns: " + ", ".join(sorted(missing_signature_cols)),
    })

clean_signature_rows = []
signature_by_lineage = defaultdict(list)

for row in signature_rows:
    lineage = (row.get("lineage") or "").strip()
    mutation_id = (row.get("mutation_id") or "").strip()

    try:
        position = int(row.get("genome_position", ""))
    except ValueError:
        position = None

    try:
        weight = float(row.get("signature_weight", "1"))
    except ValueError:
        weight = None

    if not lineage or not mutation_id:
        issues.append({
            "severity": "ERROR",
            "resource": "SIGNATURE_MUTATIONS",
            "record": mutation_id or "unknown",
            "issue": "Signature mutation has empty lineage or mutation_id",
        })

    if position is None or position < 1 or position > max(reference_contigs.values()):
        issues.append({
            "severity": "ERROR",
            "resource": "SIGNATURE_MUTATIONS",
            "record": mutation_id or "unknown",
            "issue": "Signature mutation genome_position is invalid or outside reference bounds",
        })

    if weight is None or weight <= 0:
        issues.append({
            "severity": "WARNING",
            "resource": "SIGNATURE_MUTATIONS",
            "record": mutation_id or "unknown",
            "issue": "Signature weight is missing, invalid, or non-positive",
        })

    clean_row = {
        "lineage": lineage,
        "mutation_id": mutation_id,
        "genome_position": position if position is not None else "",
        "ref": (row.get("ref") or "").strip().upper(),
        "alt": (row.get("alt") or "").strip().upper(),
        "gene": (row.get("gene") or "").strip(),
        "protein_change": (row.get("protein_change") or "").strip(),
        "signature_weight": weight if weight is not None else "",
    }

    clean_signature_rows.append(clean_row)
    if lineage:
        signature_by_lineage[lineage].append(clean_row)

write_tsv(
    SIGNATURE_MUTATIONS_OUT,
    clean_signature_rows,
    [
        "lineage",
        "mutation_id",
        "genome_position",
        "ref",
        "alt",
        "gene",
        "protein_change",
        "signature_weight",
    ],
)

# Lineage definitions
lineage_rows, lineage_fields = read_delimited(lineage_definitions)
required_lineage_cols = {"lineage", "description", "signature_mutations"}
missing_lineage_cols = required_lineage_cols - set(lineage_fields)

if missing_lineage_cols:
    issues.append({
        "severity": "ERROR",
        "resource": "LINEAGE_DEFINITIONS",
        "record": str(lineage_definitions),
        "issue": "Missing columns: " + ", ".join(sorted(missing_lineage_cols)),
    })

lineage_summary_rows = []
signature_mutation_ids = {row["mutation_id"] for row in clean_signature_rows if row["mutation_id"]}

for row in lineage_rows:
    lineage = (row.get("lineage") or "").strip()
    mutation_list = [
        value.strip()
        for value in (row.get("signature_mutations") or "").split(";")
        if value.strip()
    ]

    missing_from_signature_table = [
        mutation for mutation in mutation_list
        if mutation not in signature_mutation_ids
    ]

    if missing_from_signature_table:
        issues.append({
            "severity": "WARNING",
            "resource": "LINEAGE_DEFINITIONS",
            "record": lineage,
            "issue": "Lineage definition contains mutations absent from signature mutation table: "
            + ";".join(missing_from_signature_table),
        })

    lineage_summary_rows.append({
        "lineage": lineage,
        "description": (row.get("description") or "").strip(),
        "defined_signature_count": len(mutation_list),
        "signature_table_count": len(signature_by_lineage.get(lineage, [])),
        "signature_mutations": ";".join(mutation_list),
    })

write_tsv(
    LINEAGE_SIGNATURE_SUMMARY,
    lineage_summary_rows,
    [
        "lineage",
        "description",
        "defined_signature_count",
        "signature_table_count",
        "signature_mutations",
    ],
)

# Taxonomy marker FASTA
marker_records = read_fasta(taxonomy_markers)
marker_rows = []

for record in marker_records:
    seq = record["sequence"]

    marker_rows.append({
        "marker": record["name"],
        "description": record["description"],
        "length": len(seq),
        "gc_fraction": gc_fraction(seq),
        "n_count": seq.count("N"),
    })

    if len(seq) < 50:
        issues.append({
            "severity": "WARNING",
            "resource": "TAXONOMY_MARKERS_FASTA",
            "record": record["name"],
            "issue": "Marker sequence is shorter than 50 bp",
        })

write_tsv(
    TAXONOMY_MARKER_SUMMARY,
    marker_rows,
    ["marker", "description", "length", "gc_fraction", "n_count"],
)

summary_rows = [
    {"resource": "REFERENCE_FASTA", "metric": "contig_count", "value": len(fasta_rows)},
    {"resource": "REFERENCE_FASTA", "metric": "total_length", "value": sum(int(row["length"]) for row in fasta_rows)},
    {"resource": "GENOME_ANNOTATION_GFF", "metric": "feature_count", "value": len(feature_rows)},
    {"resource": "GENOME_ANNOTATION_GFF", "metric": "gene_count", "value": len(gene_rows)},
    {"resource": "ARTIC_PRIMER_BED", "metric": "primer_count", "value": len(primer_manifest_rows)},
    {"resource": "ARTIC_PRIMER_BED", "metric": "primer_pool_count", "value": len(primer_pool_rows)},
    {"resource": "TRACKED_MUTATION_BED", "metric": "tracked_site_count", "value": len(tracked_out_rows)},
    {"resource": "SIGNATURE_MUTATIONS", "metric": "signature_mutation_count", "value": len(clean_signature_rows)},
    {"resource": "LINEAGE_DEFINITIONS", "metric": "lineage_count", "value": len(lineage_summary_rows)},
    {"resource": "TAXONOMY_MARKERS_FASTA", "metric": "marker_count", "value": len(marker_rows)},
]

write_csv(
    RESOURCE_ISSUES,
    issues,
    ["severity", "resource", "record", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

manifest = {
    "status": status,
    "inputs": {
        "reference_fasta": str(reference_fasta),
        "genome_annotation_gff": str(annotation_gff),
        "artic_primer_bed": str(primer_bed),
        "tracked_mutation_bed": str(tracked_mutation_bed),
        "signature_mutations": str(signature_mutations),
        "lineage_definitions": str(lineage_definitions),
        "taxonomy_markers_fasta": str(taxonomy_markers),
    },
    "outputs": {
        "reference_fasta_summary": str(REFERENCE_FASTA_SUMMARY),
        "annotation_features": str(ANNOTATION_FEATURES),
        "gene_model_summary": str(GENE_MODEL_SUMMARY),
        "primer_manifest": str(PRIMER_MANIFEST),
        "primer_pool_summary": str(PRIMER_POOL_SUMMARY),
        "tracked_mutation_sites": str(TRACKED_MUTATION_SITES),
        "signature_mutations": str(SIGNATURE_MUTATIONS_OUT),
        "lineage_signature_summary": str(LINEAGE_SIGNATURE_SUMMARY),
        "taxonomy_marker_summary": str(TAXONOMY_MARKER_SUMMARY),
        "resource_issues": str(RESOURCE_ISSUES),
        "report": str(REPORT_HTML),
    },
    "summary": summary_rows,
    "warnings": warning_count,
    "errors": error_count,
}

with RESOURCE_MANIFEST.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

write_report(status, summary_rows, issues)

print("SARS-CoV-2 reference resource check complete.")
print(f"Status: {status}")
print(f"Reference contigs: {len(fasta_rows)}")
print(f"Annotated genes: {len(gene_rows)}")
print(f"Primers: {len(primer_manifest_rows)}")
print(f"Tracked mutation sites: {len(tracked_out_rows)}")
print(f"Signature mutations: {len(clean_signature_rows)}")
print(f"Lineages: {len(lineage_summary_rows)}")
print(f"Taxonomy markers: {len(marker_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 reference resource check failed. See {RESOURCE_ISSUES}")