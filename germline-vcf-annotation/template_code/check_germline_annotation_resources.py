#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("check_germline_annotation_resources")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATED_PATHS = Path("validate_germline_vcf_inputs/validated_paths.tsv")
INPUT_JSON = Path("input.json")

DEFAULTS = {
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION": "input/annotation/gene_annotation.gtf",
    "REGULATORY_REGIONS": "input/annotation/regulatory_regions.bed",
    "POPULATION_FREQUENCIES": "input/databases/population_frequencies.tsv",
    "CLINICAL_VARIANTS": "input/databases/clinical_variants.tsv",
    "DISEASE_GENES": "input/databases/disease_genes.tsv",
    "GENE_PANELS": "input/databases/gene_panels.tsv",
}


def get_input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    return value


def resolve_paths():
    paths = dict(DEFAULTS)

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        for key, default in DEFAULTS.items():
            paths[key] = get_input_value(data, key, default)

    if VALIDATED_PATHS.exists():
        with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                name = (row.get("name") or "").strip()
                path = (row.get("path") or "").strip()
                if name in DEFAULTS and path:
                    paths[name] = path

    return {key: Path(value) for key, value in paths.items()}


def add_issue(issues, severity, resource, item, message):
    issues.append({
        "severity": severity,
        "resource": resource,
        "item": item,
        "message": message,
    })


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path, resource_name, required_columns, issues):
    if not path.exists():
        add_issue(issues, "ERROR", resource_name, str(path), "Required resource file does not exist")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            add_issue(issues, "ERROR", resource_name, str(path), "Resource has no header")
            return [], []

        missing = sorted(set(required_columns) - set(reader.fieldnames))
        if missing:
            add_issue(issues, "ERROR", resource_name, str(path), "Missing columns: " + ", ".join(missing))

        rows = [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def parse_fasta(path, issues):
    rows = []
    if not path.exists():
        add_issue(issues, "ERROR", "GENOME_FASTA", str(path), "Genome FASTA does not exist")
        return rows

    current = None
    length = 0
    gc = 0
    non_acgt = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    rows.append({
                        "contig": current,
                        "length": length,
                        "gc_fraction": round(gc / length, 5) if length else 0,
                        "non_acgt_bases": non_acgt,
                    })
                current = line[1:].split()[0]
                length = 0
                gc = 0
                non_acgt = 0
                continue

            seq = line.upper()
            length += len(seq)
            gc += seq.count("G") + seq.count("C")
            non_acgt += sum(1 for base in seq if base not in {"A", "C", "G", "T", "N"})

    if current is not None:
        rows.append({
            "contig": current,
            "length": length,
            "gc_fraction": round(gc / length, 5) if length else 0,
            "non_acgt_bases": non_acgt,
        })

    if not rows:
        add_issue(issues, "ERROR", "GENOME_FASTA", str(path), "No FASTA contigs found")

    for row in rows:
        if int(row["non_acgt_bases"]) > 0:
            add_issue(issues, "WARNING", "GENOME_FASTA", row["contig"], "Contig contains non-ACGTN bases")

    return rows


def parse_gtf_attributes(text):
    attrs = {}
    for key, value in re.findall(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"', text):
        attrs[key] = value
    return attrs


def parse_gtf(path, fasta_contigs, issues):
    feature_counts = Counter()
    gene_by_id = {}
    transcript_ids = set()
    gene_names = set()
    contigs = set()
    rows_by_gene = defaultdict(lambda: {
        "gene_id": "",
        "gene_name": "",
        "contig": "",
        "start": "",
        "end": "",
        "strand": "",
        "gene_biotype": "",
        "transcript_count": 0,
        "exon_count": 0,
    })

    if not path.exists():
        add_issue(issues, "ERROR", "GENE_ANNOTATION", str(path), "GTF file does not exist")
        return [], []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 9:
                add_issue(issues, "WARNING", "GENE_ANNOTATION", f"line_{line_number}", "GTF row does not have 9 columns")
                continue

            chrom, source, feature, start, end, score, strand, frame, attrs_text = parts
            attrs = parse_gtf_attributes(attrs_text)
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            transcript_id = attrs.get("transcript_id", "")
            contigs.add(chrom)
            feature_counts[feature] += 1

            if fasta_contigs and chrom not in fasta_contigs:
                add_issue(issues, "WARNING", "GENE_ANNOTATION", chrom, "GTF contig is not present in genome FASTA")

            if feature in {"gene", "transcript", "exon"} and not gene_id:
                add_issue(issues, "WARNING", "GENE_ANNOTATION", f"line_{line_number}", "Feature is missing gene_id")

            if gene_id:
                row = rows_by_gene[gene_id]
                row["gene_id"] = gene_id
                row["gene_name"] = gene_name
                row["contig"] = row["contig"] or chrom
                row["start"] = row["start"] or start
                row["end"] = end
                row["strand"] = row["strand"] or strand
                row["gene_biotype"] = attrs.get("gene_biotype", attrs.get("transcript_biotype", row["gene_biotype"]))
                gene_names.add(gene_name)
                gene_by_id[gene_id] = gene_name

                if feature == "transcript" and transcript_id:
                    transcript_ids.add(transcript_id)
                    row["transcript_count"] += 1
                if feature == "exon":
                    row["exon_count"] += 1

    feature_rows = [
        {"feature_type": key, "count": value}
        for key, value in sorted(feature_counts.items())
    ]
    gene_rows = sorted(rows_by_gene.values(), key=lambda row: (row["contig"], int(row["start"] or 0), row["gene_name"]))

    if not gene_rows:
        add_issue(issues, "ERROR", "GENE_ANNOTATION", str(path), "No genes found in GTF")

    return feature_rows, gene_rows


def summarize_bed(path, fasta_contigs, issues):
    rows = []
    type_counts = Counter()
    if not path.exists():
        add_issue(issues, "ERROR", "REGULATORY_REGIONS", str(path), "BED file does not exist")
        return rows, []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                add_issue(issues, "WARNING", "REGULATORY_REGIONS", f"line_{line_number}", "BED row has fewer than 3 columns")
                continue
            chrom, start, end = parts[:3]
            name = parts[3] if len(parts) > 3 else f"region_{line_number}"
            region_type = parts[4] if len(parts) > 4 else "region"
            try:
                start_i = int(start)
                end_i = int(end)
                if start_i >= end_i:
                    add_issue(issues, "WARNING", "REGULATORY_REGIONS", name, "BED start is not smaller than end")
            except ValueError:
                add_issue(issues, "WARNING", "REGULATORY_REGIONS", name, "BED start/end are not integers")
                start_i = 0
                end_i = 0
            if fasta_contigs and chrom not in fasta_contigs:
                add_issue(issues, "WARNING", "REGULATORY_REGIONS", chrom, "BED contig is not present in genome FASTA")
            type_counts[region_type] += 1
            rows.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "name": name,
                "region_type": region_type,
                "length": max(0, end_i - start_i),
            })

    summary = [{"region_type": key, "count": value} for key, value in sorted(type_counts.items())]
    return rows, summary


paths = resolve_paths()
issues = []

fasta_rows = parse_fasta(paths["GENOME_FASTA"], issues)
fasta_contigs = {row["contig"] for row in fasta_rows}

gtf_feature_rows, gene_rows = parse_gtf(paths["GENE_ANNOTATION"], fasta_contigs, issues)
annotation_genes = {row["gene_name"] for row in gene_rows if row["gene_name"]}

regulatory_rows, regulatory_summary = summarize_bed(paths["REGULATORY_REGIONS"], fasta_contigs, issues)

pop_fields, pop_rows = read_tsv(
    paths["POPULATION_FREQUENCIES"],
    "POPULATION_FREQUENCIES",
    ["variant_id", "chrom", "pos", "ref", "alt", "gnomad_af", "gnomad_popmax_af", "local_cohort_af"],
    issues,
)
clinical_fields, clinical_rows = read_tsv(
    paths["CLINICAL_VARIANTS"],
    "CLINICAL_VARIANTS",
    ["variant_id", "chrom", "pos", "ref", "alt", "clinical_significance", "condition"],
    issues,
)
disease_fields, disease_rows = read_tsv(
    paths["DISEASE_GENES"],
    "DISEASE_GENES",
    ["gene_id", "gene_name", "disease_area", "mode_of_inheritance", "hpo_terms", "gene_validity"],
    issues,
)
panel_fields, panel_rows = read_tsv(
    paths["GENE_PANELS"],
    "GENE_PANELS",
    ["panel_name", "gene_name", "panel_source", "phenotype_scope"],
    issues,
)

for row in disease_rows:
    gene = (row.get("gene_name") or "").strip()
    if gene and annotation_genes and gene not in annotation_genes:
        add_issue(issues, "WARNING", "DISEASE_GENES", gene, "Disease gene is not present in gene annotation")

for row in panel_rows:
    gene = (row.get("gene_name") or "").strip()
    if gene and annotation_genes and gene not in annotation_genes:
        add_issue(issues, "WARNING", "GENE_PANELS", gene, "Panel gene is not present in gene annotation")

clinical_counts = Counter((row.get("clinical_significance") or "unspecified").strip() for row in clinical_rows)
panel_counts = Counter((row.get("panel_name") or "unspecified").strip() for row in panel_rows)
disease_area_counts = Counter((row.get("disease_area") or "unspecified").strip() for row in disease_rows)

resource_index = [
    {"resource": key, "path": str(path), "exists": "yes" if path.exists() else "no", "size_bytes": path.stat().st_size if path.exists() else ""}
    for key, path in paths.items()
]

write_table(OUTDIR / "resource_index.tsv", resource_index, ["resource", "path", "exists", "size_bytes"])
write_table(OUTDIR / "genome_fasta_summary.tsv", fasta_rows, ["contig", "length", "gc_fraction", "non_acgt_bases"])
write_table(OUTDIR / "gene_annotation_feature_summary.tsv", gtf_feature_rows, ["feature_type", "count"])
write_table(OUTDIR / "gene_annotation_genes.tsv", gene_rows, ["gene_id", "gene_name", "contig", "start", "end", "strand", "gene_biotype", "transcript_count", "exon_count"])
write_table(OUTDIR / "regulatory_regions.tsv", regulatory_rows, ["chrom", "start", "end", "name", "region_type", "length"])
write_table(OUTDIR / "regulatory_region_summary.tsv", regulatory_summary, ["region_type", "count"])
write_table(OUTDIR / "clinical_significance_summary.tsv", [{"clinical_significance": k, "count": v} for k, v in sorted(clinical_counts.items())], ["clinical_significance", "count"])
write_table(OUTDIR / "gene_panel_summary.tsv", [{"panel_name": k, "gene_count": v} for k, v in sorted(panel_counts.items())], ["panel_name", "gene_count"])
write_table(OUTDIR / "disease_area_summary.tsv", [{"disease_area": k, "gene_count": v} for k, v in sorted(disease_area_counts.items())], ["disease_area", "gene_count"])

if not issues:
    issues = [{
        "severity": "PASS",
        "resource": "ALL",
        "item": "",
        "message": "No germline annotation resource issues found",
    }]

status = "FAIL" if any(row["severity"] == "ERROR" for row in issues) else (
    "WARNING" if any(row["severity"] == "WARNING" for row in issues) else "PASS"
)

write_table(OUTDIR / "resource_issues.csv", issues, ["severity", "resource", "item", "message"], delimiter=",")

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "genome_contigs", "value": len(fasta_rows)},
    {"metric": "annotated_genes", "value": len(gene_rows)},
    {"metric": "regulatory_regions", "value": len(regulatory_rows)},
    {"metric": "population_frequency_variants", "value": len(pop_rows)},
    {"metric": "clinical_variant_records", "value": len(clinical_rows)},
    {"metric": "disease_genes", "value": len(disease_rows)},
    {"metric": "gene_panel_rows", "value": len(panel_rows)},
    {"metric": "warnings", "value": sum(1 for row in issues if row["severity"] == "WARNING")},
    {"metric": "errors", "value": sum(1 for row in issues if row["severity"] == "ERROR")},
]
write_table(OUTDIR / "resource_summary.tsv", summary_rows, ["metric", "value"])

with (OUTDIR / "resource_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "inputs": {key: str(value) for key, value in paths.items()},
        "summary": {row["metric"]: row["value"] for row in summary_rows},
        "outputs": {
            "resource_index": str(OUTDIR / "resource_index.tsv"),
            "genome_fasta_summary": str(OUTDIR / "genome_fasta_summary.tsv"),
            "gene_annotation_genes": str(OUTDIR / "gene_annotation_genes.tsv"),
            "regulatory_regions": str(OUTDIR / "regulatory_regions.tsv"),
            "clinical_significance_summary": str(OUTDIR / "clinical_significance_summary.tsv"),
            "gene_panel_summary": str(OUTDIR / "gene_panel_summary.tsv"),
            "disease_area_summary": str(OUTDIR / "disease_area_summary.tsv"),
            "resource_issues": str(OUTDIR / "resource_issues.csv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

issue_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['resource'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issues
)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)

report = f"""<!doctype html>
<html>
<head><meta charset="utf-8"><title>Germline annotation resources</title></head>
<body>
  <h1>Germline annotation resources</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
    <tbody>{summary_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="resource_index.tsv">resource_index.tsv</a></li>
    <li><a href="genome_fasta_summary.tsv">genome_fasta_summary.tsv</a></li>
    <li><a href="gene_annotation_feature_summary.tsv">gene_annotation_feature_summary.tsv</a></li>
    <li><a href="gene_annotation_genes.tsv">gene_annotation_genes.tsv</a></li>
    <li><a href="regulatory_regions.tsv">regulatory_regions.tsv</a></li>
    <li><a href="regulatory_region_summary.tsv">regulatory_region_summary.tsv</a></li>
    <li><a href="clinical_significance_summary.tsv">clinical_significance_summary.tsv</a></li>
    <li><a href="gene_panel_summary.tsv">gene_panel_summary.tsv</a></li>
    <li><a href="disease_area_summary.tsv">disease_area_summary.tsv</a></li>
    <li><a href="resource_issues.csv">resource_issues.csv</a></li>
    <li><a href="resource_manifest.json">resource_manifest.json</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead><tr><th>Severity</th><th>Resource</th><th>Item</th><th>Message</th></tr></thead>
    <tbody>{issue_html}</tbody>
  </table>
</body>
</html>
"""
(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Germline annotation resource check complete.")
print(f"Status: {status}")
print(f"Genome contigs: {len(fasta_rows)}")
print(f"Annotated genes: {len(gene_rows)}")
print(f"Regulatory regions: {len(regulatory_rows)}")
print(f"Population frequency variants: {len(pop_rows)}")
print(f"Clinical variant records: {len(clinical_rows)}")
print(f"Disease genes: {len(disease_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Germline annotation resource check failed. See {OUTDIR / 'resource_issues.csv'}")