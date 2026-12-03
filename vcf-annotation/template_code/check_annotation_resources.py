#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("check_annotation_resources")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def optional_path(value):
    if value is None:
        return None
    value = str(value).strip()
    if value == "" or value.lower() in {"none", "null", "na", "n/a", "not_available"}:
        return None
    return Path(value)


def open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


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


def parse_attributes(text):
    attributes = {}

    for key, value in re.findall(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', text):
        attributes[key] = value

    if not attributes and "=" in text:
        for item in text.strip().rstrip(";").split(";"):
            if "=" not in item:
                continue
            key, value = item.split("=", 1)
            attributes[key.strip()] = value.strip()

    return attributes


def check_required_file(path, label, issues):
    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "resource": label,
            "issue": f"File does not exist: {path}"
        })
        return False

    if not path.is_file():
        issues.append({
            "severity": "ERROR",
            "resource": label,
            "issue": f"Path is not a file: {path}"
        })
        return False

    return True


def parse_fasta(path, issues):
    contigs = []
    current = None
    length = 0
    seen = set()

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if current is not None:
                        contigs.append({
                            "contig": current,
                            "length": length
                        })

                    current = line[1:].split()[0]
                    length = 0

                    if not current:
                        issues.append({
                            "severity": "ERROR",
                            "resource": "GENOME_FASTA",
                            "issue": f"Empty FASTA header at line {line_number}"
                        })
                    elif current in seen:
                        issues.append({
                            "severity": "ERROR",
                            "resource": "GENOME_FASTA",
                            "issue": f"Duplicate FASTA contig: {current}"
                        })

                    seen.add(current)
                    continue

                if current is None:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "GENOME_FASTA",
                        "issue": f"Sequence appears before first FASTA header at line {line_number}"
                    })
                    continue

                if re.search(r"[^ACGTNacgtn]", line):
                    issues.append({
                        "severity": "WARNING",
                        "resource": "GENOME_FASTA",
                        "issue": f"Non-ACGTN bases found in {current} at line {line_number}"
                    })

                length += len(line)

        if current is not None:
            contigs.append({
                "contig": current,
                "length": length
            })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "resource": "GENOME_FASTA",
            "issue": f"Could not read FASTA: {exc}"
        })

    if not contigs:
        issues.append({
            "severity": "ERROR",
            "resource": "GENOME_FASTA",
            "issue": "No FASTA contigs found"
        })

    return contigs


def parse_gtf(path, fasta_contigs, issues):
    features = []
    gene_bounds = {}
    feature_counts = {}

    fasta_contig_names = {row["contig"] for row in fasta_contigs}
    fasta_lengths = {row["contig"]: int(row["length"]) for row in fasta_contigs}

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n\r")
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) != 9:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "ANNOTATION_GTF",
                        "issue": f"Line {line_number} does not contain 9 tab-separated columns"
                    })
                    continue

                chrom, source, feature, start, end, score, strand, frame, attr_text = parts

                try:
                    start_i = int(start)
                    end_i = int(end)
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "ANNOTATION_GTF",
                        "issue": f"Non-integer coordinates at line {line_number}: {start}-{end}"
                    })
                    continue

                if start_i < 1 or end_i < start_i:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "ANNOTATION_GTF",
                        "issue": f"Invalid coordinates at line {line_number}: {start}-{end}"
                    })
                    continue

                if chrom not in fasta_contig_names:
                    issues.append({
                        "severity": "WARNING",
                        "resource": "ANNOTATION_GTF",
                        "issue": f"GTF contig not present in FASTA: {chrom}"
                    })
                elif end_i > fasta_lengths[chrom]:
                    issues.append({
                        "severity": "WARNING",
                        "resource": "ANNOTATION_GTF",
                        "issue": f"GTF feature exceeds FASTA contig length at line {line_number}: {chrom}:{end_i}"
                    })

                attrs = parse_attributes(attr_text)
                gene_id = attrs.get("gene_id", "")
                gene_name = attrs.get("gene_name", gene_id)
                transcript_id = attrs.get("transcript_id", "")
                gene_biotype = attrs.get("gene_biotype", attrs.get("gene_type", ""))
                exon_number = attrs.get("exon_number", "")

                feature_counts[feature] = feature_counts.get(feature, 0) + 1

                features.append({
                    "chrom": chrom,
                    "source": source,
                    "feature": feature,
                    "start": start_i,
                    "end": end_i,
                    "score": score,
                    "strand": strand,
                    "frame": frame,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "transcript_id": transcript_id,
                    "gene_biotype": gene_biotype,
                    "exon_number": exon_number,
                    "source_line": line_number
                })

                if gene_id:
                    if gene_id not in gene_bounds:
                        gene_bounds[gene_id] = {
                            "chrom": chrom,
                            "start": start_i,
                            "end": end_i,
                            "strand": strand,
                            "gene_id": gene_id,
                            "gene_name": gene_name,
                            "gene_biotype": gene_biotype,
                            "has_gene_feature": feature == "gene"
                        }
                    else:
                        gene_bounds[gene_id]["start"] = min(gene_bounds[gene_id]["start"], start_i)
                        gene_bounds[gene_id]["end"] = max(gene_bounds[gene_id]["end"], end_i)
                        if gene_name and not gene_bounds[gene_id]["gene_name"]:
                            gene_bounds[gene_id]["gene_name"] = gene_name
                        if gene_biotype and not gene_bounds[gene_id]["gene_biotype"]:
                            gene_bounds[gene_id]["gene_biotype"] = gene_biotype
                        if feature == "gene":
                            gene_bounds[gene_id]["has_gene_feature"] = True

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "resource": "ANNOTATION_GTF",
            "issue": f"Could not read GTF: {exc}"
        })

    if not features:
        issues.append({
            "severity": "ERROR",
            "resource": "ANNOTATION_GTF",
            "issue": "No GTF records found"
        })

    if "gene" not in feature_counts:
        issues.append({
            "severity": "WARNING",
            "resource": "ANNOTATION_GTF",
            "issue": "No gene features found; gene table will be derived from available features"
        })

    if "exon" not in feature_counts:
        issues.append({
            "severity": "WARNING",
            "resource": "ANNOTATION_GTF",
            "issue": "No exon features found; exon consequence annotation will be limited"
        })

    if "CDS" not in feature_counts:
        issues.append({
            "severity": "WARNING",
            "resource": "ANNOTATION_GTF",
            "issue": "No CDS features found; coding consequence annotation will be limited"
        })

    genes = sorted(
        gene_bounds.values(),
        key=lambda row: (row["chrom"], int(row["start"]), int(row["end"]), row["gene_id"])
    )

    return features, genes, feature_counts


def parse_known_variants(path, issues):
    if path is None:
        return []

    rows = []

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "resource": "KNOWN_VARIANTS",
            "issue": f"File does not exist: {path}"
        })
        return rows

    required = {"chrom", "pos", "ref", "alt"}

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fieldnames = reader.fieldnames or []
            missing = required - set(fieldnames)

            if missing:
                issues.append({
                    "severity": "ERROR",
                    "resource": "KNOWN_VARIANTS",
                    "issue": "Known-variant table missing columns: " + ", ".join(sorted(missing))
                })
                return rows

            for source_row, row in enumerate(reader, start=2):
                chrom = (row.get("chrom") or "").strip()
                pos = (row.get("pos") or "").strip()
                ref = (row.get("ref") or "").strip().upper()
                alt = (row.get("alt") or "").strip().upper()

                try:
                    pos_i = int(pos)
                    if pos_i < 1:
                        raise ValueError
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "KNOWN_VARIANTS",
                        "issue": f"Invalid position at row {source_row}: {pos}"
                    })
                    continue

                population_af = (row.get("population_af") or "").strip()
                if population_af:
                    try:
                        af_float = float(population_af)
                        if af_float < 0 or af_float > 1:
                            raise ValueError
                    except ValueError:
                        issues.append({
                            "severity": "WARNING",
                            "resource": "KNOWN_VARIANTS",
                            "issue": f"Invalid population_af at row {source_row}: {population_af}"
                        })

                rows.append({
                    "chrom": chrom,
                    "pos": pos_i,
                    "ref": ref,
                    "alt": alt,
                    "dbsnp_id": (row.get("dbsnp_id") or "").strip(),
                    "clinvar_significance": (row.get("clinvar_significance") or "").strip(),
                    "population_af": population_af,
                    "evidence_source": (row.get("evidence_source") or "").strip(),
                    "notes": (row.get("notes") or "").strip(),
                    "source_row": source_row
                })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "resource": "KNOWN_VARIANTS",
            "issue": f"Could not read known-variant table: {exc}"
        })

    return rows


def parse_priority_genes(path, issues):
    if path is None:
        return []

    rows = []

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "resource": "PRIORITY_GENES",
            "issue": f"File does not exist: {path}"
        })
        return rows

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fieldnames = reader.fieldnames or []

            if "gene_id" not in fieldnames and "gene_name" not in fieldnames:
                issues.append({
                    "severity": "ERROR",
                    "resource": "PRIORITY_GENES",
                    "issue": "Priority-gene table must contain gene_id and/or gene_name"
                })
                return rows

            seen = set()

            for source_row, row in enumerate(reader, start=2):
                gene_id = (row.get("gene_id") or "").strip()
                gene_name = (row.get("gene_name") or "").strip()

                if not gene_id and not gene_name:
                    issues.append({
                        "severity": "WARNING",
                        "resource": "PRIORITY_GENES",
                        "issue": f"Empty priority-gene row skipped at row {source_row}"
                    })
                    continue

                key = (gene_id, gene_name)
                if key in seen:
                    issues.append({
                        "severity": "WARNING",
                        "resource": "PRIORITY_GENES",
                        "issue": f"Duplicate priority gene at row {source_row}: {gene_id or gene_name}"
                    })
                    continue

                seen.add(key)

                rows.append({
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "category": (row.get("category") or "").strip(),
                    "priority_reason": (row.get("priority_reason") or "").strip(),
                    "source_row": source_row
                })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "resource": "PRIORITY_GENES",
            "issue": f"Could not read priority-gene table: {exc}"
        })

    return rows


def parse_regulatory_regions(path, issues):
    if path is None:
        return []

    rows = []

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "resource": "REGULATORY_REGIONS",
            "issue": f"File does not exist: {path}"
        })
        return rows

    try:
        with path.open("r", encoding="utf-8-sig") as fh:
            for source_row, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "REGULATORY_REGIONS",
                        "issue": f"BED line {source_row} has fewer than 3 columns"
                    })
                    continue

                chrom = parts[0].strip()

                try:
                    start_0 = int(parts[1])
                    end = int(parts[2])
                    if start_0 < 0 or end <= start_0:
                        raise ValueError
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "resource": "REGULATORY_REGIONS",
                        "issue": f"Invalid BED coordinates at line {source_row}: {parts[1]}-{parts[2]}"
                    })
                    continue

                rows.append({
                    "chrom": chrom,
                    "bed_start_0based": start_0,
                    "bed_end": end,
                    "start_1based": start_0 + 1,
                    "end_1based": end,
                    "region_name": parts[3].strip() if len(parts) > 3 else "",
                    "region_type": parts[4].strip() if len(parts) > 4 else "",
                    "source_row": source_row
                })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "resource": "REGULATORY_REGIONS",
            "issue": f"Could not read regulatory BED file: {exc}"
        })

    return rows


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

genome_assembly = str(get_input_value(inputs, "GENOME_ASSEMBLY", "custom_reference")).strip()
genome_fasta = Path(str(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa")).strip())
annotation_gtf = Path(str(get_input_value(inputs, "ANNOTATION_GTF", "input/annotation/gene_annotation.gtf")).strip())
known_variants = optional_path(get_input_value(inputs, "KNOWN_VARIANTS", "input/databases/known_variants.tsv"))
priority_genes = optional_path(get_input_value(inputs, "PRIORITY_GENES", "input/databases/priority_genes.tsv"))
regulatory_regions = optional_path(get_input_value(inputs, "REGULATORY_REGIONS", "input/annotation/regulatory_regions.bed"))

issues = []

fasta_ok = check_required_file(genome_fasta, "GENOME_FASTA", issues)
gtf_ok = check_required_file(annotation_gtf, "ANNOTATION_GTF", issues)

if fasta_ok:
    contigs = parse_fasta(genome_fasta, issues)
else:
    contigs = []

if gtf_ok:
    features, genes, feature_counts = parse_gtf(annotation_gtf, contigs, issues)
else:
    features = []
    genes = []
    feature_counts = {}

known_variant_rows = parse_known_variants(known_variants, issues)
priority_gene_rows = parse_priority_genes(priority_genes, issues)
regulatory_region_rows = parse_regulatory_regions(regulatory_regions, issues)

write_tsv(
    OUTDIR / "reference_contigs.tsv",
    contigs,
    ["contig", "length"]
)

write_tsv(
    OUTDIR / "annotation_features.tsv",
    features,
    [
        "chrom",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "frame",
        "gene_id",
        "gene_name",
        "transcript_id",
        "gene_biotype",
        "exon_number",
        "source_line"
    ]
)

write_tsv(
    OUTDIR / "gene_table.tsv",
    genes,
    [
        "chrom",
        "start",
        "end",
        "strand",
        "gene_id",
        "gene_name",
        "gene_biotype",
        "has_gene_feature"
    ]
)

write_tsv(
    OUTDIR / "known_variants_clean.tsv",
    known_variant_rows,
    [
        "chrom",
        "pos",
        "ref",
        "alt",
        "dbsnp_id",
        "clinvar_significance",
        "population_af",
        "evidence_source",
        "notes",
        "source_row"
    ]
)

write_tsv(
    OUTDIR / "priority_genes_clean.tsv",
    priority_gene_rows,
    [
        "gene_id",
        "gene_name",
        "category",
        "priority_reason",
        "source_row"
    ]
)

write_tsv(
    OUTDIR / "regulatory_regions.tsv",
    regulatory_region_rows,
    [
        "chrom",
        "bed_start_0based",
        "bed_end",
        "start_1based",
        "end_1based",
        "region_name",
        "region_type",
        "source_row"
    ]
)

feature_summary_rows = [
    {"feature": feature, "count": count}
    for feature, count in sorted(feature_counts.items())
]

write_tsv(
    OUTDIR / "gtf_feature_summary.tsv",
    feature_summary_rows,
    ["feature", "count"]
)

summary_rows = [
    {"metric": "genome_assembly", "value": genome_assembly},
    {"metric": "fasta_contigs", "value": len(contigs)},
    {"metric": "fasta_total_bases", "value": sum(int(row["length"]) for row in contigs)},
    {"metric": "gtf_features", "value": len(features)},
    {"metric": "gtf_genes", "value": len(genes)},
    {"metric": "known_variant_records", "value": len(known_variant_rows)},
    {"metric": "priority_genes", "value": len(priority_gene_rows)},
    {"metric": "regulatory_regions", "value": len(regulatory_region_rows)}
]

write_tsv(
    OUTDIR / "resource_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

if issues:
    write_csv(
        OUTDIR / "resource_issues.csv",
        issues,
        ["severity", "resource", "issue"]
    )
else:
    write_csv(
        OUTDIR / "resource_issues.csv",
        [{
            "severity": "PASS",
            "resource": "all",
            "issue": "No resource issues found"
        }],
        ["severity", "resource", "issue"]
    )

status = "PASS"
if any(issue["severity"] == "ERROR" for issue in issues):
    status = "ERROR"
elif any(issue["severity"] == "WARNING" for issue in issues):
    status = "WARNING"

manifest = {
    "status": status,
    "genome_assembly": genome_assembly,
    "inputs": {
        "genome_fasta": str(genome_fasta),
        "annotation_gtf": str(annotation_gtf),
        "known_variants": str(known_variants) if known_variants is not None else None,
        "priority_genes": str(priority_genes) if priority_genes is not None else None,
        "regulatory_regions": str(regulatory_regions) if regulatory_regions is not None else None
    },
    "counts": {
        "fasta_contigs": len(contigs),
        "fasta_total_bases": sum(int(row["length"]) for row in contigs),
        "gtf_features": len(features),
        "gtf_genes": len(genes),
        "known_variant_records": len(known_variant_rows),
        "priority_genes": len(priority_gene_rows),
        "regulatory_regions": len(regulatory_region_rows),
        "issue_count": len(issues)
    },
    "outputs": {
        "reference_contigs": str(OUTDIR / "reference_contigs.tsv"),
        "annotation_features": str(OUTDIR / "annotation_features.tsv"),
        "gene_table": str(OUTDIR / "gene_table.tsv"),
        "known_variants_clean": str(OUTDIR / "known_variants_clean.tsv"),
        "priority_genes_clean": str(OUTDIR / "priority_genes_clean.tsv"),
        "regulatory_regions": str(OUTDIR / "regulatory_regions.tsv"),
        "gtf_feature_summary": str(OUTDIR / "gtf_feature_summary.tsv"),
        "resource_summary": str(OUTDIR / "resource_summary.tsv"),
        "resource_issues": str(OUTDIR / "resource_issues.csv")
    }
}

with (OUTDIR / "annotation_resource_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Annotation resource check complete.")
print(f"Status: {status}")
print(f"FASTA contigs: {len(contigs)}")
print(f"GTF genes: {len(genes)}")
print(f"Known variant records: {len(known_variant_rows)}")
print(f"Priority genes: {len(priority_gene_rows)}")
print(f"Regulatory regions: {len(regulatory_region_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "ERROR":
    raise SystemExit(f"Annotation resource check failed. See {OUTDIR / 'resource_issues.csv'}")