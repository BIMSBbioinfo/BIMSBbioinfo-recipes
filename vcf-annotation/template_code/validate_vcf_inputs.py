#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("validate_vcf_inputs")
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


def normalize_optional_path(value):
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


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def fail_if_missing(path, label, issues):
    if path is None:
        issues.append({
            "severity": "ERROR",
            "field": label,
            "issue": f"{label} was not provided"
        })
        return

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "field": label,
            "issue": f"File does not exist: {path}"
        })
        return

    if not path.is_file():
        issues.append({
            "severity": "ERROR",
            "field": label,
            "issue": f"Path is not a file: {path}"
        })


def parse_fasta_index(fasta_path, issues):
    contigs = {}
    current = None
    length = 0

    try:
        with open_text(fasta_path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if current is not None:
                        contigs[current] = length

                    current = line[1:].split()[0]
                    length = 0

                    if not current:
                        issues.append({
                            "severity": "ERROR",
                            "field": "GENOME_FASTA",
                            "issue": f"Empty FASTA sequence name at line {line_number}"
                        })
                    elif current in contigs:
                        issues.append({
                            "severity": "ERROR",
                            "field": "GENOME_FASTA",
                            "issue": f"Duplicate FASTA contig: {current}"
                        })
                    continue

                if current is None:
                    issues.append({
                        "severity": "ERROR",
                        "field": "GENOME_FASTA",
                        "issue": f"Sequence encountered before first FASTA header at line {line_number}"
                    })
                    continue

                if re.search(r"[^ACGTNacgtn]", line):
                    issues.append({
                        "severity": "WARNING",
                        "field": "GENOME_FASTA",
                        "issue": f"Non-ACGTN bases found in {current} at line {line_number}"
                    })

                length += len(line)

        if current is not None:
            contigs[current] = length

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "GENOME_FASTA",
            "issue": f"Could not read FASTA: {exc}"
        })

    if not contigs:
        issues.append({
            "severity": "ERROR",
            "field": "GENOME_FASTA",
            "issue": "No FASTA contigs found"
        })

    return contigs


def parse_gtf_summary(gtf_path, issues):
    feature_counts = {}
    gene_ids = set()
    gene_names = set()
    transcript_ids = set()
    contigs = set()

    try:
        with open_text(gtf_path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) != 9:
                    issues.append({
                        "severity": "ERROR",
                        "field": "ANNOTATION_GTF",
                        "issue": f"GTF line {line_number} does not contain 9 tab-separated columns"
                    })
                    continue

                chrom, source, feature, start, end, score, strand, frame, attributes = parts
                contigs.add(chrom)
                feature_counts[feature] = feature_counts.get(feature, 0) + 1

                try:
                    start_i = int(start)
                    end_i = int(end)
                    if start_i < 1 or end_i < start_i:
                        issues.append({
                            "severity": "ERROR",
                            "field": "ANNOTATION_GTF",
                            "issue": f"Invalid coordinates at line {line_number}: {start}-{end}"
                        })
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "field": "ANNOTATION_GTF",
                        "issue": f"Non-integer coordinates at line {line_number}: {start}-{end}"
                    })

                gene_id_match = re.search(r'gene_id\s+"([^"]+)"', attributes)
                gene_name_match = re.search(r'gene_name\s+"([^"]+)"', attributes)
                transcript_match = re.search(r'transcript_id\s+"([^"]+)"', attributes)

                if gene_id_match:
                    gene_ids.add(gene_id_match.group(1))
                if gene_name_match:
                    gene_names.add(gene_name_match.group(1))
                if transcript_match:
                    transcript_ids.add(transcript_match.group(1))

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "ANNOTATION_GTF",
            "issue": f"Could not read GTF: {exc}"
        })

    if not feature_counts:
        issues.append({
            "severity": "ERROR",
            "field": "ANNOTATION_GTF",
            "issue": "No annotation records found"
        })

    if "gene" not in feature_counts:
        issues.append({
            "severity": "WARNING",
            "field": "ANNOTATION_GTF",
            "issue": "No gene features found"
        })

    if "exon" not in feature_counts:
        issues.append({
            "severity": "WARNING",
            "field": "ANNOTATION_GTF",
            "issue": "No exon features found"
        })

    return {
        "feature_counts": feature_counts,
        "gene_count": len(gene_ids),
        "gene_name_count": len(gene_names),
        "transcript_count": len(transcript_ids),
        "contigs": sorted(contigs)
    }


def validate_vcf(vcf_path, fasta_contigs, issues):
    meta_count = 0
    header = None
    samples = []
    records = []
    contig_header_lengths = {}
    variant_type_counts = {
        "snp": 0,
        "insertion": 0,
        "deletion": 0,
        "multiallelic": 0,
        "other": 0
    }
    filter_counts = {}
    seen_ids = set()
    duplicate_ids = set()

    try:
        with open_text(vcf_path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n\r")
                if not line:
                    continue

                if line.startswith("##"):
                    meta_count += 1
                    contig_match = re.match(r"##contig=<ID=([^,>]+)(?:,length=([0-9]+))?", line)
                    if contig_match:
                        contig = contig_match.group(1)
                        length = contig_match.group(2)
                        if length is not None:
                            contig_header_lengths[contig] = int(length)
                    continue

                if line.startswith("#CHROM"):
                    header = line.split("\t")
                    if len(header) < 8:
                        issues.append({
                            "severity": "ERROR",
                            "field": "VCF_FILE",
                            "issue": "#CHROM header has fewer than 8 required VCF columns"
                        })
                    else:
                        samples = header[9:] if len(header) > 9 else []
                    continue

                if header is None:
                    issues.append({
                        "severity": "ERROR",
                        "field": "VCF_FILE",
                        "issue": f"Variant record appears before #CHROM header at line {line_number}"
                    })
                    continue

                parts = line.split("\t")
                if len(parts) < 8:
                    issues.append({
                        "severity": "ERROR",
                        "field": "VCF_FILE",
                        "issue": f"VCF line {line_number} has fewer than 8 columns"
                    })
                    continue

                chrom, pos, variant_id, ref, alt, qual, filt, info = parts[:8]

                try:
                    pos_i = int(pos)
                    if pos_i < 1:
                        issues.append({
                            "severity": "ERROR",
                            "field": "VCF_FILE",
                            "issue": f"Invalid position at line {line_number}: {pos}"
                        })
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "field": "VCF_FILE",
                        "issue": f"Non-integer position at line {line_number}: {pos}"
                    })
                    continue

                if not re.fullmatch(r"[ACGTNacgtn]+", ref):
                    issues.append({
                        "severity": "ERROR",
                        "field": "VCF_FILE",
                        "issue": f"Invalid REF allele at line {line_number}: {ref}"
                    })

                alts = alt.split(",")
                for alt_allele in alts:
                    if alt_allele in {"<DEL>", "<DUP>", "<INV>", "<INS>", "<CNV>"}:
                        variant_type_counts["other"] += 1
                    elif not re.fullmatch(r"[ACGTNacgtn.*]+", alt_allele):
                        issues.append({
                            "severity": "WARNING",
                            "field": "VCF_FILE",
                            "issue": f"Non-standard ALT allele at line {line_number}: {alt_allele}"
                        })

                if chrom not in fasta_contigs:
                    issues.append({
                        "severity": "ERROR",
                        "field": "VCF_FILE",
                        "issue": f"VCF contig not found in FASTA: {chrom}"
                    })
                else:
                    if pos_i > fasta_contigs[chrom]:
                        issues.append({
                            "severity": "ERROR",
                            "field": "VCF_FILE",
                            "issue": f"Position {chrom}:{pos_i} exceeds FASTA contig length {fasta_contigs[chrom]}"
                        })

                if chrom in contig_header_lengths and chrom in fasta_contigs:
                    if contig_header_lengths[chrom] != fasta_contigs[chrom]:
                        issues.append({
                            "severity": "WARNING",
                            "field": "VCF_FILE",
                            "issue": (
                                f"VCF contig header length for {chrom} "
                                f"({contig_header_lengths[chrom]}) does not match FASTA length "
                                f"({fasta_contigs[chrom]})"
                            )
                        })

                if len(alts) > 1:
                    variant_type_counts["multiallelic"] += 1

                for alt_allele in alts:
                    if len(ref) == 1 and len(alt_allele) == 1:
                        variant_type_counts["snp"] += 1
                    elif len(ref) < len(alt_allele):
                        variant_type_counts["insertion"] += 1
                    elif len(ref) > len(alt_allele):
                        variant_type_counts["deletion"] += 1
                    elif len(ref) == len(alt_allele):
                        variant_type_counts["other"] += 1

                filter_counts[filt] = filter_counts.get(filt, 0) + 1

                if variant_id not in {".", ""}:
                    if variant_id in seen_ids:
                        duplicate_ids.add(variant_id)
                    seen_ids.add(variant_id)

                if len(parts) > 8:
                    format_field = parts[8]
                    genotype_values = parts[9:]

                    if samples and len(genotype_values) != len(samples):
                        issues.append({
                            "severity": "ERROR",
                            "field": "VCF_FILE",
                            "issue": f"Line {line_number} sample count does not match header sample count"
                        })

                    if samples and not format_field:
                        issues.append({
                            "severity": "ERROR",
                            "field": "VCF_FILE",
                            "issue": f"Line {line_number} has sample columns but empty FORMAT"
                        })

                records.append({
                    "line": line_number,
                    "chrom": chrom,
                    "pos": pos_i,
                    "id": variant_id,
                    "ref": ref,
                    "alt": alt,
                    "filter": filt,
                    "allele_count": len(alts)
                })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "VCF_FILE",
            "issue": f"Could not read VCF: {exc}"
        })

    if header is None:
        issues.append({
            "severity": "ERROR",
            "field": "VCF_FILE",
            "issue": "Missing #CHROM header"
        })

    if meta_count == 0:
        issues.append({
            "severity": "WARNING",
            "field": "VCF_FILE",
            "issue": "No VCF metadata header lines found"
        })

    if not records:
        issues.append({
            "severity": "ERROR",
            "field": "VCF_FILE",
            "issue": "No VCF variant records found"
        })

    for duplicate_id in sorted(duplicate_ids):
        issues.append({
            "severity": "WARNING",
            "field": "VCF_FILE",
            "issue": f"Duplicate variant ID found: {duplicate_id}"
        })

    return {
        "records": records,
        "sample_names": samples,
        "record_count": len(records),
        "meta_count": meta_count,
        "variant_type_counts": variant_type_counts,
        "filter_counts": filter_counts,
        "contigs": sorted({record["chrom"] for record in records}),
        "duplicate_ids": sorted(duplicate_ids)
    }


def validate_sample_metadata(path, vcf_samples, issues):
    if path is None:
        return {
            "provided": False,
            "sample_count": 0,
            "columns": [],
            "samples": []
        }

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "field": "SAMPLE_METADATA",
            "issue": f"File does not exist: {path}"
        })
        return {
            "provided": True,
            "sample_count": 0,
            "columns": [],
            "samples": []
        }

    samples = []
    columns = []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            columns = reader.fieldnames or []

            if "sample" not in columns:
                issues.append({
                    "severity": "ERROR",
                    "field": "SAMPLE_METADATA",
                    "issue": "Sample metadata must contain a 'sample' column"
                })

            seen = set()
            for row_number, row in enumerate(reader, start=2):
                sample = (row.get("sample") or "").strip()
                if not sample:
                    issues.append({
                        "severity": "ERROR",
                        "field": "SAMPLE_METADATA",
                        "issue": f"Missing sample ID at row {row_number}"
                    })
                    continue

                if sample in seen:
                    issues.append({
                        "severity": "ERROR",
                        "field": "SAMPLE_METADATA",
                        "issue": f"Duplicate sample ID: {sample}"
                    })

                seen.add(sample)
                samples.append(sample)

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "SAMPLE_METADATA",
            "issue": f"Could not read sample metadata: {exc}"
        })

    if vcf_samples:
        missing_from_metadata = sorted(set(vcf_samples) - set(samples))
        missing_from_vcf = sorted(set(samples) - set(vcf_samples))

        if missing_from_metadata:
            issues.append({
                "severity": "WARNING",
                "field": "SAMPLE_METADATA",
                "issue": "VCF samples missing from metadata: " + ", ".join(missing_from_metadata)
            })

        if missing_from_vcf:
            issues.append({
                "severity": "WARNING",
                "field": "SAMPLE_METADATA",
                "issue": "Metadata samples missing from VCF: " + ", ".join(missing_from_vcf)
            })

    return {
        "provided": True,
        "sample_count": len(samples),
        "columns": columns,
        "samples": samples
    }


def validate_known_variants(path, issues):
    if path is None:
        return {
            "provided": False,
            "record_count": 0,
            "columns": []
        }

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "field": "KNOWN_VARIANTS",
            "issue": f"File does not exist: {path}"
        })
        return {
            "provided": True,
            "record_count": 0,
            "columns": []
        }

    required = {"chrom", "pos", "ref", "alt"}
    count = 0
    columns = []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            columns = reader.fieldnames or []
            missing = required - set(columns)

            if missing:
                issues.append({
                    "severity": "ERROR",
                    "field": "KNOWN_VARIANTS",
                    "issue": "Known-variant table missing columns: " + ", ".join(sorted(missing))
                })

            for row_number, row in enumerate(reader, start=2):
                count += 1

                try:
                    int((row.get("pos") or "").strip())
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "field": "KNOWN_VARIANTS",
                        "issue": f"Non-integer position at row {row_number}"
                    })

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "KNOWN_VARIANTS",
            "issue": f"Could not read known-variant table: {exc}"
        })

    return {
        "provided": True,
        "record_count": count,
        "columns": columns
    }


def validate_priority_genes(path, issues):
    if path is None:
        return {
            "provided": False,
            "gene_count": 0,
            "columns": []
        }

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "field": "PRIORITY_GENES",
            "issue": f"File does not exist: {path}"
        })
        return {
            "provided": True,
            "gene_count": 0,
            "columns": []
        }

    count = 0
    columns = []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            columns = reader.fieldnames or []

            if "gene_id" not in columns and "gene_name" not in columns:
                issues.append({
                    "severity": "ERROR",
                    "field": "PRIORITY_GENES",
                    "issue": "Priority-gene table must contain gene_id and/or gene_name"
                })

            seen = set()
            for row in reader:
                gene_key = (row.get("gene_id") or row.get("gene_name") or "").strip()
                if gene_key:
                    seen.add(gene_key)

            count = len(seen)

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "PRIORITY_GENES",
            "issue": f"Could not read priority-gene table: {exc}"
        })

    return {
        "provided": True,
        "gene_count": count,
        "columns": columns
    }


def validate_regulatory_regions(path, issues):
    if path is None:
        return {
            "provided": False,
            "region_count": 0
        }

    if not path.exists():
        issues.append({
            "severity": "ERROR",
            "field": "REGULATORY_REGIONS",
            "issue": f"File does not exist: {path}"
        })
        return {
            "provided": True,
            "region_count": 0
        }

    count = 0

    try:
        with path.open("r", encoding="utf-8-sig") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    issues.append({
                        "severity": "ERROR",
                        "field": "REGULATORY_REGIONS",
                        "issue": f"BED line {line_number} has fewer than 3 columns"
                    })
                    continue

                try:
                    start = int(parts[1])
                    end = int(parts[2])
                    if start < 0 or end <= start:
                        issues.append({
                            "severity": "ERROR",
                            "field": "REGULATORY_REGIONS",
                            "issue": f"Invalid BED coordinates at line {line_number}: {parts[1]}-{parts[2]}"
                        })
                except ValueError:
                    issues.append({
                        "severity": "ERROR",
                        "field": "REGULATORY_REGIONS",
                        "issue": f"Non-integer BED coordinates at line {line_number}"
                    })

                count += 1

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "field": "REGULATORY_REGIONS",
            "issue": f"Could not read regulatory BED file: {exc}"
        })

    return {
        "provided": True,
        "region_count": count
    }


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

vcf_file = Path(str(get_input_value(inputs, "VCF_FILE", "input/variants/cohort_variants.vcf")).strip())
genome_assembly = str(get_input_value(inputs, "GENOME_ASSEMBLY", "custom_reference")).strip()
genome_fasta = Path(str(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa")).strip())
annotation_gtf = Path(str(get_input_value(inputs, "ANNOTATION_GTF", "input/annotation/gene_annotation.gtf")).strip())
known_variants = normalize_optional_path(get_input_value(inputs, "KNOWN_VARIANTS", "input/databases/known_variants.tsv"))
priority_genes = normalize_optional_path(get_input_value(inputs, "PRIORITY_GENES", "input/databases/priority_genes.tsv"))
regulatory_regions = normalize_optional_path(get_input_value(inputs, "REGULATORY_REGIONS", "input/annotation/regulatory_regions.bed"))
sample_metadata = normalize_optional_path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
priority_max_af = str(get_input_value(inputs, "PRIORITY_MAX_AF", "0.01")).strip()

issues = []

required_paths = [
    (vcf_file, "VCF_FILE"),
    (genome_fasta, "GENOME_FASTA"),
    (annotation_gtf, "ANNOTATION_GTF")
]

for path, label in required_paths:
    fail_if_missing(path, label, issues)

try:
    priority_max_af_float = float(priority_max_af)
    if priority_max_af_float < 0 or priority_max_af_float > 1:
        issues.append({
            "severity": "ERROR",
            "field": "PRIORITY_MAX_AF",
            "issue": "PRIORITY_MAX_AF must be between 0 and 1"
        })
except ValueError:
    priority_max_af_float = None
    issues.append({
        "severity": "ERROR",
        "field": "PRIORITY_MAX_AF",
        "issue": f"PRIORITY_MAX_AF is not numeric: {priority_max_af}"
    })

fasta_summary = {}
gtf_summary = {}
vcf_summary = {}

if genome_fasta.exists() and genome_fasta.is_file():
    fasta_contigs = parse_fasta_index(genome_fasta, issues)
    fasta_summary = {
        "contig_count": len(fasta_contigs),
        "contigs": fasta_contigs,
        "total_bases": sum(fasta_contigs.values())
    }
else:
    fasta_contigs = {}

if annotation_gtf.exists() and annotation_gtf.is_file():
    gtf_summary = parse_gtf_summary(annotation_gtf, issues)
else:
    gtf_summary = {
        "feature_counts": {},
        "gene_count": 0,
        "gene_name_count": 0,
        "transcript_count": 0,
        "contigs": []
    }

if vcf_file.exists() and vcf_file.is_file():
    vcf_summary = validate_vcf(vcf_file, fasta_contigs, issues)
else:
    vcf_summary = {
        "records": [],
        "sample_names": [],
        "record_count": 0,
        "meta_count": 0,
        "variant_type_counts": {},
        "filter_counts": {},
        "contigs": [],
        "duplicate_ids": []
    }

sample_metadata_summary = validate_sample_metadata(
    sample_metadata,
    vcf_summary.get("sample_names", []),
    issues
)

known_variants_summary = validate_known_variants(known_variants, issues)
priority_genes_summary = validate_priority_genes(priority_genes, issues)
regulatory_regions_summary = validate_regulatory_regions(regulatory_regions, issues)

vcf_contigs = set(vcf_summary.get("contigs", []))
gtf_contigs = set(gtf_summary.get("contigs", []))

gtf_missing_vcf_contigs = sorted(vcf_contigs - gtf_contigs)
if gtf_missing_vcf_contigs:
    issues.append({
        "severity": "WARNING",
        "field": "ANNOTATION_GTF",
        "issue": "VCF contigs absent from GTF annotation: " + ", ".join(gtf_missing_vcf_contigs)
    })

status = "PASS"
if any(issue["severity"] == "ERROR" for issue in issues):
    status = "ERROR"
elif any(issue["severity"] == "WARNING" for issue in issues):
    status = "WARNING"

manifest = {
    "status": status,
    "genome_assembly": genome_assembly,
    "inputs": {
        "vcf_file": str(vcf_file),
        "genome_fasta": str(genome_fasta),
        "annotation_gtf": str(annotation_gtf),
        "known_variants": str(known_variants) if known_variants is not None else None,
        "priority_genes": str(priority_genes) if priority_genes is not None else None,
        "regulatory_regions": str(regulatory_regions) if regulatory_regions is not None else None,
        "sample_metadata": str(sample_metadata) if sample_metadata is not None else None,
        "priority_max_af": priority_max_af_float
    },
    "outputs": {
        "validation_report": str(OUTDIR / "validation_report.csv"),
        "input_manifest": str(OUTDIR / "input_manifest.json"),
        "vcf_record_summary": str(OUTDIR / "vcf_record_summary.tsv")
    },
    "vcf": {
        "record_count": vcf_summary.get("record_count", 0),
        "sample_count": len(vcf_summary.get("sample_names", [])),
        "samples": vcf_summary.get("sample_names", []),
        "contigs": vcf_summary.get("contigs", []),
        "variant_type_counts": vcf_summary.get("variant_type_counts", {}),
        "filter_counts": vcf_summary.get("filter_counts", {})
    },
    "reference": fasta_summary,
    "annotation": gtf_summary,
    "optional_resources": {
        "sample_metadata": sample_metadata_summary,
        "known_variants": known_variants_summary,
        "priority_genes": priority_genes_summary,
        "regulatory_regions": regulatory_regions_summary
    }
}

if issues:
    write_csv(
        OUTDIR / "validation_report.csv",
        issues,
        ["severity", "field", "issue"]
    )
else:
    write_csv(
        OUTDIR / "validation_report.csv",
        [{
            "severity": "PASS",
            "field": "all",
            "issue": "No validation issues found"
        }],
        ["severity", "field", "issue"]
    )

record_rows = []
for record in vcf_summary.get("records", []):
    record_rows.append({
        "line": record["line"],
        "chrom": record["chrom"],
        "pos": record["pos"],
        "id": record["id"],
        "ref": record["ref"],
        "alt": record["alt"],
        "filter": record["filter"],
        "allele_count": record["allele_count"]
    })

write_tsv(
    OUTDIR / "vcf_record_summary.tsv",
    record_rows,
    ["line", "chrom", "pos", "id", "ref", "alt", "filter", "allele_count"]
)

with (OUTDIR / "input_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "genome_assembly", "value": genome_assembly},
    {"metric": "vcf_records", "value": vcf_summary.get("record_count", 0)},
    {"metric": "vcf_samples", "value": len(vcf_summary.get("sample_names", []))},
    {"metric": "fasta_contigs", "value": fasta_summary.get("contig_count", 0)},
    {"metric": "gtf_genes", "value": gtf_summary.get("gene_count", 0)},
    {"metric": "known_variant_records", "value": known_variants_summary.get("record_count", 0)},
    {"metric": "priority_genes", "value": priority_genes_summary.get("gene_count", 0)},
    {"metric": "regulatory_regions", "value": regulatory_regions_summary.get("region_count", 0)},
    {"metric": "issue_count", "value": len(issues)}
]

write_tsv(
    OUTDIR / "validation_summary.tsv",
    summary_rows,
    ["metric", "value"]
)

print("VCF input validation complete.")
print(f"Status: {status}")
print(f"VCF records: {vcf_summary.get('record_count', 0)}")
print(f"VCF samples: {len(vcf_summary.get('sample_names', []))}")
print(f"Outputs written to: {OUTDIR}")

if status == "ERROR":
    raise SystemExit(f"Validation failed. See {OUTDIR / 'validation_report.csv'}")