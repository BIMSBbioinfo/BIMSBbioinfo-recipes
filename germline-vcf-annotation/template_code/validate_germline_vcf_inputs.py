#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("validate_germline_vcf_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

DEFAULT_INPUTS = {
    "VCF_FILE": "input/variants/germline_family_variants.vcf",
    "SAMPLE_METADATA": "input/sample_metadata.tsv",
    "PEDIGREE": "input/pedigree.ped",
    "PHENOTYPES": "input/phenotypes.tsv",
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION": "input/annotation/gene_annotation.gtf",
    "REGULATORY_REGIONS": "input/annotation/regulatory_regions.bed",
    "POPULATION_FREQUENCIES": "input/databases/population_frequencies.tsv",
    "CLINICAL_VARIANTS": "input/databases/clinical_variants.tsv",
    "DISEASE_GENES": "input/databases/disease_genes.tsv",
    "GENE_PANELS": "input/databases/gene_panels.tsv",
}

REQUIRED_INPUTS = [
    "VCF_FILE",
    "SAMPLE_METADATA",
    "PEDIGREE",
    "GENOME_FASTA",
    "GENE_ANNOTATION",
]

OPTIONAL_INPUTS = [
    "PHENOTYPES",
    "REGULATORY_REGIONS",
    "POPULATION_FREQUENCIES",
    "CLINICAL_VARIANTS",
    "DISEASE_GENES",
    "GENE_PANELS",
]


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
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, section, item, message):
    issues.append({
        "severity": severity,
        "section": section,
        "item": item,
        "message": message,
    })


def parse_int(value):
    try:
        return int(value)
    except Exception:
        return None


def parse_float(value):
    try:
        return float(value)
    except Exception:
        return None


def parse_info(info_text):
    info = {}
    if info_text in {"", "."}:
        return info
    for item in info_text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def parse_genotype_class(gt):
    if gt is None or gt == "" or gt == ".":
        return "missing"
    gt = gt.replace("|", "/")
    alleles = gt.split("/")
    if any(allele == "." for allele in alleles):
        return "missing"
    if all(allele == "0" for allele in alleles):
        return "hom_ref"
    if len(set(alleles)) == 1:
        return "hom_alt"
    return "het"


def parse_ad_depth(ad_value):
    if not ad_value or ad_value == ".":
        return None
    depths = []
    for value in ad_value.split(","):
        parsed = parse_int(value)
        if parsed is None:
            return None
        depths.append(parsed)
    return sum(depths)


def variant_type(ref, alt):
    if alt.startswith("<") and alt.endswith(">"):
        return "symbolic"
    if len(ref) == 1 and len(alt) == 1:
        return "snp"
    if len(ref) < len(alt):
        return "insertion"
    if len(ref) > len(alt):
        return "deletion"
    return "complex"


def load_inputs():
    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            raw_inputs = json.load(fh)
    else:
        raw_inputs = {}

    resolved = {}
    for key, default in DEFAULT_INPUTS.items():
        resolved[key] = normalize_optional_path(get_input_value(raw_inputs, key, default))
    return resolved


def validate_paths(paths, issues):
    rows = []
    for key in REQUIRED_INPUTS + OPTIONAL_INPUTS:
        path = paths.get(key)
        required = key in REQUIRED_INPUTS

        if path is None:
            if required:
                add_issue(issues, "ERROR", "input_paths", key, f"{key} was not provided")
            rows.append({
                "name": key,
                "path": "",
                "required": "yes" if required else "no",
                "exists": "no",
                "size_bytes": "",
            })
            continue

        exists = path.exists()
        rows.append({
            "name": key,
            "path": str(path),
            "required": "yes" if required else "no",
            "exists": "yes" if exists else "no",
            "size_bytes": path.stat().st_size if exists and path.is_file() else "",
        })

        if not exists:
            if required:
                add_issue(issues, "ERROR", "input_paths", key, f"Required file does not exist: {path}")
            else:
                add_issue(issues, "WARNING", "input_paths", key, f"Optional file does not exist: {path}")
        elif not path.is_file():
            add_issue(issues, "ERROR", "input_paths", key, f"Path is not a file: {path}")

    return rows


def parse_fasta(fasta_path, issues):
    contigs = {}
    current = None
    length = 0

    if fasta_path is None or not fasta_path.exists():
        return contigs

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
                        add_issue(issues, "ERROR", "reference", "GENOME_FASTA", f"Empty FASTA header at line {line_number}")
                    elif current in contigs:
                        add_issue(issues, "ERROR", "reference", "GENOME_FASTA", f"Duplicate FASTA contig: {current}")
                    continue
                if current is None:
                    add_issue(issues, "ERROR", "reference", "GENOME_FASTA", f"Sequence before first FASTA header at line {line_number}")
                    continue
                if re.search(r"[^ACGTNacgtn]", line):
                    add_issue(issues, "WARNING", "reference", "GENOME_FASTA", f"Non-ACGTN base at line {line_number}")
                length += len(line)
        if current is not None:
            contigs[current] = length
    except Exception as exc:
        add_issue(issues, "ERROR", "reference", "GENOME_FASTA", f"Could not read FASTA: {exc}")

    if not contigs:
        add_issue(issues, "ERROR", "reference", "GENOME_FASTA", "No FASTA contigs found")
    return contigs


def parse_gtf(gtf_path, fasta_contigs, issues):
    summary = Counter()
    gene_ids = set()
    gene_names = set()
    transcript_ids = set()
    contigs = set()

    if gtf_path is None or not gtf_path.exists():
        return {
            "feature_counts": summary,
            "gene_ids": gene_ids,
            "gene_names": gene_names,
            "transcript_ids": transcript_ids,
            "contigs": contigs,
        }

    try:
        with open_text(gtf_path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) != 9:
                    add_issue(issues, "ERROR", "annotation", "GENE_ANNOTATION", f"GTF line {line_number} does not have 9 columns")
                    continue

                chrom, source, feature, start, end, score, strand, frame, attributes = parts
                summary[feature] += 1
                contigs.add(chrom)

                if fasta_contigs and chrom not in fasta_contigs:
                    add_issue(issues, "WARNING", "annotation", "GENE_ANNOTATION", f"GTF contig {chrom} not found in FASTA")

                start_i = parse_int(start)
                end_i = parse_int(end)
                if start_i is None or end_i is None or start_i < 1 or end_i < start_i:
                    add_issue(issues, "ERROR", "annotation", "GENE_ANNOTATION", f"Invalid coordinates at line {line_number}: {start}-{end}")

                gene_id_match = re.search(r'gene_id\s+"([^"]+)"', attributes)
                gene_name_match = re.search(r'gene_name\s+"([^"]+)"', attributes)
                transcript_id_match = re.search(r'transcript_id\s+"([^"]+)"', attributes)

                if gene_id_match:
                    gene_ids.add(gene_id_match.group(1))
                if gene_name_match:
                    gene_names.add(gene_name_match.group(1))
                if transcript_id_match:
                    transcript_ids.add(transcript_id_match.group(1))

    except Exception as exc:
        add_issue(issues, "ERROR", "annotation", "GENE_ANNOTATION", f"Could not read GTF: {exc}")

    if not summary:
        add_issue(issues, "ERROR", "annotation", "GENE_ANNOTATION", "No GTF records found")
    if "gene" not in summary:
        add_issue(issues, "WARNING", "annotation", "GENE_ANNOTATION", "No gene features found")
    if "exon" not in summary:
        add_issue(issues, "WARNING", "annotation", "GENE_ANNOTATION", "No exon features found")

    return {
        "feature_counts": summary,
        "gene_ids": gene_ids,
        "gene_names": gene_names,
        "transcript_ids": transcript_ids,
        "contigs": contigs,
    }


def validate_regulatory_bed(path, fasta_contigs, issues):
    rows = 0
    if path is None or not path.exists():
        return rows

    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                rows += 1
                parts = line.split("\t")
                if len(parts) < 3:
                    add_issue(issues, "ERROR", "annotation", "REGULATORY_REGIONS", f"BED line {line_number} has fewer than 3 columns")
                    continue
                chrom, start, end = parts[0], parts[1], parts[2]
                start_i = parse_int(start)
                end_i = parse_int(end)
                if fasta_contigs and chrom not in fasta_contigs:
                    add_issue(issues, "WARNING", "annotation", "REGULATORY_REGIONS", f"BED contig {chrom} not found in FASTA")
                if start_i is None or end_i is None or start_i < 0 or end_i <= start_i:
                    add_issue(issues, "ERROR", "annotation", "REGULATORY_REGIONS", f"Invalid BED coordinates at line {line_number}: {start}-{end}")
    except Exception as exc:
        add_issue(issues, "ERROR", "annotation", "REGULATORY_REGIONS", f"Could not read BED: {exc}")

    return rows


def validate_vcf(vcf_path, fasta_contigs, issues):
    meta_count = 0
    header = None
    samples = []
    variant_rows = []
    filter_counts = Counter()
    variant_type_counts = Counter()
    format_counts = Counter()
    contig_headers = {}
    duplicate_ids = set()
    seen_ids = set()
    sample_stats = defaultdict(lambda: {
        "called": 0,
        "missing": 0,
        "hom_ref": 0,
        "het": 0,
        "hom_alt": 0,
        "non_ref": 0,
        "depth_sum": 0,
        "depth_count": 0,
        "gq_sum": 0,
        "gq_count": 0,
    })

    if vcf_path is None or not vcf_path.exists():
        return {
            "samples": [],
            "records": [],
            "filter_counts": filter_counts,
            "variant_type_counts": variant_type_counts,
            "format_counts": format_counts,
            "sample_stats": sample_stats,
            "meta_count": 0,
            "contig_headers": contig_headers,
            "duplicate_ids": duplicate_ids,
        }

    try:
        with open_text(vcf_path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.rstrip("\n")
                if not line:
                    continue
                if line.startswith("##"):
                    meta_count += 1
                    match = re.match(r"##contig=<ID=([^,>]+)(?:,length=([0-9]+))?", line)
                    if match:
                        contig_headers[match.group(1)] = parse_int(match.group(2)) if match.group(2) else None
                    continue
                if line.startswith("#CHROM"):
                    header = line.split("\t")
                    if len(header) < 8:
                        add_issue(issues, "ERROR", "vcf", "VCF_FILE", "#CHROM header has fewer than 8 columns")
                    samples = header[9:] if len(header) > 9 else []
                    if not samples:
                        add_issue(issues, "ERROR", "vcf", "VCF_FILE", "VCF contains no genotype sample columns")
                    if len(samples) != len(set(samples)):
                        add_issue(issues, "ERROR", "vcf", "VCF_FILE", "VCF sample names are not unique")
                    continue
                if line.startswith("#"):
                    continue

                if header is None:
                    add_issue(issues, "ERROR", "vcf", "VCF_FILE", f"Variant row appears before #CHROM header at line {line_number}")
                    continue

                parts = line.split("\t")
                if len(parts) < 8:
                    add_issue(issues, "ERROR", "vcf", "VCF_FILE", f"VCF record line {line_number} has fewer than 8 columns")
                    continue
                if len(parts) != len(header):
                    add_issue(issues, "ERROR", "vcf", "VCF_FILE", f"VCF record line {line_number} has {len(parts)} columns, expected {len(header)}")
                    continue

                chrom, pos, variant_id, ref, alt, qual, filter_value, info_text = parts[:8]
                pos_i = parse_int(pos)
                info = parse_info(info_text)

                if pos_i is None or pos_i < 1:
                    add_issue(issues, "ERROR", "vcf", variant_id or f"line_{line_number}", f"Invalid VCF position: {pos}")
                    continue

                if fasta_contigs and chrom not in fasta_contigs:
                    add_issue(issues, "ERROR", "vcf", variant_id or f"line_{line_number}", f"VCF contig {chrom} not found in FASTA")
                elif fasta_contigs and pos_i > fasta_contigs[chrom]:
                    add_issue(issues, "ERROR", "vcf", variant_id or f"line_{line_number}", f"VCF position {chrom}:{pos_i} is outside FASTA contig length")

                if variant_id and variant_id != ".":
                    if variant_id in seen_ids:
                        duplicate_ids.add(variant_id)
                    seen_ids.add(variant_id)

                if not re.fullmatch(r"[ACGTNacgtn]+", ref):
                    add_issue(issues, "ERROR", "vcf", variant_id or f"{chrom}:{pos}", f"Invalid REF allele: {ref}")

                alts = alt.split(",")
                if len(alts) > 1:
                    variant_type_counts["multiallelic_records"] += 1

                for alt_allele in alts:
                    if not re.fullmatch(r"([ACGTNacgtn]+|<[^>]+>)", alt_allele):
                        add_issue(issues, "ERROR", "vcf", variant_id or f"{chrom}:{pos}", f"Invalid ALT allele: {alt_allele}")
                    variant_type_counts[variant_type(ref, alt_allele)] += 1

                filter_counts[filter_value] += 1

                format_keys = []
                sample_values = []
                if len(parts) > 8:
                    format_keys = parts[8].split(":")
                    sample_values = parts[9:]
                    for key in format_keys:
                        format_counts[key] += 1
                    if "GT" not in format_keys:
                        add_issue(issues, "ERROR", "vcf", variant_id or f"{chrom}:{pos}", "FORMAT does not contain GT")
                    if "AD" not in format_keys:
                        add_issue(issues, "WARNING", "vcf", variant_id or f"{chrom}:{pos}", "FORMAT does not contain AD")
                    if "DP" not in format_keys:
                        add_issue(issues, "WARNING", "vcf", variant_id or f"{chrom}:{pos}", "FORMAT does not contain DP")
                    if "GQ" not in format_keys:
                        add_issue(issues, "WARNING", "vcf", variant_id or f"{chrom}:{pos}", "FORMAT does not contain GQ")

                for sample, sample_text in zip(samples, sample_values):
                    values = sample_text.split(":")
                    fmt = {key: values[idx] if idx < len(values) else "" for idx, key in enumerate(format_keys)}
                    gt_class = parse_genotype_class(fmt.get("GT"))

                    if gt_class == "missing":
                        sample_stats[sample]["missing"] += 1
                    else:
                        sample_stats[sample]["called"] += 1
                        sample_stats[sample][gt_class] += 1
                        if gt_class in {"het", "hom_alt"}:
                            sample_stats[sample]["non_ref"] += 1

                    depth = parse_int(fmt.get("DP", ""))
                    if depth is None:
                        depth = parse_ad_depth(fmt.get("AD", ""))
                    if depth is not None:
                        sample_stats[sample]["depth_sum"] += depth
                        sample_stats[sample]["depth_count"] += 1

                    gq = parse_float(fmt.get("GQ", ""))
                    if gq is not None:
                        sample_stats[sample]["gq_sum"] += gq
                        sample_stats[sample]["gq_count"] += 1

                variant_rows.append({
                    "chrom": chrom,
                    "pos": pos_i,
                    "variant_id": variant_id,
                    "ref": ref,
                    "alt": alt,
                    "filter": filter_value,
                    "gene": info.get("GENE", ""),
                    "effect": info.get("EFFECT", ""),
                    "line_number": line_number,
                })

    except Exception as exc:
        add_issue(issues, "ERROR", "vcf", "VCF_FILE", f"Could not read VCF: {exc}")

    if header is None:
        add_issue(issues, "ERROR", "vcf", "VCF_FILE", "Missing #CHROM header")
    if not variant_rows:
        add_issue(issues, "ERROR", "vcf", "VCF_FILE", "No variant records found")
    if duplicate_ids:
        add_issue(issues, "WARNING", "vcf", "VCF_FILE", "Duplicate variant IDs: " + ", ".join(sorted(duplicate_ids)))

    return {
        "samples": samples,
        "records": variant_rows,
        "filter_counts": filter_counts,
        "variant_type_counts": variant_type_counts,
        "format_counts": format_counts,
        "sample_stats": sample_stats,
        "meta_count": meta_count,
        "contig_headers": contig_headers,
        "duplicate_ids": duplicate_ids,
    }


def read_table(path, delimiter="\t"):
    if path is None or not path.exists():
        return [], []
    with open_text(path) as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        fieldnames = reader.fieldnames or []
        rows = [dict(row) for row in reader if any((value or "").strip() for value in row.values())]
    return fieldnames, rows


def validate_metadata(path, vcf_samples, issues):
    fieldnames, rows = read_table(path)
    required = {"sample", "family_id", "role", "affected_status", "sex"}
    missing = required - set(fieldnames)
    if missing:
        add_issue(issues, "ERROR", "metadata", "SAMPLE_METADATA", "Missing columns: " + ", ".join(sorted(missing)))

    metadata_by_sample = {}
    for index, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        if not sample:
            add_issue(issues, "ERROR", "metadata", f"row_{index}", "Missing sample ID")
            continue
        if sample in metadata_by_sample:
            add_issue(issues, "ERROR", "metadata", sample, "Duplicate sample in metadata")
        metadata_by_sample[sample] = row

        affected = (row.get("affected_status") or "").strip().lower()
        if affected not in {"affected", "unaffected", "unknown"}:
            add_issue(issues, "WARNING", "metadata", sample, f"Unexpected affected_status: {affected}")
        sex = (row.get("sex") or "").strip().lower()
        if sex not in {"male", "female", "unknown"}:
            add_issue(issues, "WARNING", "metadata", sample, f"Unexpected sex value: {sex}")

    missing_metadata = sorted(set(vcf_samples) - set(metadata_by_sample))
    extra_metadata = sorted(set(metadata_by_sample) - set(vcf_samples))

    if missing_metadata:
        add_issue(issues, "ERROR", "metadata", "SAMPLE_METADATA", "VCF samples missing from metadata: " + ", ".join(missing_metadata))
    if extra_metadata:
        add_issue(issues, "WARNING", "metadata", "SAMPLE_METADATA", "Metadata samples not present in VCF: " + ", ".join(extra_metadata))

    return fieldnames, rows, metadata_by_sample


def validate_pedigree(path, vcf_samples, metadata_by_sample, issues):
    ped_rows = []
    if path is None or not path.exists():
        return ped_rows

    seen = set()
    try:
        with open_text(path) as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                parts = re.split(r"\s+", line)
                if len(parts) < 6:
                    add_issue(issues, "ERROR", "pedigree", f"line_{line_number}", "PED row has fewer than 6 columns")
                    continue

                family_id, sample, father, mother, sex_code, affected_code = parts[:6]
                if sample in seen:
                    add_issue(issues, "ERROR", "pedigree", sample, "Duplicate sample in PED")
                seen.add(sample)

                if sample not in vcf_samples:
                    add_issue(issues, "ERROR", "pedigree", sample, "PED sample not present in VCF")
                if sample not in metadata_by_sample:
                    add_issue(issues, "WARNING", "pedigree", sample, "PED sample not present in sample metadata")

                for parent_label, parent in (("father", father), ("mother", mother)):
                    if parent != "0" and parent not in vcf_samples:
                        add_issue(issues, "WARNING", "pedigree", sample, f"{parent_label} {parent} is not present in VCF samples")

                if sex_code not in {"0", "1", "2"}:
                    add_issue(issues, "WARNING", "pedigree", sample, f"Unexpected PED sex code: {sex_code}")
                if affected_code not in {"0", "1", "2"}:
                    add_issue(issues, "WARNING", "pedigree", sample, f"Unexpected PED affected code: {affected_code}")

                if sample in metadata_by_sample:
                    metadata_family = (metadata_by_sample[sample].get("family_id") or "").strip()
                    if metadata_family and metadata_family != family_id:
                        add_issue(issues, "ERROR", "pedigree", sample, f"PED family {family_id} does not match metadata family {metadata_family}")

                ped_rows.append({
                    "family_id": family_id,
                    "sample": sample,
                    "father": father,
                    "mother": mother,
                    "sex_code": sex_code,
                    "affected_code": affected_code,
                })

    except Exception as exc:
        add_issue(issues, "ERROR", "pedigree", "PEDIGREE", f"Could not read PED file: {exc}")

    missing_ped = sorted(set(vcf_samples) - {row["sample"] for row in ped_rows})
    if missing_ped:
        add_issue(issues, "WARNING", "pedigree", "PEDIGREE", "VCF samples missing from PED: " + ", ".join(missing_ped))

    return ped_rows


def validate_phenotypes(path, vcf_samples, issues):
    fieldnames, rows = read_table(path)
    if path is None or not path.exists():
        return fieldnames, rows

    required = {"sample", "hpo_id"}
    missing = required - set(fieldnames)
    if missing:
        add_issue(issues, "ERROR", "phenotypes", "PHENOTYPES", "Missing columns: " + ", ".join(sorted(missing)))

    for index, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        hpo_id = (row.get("hpo_id") or "").strip()
        if sample and sample not in vcf_samples:
            add_issue(issues, "WARNING", "phenotypes", sample, "Phenotype sample not present in VCF")
        if hpo_id and not re.fullmatch(r"HP:[0-9]{7}", hpo_id):
            add_issue(issues, "WARNING", "phenotypes", f"row_{index}", f"Unexpected HPO ID format: {hpo_id}")

    return fieldnames, rows


def validate_database(path, label, required_columns, issues):
    fieldnames, rows = read_table(path)
    if path is None or not path.exists():
        return fieldnames, rows

    missing = set(required_columns) - set(fieldnames)
    if missing:
        add_issue(issues, "ERROR", "databases", label, "Missing columns: " + ", ".join(sorted(missing)))

    return fieldnames, rows


def build_sample_summary(vcf_samples, metadata_by_sample, sample_stats):
    rows = []
    for sample in vcf_samples:
        metadata = metadata_by_sample.get(sample, {})
        stats = sample_stats[sample]
        called = stats["called"]
        missing = stats["missing"]
        total = called + missing
        mean_depth = stats["depth_sum"] / stats["depth_count"] if stats["depth_count"] else ""
        mean_gq = stats["gq_sum"] / stats["gq_count"] if stats["gq_count"] else ""

        rows.append({
            "sample": sample,
            "family_id": metadata.get("family_id", ""),
            "role": metadata.get("role", ""),
            "affected_status": metadata.get("affected_status", ""),
            "sex": metadata.get("sex", ""),
            "called_genotypes": called,
            "missing_genotypes": missing,
            "call_rate": round(called / total, 6) if total else "",
            "hom_ref": stats["hom_ref"],
            "het": stats["het"],
            "hom_alt": stats["hom_alt"],
            "non_ref_genotypes": stats["non_ref"],
            "mean_depth": round(mean_depth, 3) if mean_depth != "" else "",
            "mean_gq": round(mean_gq, 3) if mean_gq != "" else "",
        })

    return rows


def build_family_summary(metadata_rows, ped_rows, phenotype_rows):
    family_samples = defaultdict(list)
    affected_counts = Counter()
    phenotype_counts = Counter()

    for row in metadata_rows:
        family = row.get("family_id", "")
        sample = row.get("sample", "")
        if family and sample:
            family_samples[family].append(sample)
            if row.get("affected_status") == "affected":
                affected_counts[family] += 1

    sample_to_family = {row.get("sample"): row.get("family_id") for row in metadata_rows}
    for row in phenotype_rows:
        family = sample_to_family.get(row.get("sample"))
        if family:
            phenotype_counts[family] += 1

    ped_by_family = defaultdict(list)
    for row in ped_rows:
        ped_by_family[row["family_id"]].append(row["sample"])

    families = sorted(set(family_samples) | set(ped_by_family))

    return [
        {
            "family_id": family,
            "metadata_samples": len(family_samples.get(family, [])),
            "pedigree_samples": len(ped_by_family.get(family, [])),
            "affected_samples": affected_counts.get(family, 0),
            "phenotype_rows": phenotype_counts.get(family, 0),
            "samples": ",".join(sorted(family_samples.get(family, []))),
        }
        for family in families
    ]


def html_report(status, summary, issues):
    issue_rows = "".join(
        "<tr>"
        f"<td>{html.escape(row['severity'])}</td>"
        f"<td>{html.escape(row['section'])}</td>"
        f"<td>{html.escape(row['item'])}</td>"
        f"<td>{html.escape(row['message'])}</td>"
        "</tr>"
        for row in issues
    )

    if not issue_rows:
        issue_rows = '<tr><td colspan="4">No validation issues found</td></tr>'

    metrics = "".join(
        f"<li><strong>{html.escape(str(key))}:</strong> {html.escape(str(value))}</li>"
        for key, value in summary.items()
    )

    return f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Germline VCF input validation</title>
</head>
<body>
  <h1>Germline VCF input validation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <h2>Summary</h2>
  <ul>
    {metrics}
  </ul>
  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr>
    </thead>
    <tbody>
      {issue_rows}
    </tbody>
  </table>
</body>
</html>
"""


def main():
    issues = []
    paths = load_inputs()

    input_rows = validate_paths(paths, issues)

    fasta_contigs = parse_fasta(paths["GENOME_FASTA"], issues)
    gtf_summary = parse_gtf(paths["GENE_ANNOTATION"], fasta_contigs, issues)
    regulatory_rows = validate_regulatory_bed(paths["REGULATORY_REGIONS"], fasta_contigs, issues)
    vcf_info = validate_vcf(paths["VCF_FILE"], fasta_contigs, issues)

    metadata_fields, metadata_rows, metadata_by_sample = validate_metadata(
        paths["SAMPLE_METADATA"],
        vcf_info["samples"],
        issues,
    )
    ped_rows = validate_pedigree(paths["PEDIGREE"], vcf_info["samples"], metadata_by_sample, issues)
    phenotype_fields, phenotype_rows = validate_phenotypes(paths["PHENOTYPES"], vcf_info["samples"], issues)

    pop_fields, pop_rows = validate_database(
        paths["POPULATION_FREQUENCIES"],
        "POPULATION_FREQUENCIES",
        ["variant_id", "chrom", "pos", "ref", "alt", "gnomad_af"],
        issues,
    )
    clinical_fields, clinical_rows = validate_database(
        paths["CLINICAL_VARIANTS"],
        "CLINICAL_VARIANTS",
        ["variant_id", "chrom", "pos", "ref", "alt", "clinical_significance"],
        issues,
    )
    disease_fields, disease_rows = validate_database(
        paths["DISEASE_GENES"],
        "DISEASE_GENES",
        ["gene_id", "gene_name", "mode_of_inheritance", "hpo_terms"],
        issues,
    )
    panel_fields, panel_rows = validate_database(
        paths["GENE_PANELS"],
        "GENE_PANELS",
        ["panel_name", "gene_name"],
        issues,
    )

    disease_gene_names = {row.get("gene_name", "") for row in disease_rows if row.get("gene_name")}
    panel_gene_names = {row.get("gene_name", "") for row in panel_rows if row.get("gene_name")}
    annotated_gene_names = gtf_summary["gene_names"]

    if disease_gene_names and annotated_gene_names and not disease_gene_names & annotated_gene_names:
        add_issue(issues, "WARNING", "databases", "DISEASE_GENES", "Disease genes do not overlap gene annotation gene names")
    if panel_gene_names and annotated_gene_names and not panel_gene_names & annotated_gene_names:
        add_issue(issues, "WARNING", "databases", "GENE_PANELS", "Gene panel entries do not overlap gene annotation gene names")

    sample_summary_rows = build_sample_summary(vcf_info["samples"], metadata_by_sample, vcf_info["sample_stats"])
    family_summary_rows = build_family_summary(metadata_rows, ped_rows, phenotype_rows)

    vcf_summary_rows = [
        {"metric": "metadata_header_lines", "value": vcf_info["meta_count"]},
        {"metric": "sample_count", "value": len(vcf_info["samples"])},
        {"metric": "variant_records", "value": len(vcf_info["records"])},
        {"metric": "pass_records", "value": vcf_info["filter_counts"].get("PASS", 0)},
        {"metric": "non_pass_records", "value": len(vcf_info["records"]) - vcf_info["filter_counts"].get("PASS", 0)},
        {"metric": "multiallelic_records", "value": vcf_info["variant_type_counts"].get("multiallelic_records", 0)},
        {"metric": "snp_alleles", "value": vcf_info["variant_type_counts"].get("snp", 0)},
        {"metric": "insertion_alleles", "value": vcf_info["variant_type_counts"].get("insertion", 0)},
        {"metric": "deletion_alleles", "value": vcf_info["variant_type_counts"].get("deletion", 0)},
        {"metric": "complex_alleles", "value": vcf_info["variant_type_counts"].get("complex", 0)},
    ]

    resource_rows = [
        {"resource": "GENOME_FASTA", "records": len(fasta_contigs), "details": "contigs"},
        {
            "resource": "GENE_ANNOTATION",
            "records": sum(gtf_summary["feature_counts"].values()),
            "details": f"genes={len(gtf_summary['gene_ids'])}; transcripts={len(gtf_summary['transcript_ids'])}",
        },
        {"resource": "REGULATORY_REGIONS", "records": regulatory_rows, "details": "BED intervals"},
        {"resource": "SAMPLE_METADATA", "records": len(metadata_rows), "details": "sample rows"},
        {"resource": "PEDIGREE", "records": len(ped_rows), "details": "PED rows"},
        {"resource": "PHENOTYPES", "records": len(phenotype_rows), "details": "phenotype rows"},
        {"resource": "POPULATION_FREQUENCIES", "records": len(pop_rows), "details": "frequency rows"},
        {"resource": "CLINICAL_VARIANTS", "records": len(clinical_rows), "details": "clinical rows"},
        {"resource": "DISEASE_GENES", "records": len(disease_rows), "details": "disease gene rows"},
        {"resource": "GENE_PANELS", "records": len(panel_rows), "details": "panel rows"},
    ]

    error_count = sum(1 for row in issues if row["severity"] == "ERROR")
    warning_count = sum(1 for row in issues if row["severity"] == "WARNING")
    status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

    issue_rows = issues
    if not issue_rows:
        issue_rows = [{
            "severity": "PASS",
            "section": "ALL",
            "item": "",
            "message": "No germline VCF input validation issues found",
        }]

    write_csv(
        OUTDIR / "validation_issues.csv",
        issue_rows,
        ["severity", "section", "item", "message"],
    )
    write_tsv(
        OUTDIR / "input_files_summary.tsv",
        input_rows,
        ["name", "path", "required", "exists", "size_bytes"],
    )
    write_tsv(
        OUTDIR / "validated_paths.tsv",
        [{"name": key, "path": str(value) if value is not None else ""} for key, value in paths.items()],
        ["name", "path"],
    )
    write_tsv(OUTDIR / "vcf_summary.tsv", vcf_summary_rows, ["metric", "value"])
    write_tsv(
        OUTDIR / "sample_summary.tsv",
        sample_summary_rows,
        [
            "sample",
            "family_id",
            "role",
            "affected_status",
            "sex",
            "called_genotypes",
            "missing_genotypes",
            "call_rate",
            "hom_ref",
            "het",
            "hom_alt",
            "non_ref_genotypes",
            "mean_depth",
            "mean_gq",
        ],
    )
    write_tsv(
        OUTDIR / "family_summary.tsv",
        family_summary_rows,
        ["family_id", "metadata_samples", "pedigree_samples", "affected_samples", "phenotype_rows", "samples"],
    )
    write_tsv(
        OUTDIR / "resource_summary.tsv",
        resource_rows,
        ["resource", "records", "details"],
    )

    summary = {
        "status": status,
        "errors": error_count,
        "warnings": warning_count,
        "samples": len(vcf_info["samples"]),
        "families": len(family_summary_rows),
        "variant_records": len(vcf_info["records"]),
        "pass_records": vcf_info["filter_counts"].get("PASS", 0),
        "metadata_samples": len(metadata_rows),
        "pedigree_rows": len(ped_rows),
        "phenotype_rows": len(phenotype_rows),
        "population_frequency_rows": len(pop_rows),
        "clinical_variant_rows": len(clinical_rows),
        "disease_gene_rows": len(disease_rows),
        "gene_panel_rows": len(panel_rows),
    }

    with (OUTDIR / "validation_manifest.json").open("w", encoding="utf-8") as fh:
        json.dump({
            "status": status,
            "summary": summary,
            "inputs": {key: str(value) if value is not None else "" for key, value in paths.items()},
            "outputs": {
                "validation_issues": str(OUTDIR / "validation_issues.csv"),
                "input_files_summary": str(OUTDIR / "input_files_summary.tsv"),
                "validated_paths": str(OUTDIR / "validated_paths.tsv"),
                "vcf_summary": str(OUTDIR / "vcf_summary.tsv"),
                "sample_summary": str(OUTDIR / "sample_summary.tsv"),
                "family_summary": str(OUTDIR / "family_summary.tsv"),
                "resource_summary": str(OUTDIR / "resource_summary.tsv"),
                "report": str(OUTDIR / "report.html"),
            },
        }, fh, indent=2)

    (OUTDIR / "report.html").write_text(html_report(status, summary, issues), encoding="utf-8")

    print("Germline VCF input validation complete.")
    print(f"Status: {status}")
    print(f"Samples: {len(vcf_info['samples'])}")
    print(f"Families: {len(family_summary_rows)}")
    print(f"Variant records: {len(vcf_info['records'])}")
    print(f"Errors: {error_count}")
    print(f"Warnings: {warning_count}")
    print(f"Outputs written to: {OUTDIR}")

    if error_count:
        raise SystemExit(f"Germline VCF input validation failed. See {OUTDIR / 'validation_issues.csv'}")


if __name__ == "__main__":
    main()