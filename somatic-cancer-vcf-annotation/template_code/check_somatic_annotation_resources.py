#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("check_somatic_annotation_resources")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
RESOLVED_INPUTS = Path("validate_somatic_vcf_inputs/resolved_inputs.json")

DEFAULTS = {
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION_GTF": "input/reference/annotation.gtf",
    "POPULATION_FREQUENCIES": "input/reference/population_frequencies.tsv",
    "CANCER_GENE_TABLE": "input/reference/cancer_genes.tsv",
    "CANCER_VARIANT_ANNOTATIONS": "input/reference/cancer_variant_annotations.tsv",
    "TARGET_REGIONS_BED": "input/reference/target_regions.bed",
    "GENE_SETS": "input/reference/cancer_gene_sets.gmt",
    "GENOME_ASSEMBLY": "hg38",
}


def get_input_value(data, key, default):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested in ("value", "path", "input", "default"):
            if nested in value:
                return value[nested]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def resolve_inputs():
    data = {}

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            data.update(json.load(fh))

    if RESOLVED_INPUTS.exists():
        with RESOLVED_INPUTS.open("r", encoding="utf-8") as fh:
            data.update(json.load(fh))

    resolved = {}
    for key, default in DEFAULTS.items():
        resolved[key] = str(get_input_value(data, key, default)).strip()

    return resolved


def add_issue(issues, severity, resource, item, message):
    issues.append({
        "severity": severity,
        "resource": resource,
        "item": item,
        "message": message,
    })


def write_table(path, rows, fields, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fields,
            delimiter=delimiter,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def split_fields(line):
    line = line.rstrip("\n\r")
    if "\t" in line:
        return line.split("\t")
    if "\\t" in line:
        return line.split("\\t")
    if "," in line:
        return line.split(",")
    return line.split()


def read_table(path, resource_name, required_columns, issues, optional=False):
    if not path.exists():
        severity = "WARNING" if optional else "ERROR"
        add_issue(issues, severity, resource_name, str(path), "Resource file does not exist")
        return [], []

    try:
        lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    except Exception as exc:
        add_issue(issues, "ERROR", resource_name, str(path), f"Could not read resource: {exc}")
        return [], []

    content = [
        line for line in lines
        if line.strip() and not line.lstrip().startswith("#")
    ]

    if not content:
        severity = "WARNING" if optional else "ERROR"
        add_issue(issues, severity, resource_name, str(path), "Resource has no data rows")
        return [], []

    header = [field.strip() for field in split_fields(content[0])]
    missing = sorted(set(required_columns) - set(header))

    if missing:
        add_issue(
            issues,
            "ERROR",
            resource_name,
            str(path),
            "Missing required column(s): " + ", ".join(missing),
        )

    rows = []

    for row_number, line in enumerate(content[1:], start=2):
        values = [value.strip() for value in split_fields(line)]

        if len(values) != len(header):
            add_issue(
                issues,
                "ERROR",
                resource_name,
                f"line_{row_number}",
                f"Row has {len(values)} fields but header has {len(header)}",
            )
            continue

        row = dict(zip(header, values))
        if any(value for value in row.values()):
            rows.append(row)

    return header, rows


def parse_float(value):
    try:
        return float(value)
    except Exception:
        return None


def parse_int(value):
    try:
        return int(float(value))
    except Exception:
        return None


def variant_id_from_row(row):
    chrom = (row.get("chrom") or row.get("#CHROM") or "").strip()
    pos = (row.get("pos") or row.get("POS") or "").strip()
    ref = (row.get("ref") or row.get("REF") or "").strip()
    alt = (row.get("alt") or row.get("ALT") or "").strip()
    if chrom and pos and ref and alt:
        return f"{chrom}:{pos}:{ref}:{alt}"
    return ""


def parse_fasta(path, issues):
    rows = []

    if not path.exists():
        add_issue(issues, "ERROR", "GENOME_FASTA", str(path), "Genome FASTA does not exist")
        return rows

    current = None
    length = 0
    gc = 0
    n_bases = 0
    non_acgtn = 0

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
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
                            "n_bases": n_bases,
                            "non_acgtn_bases": non_acgtn,
                        })

                    current = line[1:].split()[0]
                    length = 0
                    gc = 0
                    n_bases = 0
                    non_acgtn = 0
                    continue

                seq = line.upper()
                length += len(seq)
                gc += seq.count("G") + seq.count("C")
                n_bases += seq.count("N")
                non_acgtn += sum(1 for base in seq if base not in {"A", "C", "G", "T", "N"})

    except Exception as exc:
        add_issue(issues, "ERROR", "GENOME_FASTA", str(path), f"Could not parse FASTA: {exc}")
        return rows

    if current is not None:
        rows.append({
            "contig": current,
            "length": length,
            "gc_fraction": round(gc / length, 5) if length else 0,
            "n_bases": n_bases,
            "non_acgtn_bases": non_acgtn,
        })

    if not rows:
        add_issue(issues, "ERROR", "GENOME_FASTA", str(path), "No FASTA contigs found")

    for row in rows:
        if int(row["non_acgtn_bases"]) > 0:
            add_issue(
                issues,
                "WARNING",
                "GENOME_FASTA",
                row["contig"],
                "Contig contains bases outside A/C/G/T/N",
            )

    return rows


def parse_gtf_attributes(text):
    attrs = {}
    for key, value in re.findall(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', text):
        attrs[key] = value
    return attrs


def parse_gtf(path, fasta_contigs, issues):
    feature_counts = Counter()
    transcript_ids = set()
    contig_counts = Counter()

    genes = {}
    exons_by_gene = Counter()
    transcripts_by_gene = Counter()

    if not path.exists():
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", str(path), "GTF file does not exist")
        return [], [], []

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                fields = line.split("\t")
                if len(fields) != 9:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENE_ANNOTATION_GTF",
                        f"line_{line_number}",
                        "GTF row does not have 9 columns",
                    )
                    continue

                chrom, source, feature, start_s, end_s, score, strand, frame, attrs_text = fields
                attrs = parse_gtf_attributes(attrs_text)

                gene_id = attrs.get("gene_id", "")
                gene_name = attrs.get("gene_name", gene_id)
                gene_biotype = attrs.get("gene_biotype", attrs.get("transcript_biotype", ""))
                transcript_id = attrs.get("transcript_id", "")

                feature_counts[feature] += 1
                contig_counts[chrom] += 1

                if fasta_contigs and chrom not in fasta_contigs:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENE_ANNOTATION_GTF",
                        chrom,
                        "GTF contig is not present in genome FASTA",
                    )

                start = parse_int(start_s)
                end = parse_int(end_s)

                if start is None or end is None or start <= 0 or end < start:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENE_ANNOTATION_GTF",
                        f"line_{line_number}",
                        "Invalid start/end coordinates",
                    )

                if feature in {"gene", "transcript", "exon", "CDS"} and not gene_id:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENE_ANNOTATION_GTF",
                        f"line_{line_number}",
                        "Feature is missing gene_id",
                    )

                if gene_id:
                    if gene_id not in genes:
                        genes[gene_id] = {
                            "gene_id": gene_id,
                            "gene_name": gene_name,
                            "contig": chrom,
                            "start": start if start is not None else "",
                            "end": end if end is not None else "",
                            "strand": strand,
                            "gene_biotype": gene_biotype,
                            "transcript_count": 0,
                            "exon_count": 0,
                            "cds_count": 0,
                        }
                    else:
                        if start is not None:
                            old_start = genes[gene_id]["start"]
                            genes[gene_id]["start"] = min(old_start, start) if old_start != "" else start
                        if end is not None:
                            old_end = genes[gene_id]["end"]
                            genes[gene_id]["end"] = max(old_end, end) if old_end != "" else end
                        if not genes[gene_id]["gene_name"]:
                            genes[gene_id]["gene_name"] = gene_name
                        if not genes[gene_id]["gene_biotype"]:
                            genes[gene_id]["gene_biotype"] = gene_biotype

                    if feature == "transcript" and transcript_id:
                        transcript_ids.add(transcript_id)
                        transcripts_by_gene[gene_id] += 1

                    if feature == "exon":
                        exons_by_gene[gene_id] += 1

                    if feature == "CDS":
                        genes[gene_id]["cds_count"] += 1

    except Exception as exc:
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", str(path), f"Could not parse GTF: {exc}")
        return [], [], []

    for gene_id, row in genes.items():
        row["transcript_count"] = transcripts_by_gene[gene_id]
        row["exon_count"] = exons_by_gene[gene_id]

    if not genes:
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", str(path), "No genes found in GTF")

    feature_rows = [
        {"feature_type": feature, "count": count}
        for feature, count in sorted(feature_counts.items())
    ]

    gene_rows = sorted(
        genes.values(),
        key=lambda row: (row["contig"], int(row["start"] or 0), row["gene_name"]),
    )

    contig_rows = [
        {"contig": contig, "feature_count": count}
        for contig, count in sorted(contig_counts.items())
    ]

    return feature_rows, gene_rows, contig_rows


def summarize_population_frequencies(path, issues):
    header, rows = read_table(
        path,
        "POPULATION_FREQUENCIES",
        ["chrom", "pos", "ref", "alt"],
        issues,
    )

    cleaned = []
    af_columns = [
        column for column in header
        if column.lower() in {"af", "population_af", "gnomad_af", "gnomad_popmax_af", "local_cohort_af"}
    ]

    if header and not af_columns:
        add_issue(
            issues,
            "WARNING",
            "POPULATION_FREQUENCIES",
            str(path),
            "No allele-frequency column found",
        )

    common_count = 0
    rare_count = 0

    for row in rows:
        variant_id = variant_id_from_row(row)
        max_af = 0.0

        for column in af_columns:
            value = parse_float(row.get(column, ""))
            if value is not None:
                max_af = max(max_af, value)

        if max_af >= 0.01:
            common_count += 1
            rarity_class = "common"
        elif max_af > 0:
            rare_count += 1
            rarity_class = "rare"
        else:
            rarity_class = "absent_or_unobserved"

        cleaned.append({
            "variant_id": variant_id,
            "chrom": row.get("chrom", ""),
            "pos": row.get("pos", ""),
            "ref": row.get("ref", ""),
            "alt": row.get("alt", ""),
            "gnomad_af": row.get("gnomad_af", row.get("af", row.get("population_af", ""))),
            "gnomad_popmax_af": row.get("gnomad_popmax_af", ""),
            "max_population_af": max_af,
            "rarity_class": rarity_class,
            "comments": row.get("comments", ""),
        })

    summary = [
        {"metric": "rows", "value": len(cleaned)},
        {"metric": "frequency_columns", "value": ",".join(af_columns)},
        {"metric": "common_variants_af_ge_0_01", "value": common_count},
        {"metric": "rare_variants_af_gt_0", "value": rare_count},
    ]

    return cleaned, summary


def summarize_cancer_genes(path, annotation_genes, issues):
    header, rows = read_table(
        path,
        "CANCER_GENE_TABLE",
        ["gene_name"],
        issues,
    )

    if header and "cancer_gene_role" not in header and "role" not in header:
        add_issue(
            issues,
            "WARNING",
            "CANCER_GENE_TABLE",
            str(path),
            "Recommended column not found: cancer_gene_role",
        )

    cleaned = []
    role_counts = Counter()
    evidence_counts = Counter()
    missing_from_gtf = 0

    for row in rows:
        gene_name = row.get("gene_name", "").strip()
        role = row.get("cancer_gene_role", row.get("role", "")).strip()
        evidence = row.get("evidence_level", "").strip()

        if gene_name and annotation_genes and gene_name not in annotation_genes:
            missing_from_gtf += 1
            add_issue(
                issues,
                "WARNING",
                "CANCER_GENE_TABLE",
                gene_name,
                "Cancer gene is not present in gene annotation",
            )

        role_counts[role or "unspecified"] += 1
        evidence_counts[evidence or "unspecified"] += 1

        cleaned.append({
            "gene_id": row.get("gene_id", ""),
            "gene_name": gene_name,
            "cancer_gene_role": role,
            "tumor_types": row.get("tumor_types", ""),
            "evidence_level": evidence,
            "notes": row.get("notes", ""),
            "present_in_gene_annotation": "yes" if gene_name in annotation_genes else "no",
        })

    summary = [
        {"metric": "rows", "value": len(cleaned)},
        {"metric": "genes", "value": len({row["gene_name"] for row in cleaned if row["gene_name"]})},
        {"metric": "genes_missing_from_annotation", "value": missing_from_gtf},
    ]

    role_summary = [
        {"cancer_gene_role": role, "count": count}
        for role, count in sorted(role_counts.items())
    ]

    evidence_summary = [
        {"evidence_level": evidence, "count": count}
        for evidence, count in sorted(evidence_counts.items())
    ]

    return cleaned, summary, role_summary, evidence_summary


def summarize_cancer_variant_annotations(path, annotation_genes, issues):
    header, rows = read_table(
        path,
        "CANCER_VARIANT_ANNOTATIONS",
        ["chrom", "pos", "ref", "alt", "gene_name"],
        issues,
    )

    for recommended in ["clinical_significance", "actionability", "evidence_type"]:
        if header and recommended not in header:
            add_issue(
                issues,
                "WARNING",
                "CANCER_VARIANT_ANNOTATIONS",
                str(path),
                f"Recommended column not found: {recommended}",
            )

    cleaned = []
    clinical_counts = Counter()
    actionability_counts = Counter()
    evidence_counts = Counter()
    missing_from_gtf = 0

    for row in rows:
        gene_name = row.get("gene_name", "").strip()
        variant_id = variant_id_from_row(row)

        if gene_name and annotation_genes and gene_name not in annotation_genes:
            missing_from_gtf += 1
            add_issue(
                issues,
                "WARNING",
                "CANCER_VARIANT_ANNOTATIONS",
                gene_name,
                "Cancer variant gene is not present in gene annotation",
            )

        clinical = row.get("clinical_significance", "").strip() or "unspecified"
        actionability = row.get("actionability", "").strip() or "unspecified"
        evidence_type = row.get("evidence_type", "").strip() or "unspecified"

        clinical_counts[clinical] += 1
        actionability_counts[actionability] += 1
        evidence_counts[evidence_type] += 1

        cleaned.append({
            "variant_id": variant_id,
            "chrom": row.get("chrom", ""),
            "pos": row.get("pos", ""),
            "ref": row.get("ref", ""),
            "alt": row.get("alt", ""),
            "gene_name": gene_name,
            "variant_label": row.get("variant_label", ""),
            "clinical_significance": clinical,
            "evidence_type": evidence_type,
            "actionability": actionability,
            "associated_tumor_types": row.get("associated_tumor_types", ""),
            "drug_or_intervention": row.get("drug_or_intervention", ""),
            "resistance_or_sensitivity": row.get("resistance_or_sensitivity", ""),
            "notes": row.get("notes", ""),
            "present_in_gene_annotation": "yes" if gene_name in annotation_genes else "no",
        })

    summary = [
        {"metric": "rows", "value": len(cleaned)},
        {"metric": "unique_variants", "value": len({row["variant_id"] for row in cleaned if row["variant_id"]})},
        {"metric": "unique_genes", "value": len({row["gene_name"] for row in cleaned if row["gene_name"]})},
        {"metric": "genes_missing_from_annotation", "value": missing_from_gtf},
    ]

    clinical_summary = [
        {"clinical_significance": key, "count": value}
        for key, value in sorted(clinical_counts.items())
    ]

    actionability_summary = [
        {"actionability": key, "count": value}
        for key, value in sorted(actionability_counts.items())
    ]

    evidence_summary = [
        {"evidence_type": key, "count": value}
        for key, value in sorted(evidence_counts.items())
    ]

    return cleaned, summary, clinical_summary, actionability_summary, evidence_summary


def summarize_bed(path, fasta_contigs, issues):
    rows = []
    contig_counts = Counter()
    total_bases = 0

    if not path.exists():
        add_issue(issues, "WARNING", "TARGET_REGIONS_BED", str(path), "Optional target regions BED does not exist")
        return rows, [{"metric": "regions", "value": 0}, {"metric": "covered_bases", "value": 0}]

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                    continue

                fields = split_fields(line)
                if len(fields) < 3:
                    add_issue(
                        issues,
                        "ERROR",
                        "TARGET_REGIONS_BED",
                        f"line_{line_number}",
                        "BED row has fewer than 3 columns",
                    )
                    continue

                chrom = fields[0]
                start = parse_int(fields[1])
                end = parse_int(fields[2])
                name = fields[3] if len(fields) > 3 else f"region_{line_number}"

                if start is None or end is None or start < 0 or end <= start:
                    add_issue(
                        issues,
                        "ERROR",
                        "TARGET_REGIONS_BED",
                        f"line_{line_number}",
                        "Invalid BED start/end coordinates",
                    )
                    continue

                if fasta_contigs and chrom not in fasta_contigs:
                    add_issue(
                        issues,
                        "WARNING",
                        "TARGET_REGIONS_BED",
                        chrom,
                        "Target-region contig is not present in genome FASTA",
                    )

                length = end - start
                total_bases += length
                contig_counts[chrom] += 1

                rows.append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": name,
                    "length": length,
                })

    except Exception as exc:
        add_issue(issues, "ERROR", "TARGET_REGIONS_BED", str(path), f"Could not parse BED: {exc}")

    summary = [
        {"metric": "regions", "value": len(rows)},
        {"metric": "covered_bases", "value": total_bases},
        {"metric": "contigs", "value": len(contig_counts)},
    ]

    return rows, summary


def summarize_gmt(path, annotation_genes, issues):
    rows = []
    gene_set_rows = []
    missing_members = 0

    if not path.exists():
        add_issue(issues, "WARNING", "GENE_SETS", str(path), "Optional GMT gene-set file does not exist")
        return rows, [{"metric": "gene_sets", "value": 0}, {"metric": "gene_memberships", "value": 0}]

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line:
                    continue

                fields = split_fields(line)
                if len(fields) < 3:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENE_SETS",
                        f"line_{line_number}",
                        "GMT row has fewer than 3 columns",
                    )
                    continue

                gene_set = fields[0]
                description = fields[1]
                genes = [gene.strip() for gene in fields[2:] if gene.strip()]

                present_count = 0

                for gene in genes:
                    present = gene in annotation_genes if annotation_genes else True
                    if not present:
                        missing_members += 1

                    if present:
                        present_count += 1

                    rows.append({
                        "gene_set": gene_set,
                        "description": description,
                        "gene_name": gene,
                        "present_in_gene_annotation": "yes" if present else "no",
                    })

                gene_set_rows.append({
                    "gene_set": gene_set,
                    "description": description,
                    "gene_count": len(genes),
                    "genes_present_in_annotation": present_count,
                })

    except Exception as exc:
        add_issue(issues, "ERROR", "GENE_SETS", str(path), f"Could not parse GMT: {exc}")

    if missing_members > 0:
        add_issue(
            issues,
            "WARNING",
            "GENE_SETS",
            str(path),
            f"{missing_members} gene-set memberships are not present in the gene annotation",
        )

    summary = [
        {"metric": "gene_sets", "value": len(gene_set_rows)},
        {"metric": "gene_memberships", "value": len(rows)},
        {"metric": "members_missing_from_annotation", "value": missing_members},
    ]

    return rows, summary, gene_set_rows


resolved = resolve_inputs()
paths = {
    key: Path(value)
    for key, value in resolved.items()
    if key != "GENOME_ASSEMBLY"
}
genome_assembly = resolved.get("GENOME_ASSEMBLY", "hg38")

issues = []

fasta_rows = parse_fasta(paths["GENOME_FASTA"], issues)
fasta_contigs = {row["contig"] for row in fasta_rows}

gtf_feature_rows, gene_rows, gtf_contig_rows = parse_gtf(
    paths["GENE_ANNOTATION_GTF"],
    fasta_contigs,
    issues,
)
annotation_genes = {row["gene_name"] for row in gene_rows if row["gene_name"]}

population_rows, population_summary = summarize_population_frequencies(
    paths["POPULATION_FREQUENCIES"],
    issues,
)

cancer_gene_rows, cancer_gene_summary, cancer_role_summary, cancer_gene_evidence_summary = summarize_cancer_genes(
    paths["CANCER_GENE_TABLE"],
    annotation_genes,
    issues,
)

(
    cancer_variant_rows,
    cancer_variant_summary,
    clinical_summary,
    actionability_summary,
    cancer_variant_evidence_summary,
) = summarize_cancer_variant_annotations(
    paths["CANCER_VARIANT_ANNOTATIONS"],
    annotation_genes,
    issues,
)

target_region_rows, target_region_summary = summarize_bed(
    paths["TARGET_REGIONS_BED"],
    fasta_contigs,
    issues,
)

gene_set_membership_rows, gene_set_summary, gene_set_rows = summarize_gmt(
    paths["GENE_SETS"],
    annotation_genes,
    issues,
)

resource_index_rows = []
for key, path in paths.items():
    resource_index_rows.append({
        "resource": key,
        "path": str(path),
        "exists": "yes" if path.exists() else "no",
        "size_bytes": path.stat().st_size if path.exists() else "",
    })

write_table(
    OUTDIR / "resource_index.tsv",
    resource_index_rows,
    ["resource", "path", "exists", "size_bytes"],
)

write_table(
    OUTDIR / "genome_fasta_summary.tsv",
    fasta_rows,
    ["contig", "length", "gc_fraction", "n_bases", "non_acgtn_bases"],
)

write_table(
    OUTDIR / "gene_annotation_feature_summary.tsv",
    gtf_feature_rows,
    ["feature_type", "count"],
)

write_table(
    OUTDIR / "gene_annotation_contig_summary.tsv",
    gtf_contig_rows,
    ["contig", "feature_count"],
)

write_table(
    OUTDIR / "gene_annotation_genes.tsv",
    gene_rows,
    [
        "gene_id",
        "gene_name",
        "contig",
        "start",
        "end",
        "strand",
        "gene_biotype",
        "transcript_count",
        "exon_count",
        "cds_count",
    ],
)

write_table(
    OUTDIR / "population_frequencies.tsv",
    population_rows,
    [
        "variant_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "gnomad_af",
        "gnomad_popmax_af",
        "max_population_af",
        "rarity_class",
        "comments",
    ],
)

write_table(
    OUTDIR / "population_frequency_summary.tsv",
    population_summary,
    ["metric", "value"],
)

write_table(
    OUTDIR / "cancer_genes.tsv",
    cancer_gene_rows,
    [
        "gene_id",
        "gene_name",
        "cancer_gene_role",
        "tumor_types",
        "evidence_level",
        "notes",
        "present_in_gene_annotation",
    ],
)

write_table(
    OUTDIR / "cancer_gene_summary.tsv",
    cancer_gene_summary,
    ["metric", "value"],
)

write_table(
    OUTDIR / "cancer_gene_role_summary.tsv",
    cancer_role_summary,
    ["cancer_gene_role", "count"],
)

write_table(
    OUTDIR / "cancer_gene_evidence_summary.tsv",
    cancer_gene_evidence_summary,
    ["evidence_level", "count"],
)

write_table(
    OUTDIR / "cancer_variant_annotations.tsv",
    cancer_variant_rows,
    [
        "variant_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "gene_name",
        "variant_label",
        "clinical_significance",
        "evidence_type",
        "actionability",
        "associated_tumor_types",
        "drug_or_intervention",
        "resistance_or_sensitivity",
        "notes",
        "present_in_gene_annotation",
    ],
)

write_table(
    OUTDIR / "cancer_variant_summary.tsv",
    cancer_variant_summary,
    ["metric", "value"],
)

write_table(
    OUTDIR / "clinical_significance_summary.tsv",
    clinical_summary,
    ["clinical_significance", "count"],
)

write_table(
    OUTDIR / "actionability_summary.tsv",
    actionability_summary,
    ["actionability", "count"],
)

write_table(
    OUTDIR / "cancer_variant_evidence_summary.tsv",
    cancer_variant_evidence_summary,
    ["evidence_type", "count"],
)

write_table(
    OUTDIR / "target_regions.tsv",
    target_region_rows,
    ["chrom", "start", "end", "name", "length"],
)

write_table(
    OUTDIR / "target_region_summary.tsv",
    target_region_summary,
    ["metric", "value"],
)

write_table(
    OUTDIR / "gene_set_memberships.tsv",
    gene_set_membership_rows,
    ["gene_set", "description", "gene_name", "present_in_gene_annotation"],
)

write_table(
    OUTDIR / "gene_set_summary.tsv",
    gene_set_summary,
    ["metric", "value"],
)

write_table(
    OUTDIR / "gene_sets.tsv",
    gene_set_rows,
    ["gene_set", "description", "gene_count", "genes_present_in_annotation"],
)

if not issues:
    issues = [{
        "severity": "PASS",
        "resource": "ALL",
        "item": "",
        "message": "No somatic annotation resource issues found",
    }]

error_count = sum(1 for row in issues if row["severity"] == "ERROR")
warning_count = sum(1 for row in issues if row["severity"] == "WARNING")

status = "FAIL" if error_count > 0 else ("WARNING" if warning_count > 0 else "PASS")

write_table(
    OUTDIR / "resource_issues.csv",
    issues,
    ["severity", "resource", "item", "message"],
    delimiter=",",
)

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "genome_assembly", "value": genome_assembly},
    {"metric": "genome_contigs", "value": len(fasta_rows)},
    {"metric": "annotated_genes", "value": len(gene_rows)},
    {"metric": "population_frequency_variants", "value": len(population_rows)},
    {"metric": "cancer_genes", "value": len(cancer_gene_rows)},
    {"metric": "cancer_variant_records", "value": len(cancer_variant_rows)},
    {"metric": "target_regions", "value": len(target_region_rows)},
    {"metric": "target_region_bases", "value": sum(int(row["length"]) for row in target_region_rows) if target_region_rows else 0},
    {"metric": "gene_sets", "value": len(gene_set_rows)},
    {"metric": "gene_set_memberships", "value": len(gene_set_membership_rows)},
    {"metric": "warnings", "value": warning_count},
    {"metric": "errors", "value": error_count},
]

write_table(
    OUTDIR / "resource_summary.tsv",
    summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": status,
    "genome_assembly": genome_assembly,
    "inputs": {
        key: str(value)
        for key, value in paths.items()
    },
    "summary": {
        row["metric"]: row["value"]
        for row in summary_rows
    },
    "outputs": {
        "resource_index": str(OUTDIR / "resource_index.tsv"),
        "genome_fasta_summary": str(OUTDIR / "genome_fasta_summary.tsv"),
        "gene_annotation_feature_summary": str(OUTDIR / "gene_annotation_feature_summary.tsv"),
        "gene_annotation_genes": str(OUTDIR / "gene_annotation_genes.tsv"),
        "population_frequencies": str(OUTDIR / "population_frequencies.tsv"),
        "cancer_genes": str(OUTDIR / "cancer_genes.tsv"),
        "cancer_variant_annotations": str(OUTDIR / "cancer_variant_annotations.tsv"),
        "target_regions": str(OUTDIR / "target_regions.tsv"),
        "gene_set_memberships": str(OUTDIR / "gene_set_memberships.tsv"),
        "resource_summary": str(OUTDIR / "resource_summary.tsv"),
        "resource_issues": str(OUTDIR / "resource_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "resource_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

summary_html = "".join(
    f"<tr><td>{html.escape(str(row['metric']))}</td><td>{html.escape(str(row['value']))}</td></tr>"
    for row in summary_rows
)

issue_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['resource'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issues
)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Somatic annotation resources</title>
</head>
<body>
  <h1>Somatic annotation resources</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Metric</th><th>Value</th></tr>
    </thead>
    <tbody>
      {summary_html}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="resource_index.tsv">resource_index.tsv</a></li>
    <li><a href="genome_fasta_summary.tsv">genome_fasta_summary.tsv</a></li>
    <li><a href="gene_annotation_feature_summary.tsv">gene_annotation_feature_summary.tsv</a></li>
    <li><a href="gene_annotation_genes.tsv">gene_annotation_genes.tsv</a></li>
    <li><a href="population_frequencies.tsv">population_frequencies.tsv</a></li>
    <li><a href="population_frequency_summary.tsv">population_frequency_summary.tsv</a></li>
    <li><a href="cancer_genes.tsv">cancer_genes.tsv</a></li>
    <li><a href="cancer_gene_summary.tsv">cancer_gene_summary.tsv</a></li>
    <li><a href="cancer_variant_annotations.tsv">cancer_variant_annotations.tsv</a></li>
    <li><a href="cancer_variant_summary.tsv">cancer_variant_summary.tsv</a></li>
    <li><a href="target_regions.tsv">target_regions.tsv</a></li>
    <li><a href="target_region_summary.tsv">target_region_summary.tsv</a></li>
    <li><a href="gene_sets.tsv">gene_sets.tsv</a></li>
    <li><a href="gene_set_memberships.tsv">gene_set_memberships.tsv</a></li>
    <li><a href="resource_summary.tsv">resource_summary.tsv</a></li>
    <li><a href="resource_issues.csv">resource_issues.csv</a></li>
    <li><a href="resource_manifest.json">resource_manifest.json</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Severity</th><th>Resource</th><th>Item</th><th>Message</th></tr>
    </thead>
    <tbody>
      {issue_html}
    </tbody>
  </table>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Somatic annotation resource check complete.")
print(f"Status: {status}")
print(f"Genome contigs: {len(fasta_rows)}")
print(f"Annotated genes: {len(gene_rows)}")
print(f"Population frequency variants: {len(population_rows)}")
print(f"Cancer genes: {len(cancer_gene_rows)}")
print(f"Cancer variant records: {len(cancer_variant_rows)}")
print(f"Target regions: {len(target_region_rows)}")
print(f"Gene sets: {len(gene_set_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Somatic annotation resource check failed. See {OUTDIR / 'resource_issues.csv'}")