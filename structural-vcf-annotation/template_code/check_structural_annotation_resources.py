#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("check_structural_annotation_resources")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RESOURCE_INDEX = OUTDIR / "resource_index.tsv"
GENOME_FASTA_SUMMARY = OUTDIR / "genome_fasta_summary.tsv"
GENE_FEATURE_SUMMARY = OUTDIR / "gene_annotation_feature_summary.tsv"
GENE_CONTIG_SUMMARY = OUTDIR / "gene_annotation_contig_summary.tsv"
GENE_TABLE = OUTDIR / "gene_annotation_genes.tsv"
CYTOBANDS_OUT = OUTDIR / "cytobands.tsv"
CYTOBAND_SUMMARY = OUTDIR / "cytoband_summary.tsv"
REPEATS_OUT = OUTDIR / "repeat_regions.tsv"
REPEAT_SUMMARY = OUTDIR / "repeat_region_summary.tsv"
SEGDUPS_OUT = OUTDIR / "segmental_duplications.tsv"
SEGDUP_SUMMARY = OUTDIR / "segmental_duplication_summary.tsv"
KNOWN_SV_OUT = OUTDIR / "known_structural_variants.tsv"
KNOWN_SV_SUMMARY = OUTDIR / "known_sv_summary.tsv"
DISEASE_GENES_OUT = OUTDIR / "disease_genes.tsv"
DISEASE_GENE_SUMMARY = OUTDIR / "disease_gene_summary.tsv"
GENE_SETS_OUT = OUTDIR / "gene_sets.tsv"
GENE_SET_MEMBERSHIPS = OUTDIR / "gene_set_memberships.tsv"
GENE_SET_SUMMARY = OUTDIR / "gene_set_summary.tsv"
RESOURCE_SUMMARY = OUTDIR / "resource_summary.tsv"
RESOURCE_ISSUES = OUTDIR / "resource_issues.csv"
MANIFEST = OUTDIR / "resource_manifest.json"
REPORT = OUTDIR / "report.html"

DEFAULTS = {
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION_GTF": "input/reference/annotation.gtf",
    "GENOME_ASSEMBLY": "hg38",
    "CYTOBAND_TABLE": "input/reference/cytobands.tsv",
    "REPEAT_REGIONS_BED": "input/reference/repeat_regions.bed",
    "SEGMENTAL_DUPLICATIONS_BED": "input/reference/segmental_duplications.bed",
    "KNOWN_SV_TABLE": "input/reference/known_structural_variants.tsv",
    "DISEASE_GENE_TABLE": "input/reference/disease_genes.tsv",
    "GENE_SETS": "input/reference/gene_sets.gmt",
}


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_inputs():
    if not INPUT_JSON.exists():
        raise SystemExit("input.json was not found.")

    with INPUT_JSON.open("r", encoding="utf-8-sig") as fh:
        data = json.load(fh)

    return {
        key: str(get_input_value(data, key, default)).strip()
        for key, default in DEFAULTS.items()
    }


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, item, row, message):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def to_int(value):
    try:
        if value in (None, "", "."):
            return None
        return int(float(str(value)))
    except Exception:
        return None


def to_float(value):
    try:
        if value in (None, "", "."):
            return None
        return float(str(value))
    except Exception:
        return None


def split_gene_list(value):
    value = str(value or "").replace(",", ";").replace("|", ";")
    return [item.strip() for item in value.split(";") if item.strip()]


def read_tsv(path):
    if not path.exists():
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return rows, fieldnames


def parse_gtf_attributes(text):
    attrs = {}
    for match in re.finditer(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', text):
        attrs[match.group(1)] = match.group(2)

    if attrs:
        return attrs

    for token in text.split(";"):
        token = token.strip()
        if not token:
            continue
        parts = token.split(None, 1)
        if len(parts) == 2:
            attrs[parts[0]] = parts[1].strip().strip('"')

    return attrs


def sv_class(svtype):
    svtype = str(svtype or "").upper()
    if svtype == "DEL":
        return "copy_number_loss"
    if svtype in {"DUP", "CNV"}:
        return "copy_number_gain"
    if svtype == "INS":
        return "insertion"
    if svtype == "INV":
        return "inversion"
    if svtype in {"BND", "TRA"}:
        return "translocation_or_breakend"
    return "other_or_unknown"


def summarize_fasta(path, issues):
    contig_rows = []
    current = None
    length = 0

    if not path.exists():
        add_issue(issues, "ERROR", "GENOME_FASTA", "", f"File does not exist: {path}")
        return [], set()

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current is not None:
                    contig_rows.append({"contig": current, "length_bp": length})
                current = line[1:].split()[0]
                length = 0
                if not current:
                    add_issue(issues, "ERROR", "GENOME_FASTA", line_number, "Empty FASTA contig header")
            else:
                if current is None:
                    add_issue(issues, "ERROR", "GENOME_FASTA", line_number, "Sequence before first FASTA header")
                length += len(line)

    if current is not None:
        contig_rows.append({"contig": current, "length_bp": length})

    if not contig_rows:
        add_issue(issues, "ERROR", "GENOME_FASTA", "", "No FASTA contigs found")

    write_tsv(GENOME_FASTA_SUMMARY, contig_rows, ["contig", "length_bp"])
    return contig_rows, {row["contig"] for row in contig_rows}


def summarize_gtf(path, fasta_contigs, issues):
    feature_counts = Counter()
    contig_counts = Counter()
    genes = {}
    transcripts_by_gene = defaultdict(set)
    exon_counts = Counter()

    if not path.exists():
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", "", f"File does not exist: {path}")
        return [], set()

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", line_number, "GTF row does not have 9 columns")
                continue

            chrom, source, feature, start_text, end_text, score, strand, frame, attrs_text = parts
            start = to_int(start_text)
            end = to_int(end_text)
            attrs = parse_gtf_attributes(attrs_text)

            if start is None or end is None or start > end:
                add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", line_number, "Invalid start/end coordinates")
                continue

            if chrom not in fasta_contigs:
                add_issue(issues, "WARNING", "GENE_ANNOTATION_GTF", line_number, f"Contig not present in FASTA: {chrom}")

            gene_id = attrs.get("gene_id") or attrs.get("gene_name") or f"{chrom}:{start}-{end}"
            gene_name = attrs.get("gene_name") or gene_id
            transcript_id = attrs.get("transcript_id", "")

            feature_counts[feature] += 1
            contig_counts[chrom] += 1

            if gene_id not in genes:
                genes[gene_id] = {
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "gene_biotype": attrs.get("gene_biotype", attrs.get("gene_type", "")),
                }
            else:
                genes[gene_id]["start"] = min(genes[gene_id]["start"], start)
                genes[gene_id]["end"] = max(genes[gene_id]["end"], end)

            if transcript_id:
                transcripts_by_gene[gene_id].add(transcript_id)

            if feature == "exon":
                exon_counts[gene_id] += 1

    gene_rows = []
    for gene_id, row in genes.items():
        transcripts = sorted(transcripts_by_gene[gene_id])
        gene_rows.append({
            **row,
            "transcript_count": len(transcripts),
            "exon_count": exon_counts[gene_id],
            "transcript_ids": ";".join(transcripts),
        })

    gene_rows.sort(key=lambda row: (row["chrom"], int(row["start"]), row["gene_name"]))

    feature_rows = [
        {"feature": feature, "count": count}
        for feature, count in sorted(feature_counts.items())
    ]

    contig_rows = [
        {"contig": contig, "feature_rows": count}
        for contig, count in sorted(contig_counts.items())
    ]

    write_tsv(GENE_FEATURE_SUMMARY, feature_rows, ["feature", "count"])
    write_tsv(GENE_CONTIG_SUMMARY, contig_rows, ["contig", "feature_rows"])
    write_tsv(
        GENE_TABLE,
        gene_rows,
        [
            "gene_id",
            "gene_name",
            "chrom",
            "start",
            "end",
            "strand",
            "gene_biotype",
            "transcript_count",
            "exon_count",
            "transcript_ids",
        ],
    )

    return gene_rows, {row["gene_name"].upper() for row in gene_rows} | {row["gene_id"].upper() for row in gene_rows}


def clean_cytobands(path, fasta_contigs, issues):
    rows, fieldnames = read_tsv(path)
    cleaned = []

    if not path.exists():
        add_issue(issues, "WARNING", "CYTOBAND_TABLE", "", f"File does not exist: {path}")
        write_tsv(CYTOBANDS_OUT, [], ["chrom", "start", "end", "cytoband", "stain", "length_bp"])
        write_tsv(CYTOBAND_SUMMARY, [], ["metric", "value"])
        return []

    required = {"chrom", "start", "end", "cytoband"}
    missing = required - set(fieldnames)
    if missing:
        add_issue(issues, "ERROR", "CYTOBAND_TABLE", "", "Missing columns: " + ", ".join(sorted(missing)))

    for row_number, row in enumerate(rows, start=2):
        chrom = row.get("chrom", "")
        start = to_int(row.get("start"))
        end = to_int(row.get("end"))

        if start is None or end is None or start >= end:
            add_issue(issues, "ERROR", "CYTOBAND_TABLE", row_number, "Invalid cytoband coordinates")
            continue

        if chrom not in fasta_contigs:
            add_issue(issues, "WARNING", "CYTOBAND_TABLE", row_number, f"Contig not present in FASTA: {chrom}")

        cleaned.append({
            "chrom": chrom,
            "start": start,
            "end": end,
            "cytoband": row.get("cytoband", ""),
            "stain": row.get("stain", ""),
            "length_bp": end - start,
        })

    write_tsv(CYTOBANDS_OUT, cleaned, ["chrom", "start", "end", "cytoband", "stain", "length_bp"])
    write_tsv(
        CYTOBAND_SUMMARY,
        [
            {"metric": "cytoband_rows", "value": len(cleaned)},
            {"metric": "contigs", "value": len({row["chrom"] for row in cleaned})},
            {"metric": "total_bp", "value": sum(row["length_bp"] for row in cleaned)},
        ],
        ["metric", "value"],
    )
    return cleaned


def clean_bed(path, label, out_path, summary_path, output_kind, fasta_contigs, issues):
    cleaned = []

    if not path.exists():
        add_issue(issues, "WARNING", label, "", f"File does not exist: {path}")
        write_tsv(out_path, [], ["chrom", "start", "end", "name", "class", "score", "length_bp"])
        write_tsv(summary_path, [], ["metric", "value"])
        return []

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for row_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                parts = line.split()

            if len(parts) < 3:
                add_issue(issues, "ERROR", label, row_number, "BED-like row has fewer than 3 columns")
                continue

            chrom = parts[0]
            start = to_int(parts[1])
            end = to_int(parts[2])

            if start is None or end is None or start >= end:
                add_issue(issues, "ERROR", label, row_number, "Invalid interval coordinates")
                continue

            if chrom not in fasta_contigs:
                add_issue(issues, "WARNING", label, row_number, f"Contig not present in FASTA: {chrom}")

            if output_kind == "segdup":
                cleaned.append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": parts[3] if len(parts) > 3 else f"{chrom}:{start}-{end}",
                    "other_chrom": parts[4] if len(parts) > 4 else "",
                    "other_start": parts[5] if len(parts) > 5 else "",
                    "other_end": parts[6] if len(parts) > 6 else "",
                    "identity": parts[7] if len(parts) > 7 else "",
                    "length_bp": end - start,
                })
            else:
                cleaned.append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": parts[3] if len(parts) > 3 else f"{chrom}:{start}-{end}",
                    "class": parts[4] if len(parts) > 4 else "",
                    "score": parts[5] if len(parts) > 5 else "",
                    "length_bp": end - start,
                })

    if output_kind == "segdup":
        fields = ["chrom", "start", "end", "name", "other_chrom", "other_start", "other_end", "identity", "length_bp"]
    else:
        fields = ["chrom", "start", "end", "name", "class", "score", "length_bp"]

    write_tsv(out_path, cleaned, fields)
    write_tsv(
        summary_path,
        [
            {"metric": "regions", "value": len(cleaned)},
            {"metric": "contigs", "value": len({row["chrom"] for row in cleaned})},
            {"metric": "total_bp", "value": sum(row["length_bp"] for row in cleaned)},
        ],
        ["metric", "value"],
    )

    return cleaned


def clean_known_svs(path, fasta_contigs, annotation_genes, issues):
    rows, fieldnames = read_tsv(path)
    cleaned = []

    if not path.exists():
        add_issue(issues, "WARNING", "KNOWN_SV_TABLE", "", f"File does not exist: {path}")
        write_tsv(KNOWN_SV_OUT, [], ["variant_id", "chrom", "start", "end", "svtype", "sv_class", "length_bp", "abs_length_bp", "genes", "clinical_class", "population_frequency", "database", "notes"])
        write_tsv(KNOWN_SV_SUMMARY, [], ["metric", "value"])
        return []

    required = {"chrom", "start", "end", "svtype"}
    missing = required - set(fieldnames)
    if missing:
        add_issue(issues, "ERROR", "KNOWN_SV_TABLE", "", "Missing columns: " + ", ".join(sorted(missing)))

    for row_number, row in enumerate(rows, start=2):
        chrom = row.get("chrom", "")
        start = to_int(row.get("start"))
        end = to_int(row.get("end"))
        svtype = row.get("svtype", "").upper()
        genes = split_gene_list(row.get("gene", row.get("genes", "")))

        if start is None or end is None or start > end:
            add_issue(issues, "ERROR", "KNOWN_SV_TABLE", row_number, "Invalid known-SV coordinates")
            continue

        if chrom not in fasta_contigs:
            add_issue(issues, "WARNING", "KNOWN_SV_TABLE", row_number, f"Contig not present in FASTA: {chrom}")

        missing_genes = [gene for gene in genes if gene.upper() not in annotation_genes]
        if missing_genes:
            add_issue(
                issues,
                "WARNING",
                "KNOWN_SV_TABLE",
                row_number,
                "Known-SV genes absent from gene annotation: " + ";".join(missing_genes)
            )

        length = end - start + 1

        cleaned.append({
            "variant_id": row.get("variant_id", f"{chrom}:{start}-{end}:{svtype}"),
            "chrom": chrom,
            "start": start,
            "end": end,
            "svtype": svtype,
            "sv_class": sv_class(svtype),
            "length_bp": length,
            "abs_length_bp": abs(length),
            "genes": ";".join(genes),
            "clinical_class": row.get("clinical_class", ""),
            "population_frequency": row.get("population_frequency", ""),
            "database": row.get("database", ""),
            "notes": row.get("notes", ""),
        })

    svtype_counts = Counter(row["svtype"] for row in cleaned)
    clinical_counts = Counter(row["clinical_class"] or "not_reported" for row in cleaned)

    summary_rows = [
        {"metric": "known_sv_rows", "value": len(cleaned)},
        {"metric": "genes", "value": len({gene for row in cleaned for gene in split_gene_list(row["genes"])})},
    ]

    for key, value in sorted(svtype_counts.items()):
        summary_rows.append({"metric": f"svtype_{key}", "value": value})

    for key, value in sorted(clinical_counts.items()):
        summary_rows.append({"metric": f"clinical_class_{key}", "value": value})

    write_tsv(
        KNOWN_SV_OUT,
        cleaned,
        ["variant_id", "chrom", "start", "end", "svtype", "sv_class", "length_bp", "abs_length_bp", "genes", "clinical_class", "population_frequency", "database", "notes"],
    )
    write_tsv(KNOWN_SV_SUMMARY, summary_rows, ["metric", "value"])

    return cleaned


def clean_disease_genes(path, annotation_genes, issues):
    rows, fieldnames = read_tsv(path)
    cleaned = []

    if not path.exists():
        add_issue(issues, "WARNING", "DISEASE_GENE_TABLE", "", f"File does not exist: {path}")
        write_tsv(DISEASE_GENES_OUT, [], ["gene", "gene_id", "category", "inheritance_or_context", "disease_area", "evidence_level", "present_in_gene_annotation", "notes"])
        write_tsv(DISEASE_GENE_SUMMARY, [], ["metric", "value"])
        return [], set()

    if "gene" not in fieldnames:
        add_issue(issues, "ERROR", "DISEASE_GENE_TABLE", "", "Missing required column: gene")

    for row_number, row in enumerate(rows, start=2):
        gene = row.get("gene", "").strip()
        if not gene:
            add_issue(issues, "ERROR", "DISEASE_GENE_TABLE", row_number, "Empty gene value")
            continue

        present = "yes" if gene.upper() in annotation_genes else "no"
        if present == "no":
            add_issue(issues, "WARNING", "DISEASE_GENE_TABLE", row_number, f"Disease gene absent from gene annotation: {gene}")

        cleaned.append({
            "gene": gene,
            "gene_id": row.get("gene_id", gene),
            "category": row.get("category", ""),
            "inheritance_or_context": row.get("inheritance_or_context", ""),
            "disease_area": row.get("disease_area", ""),
            "evidence_level": row.get("evidence_level", ""),
            "present_in_gene_annotation": present,
            "notes": row.get("notes", ""),
        })

    category_counts = Counter(row["category"] or "not_reported" for row in cleaned)
    summary_rows = [
        {"metric": "disease_gene_rows", "value": len(cleaned)},
        {"metric": "genes_present_in_annotation", "value": sum(row["present_in_gene_annotation"] == "yes" for row in cleaned)},
    ]

    for key, value in sorted(category_counts.items()):
        summary_rows.append({"metric": f"category_{key}", "value": value})

    write_tsv(
        DISEASE_GENES_OUT,
        cleaned,
        ["gene", "gene_id", "category", "inheritance_or_context", "disease_area", "evidence_level", "present_in_gene_annotation", "notes"],
    )
    write_tsv(DISEASE_GENE_SUMMARY, summary_rows, ["metric", "value"])

    return cleaned, {row["gene"].upper() for row in cleaned}


def clean_gene_sets(path, annotation_genes, disease_genes, issues):
    set_rows = []
    membership_rows = []

    if not path.exists():
        add_issue(issues, "WARNING", "GENE_SETS", "", f"File does not exist: {path}")
        write_tsv(GENE_SETS_OUT, [], ["gene_set", "description", "gene_count", "genes", "genes_in_annotation", "genes_in_disease_gene_table"])
        write_tsv(GENE_SET_MEMBERSHIPS, [], ["gene_set", "description", "gene", "present_in_gene_annotation", "present_in_disease_gene_table"])
        write_tsv(GENE_SET_SUMMARY, [], ["metric", "value"])
        return []

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for row_number, raw in enumerate(fh, start=1):
            parts = raw.rstrip("\n\r").split("\t")
            if len(parts) < 3:
                add_issue(issues, "WARNING", "GENE_SETS", row_number, "GMT row has fewer than 3 columns")
                continue

            gene_set = parts[0].strip()
            description = parts[1].strip()
            genes = [gene.strip() for gene in parts[2:] if gene.strip()]

            if not gene_set:
                add_issue(issues, "ERROR", "GENE_SETS", row_number, "Empty gene-set name")
                continue

            genes_in_annotation = 0
            genes_in_disease = 0

            for gene in genes:
                present_annotation = gene.upper() in annotation_genes
                present_disease = gene.upper() in disease_genes

                if present_annotation:
                    genes_in_annotation += 1
                if present_disease:
                    genes_in_disease += 1

                if not present_annotation:
                    add_issue(issues, "WARNING", "GENE_SETS", row_number, f"Gene-set member absent from annotation: {gene}")

                membership_rows.append({
                    "gene_set": gene_set,
                    "description": description,
                    "gene": gene,
                    "present_in_gene_annotation": "yes" if present_annotation else "no",
                    "present_in_disease_gene_table": "yes" if present_disease else "no",
                })

            set_rows.append({
                "gene_set": gene_set,
                "description": description,
                "gene_count": len(genes),
                "genes": ";".join(genes),
                "genes_in_annotation": genes_in_annotation,
                "genes_in_disease_gene_table": genes_in_disease,
            })

    write_tsv(
        GENE_SETS_OUT,
        set_rows,
        ["gene_set", "description", "gene_count", "genes", "genes_in_annotation", "genes_in_disease_gene_table"],
    )
    write_tsv(
        GENE_SET_MEMBERSHIPS,
        membership_rows,
        ["gene_set", "description", "gene", "present_in_gene_annotation", "present_in_disease_gene_table"],
    )
    write_tsv(
        GENE_SET_SUMMARY,
        [
            {"metric": "gene_sets", "value": len(set_rows)},
            {"metric": "gene_set_memberships", "value": len(membership_rows)},
            {"metric": "unique_genes", "value": len({row["gene"].upper() for row in membership_rows})},
            {"metric": "memberships_in_annotation", "value": sum(row["present_in_gene_annotation"] == "yes" for row in membership_rows)},
            {"metric": "memberships_in_disease_gene_table", "value": sum(row["present_in_disease_gene_table"] == "yes" for row in membership_rows)},
        ],
        ["metric", "value"],
    )

    return set_rows


inputs = read_inputs()
issues = []

paths = {
    key: Path(value)
    for key, value in inputs.items()
    if key != "GENOME_ASSEMBLY"
}

resource_index_rows = []
for key, path in paths.items():
    resource_index_rows.append({
        "resource": key,
        "path": str(path),
        "exists": "yes" if path.exists() else "no",
        "size_bytes": path.stat().st_size if path.exists() else "",
    })

write_tsv(RESOURCE_INDEX, resource_index_rows, ["resource", "path", "exists", "size_bytes"])

fasta_rows, fasta_contigs = summarize_fasta(paths["GENOME_FASTA"], issues)
gene_rows, annotation_genes = summarize_gtf(paths["GENE_ANNOTATION_GTF"], fasta_contigs, issues)
cytoband_rows = clean_cytobands(paths["CYTOBAND_TABLE"], fasta_contigs, issues)
repeat_rows = clean_bed(paths["REPEAT_REGIONS_BED"], "REPEAT_REGIONS_BED", REPEATS_OUT, REPEAT_SUMMARY, "repeat", fasta_contigs, issues)
segdup_rows = clean_bed(paths["SEGMENTAL_DUPLICATIONS_BED"], "SEGMENTAL_DUPLICATIONS_BED", SEGDUPS_OUT, SEGDUP_SUMMARY, "segdup", fasta_contigs, issues)
known_sv_rows = clean_known_svs(paths["KNOWN_SV_TABLE"], fasta_contigs, annotation_genes, issues)
disease_gene_rows, disease_gene_names = clean_disease_genes(paths["DISEASE_GENE_TABLE"], annotation_genes, issues)
gene_set_rows = clean_gene_sets(paths["GENE_SETS"], annotation_genes, disease_gene_names, issues)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

summary_rows = [
    {"metric": "status", "value": status},
    {"metric": "genome_assembly", "value": inputs["GENOME_ASSEMBLY"]},
    {"metric": "genome_contigs", "value": len(fasta_rows)},
    {"metric": "genome_total_bp", "value": sum(int(row["length_bp"]) for row in fasta_rows)},
    {"metric": "annotated_genes", "value": len(gene_rows)},
    {"metric": "cytoband_rows", "value": len(cytoband_rows)},
    {"metric": "repeat_regions", "value": len(repeat_rows)},
    {"metric": "segmental_duplication_regions", "value": len(segdup_rows)},
    {"metric": "known_structural_variants", "value": len(known_sv_rows)},
    {"metric": "disease_genes", "value": len(disease_gene_rows)},
    {"metric": "gene_sets", "value": len(gene_set_rows)},
    {"metric": "warnings", "value": warning_count},
    {"metric": "errors", "value": error_count},
]

write_tsv(RESOURCE_SUMMARY, summary_rows, ["metric", "value"])
write_csv(RESOURCE_ISSUES, issues, ["severity", "item", "row", "message"])

manifest = {
    "status": status,
    "inputs": inputs,
    "outputs": {
        "resource_index": str(RESOURCE_INDEX),
        "genome_fasta_summary": str(GENOME_FASTA_SUMMARY),
        "gene_annotation_feature_summary": str(GENE_FEATURE_SUMMARY),
        "gene_annotation_contig_summary": str(GENE_CONTIG_SUMMARY),
        "gene_annotation_genes": str(GENE_TABLE),
        "cytobands": str(CYTOBANDS_OUT),
        "repeat_regions": str(REPEATS_OUT),
        "segmental_duplications": str(SEGDUPS_OUT),
        "known_structural_variants": str(KNOWN_SV_OUT),
        "disease_genes": str(DISEASE_GENES_OUT),
        "gene_sets": str(GENE_SETS_OUT),
        "gene_set_memberships": str(GENE_SET_MEMBERSHIPS),
        "resource_summary": str(RESOURCE_SUMMARY),
        "resource_issues": str(RESOURCE_ISSUES),
        "report": str(REPORT),
    },
}

MANIFEST.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Structural annotation resource check</title>
</head>
<body>
  <h1>Structural annotation resource check</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Genome contigs: <code>{len(fasta_rows)}</code></li>
    <li>Annotated genes: <code>{len(gene_rows)}</code></li>
    <li>Cytoband rows: <code>{len(cytoband_rows)}</code></li>
    <li>Repeat regions: <code>{len(repeat_rows)}</code></li>
    <li>Segmental duplication regions: <code>{len(segdup_rows)}</code></li>
    <li>Known structural variants: <code>{len(known_sv_rows)}</code></li>
    <li>Disease genes: <code>{len(disease_gene_rows)}</code></li>
    <li>Gene sets: <code>{len(gene_set_rows)}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Output Tables</h2>
  <ul>
    <li><a href="resource_index.tsv">resource_index.tsv</a></li>
    <li><a href="genome_fasta_summary.tsv">genome_fasta_summary.tsv</a></li>
    <li><a href="gene_annotation_genes.tsv">gene_annotation_genes.tsv</a></li>
    <li><a href="cytobands.tsv">cytobands.tsv</a></li>
    <li><a href="repeat_regions.tsv">repeat_regions.tsv</a></li>
    <li><a href="segmental_duplications.tsv">segmental_duplications.tsv</a></li>
    <li><a href="known_structural_variants.tsv">known_structural_variants.tsv</a></li>
    <li><a href="disease_genes.tsv">disease_genes.tsv</a></li>
    <li><a href="gene_sets.tsv">gene_sets.tsv</a></li>
    <li><a href="gene_set_memberships.tsv">gene_set_memberships.tsv</a></li>
    <li><a href="resource_summary.tsv">resource_summary.tsv</a></li>
    <li><a href="resource_issues.csv">resource_issues.csv</a></li>
  </ul>
</body>
</html>
"""

REPORT.write_text(report_html, encoding="utf-8")

print("Structural annotation resource check complete.")
print(f"Status: {status}")
print(f"Genome contigs: {len(fasta_rows)}")
print(f"Annotated genes: {len(gene_rows)}")
print(f"Known structural variants: {len(known_sv_rows)}")
print(f"Disease genes: {len(disease_gene_rows)}")
print(f"Gene sets: {len(gene_set_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"Structural annotation resource check failed. See {RESOURCE_ISSUES}")