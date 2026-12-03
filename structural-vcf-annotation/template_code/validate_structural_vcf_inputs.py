#!/usr/bin/env python3
# language: python

import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

OUTDIR = Path("validate_structural_vcf_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

VALIDATION_REPORT = OUTDIR / "validation_report.csv"
RESOLVED_INPUTS = OUTDIR / "resolved_inputs.json"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
RESOURCE_SUMMARY = OUTDIR / "resource_summary.tsv"
SV_RECORD_SUMMARY = OUTDIR / "sv_record_summary.tsv"
SV_SAMPLE_SUMMARY = OUTDIR / "sv_sample_summary.tsv"
BREAKEND_SUMMARY = OUTDIR / "breakend_pairing_summary.tsv"
GENOTYPE_SUPPORT_SUMMARY = OUTDIR / "genotype_support_summary.tsv"

DEFAULTS = {
    "STRUCTURAL_VCF": "input/variants/structural_variants.vcf",
    "SAMPLE_METADATA": "input/sample_metadata.tsv",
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

KNOWN_SVTYPES = {"DEL", "DUP", "INV", "INS", "BND", "TRA", "CNV"}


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

    resolved = {}
    for key, default in DEFAULTS.items():
        resolved[key] = str(get_input_value(data, key, default)).strip()

    return resolved


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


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


def add_issue(issues, severity, item, row, message):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def parse_info(info_text):
    info = {}
    if info_text in ("", "."):
        return info

    for token in info_text.split(";"):
        token = token.strip()
        if not token:
            continue
        if "=" in token:
            key, value = token.split("=", 1)
            info[key] = value
        else:
            info[token] = True

    return info


def parse_format(format_text, sample_text):
    keys = format_text.split(":") if format_text else []
    values = sample_text.split(":") if sample_text else []
    return dict(zip(keys, values))


def parse_int(value):
    try:
        return int(str(value).split(",")[0])
    except Exception:
        return None


def parse_float(value):
    try:
        return float(str(value).split(",")[0])
    except Exception:
        return None


def parse_support(value):
    if value in (None, "", "."):
        return 0

    total = 0
    for piece in str(value).split(","):
        try:
            total += int(float(piece))
        except Exception:
            pass
    return total


def genotype_has_alt(gt):
    if gt in ("", ".", "./.", ".|."):
        return False

    alleles = re.split(r"[\/|]", gt)
    return any(allele not in ("0", ".") for allele in alleles)


def read_table(path, delimiter="\t"):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            return []

        rows = []
        for row in reader:
            clean = {key: (value or "").strip() for key, value in row.items()}
            if any(clean.values()):
                rows.append(clean)

        return rows


def count_fasta(path, issues):
    if not path.exists():
        add_issue(issues, "ERROR", "GENOME_FASTA", "", f"File does not exist: {path}")
        return {"contigs": 0, "total_bases": 0, "contig_names": []}

    contigs = []
    total_bases = 0
    current = None

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                current = line[1:].split()[0]
                if not current:
                    add_issue(issues, "ERROR", "GENOME_FASTA", line_number, "FASTA header has empty contig name")
                else:
                    contigs.append(current)
            else:
                if current is None:
                    add_issue(issues, "ERROR", "GENOME_FASTA", line_number, "Sequence found before first FASTA header")
                sequence = line.upper()
                bad = set(sequence) - set("ACGTN")
                if bad:
                    add_issue(
                        issues,
                        "WARNING",
                        "GENOME_FASTA",
                        line_number,
                        "Non-ACGTN bases found: " + ",".join(sorted(bad))
                    )
                total_bases += len(sequence)

    if not contigs:
        add_issue(issues, "ERROR", "GENOME_FASTA", "", "No FASTA contigs found")

    return {
        "contigs": len(contigs),
        "total_bases": total_bases,
        "contig_names": contigs,
    }


def parse_gtf_attributes(attr_text):
    attrs = {}
    for match in re.finditer(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', attr_text):
        attrs[match.group(1)] = match.group(2)
    return attrs


def summarize_gtf(path, issues):
    summary = Counter()
    genes = set()
    contigs = set()

    if not path.exists():
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", "", f"File does not exist: {path}")
        return summary, genes, contigs

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", line_number, "GTF row does not have 9 columns")
                continue

            chrom, _, feature, start, end, _, _, _, attrs_text = parts
            contigs.add(chrom)
            summary["feature_rows"] += 1
            summary[f"{feature}_rows"] += 1

            start_i = parse_int(start)
            end_i = parse_int(end)
            if start_i is None or end_i is None or start_i > end_i:
                add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", line_number, "Invalid start/end coordinates")

            attrs = parse_gtf_attributes(attrs_text)
            gene = attrs.get("gene_name") or attrs.get("gene_id")
            if gene:
                genes.add(gene)

    if summary["feature_rows"] == 0:
        add_issue(issues, "ERROR", "GENE_ANNOTATION_GTF", "", "No annotation rows found")

    return summary, genes, contigs


def summarize_bed(path, label, issues, min_cols=3):
    rows = 0
    covered_bases = 0
    contigs = set()

    if not path.exists():
        add_issue(issues, "WARNING", label, "", f"File does not exist: {path}")
        return {"rows": 0, "covered_bases": 0, "contigs": 0}

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue

            parts = line.split("\t")
            if len(parts) < min_cols:
                parts = line.split()

            if len(parts) < min_cols:
                add_issue(issues, "ERROR", label, line_number, f"BED-like row has fewer than {min_cols} columns")
                continue

            chrom = parts[0]
            start = parse_int(parts[1])
            end = parse_int(parts[2])

            if start is None or end is None or start >= end:
                add_issue(issues, "ERROR", label, line_number, "Invalid interval coordinates")
                continue

            rows += 1
            contigs.add(chrom)
            covered_bases += end - start

    return {
        "rows": rows,
        "covered_bases": covered_bases,
        "contigs": len(contigs),
    }


def summarize_gmt(path, issues):
    gene_sets = 0
    memberships = 0
    genes = set()

    if not path.exists():
        add_issue(issues, "WARNING", "GENE_SETS", "", f"File does not exist: {path}")
        return {"gene_sets": 0, "memberships": 0, "genes": 0}

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            parts = raw.rstrip("\n\r").split("\t")
            if len(parts) < 3:
                add_issue(issues, "WARNING", "GENE_SETS", line_number, "GMT row has fewer than 3 columns")
                continue

            gene_sets += 1
            for gene in parts[2:]:
                gene = gene.strip()
                if gene:
                    memberships += 1
                    genes.add(gene)

    return {
        "gene_sets": gene_sets,
        "memberships": memberships,
        "genes": len(genes),
    }


def summarize_tsv_resource(path, label, issues, required_columns=None):
    required_columns = set(required_columns or [])
    rows = read_table(path)

    if not path.exists():
        add_issue(issues, "WARNING", label, "", f"File does not exist: {path}")
        return {"rows": 0, "columns": 0}

    if rows:
        columns = set(rows[0].keys())
    else:
        columns = set()

    missing = required_columns - columns
    if missing:
        add_issue(
            issues,
            "ERROR",
            label,
            "",
            "Missing required columns: " + ", ".join(sorted(missing))
        )

    return {
        "rows": len(rows),
        "columns": len(columns),
    }


def parse_vcf(path, sample_ids, fasta_contigs, issues):
    header = None
    metadata_lines = 0
    records = []
    svtype_counts = Counter()
    filter_counts = Counter()
    caller_counts = Counter()
    alt_sample_counts = Counter()
    sample_depths = defaultdict(list)
    sample_support = defaultdict(int)
    sample_called = Counter()
    sample_alt = Counter()
    breakends = {}
    record_rows = []
    support_rows = []

    if not path.exists():
        add_issue(issues, "ERROR", "STRUCTURAL_VCF", "", f"File does not exist: {path}")
        return {
            "header": [],
            "samples": [],
            "records": [],
            "record_rows": [],
            "support_rows": [],
            "breakend_rows": [],
            "svtype_counts": svtype_counts,
            "filter_counts": filter_counts,
            "caller_counts": caller_counts,
            "sample_rows": [],
        }

    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")
            if not line:
                continue

            if line.startswith("##"):
                metadata_lines += 1
                continue

            if line.startswith("#CHROM"):
                header = line.split("\t")
                if len(header) < 8:
                    add_issue(issues, "ERROR", "STRUCTURAL_VCF", line_number, "VCF header has fewer than 8 columns")
                continue

            if line.startswith("#"):
                continue

            if header is None:
                add_issue(issues, "ERROR", "STRUCTURAL_VCF", line_number, "VCF record appears before #CHROM header")
                continue

            parts = line.split("\t")
            if len(parts) != len(header):
                add_issue(
                    issues,
                    "ERROR",
                    "STRUCTURAL_VCF",
                    line_number,
                    f"VCF row has {len(parts)} columns but header has {len(header)}"
                )
                continue

            row = dict(zip(header, parts))
            chrom = row.get("#CHROM", "")
            pos = parse_int(row.get("POS"))
            sv_id = row.get("ID", "")
            ref = row.get("REF", "")
            alt = row.get("ALT", "")
            qual = row.get("QUAL", "")
            filt = row.get("FILTER", "")
            info = parse_info(row.get("INFO", ""))
            fmt = row.get("FORMAT", "")

            svtype = str(info.get("SVTYPE", "")).upper()
            end = parse_int(info.get("END"))
            svlen_raw = str(info.get("SVLEN", ""))
            svlen = parse_int(svlen_raw)
            caller = str(info.get("CALLER", "not_reported"))
            support = parse_int(info.get("SUPPORT"))

            if not svtype:
                if alt.startswith("<") and alt.endswith(">"):
                    svtype = alt[1:-1].upper()
                elif "[" in alt or "]" in alt:
                    svtype = "BND"

            if chrom not in fasta_contigs:
                add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, f"VCF contig not present in FASTA: {chrom}")

            if pos is None or pos <= 0:
                add_issue(issues, "ERROR", "STRUCTURAL_VCF", line_number, "Invalid POS coordinate")

            if svtype not in KNOWN_SVTYPES:
                add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, f"Unexpected or missing SVTYPE: {svtype or 'NA'}")

            if svtype not in {"BND", "TRA"} and end is None:
                add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, "Non-breakend SV is missing INFO/END")

            if end is not None and pos is not None and end < pos and svtype not in {"BND", "TRA"}:
                add_issue(issues, "ERROR", "STRUCTURAL_VCF", line_number, "INFO/END is smaller than POS")

            if svtype in {"BND", "TRA"}:
                mate_id = str(info.get("MATEID", ""))
                event = str(info.get("EVENT", ""))
                if not mate_id:
                    add_issue(issues, "WARNING", "STRUCTURAL_VCF", line_number, "Breakend record is missing MATEID")
                breakends[sv_id] = {
                    "variant_id": sv_id,
                    "mate_id": mate_id,
                    "event": event,
                    "chrom": chrom,
                    "pos": pos or "",
                }

            svtype_counts[svtype or "NA"] += 1
            filter_counts[filt or "NA"] += 1
            caller_counts[caller] += 1

            sample_alt_count = 0
            format_keys = fmt.split(":") if fmt else []

            for sample in header[9:]:
                sample_data = parse_format(fmt, row.get(sample, ""))
                gt = sample_data.get("GT", "")
                dp = parse_int(sample_data.get("DP"))
                pr_support = parse_support(sample_data.get("PR"))
                sr_support = parse_support(sample_data.get("SR"))
                total_support = pr_support + sr_support

                if gt not in ("", ".", "./.", ".|."):
                    sample_called[sample] += 1

                if genotype_has_alt(gt):
                    sample_alt[sample] += 1
                    sample_alt_count += 1

                if dp is not None:
                    sample_depths[sample].append(dp)

                sample_support[sample] += total_support

                support_rows.append({
                    "variant_id": sv_id,
                    "sample": sample,
                    "genotype": gt,
                    "depth": dp if dp is not None else "",
                    "paired_read_support_sum": pr_support,
                    "split_read_support_sum": sr_support,
                    "total_support_sum": total_support,
                    "has_alt_genotype": "yes" if genotype_has_alt(gt) else "no",
                })

            alt_sample_counts[sv_id] = sample_alt_count

            imprecision = "imprecise" if "IMPRECISE" in info else "precise" if "PRECISE" in info else "not_reported"

            record_rows.append({
                "row": line_number,
                "variant_id": sv_id,
                "chrom": chrom,
                "pos": pos if pos is not None else "",
                "end": end if end is not None else "",
                "ref": ref,
                "alt": alt,
                "svtype": svtype or "NA",
                "svlen": svlen if svlen is not None else svlen_raw,
                "filter": filt,
                "qual": qual,
                "caller": caller,
                "precision": imprecision,
                "support": support if support is not None else "",
                "alt_sample_count": sample_alt_count,
            })

            records.append(row)

    if header is None:
        add_issue(issues, "ERROR", "STRUCTURAL_VCF", "", "Missing #CHROM header")

    vcf_samples = header[9:] if header and len(header) > 9 else []
    missing_in_metadata = sorted(set(vcf_samples) - set(sample_ids))
    missing_in_vcf = sorted(set(sample_ids) - set(vcf_samples))

    for sample in missing_in_metadata:
        add_issue(issues, "WARNING", "STRUCTURAL_VCF", "", f"VCF sample is not present in metadata: {sample}")

    for sample in missing_in_vcf:
        add_issue(issues, "WARNING", "SAMPLE_METADATA", "", f"Metadata sample is not present in VCF: {sample}")

    for sample in vcf_samples:
        if sample not in format_keys and not records:
            pass

    breakend_rows = []
    for variant_id, entry in sorted(breakends.items()):
        mate_id = entry["mate_id"]
        mate_status = "mate_found" if mate_id in breakends else "mate_missing"

        if mate_id and mate_id not in breakends:
            add_issue(issues, "WARNING", "STRUCTURAL_VCF", "", f"Breakend mate not found: {variant_id} -> {mate_id}")

        breakend_rows.append({
            "variant_id": variant_id,
            "mate_id": mate_id,
            "event": entry["event"],
            "chrom": entry["chrom"],
            "pos": entry["pos"],
            "mate_status": mate_status,
        })

    sample_rows = []
    for sample in vcf_samples:
        depths = sample_depths[sample]
        mean_depth = sum(depths) / len(depths) if depths else 0

        sample_rows.append({
            "sample": sample,
            "metadata_status": "present" if sample in sample_ids else "missing_from_metadata",
            "called_genotypes": sample_called[sample],
            "alt_genotypes": sample_alt[sample],
            "mean_depth": f"{mean_depth:.3f}",
            "total_support_sum": sample_support[sample],
        })

    return {
        "metadata_lines": metadata_lines,
        "header": header or [],
        "samples": vcf_samples,
        "records": records,
        "record_rows": record_rows,
        "support_rows": support_rows,
        "breakend_rows": breakend_rows,
        "svtype_counts": svtype_counts,
        "filter_counts": filter_counts,
        "caller_counts": caller_counts,
        "sample_rows": sample_rows,
    }


inputs = read_inputs()

with RESOLVED_INPUTS.open("w", encoding="utf-8") as fh:
    json.dump(inputs, fh, indent=2)

issues = []

paths = {
    key: Path(value)
    for key, value in inputs.items()
    if key != "GENOME_ASSEMBLY"
}

for key, path in paths.items():
    if not path.exists():
        severity = "ERROR" if key in {
            "STRUCTURAL_VCF",
            "SAMPLE_METADATA",
            "GENOME_FASTA",
            "GENE_ANNOTATION_GTF",
        } else "WARNING"
        add_issue(issues, severity, key, "", f"File does not exist: {path}")

sample_rows_raw = read_table(paths["SAMPLE_METADATA"])
sample_ids = []

if paths["SAMPLE_METADATA"].exists():
    if not sample_rows_raw:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", "", "Sample metadata contains no rows")
    else:
        columns = set(sample_rows_raw[0].keys())
        if "sample_id" not in columns:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", "", "Sample metadata must contain sample_id column")

        seen_samples = set()
        for row_number, row in enumerate(sample_rows_raw, start=2):
            sample_id = row.get("sample_id", "").strip()
            if not sample_id:
                add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, "Empty sample_id")
                continue

            if sample_id in seen_samples:
                add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, f"Duplicate sample_id: {sample_id}")

            seen_samples.add(sample_id)
            sample_ids.append(sample_id)

fasta_summary = count_fasta(paths["GENOME_FASTA"], issues)
fasta_contigs = set(fasta_summary["contig_names"])

gtf_summary, gtf_genes, gtf_contigs = summarize_gtf(paths["GENE_ANNOTATION_GTF"], issues)

missing_gtf_contigs = sorted(gtf_contigs - fasta_contigs)
for contig in missing_gtf_contigs:
    add_issue(issues, "WARNING", "GENE_ANNOTATION_GTF", "", f"GTF contig not present in FASTA: {contig}")

vcf_summary = parse_vcf(
    paths["STRUCTURAL_VCF"],
    sample_ids,
    fasta_contigs,
    issues,
)

cytoband_summary = summarize_tsv_resource(
    paths["CYTOBAND_TABLE"],
    "CYTOBAND_TABLE",
    issues,
    required_columns={"chrom", "start", "end", "cytoband"},
)

repeat_summary = summarize_bed(paths["REPEAT_REGIONS_BED"], "REPEAT_REGIONS_BED", issues)
segdup_summary = summarize_bed(paths["SEGMENTAL_DUPLICATIONS_BED"], "SEGMENTAL_DUPLICATIONS_BED", issues)

known_sv_summary = summarize_tsv_resource(
    paths["KNOWN_SV_TABLE"],
    "KNOWN_SV_TABLE",
    issues,
    required_columns={"chrom", "start", "end", "svtype"},
)

disease_gene_summary = summarize_tsv_resource(
    paths["DISEASE_GENE_TABLE"],
    "DISEASE_GENE_TABLE",
    issues,
    required_columns={"gene"},
)

gene_set_summary = summarize_gmt(paths["GENE_SETS"], issues)

resource_rows = [
    {"resource": "GENOME_FASTA", "metric": "contigs", "value": fasta_summary["contigs"]},
    {"resource": "GENOME_FASTA", "metric": "total_bases", "value": fasta_summary["total_bases"]},
    {"resource": "GENE_ANNOTATION_GTF", "metric": "feature_rows", "value": gtf_summary["feature_rows"]},
    {"resource": "GENE_ANNOTATION_GTF", "metric": "gene_rows", "value": gtf_summary["gene_rows"]},
    {"resource": "GENE_ANNOTATION_GTF", "metric": "transcript_rows", "value": gtf_summary["transcript_rows"]},
    {"resource": "GENE_ANNOTATION_GTF", "metric": "exon_rows", "value": gtf_summary["exon_rows"]},
    {"resource": "GENE_ANNOTATION_GTF", "metric": "genes", "value": len(gtf_genes)},
    {"resource": "CYTOBAND_TABLE", "metric": "rows", "value": cytoband_summary["rows"]},
    {"resource": "REPEAT_REGIONS_BED", "metric": "regions", "value": repeat_summary["rows"]},
    {"resource": "REPEAT_REGIONS_BED", "metric": "covered_bases", "value": repeat_summary["covered_bases"]},
    {"resource": "SEGMENTAL_DUPLICATIONS_BED", "metric": "regions", "value": segdup_summary["rows"]},
    {"resource": "SEGMENTAL_DUPLICATIONS_BED", "metric": "covered_bases", "value": segdup_summary["covered_bases"]},
    {"resource": "KNOWN_SV_TABLE", "metric": "rows", "value": known_sv_summary["rows"]},
    {"resource": "DISEASE_GENE_TABLE", "metric": "rows", "value": disease_gene_summary["rows"]},
    {"resource": "GENE_SETS", "metric": "gene_sets", "value": gene_set_summary["gene_sets"]},
    {"resource": "GENE_SETS", "metric": "gene_memberships", "value": gene_set_summary["memberships"]},
]

write_tsv(RESOURCE_SUMMARY, resource_rows, ["resource", "metric", "value"])

write_tsv(
    SV_RECORD_SUMMARY,
    vcf_summary["record_rows"],
    [
        "row",
        "variant_id",
        "chrom",
        "pos",
        "end",
        "ref",
        "alt",
        "svtype",
        "svlen",
        "filter",
        "qual",
        "caller",
        "precision",
        "support",
        "alt_sample_count",
    ],
)

write_tsv(
    SV_SAMPLE_SUMMARY,
    vcf_summary["sample_rows"],
    [
        "sample",
        "metadata_status",
        "called_genotypes",
        "alt_genotypes",
        "mean_depth",
        "total_support_sum",
    ],
)

write_tsv(
    BREAKEND_SUMMARY,
    vcf_summary["breakend_rows"],
    ["variant_id", "mate_id", "event", "chrom", "pos", "mate_status"],
)

write_tsv(
    GENOTYPE_SUPPORT_SUMMARY,
    vcf_summary["support_rows"],
    [
        "variant_id",
        "sample",
        "genotype",
        "depth",
        "paired_read_support_sum",
        "split_read_support_sum",
        "total_support_sum",
        "has_alt_genotype",
    ],
)

write_csv(VALIDATION_REPORT, issues, ["severity", "item", "row", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

summary = {
    "status": status,
    "genome_assembly": inputs["GENOME_ASSEMBLY"],
    "structural_vcf": inputs["STRUCTURAL_VCF"],
    "sample_metadata": inputs["SAMPLE_METADATA"],
    "sample_count_metadata": len(sample_ids),
    "sample_count_vcf": len(vcf_summary["samples"]),
    "vcf_records": len(vcf_summary["records"]),
    "metadata_lines": vcf_summary["metadata_lines"],
    "svtype_counts": dict(vcf_summary["svtype_counts"]),
    "filter_counts": dict(vcf_summary["filter_counts"]),
    "caller_counts": dict(vcf_summary["caller_counts"]),
    "breakend_records": len(vcf_summary["breakend_rows"]),
    "genome_contigs": fasta_summary["contigs"],
    "gene_annotation_genes": len(gtf_genes),
    "known_sv_rows": known_sv_summary["rows"],
    "disease_gene_rows": disease_gene_summary["rows"],
    "gene_sets": gene_set_summary["gene_sets"],
    "errors": error_count,
    "warnings": warning_count,
    "outputs": {
        "validation_report": str(VALIDATION_REPORT),
        "resource_summary": str(RESOURCE_SUMMARY),
        "sv_record_summary": str(SV_RECORD_SUMMARY),
        "sv_sample_summary": str(SV_SAMPLE_SUMMARY),
        "breakend_pairing_summary": str(BREAKEND_SUMMARY),
        "genotype_support_summary": str(GENOTYPE_SUPPORT_SUMMARY),
    },
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("Validated structural VCF workflow inputs.")
print(f"Status: {status}")
print(f"SV records: {len(vcf_summary['records'])}")
print(f"VCF samples: {len(vcf_summary['samples'])}")
print(f"SV types: {dict(vcf_summary['svtype_counts'])}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Structural VCF input validation failed. "
        f"See {VALIDATION_REPORT}"
    )