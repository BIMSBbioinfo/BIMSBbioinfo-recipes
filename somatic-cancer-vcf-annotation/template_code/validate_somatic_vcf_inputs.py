#!/usr/bin/env python3
# language: python

import csv
import json
import re
import sys
from pathlib import Path


OUTDIR = Path("validate_somatic_vcf_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

REPORT_CSV = OUTDIR / "validation_report.csv"
SUMMARY_JSON = OUTDIR / "input_summary.json"
RESOLVED_INPUTS_JSON = OUTDIR / "resolved_inputs.json"
VCF_RECORD_SUMMARY = OUTDIR / "vcf_record_summary.tsv"
VCF_SAMPLE_SUMMARY = OUTDIR / "vcf_sample_summary.tsv"
SAMPLE_PAIRING_TSV = OUTDIR / "sample_pairing.tsv"
RESOURCE_SUMMARY_TSV = OUTDIR / "resource_summary.tsv"

DEFAULTS = {
    "SOMATIC_VCF": "input/variants/somatic_variants.vcf",
    "SAMPLE_METADATA": "input/sample_metadata.tsv",
    "GENOME_FASTA": "input/reference/genome.fa",
    "GENE_ANNOTATION_GTF": "input/reference/annotation.gtf",
    "GENOME_ASSEMBLY": "hg38",
    "POPULATION_FREQUENCIES": "input/reference/population_frequencies.tsv",
    "CANCER_GENE_TABLE": "input/reference/cancer_genes.tsv",
    "CANCER_VARIANT_ANNOTATIONS": "input/reference/cancer_variant_annotations.tsv",
    "TARGET_REGIONS_BED": "input/reference/target_regions.bed",
    "GENE_SETS": "input/reference/cancer_gene_sets.gmt",
}


issues = []


def add_issue(severity, item, message, row=""):
    issues.append({
        "severity": severity,
        "item": item,
        "row": row,
        "message": message,
    })


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    if value is None or str(value).strip() == "":
        return default
    return value


def read_inputs():
    if Path("input.json").exists():
        with Path("input.json").open("r", encoding="utf-8") as fh:
            data = json.load(fh)
    else:
        data = {}

    resolved = {}
    for key, default in DEFAULTS.items():
        resolved[key] = str(get_input_value(data, key, default)).strip()

    return resolved


def as_path(value):
    return Path(str(value).strip())


def split_fields(line):
    line = line.rstrip("\n\r")
    if "\t" in line:
        return line.split("\t")
    if "\\t" in line:
        return line.split("\\t")
    return line.split()


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_table(path, required_columns=None, item_name="table", optional=False):
    rows = []

    if not path.exists():
        if optional:
            add_issue("WARNING", item_name, f"Optional file not found: {path}")
            return [], []
        add_issue("ERROR", item_name, f"File not found: {path}")
        return [], []

    try:
        raw_lines = path.read_text(encoding="utf-8-sig").splitlines()
    except Exception as exc:
        add_issue("ERROR", item_name, f"Could not read {path}: {exc}")
        return [], []

    content_lines = [
        line for line in raw_lines
        if line.strip() and not line.lstrip().startswith("#")
    ]

    if not content_lines:
        add_issue("ERROR" if not optional else "WARNING", item_name, f"No tabular rows found in {path}")
        return [], []

    header = split_fields(content_lines[0])
    if not header:
        add_issue("ERROR", item_name, f"No header found in {path}")
        return [], []

    if required_columns:
        missing = [col for col in required_columns if col not in header]
        if missing:
            add_issue(
                "ERROR",
                item_name,
                "Missing required column(s): " + ", ".join(missing),
            )

    for row_number, line in enumerate(content_lines[1:], start=2):
        values = split_fields(line)
        if len(values) != len(header):
            add_issue(
                "ERROR",
                item_name,
                f"Row has {len(values)} fields but header has {len(header)}",
                row=row_number,
            )
            continue

        rows.append(dict(zip(header, values)))

    return rows, header


def parse_info(info_text):
    result = {}
    if not info_text or info_text == ".":
        return result

    for entry in info_text.split(";"):
        if not entry:
            continue
        if "=" in entry:
            key, value = entry.split("=", 1)
            result[key] = value
        else:
            result[entry] = True

    return result


def parse_float(value):
    if value is None or value == "" or value == ".":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_int(value):
    if value is None or value == "" or value == ".":
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def parse_format_sample(format_keys, sample_value):
    values = sample_value.split(":")
    parsed = {}

    for key, value in zip(format_keys, values):
        parsed[key] = value

    return parsed


def allele_type(ref, alt):
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return "symbolic_or_breakend"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    if len(ref) < len(alt) and alt.startswith(ref):
        return "insertion"
    if len(ref) > len(alt) and ref.startswith(alt):
        return "deletion"
    return "complex"


def is_transition(ref, alt):
    return (ref, alt) in {
        ("A", "G"),
        ("G", "A"),
        ("C", "T"),
        ("T", "C"),
    }


def parse_gt_has_alt(gt):
    if not gt or gt in {".", "./.", ".|.", "0/0", "0|0"}:
        return False
    alleles = re.split(r"[/|]", gt)
    return any(a not in {"0", "."} for a in alleles)


def validate_sample_metadata(path):
    required = ["sample", "patient_id", "role", "tumor_type"]
    rows, header = read_table(path, required, "SAMPLE_METADATA")

    sample_rows = {}
    patient_to_samples = {}
    tumor_rows = []
    normal_rows = []

    for i, row in enumerate(rows, start=2):
        sample = row.get("sample", "").strip()
        patient_id = row.get("patient_id", "").strip()
        role = row.get("role", "").strip().lower()
        tumor_type = row.get("tumor_type", "").strip()

        if not sample:
            add_issue("ERROR", "SAMPLE_METADATA", "Missing sample ID", row=i)
            continue

        if sample in sample_rows:
            add_issue("ERROR", "SAMPLE_METADATA", f"Duplicate sample ID: {sample}", row=i)

        if not patient_id:
            add_issue("ERROR", "SAMPLE_METADATA", f"Sample {sample} is missing patient_id", row=i)

        if role not in {"tumor", "normal"}:
            add_issue(
                "ERROR",
                "SAMPLE_METADATA",
                f"Sample {sample} has invalid role '{role}'. Expected tumor or normal.",
                row=i,
            )

        if role == "tumor" and not tumor_type:
            add_issue("ERROR", "SAMPLE_METADATA", f"Tumor sample {sample} is missing tumor_type", row=i)

        sample_rows[sample] = row
        patient_to_samples.setdefault(patient_id, []).append(sample)

        if role == "tumor":
            tumor_rows.append(row)
        elif role == "normal":
            normal_rows.append(row)

    if not tumor_rows:
        add_issue("ERROR", "SAMPLE_METADATA", "No tumor samples found")

    sample_pairing_rows = []

    for tumor in tumor_rows:
        tumor_sample = tumor.get("sample", "").strip()
        patient_id = tumor.get("patient_id", "").strip()
        matched_normal = tumor.get("matched_normal", "").strip()

        if matched_normal:
            if matched_normal not in sample_rows:
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} references missing matched_normal {matched_normal}",
                )
                normal_status = "missing"
            elif sample_rows[matched_normal].get("role", "").strip().lower() != "normal":
                add_issue(
                    "ERROR",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} matched_normal {matched_normal} is not marked as normal",
                )
                normal_status = "invalid_role"
            else:
                normal_status = "matched"
        else:
            patient_normals = [
                s for s in patient_to_samples.get(patient_id, [])
                if sample_rows.get(s, {}).get("role", "").strip().lower() == "normal"
            ]
            if patient_normals:
                matched_normal = patient_normals[0]
                normal_status = "inferred_from_patient"
                add_issue(
                    "WARNING",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} has no matched_normal value; inferred {matched_normal} from patient_id",
                )
            else:
                normal_status = "tumor_only"
                add_issue(
                    "WARNING",
                    "SAMPLE_METADATA",
                    f"Tumor sample {tumor_sample} has no matched normal sample",
                )

        sample_pairing_rows.append({
            "patient_id": patient_id,
            "tumor_sample": tumor_sample,
            "normal_sample": matched_normal,
            "tumor_type": tumor.get("tumor_type", ""),
            "purity": tumor.get("purity", ""),
            "ploidy": tumor.get("ploidy", ""),
            "pairing_status": normal_status,
        })

    write_tsv(
        SAMPLE_PAIRING_TSV,
        sample_pairing_rows,
        ["patient_id", "tumor_sample", "normal_sample", "tumor_type", "purity", "ploidy", "pairing_status"],
    )

    return {
        "rows": rows,
        "header": header,
        "sample_rows": sample_rows,
        "tumor_samples": [r.get("sample", "").strip() for r in tumor_rows],
        "normal_samples": [r.get("sample", "").strip() for r in normal_rows],
        "sample_pairings": sample_pairing_rows,
    }


def validate_vcf(path, metadata):
    if not path.exists():
        add_issue("ERROR", "SOMATIC_VCF", f"File not found: {path}")
        return {
            "samples": [],
            "records": [],
            "record_count": 0,
            "pass_count": 0,
            "non_pass_count": 0,
            "contigs": set(),
            "allele_type_counts": {},
            "sample_metrics": [],
        }

    samples = []
    records = []
    header_seen = False
    fileformat_seen = False
    record_count = 0
    pass_count = 0
    non_pass_count = 0
    multiallelic_count = 0
    somatic_flag_count = 0
    contigs = set()
    allele_type_counts = {
        "snv": 0,
        "insertion": 0,
        "deletion": 0,
        "complex": 0,
        "symbolic_or_breakend": 0,
    }

    sample_metrics = {}
    metadata_samples = set(metadata["sample_rows"].keys())
    tumor_samples = set(metadata["tumor_samples"])
    normal_samples = set(metadata["normal_samples"])

    try:
        fh = path.open("r", encoding="utf-8-sig", errors="replace")
    except Exception as exc:
        add_issue("ERROR", "SOMATIC_VCF", f"Could not read VCF: {exc}")
        return {
            "samples": [],
            "records": [],
            "record_count": 0,
            "pass_count": 0,
            "non_pass_count": 0,
            "contigs": set(),
            "allele_type_counts": allele_type_counts,
            "sample_metrics": [],
        }

    with fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n\r")
            if not line:
                continue

            if line.startswith("##fileformat="):
                fileformat_seen = True
                continue

            if line.startswith("##"):
                continue

            if line.startswith("#CHROM"):
                header_seen = True
                fields = split_fields(line)

                if len(fields) < 8:
                    add_issue("ERROR", "SOMATIC_VCF", "#CHROM header has fewer than 8 columns", row=line_number)
                    continue

                expected = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                if fields[:8] != expected:
                    add_issue(
                        "ERROR",
                        "SOMATIC_VCF",
                        "VCF header first 8 columns do not match expected VCF fields",
                        row=line_number,
                    )

                samples = fields[9:] if len(fields) > 9 else []
                for sample in samples:
                    sample_metrics[sample] = {
                        "sample": sample,
                        "role": metadata["sample_rows"].get(sample, {}).get("role", ""),
                        "patient_id": metadata["sample_rows"].get(sample, {}).get("patient_id", ""),
                        "called_genotypes": 0,
                        "alt_genotypes": 0,
                        "mean_depth_sum": 0.0,
                        "mean_depth_n": 0,
                        "max_af": 0.0,
                    }

                vcf_sample_set = set(samples)

                missing_from_metadata = sorted(vcf_sample_set - metadata_samples)
                metadata_not_in_vcf = sorted(metadata_samples - vcf_sample_set)

                for sample in missing_from_metadata:
                    add_issue("ERROR", "SOMATIC_VCF", f"VCF sample missing from sample metadata: {sample}")

                for sample in metadata_not_in_vcf:
                    add_issue("WARNING", "SOMATIC_VCF", f"Sample metadata row not present in VCF: {sample}")

                if not (vcf_sample_set & tumor_samples):
                    add_issue("ERROR", "SOMATIC_VCF", "No tumor metadata sample is present in the VCF")

                continue

            if line.startswith("#"):
                continue

            if not header_seen:
                add_issue("ERROR", "SOMATIC_VCF", "Variant record appears before #CHROM header", row=line_number)
                continue

            fields = split_fields(line)
            if len(fields) < 8:
                add_issue("ERROR", "SOMATIC_VCF", "Variant row has fewer than 8 fields", row=line_number)
                continue

            chrom, pos_s, vid, ref, alt_s, qual, filt, info_s = fields[:8]
            format_s = fields[8] if len(fields) > 8 else ""
            sample_values = fields[9:] if len(fields) > 9 else []

            pos = parse_int(pos_s)
            if pos is None or pos <= 0:
                add_issue("ERROR", "SOMATIC_VCF", f"Invalid POS value: {pos_s}", row=line_number)
                continue

            if not re.match(r"^[ACGTN]+$", ref, flags=re.IGNORECASE):
                add_issue("WARNING", "SOMATIC_VCF", f"REF allele is non-standard: {ref}", row=line_number)

            alts = [a.strip() for a in alt_s.split(",") if a.strip()]
            if not alts or alt_s == ".":
                add_issue("ERROR", "SOMATIC_VCF", "ALT allele is missing", row=line_number)
                continue

            if len(alts) > 1:
                multiallelic_count += 1

            if filt in {"PASS", "."}:
                pass_count += 1
            else:
                non_pass_count += 1

            info = parse_info(info_s)
            if "SOMATIC" in info or "SS" in info or "TUMOR_AF" in info:
                somatic_flag_count += 1
            else:
                add_issue(
                    "WARNING",
                    "SOMATIC_VCF",
                    "Record lacks SOMATIC, SS, or TUMOR_AF evidence in INFO",
                    row=line_number,
                )

            if len(sample_values) != len(samples):
                add_issue(
                    "ERROR",
                    "SOMATIC_VCF",
                    f"Record has {len(sample_values)} sample columns but header has {len(samples)} samples",
                    row=line_number,
                )

            format_keys = format_s.split(":") if format_s else []
            has_tumor_alt = False
            has_normal_alt_signal = False
            tumor_af_max = 0.0
            normal_af_max = 0.0

            for sample, sample_value in zip(samples, sample_values):
                parsed = parse_format_sample(format_keys, sample_value)
                gt = parsed.get("GT", "")
                dp = parse_int(parsed.get("DP"))

                af = None
                if "AF" in parsed:
                    af_values = [
                        parse_float(x)
                        for x in parsed.get("AF", "").split(",")
                        if x != ""
                    ]
                    af_values = [x for x in af_values if x is not None]
                    if af_values:
                        af = max(af_values)

                if af is None and "AD" in parsed:
                    ad_values = [
                        parse_int(x)
                        for x in parsed.get("AD", "").split(",")
                        if x != ""
                    ]
                    ad_values = [x for x in ad_values if x is not None]
                    if len(ad_values) >= 2 and sum(ad_values) > 0:
                        af = max(ad_values[1:]) / sum(ad_values)

                if sample not in sample_metrics:
                    continue

                if gt and gt not in {".", "./.", ".|."}:
                    sample_metrics[sample]["called_genotypes"] += 1

                if parse_gt_has_alt(gt) or (af is not None and af > 0.0):
                    sample_metrics[sample]["alt_genotypes"] += 1

                if dp is not None:
                    sample_metrics[sample]["mean_depth_sum"] += float(dp)
                    sample_metrics[sample]["mean_depth_n"] += 1

                if af is not None:
                    sample_metrics[sample]["max_af"] = max(sample_metrics[sample]["max_af"], af)

                if sample in tumor_samples and af is not None:
                    tumor_af_max = max(tumor_af_max, af)
                    if af >= 0.03:
                        has_tumor_alt = True

                if sample in normal_samples and af is not None:
                    normal_af_max = max(normal_af_max, af)
                    if af >= 0.03:
                        has_normal_alt_signal = True

            if not has_tumor_alt:
                add_issue(
                    "WARNING",
                    "SOMATIC_VCF",
                    "Record has no tumor sample with alternate allele fraction >= 0.03",
                    row=line_number,
                )

            if has_normal_alt_signal:
                add_issue(
                    "WARNING",
                    "SOMATIC_VCF",
                    "Record has normal-sample alternate allele signal >= 0.03",
                    row=line_number,
                )

            contigs.add(chrom)

            for alt in alts:
                atype = allele_type(ref.upper(), alt.upper())
                allele_type_counts[atype] = allele_type_counts.get(atype, 0) + 1

            record_count += 1
            records.append({
                "row": line_number,
                "chrom": chrom,
                "pos": pos,
                "id": vid,
                "ref": ref,
                "alt": alt_s,
                "filter": filt,
                "alt_count": len(alts),
                "tumor_af_max": round(tumor_af_max, 5),
                "normal_af_max": round(normal_af_max, 5),
                "has_somatic_info": "yes" if ("SOMATIC" in info or "SS" in info or "TUMOR_AF" in info) else "no",
            })

    if not fileformat_seen:
        add_issue("ERROR", "SOMATIC_VCF", "Missing ##fileformat header")

    if not header_seen:
        add_issue("ERROR", "SOMATIC_VCF", "Missing #CHROM header")

    if record_count == 0:
        add_issue("ERROR", "SOMATIC_VCF", "No variant records found")

    if somatic_flag_count == 0 and record_count > 0:
        add_issue("WARNING", "SOMATIC_VCF", "No records contain SOMATIC, SS, or TUMOR_AF evidence")

    sample_summary_rows = []
    for sample, metrics in sample_metrics.items():
        n_depth = metrics["mean_depth_n"]
        mean_depth = metrics["mean_depth_sum"] / n_depth if n_depth else 0.0
        sample_summary_rows.append({
            "sample": sample,
            "role": metrics["role"],
            "patient_id": metrics["patient_id"],
            "called_genotypes": metrics["called_genotypes"],
            "alt_genotypes": metrics["alt_genotypes"],
            "mean_depth": round(mean_depth, 3),
            "max_af": round(metrics["max_af"], 5),
        })

    write_tsv(
        VCF_RECORD_SUMMARY,
        records,
        ["row", "chrom", "pos", "id", "ref", "alt", "filter", "alt_count", "tumor_af_max", "normal_af_max", "has_somatic_info"],
    )

    write_tsv(
        VCF_SAMPLE_SUMMARY,
        sample_summary_rows,
        ["sample", "role", "patient_id", "called_genotypes", "alt_genotypes", "mean_depth", "max_af"],
    )

    return {
        "samples": samples,
        "records": records,
        "record_count": record_count,
        "pass_count": pass_count,
        "non_pass_count": non_pass_count,
        "multiallelic_count": multiallelic_count,
        "contigs": contigs,
        "allele_type_counts": allele_type_counts,
        "sample_metrics": sample_summary_rows,
    }


def validate_fasta(path, vcf_contigs):
    if not path.exists():
        add_issue("ERROR", "GENOME_FASTA", f"File not found: {path}")
        return {"contigs": {}, "contig_count": 0, "total_bases": 0}

    contigs = {}
    current = None

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    current = line[1:].split()[0]
                    contigs[current] = 0
                elif current:
                    contigs[current] += len(line)
    except Exception as exc:
        add_issue("ERROR", "GENOME_FASTA", f"Could not read FASTA: {exc}")
        return {"contigs": {}, "contig_count": 0, "total_bases": 0}

    if not contigs:
        add_issue("ERROR", "GENOME_FASTA", "No FASTA contigs found")

    missing_contigs = sorted(set(vcf_contigs) - set(contigs))
    for chrom in missing_contigs:
        add_issue("WARNING", "GENOME_FASTA", f"VCF contig not found in FASTA: {chrom}")

    return {
        "contigs": contigs,
        "contig_count": len(contigs),
        "total_bases": sum(contigs.values()),
    }


def parse_gtf_attributes(attr_text):
    attrs = {}
    for match in re.finditer(r'(\S+)\s+"([^"]*)"', attr_text):
        attrs[match.group(1)] = match.group(2)
    return attrs


def validate_gtf(path):
    if not path.exists():
        add_issue("ERROR", "GENE_ANNOTATION_GTF", f"File not found: {path}")
        return {"feature_rows": 0, "gene_rows": 0, "transcript_rows": 0, "exon_rows": 0, "gene_count": 0}

    feature_rows = 0
    gene_rows = 0
    transcript_rows = 0
    exon_rows = 0
    gene_ids = set()
    missing_gene_id = 0

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, line in enumerate(fh, start=1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue

                fields = split_fields(line)
                if len(fields) < 9:
                    add_issue("ERROR", "GENE_ANNOTATION_GTF", "GTF row has fewer than 9 fields", row=line_number)
                    continue

                feature_rows += 1
                feature_type = fields[2]
                attrs = parse_gtf_attributes(fields[8])
                gene_id = attrs.get("gene_id", "")

                if not gene_id:
                    missing_gene_id += 1
                else:
                    gene_ids.add(gene_id)

                if feature_type == "gene":
                    gene_rows += 1
                elif feature_type == "transcript":
                    transcript_rows += 1
                elif feature_type == "exon":
                    exon_rows += 1

    except Exception as exc:
        add_issue("ERROR", "GENE_ANNOTATION_GTF", f"Could not read GTF: {exc}")

    if feature_rows == 0:
        add_issue("ERROR", "GENE_ANNOTATION_GTF", "No GTF feature rows found")

    if missing_gene_id > 0:
        add_issue("WARNING", "GENE_ANNOTATION_GTF", f"{missing_gene_id} GTF rows lack gene_id")

    return {
        "feature_rows": feature_rows,
        "gene_rows": gene_rows,
        "transcript_rows": transcript_rows,
        "exon_rows": exon_rows,
        "gene_count": len(gene_ids),
    }


def validate_population_table(path):
    rows, header = read_table(
        path,
        ["chrom", "pos", "ref", "alt"],
        "POPULATION_FREQUENCIES",
    )

    af_columns = [c for c in header if c.lower() in {"af", "gnomad_af", "population_af", "gnomad_popmax_af"}]
    if header and not af_columns:
        add_issue(
            "WARNING",
            "POPULATION_FREQUENCIES",
            "No allele-frequency column named af, gnomad_af, population_af, or gnomad_popmax_af",
        )

    return {
        "rows": len(rows),
        "columns": header,
        "af_columns": af_columns,
    }


def validate_cancer_gene_table(path):
    rows, header = read_table(
        path,
        ["gene_name"],
        "CANCER_GENE_TABLE",
    )

    if header and "cancer_gene_role" not in header and "role" not in header:
        add_issue(
            "WARNING",
            "CANCER_GENE_TABLE",
            "No cancer gene role column found; expected cancer_gene_role or role",
        )

    return {
        "rows": len(rows),
        "columns": header,
        "genes": len({row.get("gene_name", "") for row in rows if row.get("gene_name", "")}),
    }


def validate_cancer_variant_annotations(path):
    rows, header = read_table(
        path,
        ["chrom", "pos", "ref", "alt", "gene_name"],
        "CANCER_VARIANT_ANNOTATIONS",
    )

    for useful_col in ["clinical_significance", "actionability", "evidence_type"]:
        if header and useful_col not in header:
            add_issue(
                "WARNING",
                "CANCER_VARIANT_ANNOTATIONS",
                f"Recommended column not found: {useful_col}",
            )

    return {
        "rows": len(rows),
        "columns": header,
    }


def validate_bed(path):
    if not path.exists():
        add_issue("WARNING", "TARGET_REGIONS_BED", f"Optional file not found: {path}")
        return {"rows": 0, "covered_bases": 0}

    rows = 0
    covered = 0

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, line in enumerate(fh, start=1):
                line = line.strip()
                if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                    continue

                fields = split_fields(line)
                if len(fields) < 3:
                    add_issue("ERROR", "TARGET_REGIONS_BED", "BED row has fewer than 3 columns", row=line_number)
                    continue

                start = parse_int(fields[1])
                end = parse_int(fields[2])
                if start is None or end is None or start < 0 or end <= start:
                    add_issue("ERROR", "TARGET_REGIONS_BED", "Invalid BED start/end coordinates", row=line_number)
                    continue

                rows += 1
                covered += end - start

    except Exception as exc:
        add_issue("ERROR", "TARGET_REGIONS_BED", f"Could not read BED: {exc}")

    return {"rows": rows, "covered_bases": covered}


def validate_gmt(path):
    if not path.exists():
        add_issue("WARNING", "GENE_SETS", f"Optional file not found: {path}")
        return {"gene_sets": 0, "gene_memberships": 0}

    gene_sets = 0
    memberships = 0

    try:
        with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
            for line_number, line in enumerate(fh, start=1):
                line = line.strip()
                if not line:
                    continue

                fields = split_fields(line)
                if len(fields) < 3:
                    add_issue("WARNING", "GENE_SETS", "GMT row has fewer than 3 columns", row=line_number)
                    continue

                gene_sets += 1
                memberships += len(fields) - 2

    except Exception as exc:
        add_issue("ERROR", "GENE_SETS", f"Could not read GMT: {exc}")

    return {
        "gene_sets": gene_sets,
        "gene_memberships": memberships,
    }


def main():
    inputs = read_inputs()

    paths = {
        "SOMATIC_VCF": as_path(inputs["SOMATIC_VCF"]),
        "SAMPLE_METADATA": as_path(inputs["SAMPLE_METADATA"]),
        "GENOME_FASTA": as_path(inputs["GENOME_FASTA"]),
        "GENE_ANNOTATION_GTF": as_path(inputs["GENE_ANNOTATION_GTF"]),
        "POPULATION_FREQUENCIES": as_path(inputs["POPULATION_FREQUENCIES"]),
        "CANCER_GENE_TABLE": as_path(inputs["CANCER_GENE_TABLE"]),
        "CANCER_VARIANT_ANNOTATIONS": as_path(inputs["CANCER_VARIANT_ANNOTATIONS"]),
        "TARGET_REGIONS_BED": as_path(inputs["TARGET_REGIONS_BED"]),
        "GENE_SETS": as_path(inputs["GENE_SETS"]),
    }

    resolved_for_json = dict(inputs)
    for key, path in paths.items():
        resolved_for_json[key] = str(path)

    with RESOLVED_INPUTS_JSON.open("w", encoding="utf-8") as fh:
        json.dump(resolved_for_json, fh, indent=2)

    metadata = validate_sample_metadata(paths["SAMPLE_METADATA"])
    vcf = validate_vcf(paths["SOMATIC_VCF"], metadata)
    fasta = validate_fasta(paths["GENOME_FASTA"], vcf["contigs"])
    gtf = validate_gtf(paths["GENE_ANNOTATION_GTF"])
    population = validate_population_table(paths["POPULATION_FREQUENCIES"])
    cancer_genes = validate_cancer_gene_table(paths["CANCER_GENE_TABLE"])
    cancer_variants = validate_cancer_variant_annotations(paths["CANCER_VARIANT_ANNOTATIONS"])
    target_regions = validate_bed(paths["TARGET_REGIONS_BED"])
    gene_sets = validate_gmt(paths["GENE_SETS"])

    resource_rows = [
        {"resource": "GENOME_FASTA", "metric": "contigs", "value": fasta["contig_count"]},
        {"resource": "GENOME_FASTA", "metric": "total_bases", "value": fasta["total_bases"]},
        {"resource": "GENE_ANNOTATION_GTF", "metric": "feature_rows", "value": gtf["feature_rows"]},
        {"resource": "GENE_ANNOTATION_GTF", "metric": "gene_rows", "value": gtf["gene_rows"]},
        {"resource": "GENE_ANNOTATION_GTF", "metric": "transcript_rows", "value": gtf["transcript_rows"]},
        {"resource": "GENE_ANNOTATION_GTF", "metric": "exon_rows", "value": gtf["exon_rows"]},
        {"resource": "GENE_ANNOTATION_GTF", "metric": "genes", "value": gtf["gene_count"]},
        {"resource": "POPULATION_FREQUENCIES", "metric": "rows", "value": population["rows"]},
        {"resource": "CANCER_GENE_TABLE", "metric": "rows", "value": cancer_genes["rows"]},
        {"resource": "CANCER_GENE_TABLE", "metric": "genes", "value": cancer_genes["genes"]},
        {"resource": "CANCER_VARIANT_ANNOTATIONS", "metric": "rows", "value": cancer_variants["rows"]},
        {"resource": "TARGET_REGIONS_BED", "metric": "regions", "value": target_regions["rows"]},
        {"resource": "TARGET_REGIONS_BED", "metric": "covered_bases", "value": target_regions["covered_bases"]},
        {"resource": "GENE_SETS", "metric": "gene_sets", "value": gene_sets["gene_sets"]},
        {"resource": "GENE_SETS", "metric": "gene_memberships", "value": gene_sets["gene_memberships"]},
    ]

    write_tsv(RESOURCE_SUMMARY_TSV, resource_rows, ["resource", "metric", "value"])

    error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
    warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
    status = "PASS" if error_count == 0 else "FAIL"

    summary = {
        "status": status,
        "genome_assembly": inputs["GENOME_ASSEMBLY"],
        "somatic_vcf": str(paths["SOMATIC_VCF"]),
        "sample_metadata": str(paths["SAMPLE_METADATA"]),
        "sample_count": len(metadata["sample_rows"]),
        "tumor_sample_count": len(metadata["tumor_samples"]),
        "normal_sample_count": len(metadata["normal_samples"]),
        "vcf_sample_count": len(vcf["samples"]),
        "variant_records": vcf["record_count"],
        "pass_records": vcf["pass_count"],
        "non_pass_records": vcf["non_pass_count"],
        "multiallelic_records": vcf["multiallelic_count"],
        "snv_alleles": vcf["allele_type_counts"].get("snv", 0),
        "insertion_alleles": vcf["allele_type_counts"].get("insertion", 0),
        "deletion_alleles": vcf["allele_type_counts"].get("deletion", 0),
        "complex_alleles": vcf["allele_type_counts"].get("complex", 0),
        "symbolic_or_breakend_alleles": vcf["allele_type_counts"].get("symbolic_or_breakend", 0),
        "resource_summary": str(RESOURCE_SUMMARY_TSV),
        "vcf_record_summary": str(VCF_RECORD_SUMMARY),
        "vcf_sample_summary": str(VCF_SAMPLE_SUMMARY),
        "sample_pairing": str(SAMPLE_PAIRING_TSV),
        "errors": error_count,
        "warnings": warning_count,
    }

    with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    write_csv(
        REPORT_CSV,
        issues,
        ["severity", "item", "row", "message"],
    )

    print("Validated somatic cancer VCF workflow inputs.")
    print(f"Status: {status}")
    print(f"Samples in metadata: {len(metadata['sample_rows'])}")
    print(f"Tumor samples: {len(metadata['tumor_samples'])}")
    print(f"Normal samples: {len(metadata['normal_samples'])}")
    print(f"VCF records: {vcf['record_count']}")
    print(f"Warnings: {warning_count}")
    print(f"Errors: {error_count}")
    print(f"Outputs written to: {OUTDIR}")

    if error_count > 0:
        raise SystemExit(f"Somatic VCF input validation failed. See {REPORT_CSV}")


if __name__ == "__main__":
    main()