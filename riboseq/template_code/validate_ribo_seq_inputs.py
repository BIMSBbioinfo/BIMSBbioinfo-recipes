#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("validate_riboseq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

MAX_FASTQ_RECORDS_TO_INSPECT = 1000
VALID_DNA_RE = re.compile(r"^[ACGTNacgtn]+$")


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def add_issue(issues, severity, item, field, message):
    issues.append({
        "severity": severity,
        "item": item,
        "field": field,
        "message": message
    })


def parse_int(value, default=None):
    value = clean_text(value)
    if value == "":
        if default is None:
            raise ValueError("empty integer value")
        return default
    return int(value)


def parse_optional_path(inputs, key, default=""):
    value = clean_text(get_input_value(inputs, key, default))
    if not value:
        return None
    return Path(value)


def guess_delimiter(path):
    if path.suffix.lower() == ".csv":
        return ","
    return "\t"


def read_table(path, issues, item, required=True):
    if path is None:
        if required:
            add_issue(issues, "ERROR", item, "path", "Required path is empty")
        return [], []

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", item, "path", f"File does not exist: {path}")
        return [], []

    if path.is_dir():
        add_issue(issues, "ERROR", item, "path", f"Expected file but found directory: {path}")
        return [], []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=guess_delimiter(path))
            fieldnames = reader.fieldnames or []
            rows = [
                {key: clean_text(value) for key, value in row.items()}
                for row in reader
                if any(clean_text(value) for value in row.values())
            ]
    except Exception as exc:
        add_issue(issues, "ERROR", item, "read", f"Could not read table {path}: {exc}")
        return [], []

    if required and not fieldnames:
        add_issue(issues, "ERROR", item, "header", f"Table has no header: {path}")

    if required and not rows:
        add_issue(issues, "ERROR", item, "rows", f"Table has no data rows: {path}")

    return fieldnames, rows


def first_existing_field(fields, candidates):
    lower_map = {field.lower(): field for field in fields}
    for candidate in candidates:
        if candidate in fields:
            return candidate
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def parse_sample_list(value):
    value = clean_text(value).replace(";", ",")
    return [item.strip() for item in value.split(",") if item.strip()]


def open_fastq(path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def inspect_fastq(path):
    result = {
        "exists": path.exists(),
        "inspected_reads": 0,
        "min_length": "",
        "max_length": "",
        "mean_length": "",
        "errors": []
    }

    if not path.exists():
        result["errors"].append(f"FASTQ file does not exist: {path}")
        return result

    if path.is_dir():
        result["errors"].append(f"FASTQ path is a directory: {path}")
        return result

    lengths = []

    try:
        with open_fastq(path) as fh:
            for record_index in range(1, MAX_FASTQ_RECORDS_TO_INSPECT + 1):
                header = fh.readline()
                if header == "":
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                if not seq or not plus or not qual:
                    result["errors"].append(
                        f"Incomplete FASTQ record at inspected record {record_index}"
                    )
                    break

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                if not header.startswith("@"):
                    result["errors"].append(
                        f"Record {record_index} header does not start with @"
                    )

                if not plus.startswith("+"):
                    result["errors"].append(
                        f"Record {record_index} separator does not start with +"
                    )

                if len(seq) != len(qual):
                    result["errors"].append(
                        f"Record {record_index} sequence and quality lengths differ"
                    )

                if seq and not VALID_DNA_RE.match(seq):
                    result["errors"].append(
                        f"Record {record_index} contains non-ACGTN sequence characters"
                    )

                lengths.append(len(seq))
                result["inspected_reads"] += 1

                if len(result["errors"]) >= 20:
                    result["errors"].append("Stopped reporting after 20 FASTQ-format errors")
                    break

    except Exception as exc:
        result["errors"].append(f"Could not read FASTQ file: {exc}")

    if lengths:
        result["min_length"] = min(lengths)
        result["max_length"] = max(lengths)
        result["mean_length"] = round(sum(lengths) / len(lengths), 3)
    else:
        result["errors"].append("No FASTQ reads were inspected")

    return result


def inspect_fasta(path):
    result = {
        "sequence_count": 0,
        "total_bases": 0
    }

    if path is None or not path.exists():
        return result

    current_seen = False
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                result["sequence_count"] += 1
                current_seen = True
            elif current_seen:
                result["total_bases"] += len(line)

    return result


def inspect_gtf(path):
    result = {
        "feature_count": 0,
        "gene_count": 0,
        "transcript_count": 0,
        "cds_count": 0,
        "exon_count": 0
    }

    if path is None or not path.exists():
        return result

    genes = set()
    transcripts = set()

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) < 9:
                continue

            feature = parts[2]
            attrs = parts[8]

            result["feature_count"] += 1
            if feature == "CDS":
                result["cds_count"] += 1
            if feature == "exon":
                result["exon_count"] += 1

            gene_match = re.search(r'gene_id "([^"]+)"', attrs)
            tx_match = re.search(r'transcript_id "([^"]+)"', attrs)

            if gene_match:
                genes.add(gene_match.group(1))
            if tx_match:
                transcripts.add(tx_match.group(1))

    result["gene_count"] = len(genes)
    result["transcript_count"] = len(transcripts)
    return result


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if not Path("input.json").exists():
    raise SystemExit("input.json was not found. Connect Data Input to this node.")

with Path("input.json").open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

issues = []

ribo_manifest_path = parse_optional_path(inputs, "RIBO_FASTQ_MANIFEST", "input/riboseq_fastq_manifest.tsv")
rnaseq_manifest_path = parse_optional_path(inputs, "RNASEQ_FASTQ_MANIFEST", "input/rnaseq_fastq_manifest.tsv")
sample_metadata_path = parse_optional_path(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv")
contrasts_path = parse_optional_path(inputs, "CONTRASTS", "input/contrasts.tsv")
genome_fasta_path = parse_optional_path(inputs, "GENOME_FASTA", "input/reference/toy_genome.fa")
annotation_gtf_path = parse_optional_path(inputs, "ANNOTATION_GTF", "input/reference/toy_annotation.gtf")
transcript_fasta_path = parse_optional_path(inputs, "TRANSCRIPT_FASTA", "input/reference/toy_transcripts.fa")
contaminant_fasta_path = parse_optional_path(inputs, "CONTAMINANT_FASTA", "input/reference/contaminants.fa")
gene_sets_path = parse_optional_path(inputs, "GENE_SETS", "input/reference/gene_sets.gmt")

try:
    read_length_min = parse_int(get_input_value(inputs, "READ_LENGTH_MIN", 25), 25)
except Exception:
    read_length_min = None
    add_issue(issues, "ERROR", "parameters", "READ_LENGTH_MIN", "READ_LENGTH_MIN must be an integer")

try:
    read_length_max = parse_int(get_input_value(inputs, "READ_LENGTH_MAX", 35), 35)
except Exception:
    read_length_max = None
    add_issue(issues, "ERROR", "parameters", "READ_LENGTH_MAX", "READ_LENGTH_MAX must be an integer")

try:
    p_site_offset = parse_int(get_input_value(inputs, "P_SITE_OFFSET", 12), 12)
except Exception:
    p_site_offset = None
    add_issue(issues, "ERROR", "parameters", "P_SITE_OFFSET", "P_SITE_OFFSET must be an integer")

adapter_sequence = clean_text(get_input_value(inputs, "ADAPTER_SEQUENCE", ""))
aligner = clean_text(get_input_value(inputs, "ALIGNER", "hisat2")).lower()

if read_length_min is not None and read_length_min <= 0:
    add_issue(issues, "ERROR", "parameters", "READ_LENGTH_MIN", "READ_LENGTH_MIN must be positive")

if read_length_max is not None and read_length_max <= 0:
    add_issue(issues, "ERROR", "parameters", "READ_LENGTH_MAX", "READ_LENGTH_MAX must be positive")

if read_length_min is not None and read_length_max is not None and read_length_min > read_length_max:
    add_issue(issues, "ERROR", "parameters", "READ_LENGTH_RANGE", "READ_LENGTH_MIN cannot exceed READ_LENGTH_MAX")

if p_site_offset is not None and p_site_offset < 0:
    add_issue(issues, "ERROR", "parameters", "P_SITE_OFFSET", "P_SITE_OFFSET must be non-negative")

if adapter_sequence and not VALID_DNA_RE.match(adapter_sequence):
    add_issue(issues, "ERROR", "parameters", "ADAPTER_SEQUENCE", "Adapter sequence must contain only A/C/G/T/N")

if aligner not in {"hisat2", "star"}:
    add_issue(issues, "ERROR", "parameters", "ALIGNER", "ALIGNER must be hisat2 or star")

# ------------------------------------------------------------------
# Required Ribo-seq FASTQ manifest
# ------------------------------------------------------------------
ribo_fields, ribo_rows = read_table(
    ribo_manifest_path,
    issues,
    "RIBO_FASTQ_MANIFEST",
    required=True
)

ribo_sample_col = first_existing_field(ribo_fields, ["sample", "sample_id", "name"])
ribo_fastq_col = first_existing_field(ribo_fields, ["fastq", "fastq_path", "path", "read1", "r1"])
ribo_bio_col = first_existing_field(ribo_fields, ["biological_sample", "bio_sample", "subject", "pair_id"])
ribo_condition_col = first_existing_field(ribo_fields, ["condition", "group", "treatment"])
ribo_replicate_col = first_existing_field(ribo_fields, ["replicate", "rep"])

if ribo_fields:
    if ribo_sample_col is None:
        add_issue(issues, "ERROR", "RIBO_FASTQ_MANIFEST", "sample", "Missing sample column")
    if ribo_fastq_col is None:
        add_issue(issues, "ERROR", "RIBO_FASTQ_MANIFEST", "fastq", "Missing FASTQ path column")

ribo_samples = {}
fastq_inspection_rows = []

if ribo_sample_col and ribo_fastq_col:
    seen = set()
    for row_number, row in enumerate(ribo_rows, start=2):
        sample = clean_text(row.get(ribo_sample_col))
        fastq = clean_text(row.get(ribo_fastq_col))
        biological_sample = clean_text(row.get(ribo_bio_col)) if ribo_bio_col else sample
        condition = clean_text(row.get(ribo_condition_col)) if ribo_condition_col else ""
        replicate = clean_text(row.get(ribo_replicate_col)) if ribo_replicate_col else ""

        if not sample:
            add_issue(issues, "ERROR", "RIBO_FASTQ_MANIFEST", "sample", f"Missing sample at row {row_number}")
            continue

        if sample in seen:
            add_issue(issues, "ERROR", "RIBO_FASTQ_MANIFEST", "sample", f"Duplicate sample: {sample}")

        seen.add(sample)

        if not fastq:
            add_issue(issues, "ERROR", "RIBO_FASTQ_MANIFEST", "fastq", f"Missing FASTQ path for {sample}")
            continue

        fastq_path = Path(fastq)
        inspection = inspect_fastq(fastq_path)

        for error in inspection["errors"]:
            add_issue(issues, "ERROR", f"RIBO_FASTQ:{sample}", str(fastq_path), error)

        if inspection["inspected_reads"] > 0 and read_length_min is not None and read_length_max is not None:
            if inspection["mean_length"] != "" and not (read_length_min <= inspection["mean_length"] <= read_length_max):
                add_issue(
                    issues,
                    "WARNING",
                    f"RIBO_FASTQ:{sample}",
                    "read_length",
                    f"Mean inspected read length {inspection['mean_length']} is outside configured Ribo-seq footprint range {read_length_min}-{read_length_max}"
                )

        fastq_inspection_rows.append({
            "assay": "riboseq",
            "sample": sample,
            "fastq": str(fastq_path),
            "exists": "yes" if inspection["exists"] else "no",
            "inspected_reads": inspection["inspected_reads"],
            "min_length": inspection["min_length"],
            "max_length": inspection["max_length"],
            "mean_length": inspection["mean_length"],
            "error_count": len(inspection["errors"])
        })

        ribo_samples[sample] = {
            "sample": sample,
            "biological_sample": biological_sample,
            "assay": "riboseq",
            "condition": condition,
            "replicate": replicate,
            "fastq": str(fastq_path)
        }

# ------------------------------------------------------------------
# Optional RNA-seq manifest
# ------------------------------------------------------------------
rnaseq_branch_enabled = False
rnaseq_samples = {}

if rnaseq_manifest_path is None or not rnaseq_manifest_path.exists():
    add_issue(
        issues,
        "INFO",
        "RNASEQ_FASTQ_MANIFEST",
        "path",
        "Optional RNA-seq manifest is absent; translation-efficiency branch will be skipped"
    )
else:
    rna_fields, rna_rows = read_table(
        rnaseq_manifest_path,
        issues,
        "RNASEQ_FASTQ_MANIFEST",
        required=False
    )

    rna_sample_col = first_existing_field(rna_fields, ["sample", "sample_id", "name"])
    rna_fastq_col = first_existing_field(rna_fields, ["fastq", "fastq_path", "path", "read1", "r1"])
    rna_bio_col = first_existing_field(rna_fields, ["biological_sample", "bio_sample", "subject", "pair_id"])
    rna_condition_col = first_existing_field(rna_fields, ["condition", "group", "treatment"])
    rna_replicate_col = first_existing_field(rna_fields, ["replicate", "rep"])

    if not rna_rows:
        add_issue(
            issues,
            "INFO",
            "RNASEQ_FASTQ_MANIFEST",
            "rows",
            "Optional RNA-seq manifest is empty; translation-efficiency branch will be skipped"
        )
    elif rna_sample_col is None or rna_fastq_col is None:
        add_issue(
            issues,
            "ERROR",
            "RNASEQ_FASTQ_MANIFEST",
            "columns",
            "RNA-seq manifest is present but missing sample or FASTQ path columns"
        )
    else:
        rnaseq_branch_enabled = True
        seen = set()

        for row_number, row in enumerate(rna_rows, start=2):
            sample = clean_text(row.get(rna_sample_col))
            fastq = clean_text(row.get(rna_fastq_col))
            biological_sample = clean_text(row.get(rna_bio_col)) if rna_bio_col else sample
            condition = clean_text(row.get(rna_condition_col)) if rna_condition_col else ""
            replicate = clean_text(row.get(rna_replicate_col)) if rna_replicate_col else ""

            if not sample:
                add_issue(issues, "ERROR", "RNASEQ_FASTQ_MANIFEST", "sample", f"Missing sample at row {row_number}")
                continue

            if sample in seen:
                add_issue(issues, "ERROR", "RNASEQ_FASTQ_MANIFEST", "sample", f"Duplicate sample: {sample}")

            seen.add(sample)

            if not fastq:
                add_issue(issues, "ERROR", "RNASEQ_FASTQ_MANIFEST", "fastq", f"Missing FASTQ path for {sample}")
                continue

            fastq_path = Path(fastq)
            inspection = inspect_fastq(fastq_path)

            for error in inspection["errors"]:
                add_issue(issues, "ERROR", f"RNASEQ_FASTQ:{sample}", str(fastq_path), error)

            fastq_inspection_rows.append({
                "assay": "rnaseq",
                "sample": sample,
                "fastq": str(fastq_path),
                "exists": "yes" if inspection["exists"] else "no",
                "inspected_reads": inspection["inspected_reads"],
                "min_length": inspection["min_length"],
                "max_length": inspection["max_length"],
                "mean_length": inspection["mean_length"],
                "error_count": len(inspection["errors"])
            })

            rnaseq_samples[sample] = {
                "sample": sample,
                "biological_sample": biological_sample,
                "assay": "rnaseq",
                "condition": condition,
                "replicate": replicate,
                "fastq": str(fastq_path)
            }

# ------------------------------------------------------------------
# Sample metadata
# ------------------------------------------------------------------
metadata_fields, metadata_rows = read_table(
    sample_metadata_path,
    issues,
    "SAMPLE_METADATA",
    required=True
)

metadata_sample_col = first_existing_field(metadata_fields, ["sample", "sample_id", "name"])
metadata_assay_col = first_existing_field(metadata_fields, ["assay", "library_type"])
metadata_bio_col = first_existing_field(metadata_fields, ["biological_sample", "bio_sample", "subject", "pair_id"])
metadata_condition_col = first_existing_field(metadata_fields, ["condition", "group", "treatment"])

if metadata_fields and metadata_sample_col is None:
    add_issue(issues, "ERROR", "SAMPLE_METADATA", "sample", "Missing sample column")

metadata_by_sample = {}

if metadata_sample_col:
    for row_number, row in enumerate(metadata_rows, start=2):
        sample = clean_text(row.get(metadata_sample_col))

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", "sample", f"Missing sample at row {row_number}")
            continue

        if sample in metadata_by_sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", "sample", f"Duplicate metadata sample: {sample}")

        clean_row = {field: clean_text(row.get(field)) for field in metadata_fields}
        clean_row["sample"] = sample
        metadata_by_sample[sample] = clean_row

required_samples = set(ribo_samples)
if rnaseq_branch_enabled:
    required_samples.update(rnaseq_samples)

missing_metadata = sorted(required_samples - set(metadata_by_sample))
if missing_metadata:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_METADATA",
        "sample",
        "FASTQ samples missing from metadata: " + ", ".join(missing_metadata)
    )

if rnaseq_branch_enabled and metadata_bio_col is None:
    add_issue(
        issues,
        "WARNING",
        "SAMPLE_METADATA",
        "biological_sample",
        "Matched RNA-seq branch is enabled, but metadata has no biological_sample column for pairing"
    )

# Check biological pairing for optional translation-efficiency branch.
if rnaseq_branch_enabled:
    ribo_bios = {row["biological_sample"] for row in ribo_samples.values() if row["biological_sample"]}
    rna_bios = {row["biological_sample"] for row in rnaseq_samples.values() if row["biological_sample"]}

    missing_rna_pairs = sorted(ribo_bios - rna_bios)
    missing_ribo_pairs = sorted(rna_bios - ribo_bios)

    if missing_rna_pairs:
        add_issue(
            issues,
            "WARNING",
            "RNASEQ_FASTQ_MANIFEST",
            "biological_sample",
            "Ribo-seq biological samples without matched RNA-seq: " + ", ".join(missing_rna_pairs)
        )

    if missing_ribo_pairs:
        add_issue(
            issues,
            "WARNING",
            "RIBO_FASTQ_MANIFEST",
            "biological_sample",
            "RNA-seq biological samples without matched Ribo-seq: " + ", ".join(missing_ribo_pairs)
        )

# ------------------------------------------------------------------
# Contrasts
# ------------------------------------------------------------------
contrast_fields, contrast_rows = read_table(
    contrasts_path,
    issues,
    "CONTRASTS",
    required=True
)

contrast_name_col = first_existing_field(contrast_fields, ["contrast_name", "contrast", "name"])
variable_col = first_existing_field(contrast_fields, ["variable", "group_column"])
numerator_col = first_existing_field(contrast_fields, ["numerator", "case", "treatment"])
denominator_col = first_existing_field(contrast_fields, ["denominator", "control", "baseline"])
ribo_treat_col = first_existing_field(contrast_fields, ["riboseq_treatment_samples", "ribo_treatment_samples"])
ribo_ctrl_col = first_existing_field(contrast_fields, ["riboseq_control_samples", "ribo_control_samples"])
rna_treat_col = first_existing_field(contrast_fields, ["rnaseq_treatment_samples", "rna_treatment_samples"])
rna_ctrl_col = first_existing_field(contrast_fields, ["rnaseq_control_samples", "rna_control_samples"])

if contrast_fields and contrast_name_col is None:
    add_issue(issues, "ERROR", "CONTRASTS", "contrast_name", "Missing contrast name column")

contrast_manifest_rows = []

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = clean_text(row.get(contrast_name_col)) if contrast_name_col else f"contrast_{row_number}"

    if not contrast_name:
        add_issue(issues, "ERROR", "CONTRASTS", "contrast_name", f"Missing contrast name at row {row_number}")
        continue

    ribo_treatment_samples = []
    ribo_control_samples = []
    rna_treatment_samples = []
    rna_control_samples = []

    if ribo_treat_col and ribo_ctrl_col:
        ribo_treatment_samples = parse_sample_list(row.get(ribo_treat_col))
        ribo_control_samples = parse_sample_list(row.get(ribo_ctrl_col))

    elif variable_col and numerator_col and denominator_col and metadata_condition_col:
        variable = clean_text(row.get(variable_col))
        numerator = clean_text(row.get(numerator_col))
        denominator = clean_text(row.get(denominator_col))

        if variable not in metadata_fields:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                f"Contrast variable not found in metadata: {variable}"
            )
        else:
            for sample, metadata in metadata_by_sample.items():
                assay = clean_text(metadata.get(metadata_assay_col)) if metadata_assay_col else ""
                value = clean_text(metadata.get(variable))

                if sample in ribo_samples:
                    if value == numerator:
                        ribo_treatment_samples.append(sample)
                    elif value == denominator:
                        ribo_control_samples.append(sample)

                if rnaseq_branch_enabled and sample in rnaseq_samples:
                    if value == numerator:
                        rna_treatment_samples.append(sample)
                    elif value == denominator:
                        rna_control_samples.append(sample)

    else:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Expected riboseq_treatment_samples/riboseq_control_samples or variable/numerator/denominator columns"
        )
        continue

    if rnaseq_branch_enabled and rna_treat_col and rna_ctrl_col:
        rna_treatment_samples = parse_sample_list(row.get(rna_treat_col))
        rna_control_samples = parse_sample_list(row.get(rna_ctrl_col))

    if not ribo_treatment_samples:
        add_issue(issues, "ERROR", "CONTRASTS", contrast_name, "No Ribo-seq treatment samples resolved")

    if not ribo_control_samples:
        add_issue(issues, "ERROR", "CONTRASTS", contrast_name, "No Ribo-seq control samples resolved")

    unknown_ribo_treatment = sorted(set(ribo_treatment_samples) - set(ribo_samples))
    unknown_ribo_control = sorted(set(ribo_control_samples) - set(ribo_samples))
    overlap_ribo = sorted(set(ribo_treatment_samples) & set(ribo_control_samples))

    if unknown_ribo_treatment:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Ribo-seq treatment samples not in Ribo-seq manifest: " + ", ".join(unknown_ribo_treatment)
        )

    if unknown_ribo_control:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Ribo-seq control samples not in Ribo-seq manifest: " + ", ".join(unknown_ribo_control)
        )

    if overlap_ribo:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Ribo-seq samples present in both treatment and control: " + ", ".join(overlap_ribo)
        )

    if rnaseq_branch_enabled:
        unknown_rna_treatment = sorted(set(rna_treatment_samples) - set(rnaseq_samples))
        unknown_rna_control = sorted(set(rna_control_samples) - set(rnaseq_samples))

        if not rna_treatment_samples or not rna_control_samples:
            add_issue(
                issues,
                "WARNING",
                "CONTRASTS",
                contrast_name,
                "Matched RNA-seq branch is enabled but RNA-seq samples were not resolved for this contrast"
            )

        if unknown_rna_treatment:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "RNA-seq treatment samples not in RNA-seq manifest: " + ", ".join(unknown_rna_treatment)
            )

        if unknown_rna_control:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                contrast_name,
                "RNA-seq control samples not in RNA-seq manifest: " + ", ".join(unknown_rna_control)
            )

    contrast_manifest_rows.append({
        "contrast_name": contrast_name,
        "treatment_label": clean_text(row.get("treatment_label")) or clean_text(row.get(numerator_col)) or "treatment",
        "control_label": clean_text(row.get("control_label")) or clean_text(row.get(denominator_col)) or "control",
        "riboseq_treatment_samples": ",".join(ribo_treatment_samples),
        "riboseq_control_samples": ",".join(ribo_control_samples),
        "rnaseq_treatment_samples": ",".join(rna_treatment_samples),
        "rnaseq_control_samples": ",".join(rna_control_samples),
        "translation_efficiency_enabled": "yes" if rnaseq_branch_enabled and rna_treatment_samples and rna_control_samples else "no"
    })

# ------------------------------------------------------------------
# Reference files
# ------------------------------------------------------------------
reference_rows = []

required_reference_paths = [
    ("GENOME_FASTA", genome_fasta_path),
    ("ANNOTATION_GTF", annotation_gtf_path),
    ("CONTAMINANT_FASTA", contaminant_fasta_path),
]

optional_reference_paths = [
    ("TRANSCRIPT_FASTA", transcript_fasta_path),
    ("GENE_SETS", gene_sets_path),
]

for label, path in required_reference_paths:
    if path is None or not path.exists():
        add_issue(issues, "ERROR", label, "path", f"Required reference file not found: {path}")
    elif path.is_dir():
        add_issue(issues, "ERROR", label, "path", f"Expected file but found directory: {path}")

for label, path in optional_reference_paths:
    if path is None or not path.exists():
        add_issue(issues, "WARNING", label, "path", f"Optional reference file not found: {path}")

genome_stats = inspect_fasta(genome_fasta_path)
transcript_stats = inspect_fasta(transcript_fasta_path)
contaminant_stats = inspect_fasta(contaminant_fasta_path)
gtf_stats = inspect_gtf(annotation_gtf_path)

if genome_fasta_path and genome_fasta_path.exists() and genome_stats["sequence_count"] == 0:
    add_issue(issues, "ERROR", "GENOME_FASTA", "content", "Genome FASTA contains no sequences")

if contaminant_fasta_path and contaminant_fasta_path.exists() and contaminant_stats["sequence_count"] == 0:
    add_issue(issues, "ERROR", "CONTAMINANT_FASTA", "content", "Contaminant FASTA contains no sequences")

if annotation_gtf_path and annotation_gtf_path.exists():
    if gtf_stats["gene_count"] == 0:
        add_issue(issues, "ERROR", "ANNOTATION_GTF", "gene_id", "GTF contains no gene_id entries")
    if gtf_stats["cds_count"] == 0:
        add_issue(issues, "WARNING", "ANNOTATION_GTF", "CDS", "GTF contains no CDS features; Ribo-seq CDS periodicity/counting may be limited")

reference_rows.extend([
    {
        "name": "GENOME_FASTA",
        "path": str(genome_fasta_path),
        "required": "yes",
        "exists": "yes" if genome_fasta_path and genome_fasta_path.exists() else "no",
        "summary": json.dumps(genome_stats)
    },
    {
        "name": "ANNOTATION_GTF",
        "path": str(annotation_gtf_path),
        "required": "yes",
        "exists": "yes" if annotation_gtf_path and annotation_gtf_path.exists() else "no",
        "summary": json.dumps(gtf_stats)
    },
    {
        "name": "TRANSCRIPT_FASTA",
        "path": str(transcript_fasta_path),
        "required": "no",
        "exists": "yes" if transcript_fasta_path and transcript_fasta_path.exists() else "no",
        "summary": json.dumps(transcript_stats)
    },
    {
        "name": "CONTAMINANT_FASTA",
        "path": str(contaminant_fasta_path),
        "required": "yes",
        "exists": "yes" if contaminant_fasta_path and contaminant_fasta_path.exists() else "no",
        "summary": json.dumps(contaminant_stats)
    },
    {
        "name": "GENE_SETS",
        "path": str(gene_sets_path),
        "required": "no",
        "exists": "yes" if gene_sets_path and gene_sets_path.exists() else "no",
        "summary": "{}"
    }
])

# ------------------------------------------------------------------
# Write normalized outputs
# ------------------------------------------------------------------
write_tsv(
    OUTDIR / "riboseq_fastq_manifest.tsv",
    list(ribo_samples.values()),
    ["sample", "biological_sample", "assay", "condition", "replicate", "fastq"]
)

write_tsv(
    OUTDIR / "rnaseq_fastq_manifest.tsv",
    list(rnaseq_samples.values()),
    ["sample", "biological_sample", "assay", "condition", "replicate", "fastq"]
)

all_sample_rows = list(ribo_samples.values()) + list(rnaseq_samples.values())
write_tsv(
    OUTDIR / "sample_manifest.tsv",
    all_sample_rows,
    ["sample", "biological_sample", "assay", "condition", "replicate", "fastq"]
)

write_tsv(
    OUTDIR / "contrast_manifest.tsv",
    contrast_manifest_rows,
    [
        "contrast_name",
        "treatment_label",
        "control_label",
        "riboseq_treatment_samples",
        "riboseq_control_samples",
        "rnaseq_treatment_samples",
        "rnaseq_control_samples",
        "translation_efficiency_enabled"
    ]
)

write_tsv(
    OUTDIR / "fastq_inspection_summary.tsv",
    fastq_inspection_rows,
    [
        "assay",
        "sample",
        "fastq",
        "exists",
        "inspected_reads",
        "min_length",
        "max_length",
        "mean_length",
        "error_count"
    ]
)

write_tsv(
    OUTDIR / "reference_manifest.tsv",
    reference_rows,
    ["name", "path", "required", "exists", "summary"]
)

parameter_rows = [
    {"parameter": "READ_LENGTH_MIN", "value": read_length_min},
    {"parameter": "READ_LENGTH_MAX", "value": read_length_max},
    {"parameter": "P_SITE_OFFSET", "value": p_site_offset},
    {"parameter": "ADAPTER_SEQUENCE", "value": adapter_sequence},
    {"parameter": "ALIGNER", "value": aligner},
]

write_tsv(
    OUTDIR / "parameter_summary.tsv",
    parameter_rows,
    ["parameter", "value"]
)

branch_status = {
    "riboseq_enabled": True,
    "rnaseq_branch_enabled": rnaseq_branch_enabled,
    "translation_efficiency_possible": any(
        row["translation_efficiency_enabled"] == "yes"
        for row in contrast_manifest_rows
    ),
    "reason_if_rnaseq_disabled": "" if rnaseq_branch_enabled else "RNASEQ_FASTQ_MANIFEST absent, empty, or not provided"
}

with (OUTDIR / "optional_branch_status.json").open("w", encoding="utf-8") as fh:
    json.dump(branch_status, fh, indent=2)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
info_count = sum(1 for issue in issues if issue["severity"] == "INFO")

validation_report_path = OUTDIR / "validation_report.csv"
with validation_report_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["severity", "item", "field", "message"]
    )
    writer.writeheader()

    if issues:
        writer.writerows(issues)
    else:
        writer.writerow({
            "severity": "INFO",
            "item": "workflow_inputs",
            "field": "all",
            "message": "All validations passed"
        })

summary = {
    "inputs": {
        "RIBO_FASTQ_MANIFEST": str(ribo_manifest_path),
        "RNASEQ_FASTQ_MANIFEST": str(rnaseq_manifest_path) if rnaseq_manifest_path else "",
        "SAMPLE_METADATA": str(sample_metadata_path),
        "CONTRASTS": str(contrasts_path),
        "GENOME_FASTA": str(genome_fasta_path),
        "ANNOTATION_GTF": str(annotation_gtf_path),
        "TRANSCRIPT_FASTA": str(transcript_fasta_path),
        "CONTAMINANT_FASTA": str(contaminant_fasta_path),
        "GENE_SETS": str(gene_sets_path) if gene_sets_path else ""
    },
    "parameters": {
        "READ_LENGTH_MIN": read_length_min,
        "READ_LENGTH_MAX": read_length_max,
        "P_SITE_OFFSET": p_site_offset,
        "ADAPTER_SEQUENCE": adapter_sequence,
        "ALIGNER": aligner
    },
    "riboseq_sample_count": len(ribo_samples),
    "rnaseq_sample_count": len(rnaseq_samples),
    "rnaseq_branch_enabled": rnaseq_branch_enabled,
    "translation_efficiency_possible": branch_status["translation_efficiency_possible"],
    "contrast_count": len(contrast_manifest_rows),
    "genome": genome_stats,
    "annotation": gtf_stats,
    "transcripts": transcript_stats,
    "contaminants": contaminant_stats,
    "error_count": error_count,
    "warning_count": warning_count,
    "info_count": info_count,
    "outputs": {
        "validation_report": str(validation_report_path),
        "riboseq_fastq_manifest": str(OUTDIR / "riboseq_fastq_manifest.tsv"),
        "rnaseq_fastq_manifest": str(OUTDIR / "rnaseq_fastq_manifest.tsv"),
        "sample_manifest": str(OUTDIR / "sample_manifest.tsv"),
        "contrast_manifest": str(OUTDIR / "contrast_manifest.tsv"),
        "fastq_inspection_summary": str(OUTDIR / "fastq_inspection_summary.tsv"),
        "reference_manifest": str(OUTDIR / "reference_manifest.tsv"),
        "parameter_summary": str(OUTDIR / "parameter_summary.tsv"),
        "optional_branch_status": str(OUTDIR / "optional_branch_status.json")
    }
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Validation report written to: {validation_report_path}")
print(f"Ribo-seq samples: {len(ribo_samples)}")
print(f"RNA-seq samples: {len(rnaseq_samples)}")
print(f"RNA-seq optional branch enabled: {rnaseq_branch_enabled}")
print(f"Translation-efficiency possible: {branch_status['translation_efficiency_possible']}")
print(f"Contrasts: {len(contrast_manifest_rows)}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        f"Ribo-seq input validation failed with {error_count} error(s). "
        f"See {validation_report_path}"
    )