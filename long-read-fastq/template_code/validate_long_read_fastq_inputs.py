#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import re
from pathlib import Path


OUTDIR = Path("validate_longread_fastq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATION_ISSUES = OUTDIR / "validation_issues.csv"
SAMPLE_SUMMARY = OUTDIR / "sample_summary.tsv"
FASTQ_SUMMARY = OUTDIR / "fastq_file_summary.tsv"
REFERENCE_SUMMARY = OUTDIR / "reference_summary.tsv"
CONTRAST_SUMMARY = OUTDIR / "contrast_summary.tsv"
VALIDATED_SAMPLES = OUTDIR / "validated_samples.tsv"
VALIDATED_PATHS = OUTDIR / "validated_paths.tsv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
REPORT_HTML = OUTDIR / "report.html"

SAMPLE_COLUMN_ALIASES = ["sample", "sample_id", "name"]
CONDITION_COLUMN_ALIASES = ["condition", "sample_type", "group", "treatment"]
FASTQ_COLUMN_ALIASES = ["fastq", "fastq_1", "fastq_r1", "read", "read_file", "reads", "path", "file"]
REPLICATE_COLUMN_ALIASES = ["replicate", "rep", "biological_replicate"]
PLATFORM_COLUMN_ALIASES = ["platform", "sequencing_platform"]
READ_TYPE_COLUMN_ALIASES = ["read_type", "library_type", "protocol"]

ALLOWED_ALIGNERS = {"minimap2"}
ALLOWED_PLATFORMS = {"nanopore", "pacbio", "pacbio_hifi"}
ALLOWED_READ_TYPES = {"direct_rna", "cdna", "cdna_pcr"}

BASE_RE = re.compile(r"^[ACGTUNacgtun.]+$")


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def add_issue(issues, severity, source, row, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "row": row,
        "issue": issue,
    })


def clean_row(row, fieldnames):
    return {field: row.get(field, "") for field in fieldnames}


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(clean_row(row, fieldnames))


def sniff_delimiter(path):
    return "," if path.suffix.lower() == ".csv" else "\t"


def read_table(path, label, issues, required=True):
    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, "", f"File does not exist: {path}")
        return [], []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter=sniff_delimiter(path))
            if reader.fieldnames is None:
                add_issue(issues, "ERROR", label, "", "Table has no header")
                return [], []

            rows = []
            for row in reader:
                clean = {
                    key: (value or "").strip()
                    for key, value in row.items()
                    if key is not None
                }
                if any(clean.values()):
                    rows.append(clean)

            return list(reader.fieldnames), rows

    except Exception as exc:
        add_issue(issues, "ERROR", label, "", f"Could not read table: {exc}")
        return [], []


def find_column(fieldnames, aliases):
    lower = {field.lower(): field for field in fieldnames}
    for alias in aliases:
        if alias.lower() in lower:
            return lower[alias.lower()]
    return None


def open_text_auto(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def resolve_fastq_path(path_text, reads_dir):
    raw = Path(path_text)

    if raw.exists():
        return raw

    if not raw.is_absolute():
        candidate = reads_dir / raw.name
        if candidate.exists():
            return candidate

    return raw


def n50(lengths):
    if not lengths:
        return ""

    total = sum(lengths)
    threshold = total / 2
    running = 0

    for length in sorted(lengths, reverse=True):
        running += length
        if running >= threshold:
            return length

    return ""


def inspect_fastq(path, max_records=250000):
    result = {
        "path": str(path),
        "exists": path.exists(),
        "format_ok": False,
        "records_checked": 0,
        "total_records_if_small": "",
        "read_length_min": "",
        "read_length_max": "",
        "read_length_mean": "",
        "read_length_n50": "",
        "longest_read": "",
        "message": "",
    }

    if not path.exists():
        result["message"] = "FASTQ file does not exist"
        return result

    lengths = []
    records = 0

    try:
        with open_text_auto(path) as fh:
            while True:
                header = fh.readline()

                if header == "":
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                if not seq or not plus or not qual:
                    result["message"] = f"Incomplete FASTQ record after {records} complete records"
                    return result

                records += 1

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                if not header.startswith("@"):
                    result["message"] = f"Record {records} header does not start with @"
                    return result

                if not plus.startswith("+"):
                    result["message"] = f"Record {records} separator does not start with +"
                    return result

                if len(seq) != len(qual):
                    result["message"] = f"Record {records} sequence and quality lengths differ"
                    return result

                if not BASE_RE.match(seq):
                    result["message"] = f"Record {records} contains unsupported sequence characters"
                    return result

                lengths.append(len(seq))

                if records >= max_records:
                    break

        if records == 0:
            result["message"] = "FASTQ file contains no reads"
            return result

        result["format_ok"] = True
        result["records_checked"] = records
        result["read_length_min"] = min(lengths)
        result["read_length_max"] = max(lengths)
        result["read_length_mean"] = round(sum(lengths) / len(lengths), 2)
        result["read_length_n50"] = n50(lengths)
        result["longest_read"] = max(lengths)

        if records < max_records:
            result["total_records_if_small"] = records
            result["message"] = "OK"
        else:
            result["message"] = f"OK, stopped after {max_records} records"

        return result

    except Exception as exc:
        result["message"] = f"FASTQ read failed: {exc}"
        return result


def inspect_fasta(path, label):
    summary = {
        "resource": label,
        "path": str(path),
        "exists": path.exists(),
        "record_count": 0,
        "total_bases": 0,
        "min_length": "",
        "max_length": "",
        "feature_rows": "",
        "gene_rows": "",
        "transcript_rows": "",
        "exon_rows": "",
        "gene_set_count": "",
        "has_gene_id": "",
        "has_transcript_id": "",
        "message": "",
    }

    if not path.exists():
        summary["message"] = "File does not exist"
        return summary

    lengths = []
    current_length = None

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if current_length is not None:
                        lengths.append(current_length)
                    current_length = 0
                    summary["record_count"] += 1
                else:
                    if current_length is None:
                        summary["message"] = "Sequence encountered before FASTA header"
                        return summary
                    current_length += len(line)
                    summary["total_bases"] += len(line)

        if current_length is not None:
            lengths.append(current_length)

        if not lengths:
            summary["message"] = "No FASTA records found"
            return summary

        summary["min_length"] = min(lengths)
        summary["max_length"] = max(lengths)
        summary["message"] = "OK"
        return summary

    except Exception as exc:
        summary["message"] = f"FASTA read failed: {exc}"
        return summary


def inspect_gtf(path):
    summary = {
        "resource": "ANNOTATION_GTF",
        "path": str(path),
        "exists": path.exists(),
        "record_count": "",
        "total_bases": "",
        "min_length": "",
        "max_length": "",
        "feature_rows": 0,
        "gene_rows": 0,
        "transcript_rows": 0,
        "exon_rows": 0,
        "gene_set_count": "",
        "has_gene_id": False,
        "has_transcript_id": False,
        "message": "",
    }

    if not path.exists():
        summary["message"] = "File does not exist"
        return summary

    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) < 9:
                    summary["message"] = "GTF contains a row with fewer than 9 columns"
                    return summary

                feature_type = parts[2]
                attrs = parts[8]

                summary["feature_rows"] += 1

                if feature_type == "gene":
                    summary["gene_rows"] += 1
                elif feature_type == "transcript":
                    summary["transcript_rows"] += 1
                elif feature_type == "exon":
                    summary["exon_rows"] += 1

                if "gene_id" in attrs:
                    summary["has_gene_id"] = True
                if "transcript_id" in attrs:
                    summary["has_transcript_id"] = True

        if summary["feature_rows"] == 0:
            summary["message"] = "No annotation feature rows found"
        elif not summary["has_gene_id"]:
            summary["message"] = "No gene_id attributes found"
        elif summary["transcript_rows"] == 0 and summary["exon_rows"] == 0:
            summary["message"] = "No transcript or exon features found"
        elif not summary["has_transcript_id"]:
            summary["message"] = "No transcript_id attributes found"
        else:
            summary["message"] = "OK"

        return summary

    except Exception as exc:
        summary["message"] = f"GTF read failed: {exc}"
        return summary


def inspect_gmt(path):
    summary = {
        "resource": "GENE_SETS",
        "path": str(path),
        "exists": path.exists(),
        "record_count": "",
        "total_bases": "",
        "min_length": "",
        "max_length": "",
        "feature_rows": "",
        "gene_rows": "",
        "transcript_rows": "",
        "exon_rows": "",
        "gene_set_count": 0,
        "has_gene_id": "",
        "has_transcript_id": "",
        "message": "",
    }

    if not path.exists():
        summary["message"] = "File does not exist"
        return summary

    try:
        with path.open("r", encoding="utf-8-sig") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line:
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    summary["message"] = f"GMT line {line_number} has fewer than 3 columns"
                    return summary

                summary["gene_set_count"] += 1

        if summary["gene_set_count"] == 0:
            summary["message"] = "No gene sets found"
        else:
            summary["message"] = "OK"

        return summary

    except Exception as exc:
        summary["message"] = f"GMT read failed: {exc}"
        return summary


inputs = read_input_json()

sample_sheet_path = Path(get_input_value(inputs, "SAMPLE_SHEET", "input/sample_sheet.csv"))
reads_dir = Path(get_input_value(inputs, "READS_DIR", "input/reads"))
sample_metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
genome_fasta_path = Path(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"))
annotation_gtf_path = Path(get_input_value(inputs, "ANNOTATION_GTF", "input/reference/annotation.gtf"))
transcript_fasta_path = Path(get_input_value(inputs, "TRANSCRIPT_FASTA", "input/reference/transcripts.fa"))
isoform_annotation_path = Path(get_input_value(inputs, "ISOFORM_ANNOTATION", "input/reference/isoform_annotation.tsv"))
contrasts_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))
gene_sets_path = Path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))

aligner = str(get_input_value(inputs, "ALIGNER", "minimap2")).strip().lower()
platform = str(get_input_value(inputs, "PLATFORM", "nanopore")).strip().lower()
read_type = str(get_input_value(inputs, "READ_TYPE", "direct_rna")).strip().lower()

issues = []

if aligner not in ALLOWED_ALIGNERS:
    add_issue(
        issues,
        "ERROR",
        "ALIGNER",
        "",
        "Unsupported aligner. Current recipe supports: " + ", ".join(sorted(ALLOWED_ALIGNERS)),
    )

if platform not in ALLOWED_PLATFORMS:
    add_issue(
        issues,
        "ERROR",
        "PLATFORM",
        "",
        "Unsupported platform. Expected one of: " + ", ".join(sorted(ALLOWED_PLATFORMS)),
    )

if read_type not in ALLOWED_READ_TYPES:
    add_issue(
        issues,
        "ERROR",
        "READ_TYPE",
        "",
        "Unsupported read type. Expected one of: " + ", ".join(sorted(ALLOWED_READ_TYPES)),
    )

if not reads_dir.exists():
    add_issue(issues, "ERROR", "READS_DIR", "", f"Reads directory does not exist: {reads_dir}")

sample_fields, sample_rows = read_table(sample_sheet_path, "SAMPLE_SHEET", issues, required=True)
metadata_fields, metadata_rows = read_table(sample_metadata_path, "SAMPLE_METADATA", issues, required=True)
contrast_fields, contrast_rows = read_table(contrasts_path, "CONTRASTS", issues, required=True)
isoform_fields, isoform_rows = read_table(isoform_annotation_path, "ISOFORM_ANNOTATION", issues, required=True)

sample_col = find_column(sample_fields, SAMPLE_COLUMN_ALIASES)
condition_col = find_column(sample_fields, CONDITION_COLUMN_ALIASES)
fastq_col = find_column(sample_fields, FASTQ_COLUMN_ALIASES)
replicate_col = find_column(sample_fields, REPLICATE_COLUMN_ALIASES)
platform_col = find_column(sample_fields, PLATFORM_COLUMN_ALIASES)
read_type_col = find_column(sample_fields, READ_TYPE_COLUMN_ALIASES)

if sample_fields:
    if sample_col is None:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", "", "No sample column found")
    if condition_col is None:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", "", "No condition column found")
    if fastq_col is None:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", "", "No FASTQ path column found")
    if replicate_col is None:
        add_issue(issues, "WARNING", "SAMPLE_SHEET", "", "No replicate column found")
    if platform_col is None:
        add_issue(issues, "WARNING", "SAMPLE_SHEET", "", "No platform column found; using input PLATFORM")
    if read_type_col is None:
        add_issue(issues, "WARNING", "SAMPLE_SHEET", "", "No read_type column found; using input READ_TYPE")

sample_summary_rows = []
fastq_summary_rows = []
validated_sample_rows = []
seen_samples = set()

if sample_rows and sample_col and condition_col and fastq_col:
    for row_number, row in enumerate(sample_rows, start=2):
        sample = row.get(sample_col, "").strip()
        condition = row.get(condition_col, "").strip()
        replicate = row.get(replicate_col, "").strip() if replicate_col else ""
        sample_platform = row.get(platform_col, "").strip().lower() if platform_col else platform
        sample_read_type = row.get(read_type_col, "").strip().lower() if read_type_col else read_type
        fastq_text = row.get(fastq_col, "").strip()

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", row_number, "Missing sample ID")
            continue

        if sample in seen_samples:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", row_number, f"Duplicate sample ID: {sample}")
            continue

        seen_samples.add(sample)

        if not condition:
            add_issue(issues, "ERROR", sample, row_number, "Missing condition")

        if sample_platform and sample_platform not in ALLOWED_PLATFORMS:
            add_issue(issues, "ERROR", sample, row_number, f"Unsupported sample platform: {sample_platform}")

        if sample_read_type and sample_read_type not in ALLOWED_READ_TYPES:
            add_issue(issues, "ERROR", sample, row_number, f"Unsupported sample read_type: {sample_read_type}")

        if not fastq_text:
            add_issue(issues, "ERROR", sample, row_number, "Missing FASTQ path")
            continue

        fastq_path = resolve_fastq_path(fastq_text, reads_dir)
        fq_summary = inspect_fastq(fastq_path)
        fq_summary["sample"] = sample
        fastq_summary_rows.append(fq_summary)

        if not fq_summary["exists"]:
            add_issue(issues, "ERROR", sample, row_number, f"FASTQ file does not exist: {fastq_path}")
        elif not fq_summary["format_ok"]:
            add_issue(issues, "ERROR", sample, row_number, fq_summary["message"])

        sample_summary_rows.append({
            "sample": sample,
            "condition": condition,
            "replicate": replicate,
            "platform": sample_platform or platform,
            "read_type": sample_read_type or read_type,
            "fastq": str(fastq_path),
            "records_checked": fq_summary["records_checked"],
            "read_length_mean": fq_summary["read_length_mean"],
            "read_length_n50": fq_summary["read_length_n50"],
            "read_length_max": fq_summary["read_length_max"],
            "format_ok": fq_summary["format_ok"],
        })

        validated_sample_rows.append({
            "sample": sample,
            "condition": condition,
            "replicate": replicate,
            "platform": sample_platform or platform,
            "read_type": sample_read_type or read_type,
            "fastq": str(fastq_path),
        })

if not sample_summary_rows:
    add_issue(issues, "ERROR", "SAMPLE_SHEET", "", "No valid sample rows found")

metadata_samples = set()
if metadata_fields:
    if "sample" not in metadata_fields:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", "", "Metadata table must contain a sample column")
    else:
        for row_number, row in enumerate(metadata_rows, start=2):
            sample = row.get("sample", "").strip()
            if not sample:
                add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, "Missing sample ID")
            elif sample in metadata_samples:
                add_issue(issues, "ERROR", "SAMPLE_METADATA", row_number, f"Duplicate sample ID: {sample}")
            else:
                metadata_samples.add(sample)

    if "condition" not in metadata_fields:
        add_issue(issues, "ERROR", "SAMPLE_METADATA", "", "Metadata table must contain a condition column")

sample_sheet_samples = {row["sample"] for row in validated_sample_rows}

if metadata_samples and sample_sheet_samples:
    missing_metadata = sorted(sample_sheet_samples - metadata_samples)
    extra_metadata = sorted(metadata_samples - sample_sheet_samples)

    if missing_metadata:
        add_issue(
            issues,
            "ERROR",
            "SAMPLE_METADATA",
            "",
            "Samples in sample sheet missing from metadata: " + ", ".join(missing_metadata),
        )

    if extra_metadata:
        add_issue(
            issues,
            "WARNING",
            "SAMPLE_METADATA",
            "",
            "Samples in metadata not present in sample sheet: " + ", ".join(extra_metadata),
        )

condition_counts = {}
for row in validated_sample_rows:
    condition_counts[row["condition"]] = condition_counts.get(row["condition"], 0) + 1

for condition, count in sorted(condition_counts.items()):
    if count < 2:
        add_issue(issues, "WARNING", "SAMPLE_SHEET", "", f"Condition {condition} has fewer than two samples")

genome_summary = inspect_fasta(genome_fasta_path, "GENOME_FASTA")
transcript_summary = inspect_fasta(transcript_fasta_path, "TRANSCRIPT_FASTA")
gtf_summary = inspect_gtf(annotation_gtf_path)
gene_sets_summary = inspect_gmt(gene_sets_path)

reference_rows = [genome_summary, transcript_summary, gtf_summary, gene_sets_summary]

if genome_summary["message"] != "OK":
    add_issue(issues, "ERROR", "GENOME_FASTA", "", genome_summary["message"])

if transcript_summary["message"] != "OK":
    add_issue(issues, "ERROR", "TRANSCRIPT_FASTA", "", transcript_summary["message"])

if gtf_summary["message"] != "OK":
    add_issue(issues, "ERROR", "ANNOTATION_GTF", "", gtf_summary["message"])

if gene_sets_summary["message"] != "OK":
    add_issue(issues, "WARNING", "GENE_SETS", "", gene_sets_summary["message"])

required_isoform_cols = {"isoform_id", "gene_id", "gene_name", "length"}
if isoform_fields:
    missing_isoform_cols = sorted(required_isoform_cols - set(isoform_fields))
    if missing_isoform_cols:
        add_issue(
            issues,
            "ERROR",
            "ISOFORM_ANNOTATION",
            "",
            "Missing required columns: " + ", ".join(missing_isoform_cols),
        )

    seen_isoforms = set()
    for row_number, row in enumerate(isoform_rows, start=2):
        isoform_id = row.get("isoform_id", "").strip()
        gene_id = row.get("gene_id", "").strip()

        if not isoform_id:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, "Missing isoform_id")
            continue

        if isoform_id in seen_isoforms:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Duplicate isoform_id: {isoform_id}")

        seen_isoforms.add(isoform_id)

        if not gene_id:
            add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has no gene_id")

        if "length" in isoform_fields:
            try:
                length = float(row.get("length", ""))
                if length <= 0:
                    add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has non-positive length")
            except ValueError:
                add_issue(issues, "ERROR", "ISOFORM_ANNOTATION", row_number, f"Isoform {isoform_id} has invalid length")

if contrast_fields:
    required_contrast_cols = {"contrast_name", "variable", "numerator", "denominator"}
    missing_contrast_cols = sorted(required_contrast_cols - set(contrast_fields))

    if missing_contrast_cols:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            "",
            "Missing required columns: " + ", ".join(missing_contrast_cols),
        )

    contrast_names = set()
    metadata_values = {
        field: {row.get(field, "").strip() for row in metadata_rows if row.get(field, "").strip()}
        for field in metadata_fields
    }

    contrast_summary_rows = []

    for row_number, row in enumerate(contrast_rows, start=2):
        contrast_name = row.get("contrast_name", "").strip()
        variable = row.get("variable", "").strip()
        numerator = row.get("numerator", "").strip()
        denominator = row.get("denominator", "").strip()

        if not contrast_name:
            add_issue(issues, "ERROR", "CONTRASTS", row_number, "Missing contrast_name")
            continue

        if contrast_name in contrast_names:
            add_issue(issues, "ERROR", "CONTRASTS", row_number, f"Duplicate contrast_name: {contrast_name}")

        contrast_names.add(contrast_name)

        if variable not in metadata_fields:
            add_issue(issues, "ERROR", "CONTRASTS", row_number, f"Variable not found in sample metadata: {variable}")
            numerator_count = 0
            denominator_count = 0
        else:
            numerator_count = sum(1 for sample_row in metadata_rows if sample_row.get(variable, "") == numerator)
            denominator_count = sum(1 for sample_row in metadata_rows if sample_row.get(variable, "") == denominator)

            if numerator not in metadata_values.get(variable, set()):
                add_issue(issues, "ERROR", "CONTRASTS", row_number, f"Numerator not found in {variable}: {numerator}")

            if denominator not in metadata_values.get(variable, set()):
                add_issue(issues, "ERROR", "CONTRASTS", row_number, f"Denominator not found in {variable}: {denominator}")

            if numerator_count < 2:
                add_issue(issues, "WARNING", "CONTRASTS", row_number, f"Numerator group has fewer than two samples: {numerator}")

            if denominator_count < 2:
                add_issue(issues, "WARNING", "CONTRASTS", row_number, f"Denominator group has fewer than two samples: {denominator}")

        contrast_summary_rows.append({
            "contrast_name": contrast_name,
            "variable": variable,
            "numerator": numerator,
            "denominator": denominator,
            "numerator_sample_count": numerator_count,
            "denominator_sample_count": denominator_count,
        })
else:
    contrast_summary_rows = []

write_tsv(
    SAMPLE_SUMMARY,
    sample_summary_rows,
    [
        "sample",
        "condition",
        "replicate",
        "platform",
        "read_type",
        "fastq",
        "records_checked",
        "read_length_mean",
        "read_length_n50",
        "read_length_max",
        "format_ok",
    ],
)

write_tsv(
    VALIDATED_SAMPLES,
    validated_sample_rows,
    ["sample", "condition", "replicate", "platform", "read_type", "fastq"],
)

write_tsv(
    FASTQ_SUMMARY,
    fastq_summary_rows,
    [
        "sample",
        "path",
        "exists",
        "format_ok",
        "records_checked",
        "total_records_if_small",
        "read_length_min",
        "read_length_max",
        "read_length_mean",
        "read_length_n50",
        "longest_read",
        "message",
    ],
)

write_tsv(
    REFERENCE_SUMMARY,
    reference_rows,
    [
        "resource",
        "path",
        "exists",
        "record_count",
        "total_bases",
        "min_length",
        "max_length",
        "feature_rows",
        "gene_rows",
        "transcript_rows",
        "exon_rows",
        "gene_set_count",
        "has_gene_id",
        "has_transcript_id",
        "message",
    ],
)

write_tsv(
    CONTRAST_SUMMARY,
    contrast_summary_rows,
    [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "numerator_sample_count",
        "denominator_sample_count",
    ],
)

with VALIDATED_PATHS.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["name", "path"])
    writer.writerow(["SAMPLE_SHEET", str(sample_sheet_path)])
    writer.writerow(["READS_DIR", str(reads_dir)])
    writer.writerow(["SAMPLE_METADATA", str(sample_metadata_path)])
    writer.writerow(["GENOME_FASTA", str(genome_fasta_path)])
    writer.writerow(["ANNOTATION_GTF", str(annotation_gtf_path)])
    writer.writerow(["TRANSCRIPT_FASTA", str(transcript_fasta_path)])
    writer.writerow(["ISOFORM_ANNOTATION", str(isoform_annotation_path)])
    writer.writerow(["CONTRASTS", str(contrasts_path)])
    writer.writerow(["GENE_SETS", str(gene_sets_path)])
    writer.writerow(["VALIDATED_SAMPLES", str(VALIDATED_SAMPLES)])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

if not issues:
    report_issues = [{
        "severity": "PASS",
        "source": "ALL",
        "row": "",
        "issue": "No validation issues found",
    }]
else:
    report_issues = issues

write_csv(
    VALIDATION_ISSUES,
    report_issues,
    ["severity", "source", "row", "issue"],
)

status = "PASS"
if error_count > 0:
    status = "FAIL"
elif warning_count > 0:
    status = "WARNING"

summary = {
    "status": status,
    "sample_count": len(validated_sample_rows),
    "condition_count": len(condition_counts),
    "conditions": sorted(condition_counts),
    "fastq_file_count": len(fastq_summary_rows),
    "isoform_count": len(isoform_rows),
    "contrast_count": len(contrast_summary_rows),
    "aligner": aligner,
    "platform": platform,
    "read_type": read_type,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "validation_issues": str(VALIDATION_ISSUES),
        "sample_summary": str(SAMPLE_SUMMARY),
        "fastq_file_summary": str(FASTQ_SUMMARY),
        "reference_summary": str(REFERENCE_SUMMARY),
        "contrast_summary": str(CONTRAST_SUMMARY),
        "validated_samples": str(VALIDATED_SAMPLES),
        "validated_paths": str(VALIDATED_PATHS),
        "input_summary": str(INPUT_SUMMARY),
        "report": str(REPORT_HTML),
    },
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

issue_rows = []
for issue in report_issues:
    issue_rows.append(
        "<tr>"
        f"<td>{html.escape(str(issue['severity']))}</td>"
        f"<td>{html.escape(str(issue['source']))}</td>"
        f"<td>{html.escape(str(issue['row']))}</td>"
        f"<td>{html.escape(str(issue['issue']))}</td>"
        "</tr>"
    )

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read RNA-seq FASTQ input validation</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; line-height: 1.4; }}
    table {{ border-collapse: collapse; margin: 16px 0; }}
    th, td {{ border: 1px solid #ccc; padding: 6px 10px; text-align: left; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 2px 4px; }}
  </style>
</head>
<body>
  <h1>Long-read RNA-seq FASTQ input validation</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Configuration</h2>
  <ul>
    <li>Aligner: <code>{html.escape(aligner)}</code></li>
    <li>Platform: <code>{html.escape(platform)}</code></li>
    <li>Read type: <code>{html.escape(read_type)}</code></li>
  </ul>

  <h2>Summary</h2>
  <table>
    <tr><th>Metric</th><th>Value</th></tr>
    <tr><td>Samples</td><td>{len(validated_sample_rows)}</td></tr>
    <tr><td>FASTQ files</td><td>{len(fastq_summary_rows)}</td></tr>
    <tr><td>Isoforms in annotation</td><td>{len(isoform_rows)}</td></tr>
    <tr><td>Contrasts</td><td>{len(contrast_summary_rows)}</td></tr>
    <tr><td>Errors</td><td>{error_count}</td></tr>
    <tr><td>Warnings</td><td>{warning_count}</td></tr>
  </table>

  <h2>Issues</h2>
  <table>
    <tr><th>Severity</th><th>Source</th><th>Row</th><th>Issue</th></tr>
    {''.join(issue_rows)}
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="validation_issues.csv">validation_issues.csv</a></li>
    <li><a href="sample_summary.tsv">sample_summary.tsv</a></li>
    <li><a href="fastq_file_summary.tsv">fastq_file_summary.tsv</a></li>
    <li><a href="reference_summary.tsv">reference_summary.tsv</a></li>
    <li><a href="contrast_summary.tsv">contrast_summary.tsv</a></li>
    <li><a href="validated_samples.tsv">validated_samples.tsv</a></li>
    <li><a href="validated_paths.tsv">validated_paths.tsv</a></li>
    <li><a href="input_summary.json">input_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Validated long-read RNA-seq FASTQ inputs.")
print(f"Status: {status}")
print(f"Samples: {len(validated_sample_rows)}")
print(f"FASTQ files: {len(fastq_summary_rows)}")
print(f"Isoforms: {len(isoform_rows)}")
print(f"Contrasts: {len(contrast_summary_rows)}")
print(f"Errors: {error_count}")
print(f"Warnings: {warning_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        "Long-read FASTQ input validation failed. "
        "See validate_longread_fastq_inputs/validation_issues.csv"
    )