#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("validate_ripseq_fastq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

ISSUES_OUT = OUTDIR / "validation_issues.csv"
SAMPLE_SUMMARY_OUT = OUTDIR / "sample_summary.tsv"
FASTQ_SUMMARY_OUT = OUTDIR / "fastq_file_summary.tsv"
CONTRAST_SUMMARY_OUT = OUTDIR / "contrast_summary.tsv"
INPUT_SUMMARY_OUT = OUTDIR / "input_summary.json"


def get_input_value(inputs, key, default):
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


def add_issue(issues, severity, item, message):
    issues.append({
        "severity": severity,
        "item": item,
        "message": message
    })


def write_issues(issues):
    with ISSUES_OUT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
        writer.writeheader()
        if issues:
            writer.writerows(issues)
        else:
            writer.writerow({
                "severity": "PASS",
                "item": "ALL",
                "message": "No validation issues found"
            })


def fail_if_errors(issues):
    errors = [issue for issue in issues if issue["severity"] == "ERROR"]
    if errors:
        raise SystemExit(
            f"Validation failed with {len(errors)} error(s). See {ISSUES_OUT}"
        )


def open_text_auto(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_csv_rows(path, delimiter=","):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        fieldnames = reader.fieldnames or []
        rows = [dict(row) for row in reader]
    return rows, fieldnames


def resolve_path(path_text):
    path_text = str(path_text or "").strip()
    if not path_text:
        return Path("")
    return Path(path_text)


def count_fastq_records(path, max_records=200000):
    result = {
        "path": str(path),
        "exists": path.exists(),
        "records_checked": 0,
        "total_records_if_small": None,
        "read_length_min": None,
        "read_length_max": None,
        "read_length_mean": None,
        "format_ok": False,
        "message": ""
    }

    if not path.exists():
        result["message"] = "File does not exist"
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

                if not re.fullmatch(r"[ACGTNacgtn.]+", seq):
                    result["message"] = f"Record {records} contains non-IUPAC/simple FASTQ bases"
                    return result

                lengths.append(len(seq))

                if records >= max_records:
                    break

        if records == 0:
            result["message"] = "FASTQ file contains no records"
            return result

        result["records_checked"] = records
        result["format_ok"] = True
        result["read_length_min"] = min(lengths)
        result["read_length_max"] = max(lengths)
        result["read_length_mean"] = sum(lengths) / len(lengths)

        if records < max_records:
            result["total_records_if_small"] = records
            result["message"] = "OK"
        else:
            result["message"] = f"OK, stopped after {max_records} records"

        return result

    except Exception as exc:
        result["message"] = f"Read failed: {exc}"
        return result


def inspect_fasta(path, label):
    summary = {
        "path": str(path),
        "exists": path.exists(),
        "record_count": 0,
        "total_bases": 0,
        "message": ""
    }

    if not path.exists():
        summary["message"] = f"{label} does not exist"
        return summary

    try:
        current = None
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    summary["record_count"] += 1
                    current = line[1:].split()[0]
                else:
                    summary["total_bases"] += len(line)
                    if current is None:
                        summary["message"] = f"{label} sequence encountered before FASTA header"
                        return summary

        if summary["record_count"] == 0:
            summary["message"] = f"{label} contains no FASTA records"
        else:
            summary["message"] = "OK"

        return summary

    except Exception as exc:
        summary["message"] = f"{label} read failed: {exc}"
        return summary


def inspect_gtf(path):
    summary = {
        "path": str(path),
        "exists": path.exists(),
        "feature_rows": 0,
        "gene_rows": 0,
        "exon_rows": 0,
        "has_gene_id": False,
        "message": ""
    }

    if not path.exists():
        summary["message"] = "GTF does not exist"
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

                summary["feature_rows"] += 1
                feature_type = parts[2]

                if feature_type == "gene":
                    summary["gene_rows"] += 1
                if feature_type == "exon":
                    summary["exon_rows"] += 1
                if 'gene_id "' in parts[8] or "gene_id " in parts[8]:
                    summary["has_gene_id"] = True

        if summary["feature_rows"] == 0:
            summary["message"] = "GTF contains no feature rows"
        elif not summary["has_gene_id"]:
            summary["message"] = "GTF has no gene_id attributes"
        elif summary["exon_rows"] == 0:
            summary["message"] = "GTF has no exon features"
        else:
            summary["message"] = "OK"

        return summary

    except Exception as exc:
        summary["message"] = f"GTF read failed: {exc}"
        return summary


def inspect_gmt(path):
    summary = {
        "path": str(path),
        "exists": path.exists(),
        "gene_set_count": 0,
        "message": ""
    }

    if not path.exists():
        summary["message"] = "Gene set file does not exist"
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
            summary["message"] = "GMT contains no gene sets"
        else:
            summary["message"] = "OK"

        return summary

    except Exception as exc:
        summary["message"] = f"GMT read failed: {exc}"
        return summary


inputs = read_input_json()

sample_sheet_path = resolve_path(get_input_value(inputs, "SAMPLE_SHEET", "input/sample_sheet.csv"))
reads_dir = resolve_path(get_input_value(inputs, "READS_DIR", "input/reads"))
genome_fasta = resolve_path(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"))
annotation_gtf = resolve_path(get_input_value(inputs, "ANNOTATION_GTF", "input/reference/annotation.gtf"))
contaminant_fasta = resolve_path(get_input_value(inputs, "CONTAMINANT_FASTA", "input/reference/contaminants.fa"))
contrasts_path = resolve_path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))
gene_annotation_path = resolve_path(get_input_value(inputs, "GENE_ANNOTATION", "input/reference/gene_annotation.tsv"))
gene_sets_path = resolve_path(get_input_value(inputs, "GENE_SETS", "input/reference/gene_sets.gmt"))
mapper = str(get_input_value(inputs, "MAPPER", "hisat2")).strip().lower()
strandedness = str(get_input_value(inputs, "STRANDEDNESS", "unstranded")).strip().lower()

issues = []

if mapper not in {"hisat2", "star"}:
    add_issue(issues, "ERROR", "MAPPER", "MAPPER must be one of: hisat2, star")

if strandedness not in {"unstranded", "forward", "reverse"}:
    add_issue(issues, "ERROR", "STRANDEDNESS", "STRANDEDNESS must be one of: unstranded, forward, reverse")

if not sample_sheet_path.exists():
    add_issue(issues, "ERROR", "SAMPLE_SHEET", f"Sample sheet does not exist: {sample_sheet_path}")
    write_issues(issues)
    fail_if_errors(issues)

if not reads_dir.exists() or not reads_dir.is_dir():
    add_issue(issues, "ERROR", "READS_DIR", f"Reads directory does not exist or is not a directory: {reads_dir}")

sample_rows, sample_fields = read_csv_rows(sample_sheet_path, delimiter=",")

required_sample_fields = {
    "sample",
    "condition",
    "assay",
    "replicate",
    "read_layout",
    "fastq_1"
}

missing_sample_fields = sorted(required_sample_fields - set(sample_fields))
if missing_sample_fields:
    add_issue(
        issues,
        "ERROR",
        "SAMPLE_SHEET",
        "Sample sheet missing required columns: " + ", ".join(missing_sample_fields)
    )

if "fastq_2" not in sample_fields:
    add_issue(
        issues,
        "WARNING",
        "SAMPLE_SHEET",
        "Sample sheet has no fastq_2 column; only single-end samples can be represented"
    )

seen_samples = set()
sample_summary_rows = []
fastq_summary_rows = []

valid_sample_rows = []

for row_number, row in enumerate(sample_rows, start=2):
    sample = (row.get("sample") or "").strip()
    condition = (row.get("condition") or "").strip()
    assay = (row.get("assay") or "").strip()
    replicate = (row.get("replicate") or "").strip()
    read_layout = (row.get("read_layout") or "").strip().lower()
    fastq_1_text = (row.get("fastq_1") or "").strip()
    fastq_2_text = (row.get("fastq_2") or "").strip()

    if not sample:
        add_issue(issues, "ERROR", f"sample_sheet row {row_number}", "Missing sample ID")
        continue

    if sample in seen_samples:
        add_issue(issues, "ERROR", sample, f"Duplicate sample ID: {sample}")
        continue

    seen_samples.add(sample)

    if not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
        add_issue(
            issues,
            "WARNING",
            sample,
            "Sample ID contains characters outside A-Z, a-z, 0-9, underscore, dot, dash"
        )

    if not condition:
        add_issue(issues, "ERROR", sample, "Missing condition")

    if assay not in {"INPUT", "RIP"}:
        add_issue(issues, "ERROR", sample, "assay must be INPUT or RIP")

    if not replicate:
        add_issue(issues, "WARNING", sample, "Missing replicate label")

    if read_layout not in {"single_end", "paired_end"}:
        add_issue(issues, "ERROR", sample, "read_layout must be single_end or paired_end")

    if not fastq_1_text:
        add_issue(issues, "ERROR", sample, "Missing fastq_1 path")

    if read_layout == "paired_end" and not fastq_2_text:
        add_issue(issues, "ERROR", sample, "paired_end sample is missing fastq_2 path")

    if read_layout == "single_end" and fastq_2_text:
        add_issue(issues, "WARNING", sample, "single_end sample has fastq_2 path; it will be ignored by downstream nodes")

    fastq_1 = resolve_path(fastq_1_text)
    fastq_2 = resolve_path(fastq_2_text)

    fq1_summary = count_fastq_records(fastq_1)
    fq1_summary["sample"] = sample
    fq1_summary["mate"] = "R1"
    fastq_summary_rows.append(fq1_summary)

    if not fq1_summary["exists"]:
        add_issue(issues, "ERROR", sample, f"fastq_1 does not exist: {fastq_1}")
    elif not fq1_summary["format_ok"]:
        add_issue(issues, "ERROR", sample, f"fastq_1 failed FASTQ validation: {fq1_summary['message']}")

    fq2_summary = None

    if read_layout == "paired_end":
        fq2_summary = count_fastq_records(fastq_2)
        fq2_summary["sample"] = sample
        fq2_summary["mate"] = "R2"
        fastq_summary_rows.append(fq2_summary)

        if not fq2_summary["exists"]:
            add_issue(issues, "ERROR", sample, f"fastq_2 does not exist: {fastq_2}")
        elif not fq2_summary["format_ok"]:
            add_issue(issues, "ERROR", sample, f"fastq_2 failed FASTQ validation: {fq2_summary['message']}")

        if (
            fq1_summary["format_ok"]
            and fq2_summary["format_ok"]
            and fq1_summary["total_records_if_small"] is not None
            and fq2_summary["total_records_if_small"] is not None
            and fq1_summary["total_records_if_small"] != fq2_summary["total_records_if_small"]
        ):
            add_issue(
                issues,
                "ERROR",
                sample,
                "Paired FASTQ files have different record counts"
            )

    valid_sample_rows.append(row)

    sample_summary_rows.append({
        "sample": sample,
        "condition": condition,
        "assay": assay,
        "replicate": replicate,
        "read_layout": read_layout,
        "fastq_1": fastq_1_text,
        "fastq_2": fastq_2_text,
        "fastq_1_records_checked": fq1_summary["records_checked"],
        "fastq_2_records_checked": fq2_summary["records_checked"] if fq2_summary else "",
        "fastq_1_mean_read_length": fq1_summary["read_length_mean"],
        "fastq_2_mean_read_length": fq2_summary["read_length_mean"] if fq2_summary else ""
    })

if not valid_sample_rows:
    add_issue(issues, "ERROR", "SAMPLE_SHEET", "Sample sheet contains no valid sample rows")

conditions = sorted({(row.get("condition") or "").strip() for row in valid_sample_rows if (row.get("condition") or "").strip()})
assays = sorted({(row.get("assay") or "").strip() for row in valid_sample_rows if (row.get("assay") or "").strip()})
layouts = sorted({(row.get("read_layout") or "").strip().lower() for row in valid_sample_rows if (row.get("read_layout") or "").strip()})

sample_group_counts = {}
for row in valid_sample_rows:
    condition = (row.get("condition") or "").strip()
    assay = (row.get("assay") or "").strip()
    sample_group_counts[(condition, assay)] = sample_group_counts.get((condition, assay), 0) + 1

for condition in conditions:
    for assay in ["INPUT", "RIP"]:
        count = sample_group_counts.get((condition, assay), 0)
        if count == 0:
            add_issue(issues, "ERROR", f"{condition}/{assay}", "Missing samples for this condition/assay group")
        elif count < 2:
            add_issue(issues, "WARNING", f"{condition}/{assay}", "Fewer than two replicates for this condition/assay group")

genome_summary = inspect_fasta(genome_fasta, "Genome FASTA")
if genome_summary["message"] != "OK":
    add_issue(issues, "ERROR", "GENOME_FASTA", genome_summary["message"])

contaminant_summary = inspect_fasta(contaminant_fasta, "Contaminant FASTA")
if contaminant_summary["message"] != "OK":
    add_issue(issues, "ERROR", "CONTAMINANT_FASTA", contaminant_summary["message"])

gtf_summary = inspect_gtf(annotation_gtf)
if gtf_summary["message"] != "OK":
    add_issue(issues, "ERROR", "ANNOTATION_GTF", gtf_summary["message"])

if not contrasts_path.exists():
    add_issue(issues, "ERROR", "CONTRASTS", f"Contrast table does not exist: {contrasts_path}")
    contrast_rows = []
    contrast_fields = []
else:
    contrast_rows, contrast_fields = read_csv_rows(contrasts_path, delimiter="\t")

required_contrast_fields = {"contrast_name", "variable", "numerator", "denominator"}
missing_contrast_fields = sorted(required_contrast_fields - set(contrast_fields))
if missing_contrast_fields:
    add_issue(
        issues,
        "ERROR",
        "CONTRASTS",
        "Contrast table missing required columns: " + ", ".join(missing_contrast_fields)
    )

if "subset_variable" not in contrast_fields:
    add_issue(issues, "WARNING", "CONTRASTS", "Contrast table has no subset_variable column")

if "subset_value" not in contrast_fields:
    add_issue(issues, "WARNING", "CONTRASTS", "Contrast table has no subset_value column")

if "contrast_type" not in contrast_fields:
    add_issue(issues, "WARNING", "CONTRASTS", "Contrast table has no contrast_type column; downstream analysis will treat contrasts as simple")

contrast_summary_rows = []

metadata_values = {}
for field in sample_fields:
    metadata_values[field] = sorted({(row.get(field) or "").strip() for row in valid_sample_rows if (row.get(field) or "").strip()})

for row_number, contrast in enumerate(contrast_rows, start=2):
    contrast_name = (contrast.get("contrast_name") or "").strip()
    variable = (contrast.get("variable") or "").strip()
    numerator = (contrast.get("numerator") or "").strip()
    denominator = (contrast.get("denominator") or "").strip()
    subset_variable = (contrast.get("subset_variable") or "").strip()
    subset_value = (contrast.get("subset_value") or "").strip()
    contrast_type = (contrast.get("contrast_type") or "simple").strip().lower()

    if not contrast_name:
        add_issue(issues, "ERROR", f"contrast row {row_number}", "Missing contrast_name")
        continue

    if variable not in sample_fields:
        add_issue(issues, "ERROR", contrast_name, f"Contrast variable not found in sample sheet: {variable}")
        continue

    if numerator not in metadata_values.get(variable, []):
        add_issue(issues, "ERROR", contrast_name, f"Numerator value not present for {variable}: {numerator}")

    if denominator not in metadata_values.get(variable, []):
        add_issue(issues, "ERROR", contrast_name, f"Denominator value not present for {variable}: {denominator}")

    if subset_variable:
        if subset_variable not in sample_fields:
            add_issue(issues, "ERROR", contrast_name, f"subset_variable not found in sample sheet: {subset_variable}")
        elif subset_value and subset_value not in metadata_values.get(subset_variable, []):
            add_issue(issues, "ERROR", contrast_name, f"subset_value not present for {subset_variable}: {subset_value}")

    if contrast_type not in {"simple", "interaction", "rip_interaction", "condition_assay_interaction"}:
        add_issue(
            issues,
            "ERROR",
            contrast_name,
            "contrast_type must be simple, interaction, rip_interaction, or condition_assay_interaction"
        )

    eligible = []
    for sample_row in valid_sample_rows:
        if subset_variable and subset_value:
            if (sample_row.get(subset_variable) or "").strip() != subset_value:
                continue
        eligible.append(sample_row)

    numerator_samples = [
        row for row in eligible
        if (row.get(variable) or "").strip() == numerator
    ]
    denominator_samples = [
        row for row in eligible
        if (row.get(variable) or "").strip() == denominator
    ]

    if contrast_type == "simple":
        if len(numerator_samples) < 2 or len(denominator_samples) < 2:
            add_issue(
                issues,
                "WARNING",
                contrast_name,
                "Simple contrast has fewer than two samples in numerator or denominator group"
            )

    contrast_summary_rows.append({
        "contrast_name": contrast_name,
        "variable": variable,
        "numerator": numerator,
        "denominator": denominator,
        "subset_variable": subset_variable,
        "subset_value": subset_value,
        "contrast_type": contrast_type,
        "numerator_sample_count": len(numerator_samples),
        "denominator_sample_count": len(denominator_samples)
    })

if not gene_annotation_path.exists():
    add_issue(issues, "WARNING", "GENE_ANNOTATION", f"Gene annotation table does not exist: {gene_annotation_path}")
else:
    gene_annotation_rows, gene_annotation_fields = read_csv_rows(gene_annotation_path, delimiter="\t")
    if "gene_id" not in gene_annotation_fields:
        add_issue(issues, "ERROR", "GENE_ANNOTATION", "Gene annotation table must contain gene_id column")
    if "gene_name" not in gene_annotation_fields:
        add_issue(issues, "WARNING", "GENE_ANNOTATION", "Gene annotation table has no gene_name column")

if not gene_sets_path.exists():
    add_issue(issues, "WARNING", "GENE_SETS", f"Gene-set file does not exist: {gene_sets_path}")
    gene_sets_summary = {
        "path": str(gene_sets_path),
        "exists": False,
        "gene_set_count": 0,
        "message": "Gene set file does not exist"
    }
else:
    gene_sets_summary = inspect_gmt(gene_sets_path)
    if gene_sets_summary["message"] != "OK":
        add_issue(issues, "ERROR", "GENE_SETS", gene_sets_summary["message"])

with SAMPLE_SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fields = [
        "sample",
        "condition",
        "assay",
        "replicate",
        "read_layout",
        "fastq_1",
        "fastq_2",
        "fastq_1_records_checked",
        "fastq_2_records_checked",
        "fastq_1_mean_read_length",
        "fastq_2_mean_read_length"
    ]
    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(sample_summary_rows)

with FASTQ_SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fields = [
        "sample",
        "mate",
        "path",
        "exists",
        "records_checked",
        "total_records_if_small",
        "read_length_min",
        "read_length_max",
        "read_length_mean",
        "format_ok",
        "message"
    ]
    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for row in fastq_summary_rows:
        writer.writerow({field: row.get(field, "") for field in fields})

with CONTRAST_SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fields = [
        "contrast_name",
        "variable",
        "numerator",
        "denominator",
        "subset_variable",
        "subset_value",
        "contrast_type",
        "numerator_sample_count",
        "denominator_sample_count"
    ]
    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(contrast_summary_rows)

summary = {
    "status": "FAIL" if any(issue["severity"] == "ERROR" for issue in issues) else ("WARNING" if issues else "PASS"),
    "sample_sheet": str(sample_sheet_path),
    "reads_dir": str(reads_dir),
    "genome_fasta": genome_summary,
    "annotation_gtf": gtf_summary,
    "contaminant_fasta": contaminant_summary,
    "contrasts": str(contrasts_path),
    "gene_annotation": str(gene_annotation_path),
    "gene_sets": gene_sets_summary,
    "mapper": mapper,
    "strandedness": strandedness,
    "sample_count": len(valid_sample_rows),
    "condition_count": len(conditions),
    "conditions": conditions,
    "assays": assays,
    "read_layouts": layouts,
    "contrast_count": len(contrast_summary_rows),
    "fastq_file_count": len(fastq_summary_rows),
    "issue_count": len(issues),
    "error_count": sum(1 for issue in issues if issue["severity"] == "ERROR"),
    "warning_count": sum(1 for issue in issues if issue["severity"] == "WARNING"),
    "outputs": {
        "validation_issues": str(ISSUES_OUT),
        "sample_summary": str(SAMPLE_SUMMARY_OUT),
        "fastq_file_summary": str(FASTQ_SUMMARY_OUT),
        "contrast_summary": str(CONTRAST_SUMMARY_OUT),
        "input_summary": str(INPUT_SUMMARY_OUT)
    }
}

with INPUT_SUMMARY_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

write_issues(issues)

print("Validated RIP-seq FASTQ workflow inputs.")
print(f"Status: {summary['status']}")
print(f"Samples: {summary['sample_count']}")
print(f"FASTQ files: {summary['fastq_file_count']}")
print(f"Contrasts: {summary['contrast_count']}")
print(f"Issues: {summary['issue_count']}")

fail_if_errors(issues)