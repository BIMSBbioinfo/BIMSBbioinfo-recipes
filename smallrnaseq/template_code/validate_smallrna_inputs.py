#!/usr/bin/env python3

import csv
import gzip
import json
import re
from pathlib import Path


OUTDIR = Path("validate_smallrna_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATION_REPORT = OUTDIR / "validation_report.csv"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
FASTQ_MANIFEST = OUTDIR / "sample_fastq_manifest.tsv"


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        raise SystemExit("input.json was not found. Connect this node to the Data Input node.")

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def unwrap_value(value, default=None):
    if value is None:
        return default

    if isinstance(value, dict):
        for key in ("value", "path", "input", "default"):
            if key in value and value[key] not in (None, ""):
                return value[key]
        return default

    return value


def get_input(inputs, keys, default=None):
    for key in keys:
        if key in inputs:
            value = unwrap_value(inputs.get(key), default=None)
            if value not in (None, ""):
                return value
    return default


def as_path(value):
    if value in (None, ""):
        return None
    return Path(str(value))


def add_issue(issues, severity, item, message):
    issues.append({
        "severity": severity,
        "item": item,
        "message": message
    })


def file_exists(path, label, issues, required=True):
    if path is None:
        if required:
            add_issue(issues, "ERROR", label, "Missing required input value")
        return False

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, f"File does not exist: {path}")
        else:
            add_issue(issues, "WARNING", label, f"Optional file does not exist: {path}")
        return False

    if not path.is_file():
        add_issue(issues, "ERROR", label, f"Expected a file, found something else: {path}")
        return False

    return True


def dir_exists(path, label, issues, required=True):
    if path is None:
        if required:
            add_issue(issues, "ERROR", label, "Missing required input value")
        return False

    if not path.exists():
        if required:
            add_issue(issues, "ERROR", label, f"Directory does not exist: {path}")
        else:
            add_issue(issues, "WARNING", label, f"Optional directory does not exist: {path}")
        return False

    if not path.is_dir():
        add_issue(issues, "ERROR", label, f"Expected a directory, found something else: {path}")
        return False

    return True


def open_text_or_gzip(path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def fasta_record_count(path):
    count = 0
    try:
        with open_text_or_gzip(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    count += 1
    except Exception:
        return None
    return count


def looks_like_fasta(path):
    try:
        with open_text_or_gzip(path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                return line.startswith(">")
    except Exception:
        return False
    return False


def fastq_extension_ok(path):
    name = path.name.lower()
    return (
        name.endswith(".fastq")
        or name.endswith(".fq")
        or name.endswith(".fastq.gz")
        or name.endswith(".fq.gz")
    )


def check_fastq_light(path, max_records=100):
    result = {
        "checked_records": 0,
        "valid": True,
        "message": "OK"
    }

    try:
        with open_text_or_gzip(path) as fh:
            while result["checked_records"] < max_records:
                header = fh.readline()
                if header == "":
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                if not seq or not plus or not qual:
                    result["valid"] = False
                    result["message"] = "Incomplete FASTQ record"
                    return result

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                if not header.startswith("@"):
                    result["valid"] = False
                    result["message"] = "FASTQ header does not start with @"
                    return result

                if not plus.startswith("+"):
                    result["valid"] = False
                    result["message"] = "FASTQ separator line does not start with +"
                    return result

                if len(seq) != len(qual):
                    result["valid"] = False
                    result["message"] = "Sequence and quality lengths differ"
                    return result

                if not re.fullmatch(r"[ACGTUNacgtun.]+", seq):
                    result["valid"] = False
                    result["message"] = "Sequence contains unexpected characters"
                    return result

                result["checked_records"] += 1

        if result["checked_records"] == 0:
            result["valid"] = False
            result["message"] = "FASTQ file contains no readable records"

    except Exception as exc:
        result["valid"] = False
        result["message"] = f"Could not read FASTQ: {exc}"

    return result


def resolve_fastq_path(raw_value, sample_sheet_path, reads_dir):
    if raw_value in (None, ""):
        return None

    raw = Path(str(raw_value))

    candidates = []

    if raw.is_absolute():
        candidates.append(raw)
    else:
        candidates.append(raw)
        candidates.append(sample_sheet_path.parent / raw)
        if reads_dir is not None:
            candidates.append(reads_dir / raw.name)

    for candidate in candidates:
        if candidate.exists():
            return candidate

    return candidates[0] if candidates else raw


def read_sample_sheet(sample_sheet_path, reads_dir, issues):
    rows = []

    with sample_sheet_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)

        if reader.fieldnames is None:
            add_issue(issues, "ERROR", "SAMPLE_SHEET", "Sample sheet has no header")
            return rows

        fieldnames = set(reader.fieldnames)

        sample_columns = ["sample", "name", "sample_id", "library_id"]
        condition_columns = ["condition", "sample_type", "group"]
        read1_columns = ["fastq_1", "read1", "fastq_path", "fastq", "r1"]
        read2_columns = ["fastq_2", "read2", "r2"]

        sample_col = next((col for col in sample_columns if col in fieldnames), None)
        condition_col = next((col for col in condition_columns if col in fieldnames), None)
        read1_col = next((col for col in read1_columns if col in fieldnames), None)
        read2_col = next((col for col in read2_columns if col in fieldnames), None)

        if sample_col is None:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_SHEET",
                "Missing sample column. Expected one of: " + ", ".join(sample_columns)
            )

        if condition_col is None:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_SHEET",
                "Missing condition column. Expected one of: " + ", ".join(condition_columns)
            )

        if read1_col is None:
            add_issue(
                issues,
                "ERROR",
                "SAMPLE_SHEET",
                "Missing FASTQ column. Expected one of: " + ", ".join(read1_columns)
            )

        if sample_col is None or condition_col is None or read1_col is None:
            return rows

        seen_samples = set()

        for row_number, row in enumerate(reader, start=2):
            if not any((value or "").strip() for value in row.values()):
                continue

            sample = (row.get(sample_col) or "").strip()
            condition = (row.get(condition_col) or "").strip()
            batch = (row.get("batch") or "").strip()
            paired_end = (row.get("paired_end") or "no").strip().lower() in {"yes", "true", "1", "paired", "pe"}

            if not sample:
                add_issue(issues, "ERROR", f"SAMPLE_SHEET row {row_number}", "Missing sample name")
                continue

            if sample in seen_samples:
                add_issue(issues, "ERROR", f"SAMPLE_SHEET row {row_number}", f"Duplicate sample name: {sample}")
                continue

            seen_samples.add(sample)

            if not condition:
                add_issue(issues, "ERROR", f"SAMPLE_SHEET row {row_number}", f"Missing condition for sample {sample}")

            read1 = resolve_fastq_path((row.get(read1_col) or "").strip(), sample_sheet_path, reads_dir)
            read2 = None

            if read1 is None:
                add_issue(issues, "ERROR", sample, "Missing read 1 FASTQ path")
            elif not read1.exists():
                add_issue(issues, "ERROR", sample, f"Read 1 FASTQ does not exist: {read1}")
            elif not fastq_extension_ok(read1):
                add_issue(issues, "WARNING", sample, f"Read 1 path does not look like FASTQ: {read1}")

            if paired_end:
                if read2_col is None:
                    add_issue(issues, "ERROR", sample, "paired_end is true but no read 2 column exists")
                else:
                    read2 = resolve_fastq_path((row.get(read2_col) or "").strip(), sample_sheet_path, reads_dir)
                    if read2 is None:
                        add_issue(issues, "ERROR", sample, "Missing read 2 FASTQ path")
                    elif not read2.exists():
                        add_issue(issues, "ERROR", sample, f"Read 2 FASTQ does not exist: {read2}")
                    elif not fastq_extension_ok(read2):
                        add_issue(issues, "WARNING", sample, f"Read 2 path does not look like FASTQ: {read2}")

            rows.append({
                "sample": sample,
                "condition": condition,
                "batch": batch,
                "paired_end": "yes" if paired_end else "no",
                "read1": str(read1) if read1 is not None else "",
                "read2": str(read2) if read2 is not None else ""
            })

    if not rows:
        add_issue(issues, "ERROR", "SAMPLE_SHEET", "No sample rows found")

    return rows


def validate_contrasts(contrasts_path, sample_rows, issues):
    if not contrasts_path or not contrasts_path.exists():
        return

    conditions = {row["condition"] for row in sample_rows if row.get("condition")}

    with contrasts_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            add_issue(issues, "ERROR", "CONTRASTS", "Contrast table has no header")
            return

        fieldnames = set(reader.fieldnames)

        has_standard = {"contrast_name", "variable", "numerator", "denominator"}.issubset(fieldnames)
        has_case_control = {"contrast_name", "case", "control"}.issubset(fieldnames)

        if not has_standard and not has_case_control:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                "Expected columns either contrast_name/variable/numerator/denominator or contrast_name/case/control"
            )
            return

        contrast_count = 0

        for row_number, row in enumerate(reader, start=2):
            if not any((value or "").strip() for value in row.values()):
                continue

            contrast_count += 1

            if has_standard:
                numerator = (row.get("numerator") or "").strip()
                denominator = (row.get("denominator") or "").strip()
            else:
                numerator = (row.get("case") or "").strip()
                denominator = (row.get("control") or "").strip()

            if numerator and numerator not in conditions:
                add_issue(
                    issues,
                    "ERROR",
                    f"CONTRASTS row {row_number}",
                    f"Numerator/case group not present in sample metadata: {numerator}"
                )

            if denominator and denominator not in conditions:
                add_issue(
                    issues,
                    "ERROR",
                    f"CONTRASTS row {row_number}",
                    f"Denominator/control group not present in sample metadata: {denominator}"
                )

        if contrast_count == 0:
            add_issue(issues, "ERROR", "CONTRASTS", "No contrast rows found")


def write_validation_report(issues):
    with VALIDATION_REPORT.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["severity", "item", "message"])
        writer.writeheader()

        if issues:
            writer.writerows(issues)
        else:
            writer.writerow({
                "severity": "OK",
                "item": "all_inputs",
                "message": "No validation issues found"
            })


def write_fastq_manifest(sample_rows):
    with FASTQ_MANIFEST.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "sample",
                "condition",
                "batch",
                "paired_end",
                "read1",
                "read2",
                "read1_checked_records",
                "read2_checked_records"
            ],
            delimiter="\t"
        )
        writer.writeheader()

        for row in sample_rows:
            read1_check = ""
            read2_check = ""

            read1 = Path(row["read1"]) if row.get("read1") else None
            read2 = Path(row["read2"]) if row.get("read2") else None

            if read1 and read1.exists():
                read1_result = check_fastq_light(read1)
                read1_check = read1_result["checked_records"]

            if read2 and read2.exists():
                read2_result = check_fastq_light(read2)
                read2_check = read2_result["checked_records"]

            out = dict(row)
            out["read1_checked_records"] = read1_check
            out["read2_checked_records"] = read2_check
            writer.writerow(out)


def main():
    issues = []
    inputs = read_input_json()

    sample_sheet = as_path(get_input(inputs, ["SAMPLE_SHEET", "INPUT_1"], "input/sample_sheet.csv"))
    reads_dir = as_path(get_input(inputs, ["READS_DIR", "INPUT_2"], "input/reads"))
    mature_fasta = as_path(get_input(inputs, ["MIRBASE_MATURE_FASTA", "MATURE_FASTA", "INPUT_3"], "input/reference/mature.fa"))
    species_prefix = str(get_input(inputs, ["MIRBASE_SPECIES_PREFIX", "SPECIES_PREFIX", "INPUT_4"], "hsa")).strip()
    contaminant_fasta = as_path(get_input(inputs, ["CONTAMINANT_FASTA", "INPUT_5"], "input/reference/contaminants.fa"))
    genome_fasta = as_path(get_input(inputs, ["GENOME_FASTA", "INPUT_6"], "input/reference/toy_genome.fa"))
    annotation_gtf = as_path(get_input(inputs, ["GENOME_ANNOTATION_GTF", "GTF", "ANNOTATION_GTF", "INPUT_7"], "input/reference/annotation.gtf"))
    contrasts = as_path(get_input(inputs, ["CONTRASTS", "INPUT_8"], "input/contrasts.tsv"))

    adapter = str(get_input(inputs, ["ADAPTER_SEQUENCE", "ADAPTER", "INPUT_9"], "")).strip()
    min_length = str(get_input(inputs, ["MIN_LENGTH", "INPUT_10"], "15")).strip()
    max_length = str(get_input(inputs, ["MAX_LENGTH", "INPUT_11"], "30")).strip()
    quality_cutoff = str(get_input(inputs, ["QUALITY_CUTOFF", "INPUT_12"], "20")).strip()
    threads = str(get_input(inputs, ["THREADS", "INPUT_13"], "2")).strip()

    target_table = as_path(get_input(inputs, ["TARGET_TABLE"], "input/reference/mirna_targets.tsv"))
    target_feature_sets = as_path(get_input(inputs, ["TARGET_FEATURE_SETS"], "input/reference/target_featuresets.gmt"))
    matched_mrna_results = as_path(get_input(inputs, ["MATCHED_MRNA_RESULTS"], "input/matched_mrna_differential_expression.tsv"))

    file_exists(sample_sheet, "SAMPLE_SHEET", issues)
    dir_exists(reads_dir, "READS_DIR", issues)
    file_exists(mature_fasta, "MIRBASE_MATURE_FASTA", issues)
    file_exists(contaminant_fasta, "CONTAMINANT_FASTA", issues)
    file_exists(genome_fasta, "GENOME_FASTA", issues)
    file_exists(annotation_gtf, "GENOME_ANNOTATION_GTF", issues)
    file_exists(contrasts, "CONTRASTS", issues)

    file_exists(target_table, "TARGET_TABLE", issues, required=False)
    file_exists(target_feature_sets, "TARGET_FEATURE_SETS", issues, required=False)
    file_exists(matched_mrna_results, "MATCHED_MRNA_RESULTS", issues, required=False)

    if mature_fasta and mature_fasta.exists() and not looks_like_fasta(mature_fasta):
        add_issue(issues, "ERROR", "MIRBASE_MATURE_FASTA", "File does not look like FASTA")

    if contaminant_fasta and contaminant_fasta.exists() and not looks_like_fasta(contaminant_fasta):
        add_issue(issues, "ERROR", "CONTAMINANT_FASTA", "File does not look like FASTA")

    if genome_fasta and genome_fasta.exists() and not looks_like_fasta(genome_fasta):
        add_issue(issues, "ERROR", "GENOME_FASTA", "File does not look like FASTA")

    if not species_prefix:
        add_issue(issues, "ERROR", "MIRBASE_SPECIES_PREFIX", "Species prefix is empty")

    if not adapter:
        add_issue(issues, "ERROR", "ADAPTER_SEQUENCE", "Adapter sequence is empty")
    elif not re.fullmatch(r"[ACGTUNacgtun]+", adapter):
        add_issue(issues, "ERROR", "ADAPTER_SEQUENCE", "Adapter contains characters outside A/C/G/T/U/N")

    numeric_values = {
        "MIN_LENGTH": min_length,
        "MAX_LENGTH": max_length,
        "QUALITY_CUTOFF": quality_cutoff,
        "THREADS": threads
    }

    parsed_numeric = {}

    for key, value in numeric_values.items():
        try:
            parsed = int(value)
            parsed_numeric[key] = parsed
            if parsed <= 0:
                add_issue(issues, "ERROR", key, "Value must be a positive integer")
        except ValueError:
            add_issue(issues, "ERROR", key, f"Value is not an integer: {value}")

    if "MIN_LENGTH" in parsed_numeric and "MAX_LENGTH" in parsed_numeric:
        if parsed_numeric["MIN_LENGTH"] > parsed_numeric["MAX_LENGTH"]:
            add_issue(issues, "ERROR", "MIN_LENGTH/MAX_LENGTH", "MIN_LENGTH is greater than MAX_LENGTH")

    sample_rows = []
    if sample_sheet and sample_sheet.exists():
        sample_rows = read_sample_sheet(sample_sheet, reads_dir, issues)

    for row in sample_rows:
        for read_key in ["read1", "read2"]:
            if not row.get(read_key):
                continue

            fastq_path = Path(row[read_key])
            if fastq_path.exists():
                check = check_fastq_light(fastq_path)
                if not check["valid"]:
                    add_issue(
                        issues,
                        "ERROR",
                        f"{row['sample']} {read_key}",
                        f"{check['message']}: {fastq_path}"
                    )

    validate_contrasts(contrasts, sample_rows, issues)

    write_validation_report(issues)
    write_fastq_manifest(sample_rows)

    summary = {
        "sample_sheet": str(sample_sheet),
        "reads_dir": str(reads_dir),
        "mirbase_mature_fasta": str(mature_fasta),
        "mirbase_species_prefix": species_prefix,
        "contaminant_fasta": str(contaminant_fasta),
        "genome_fasta": str(genome_fasta),
        "genome_annotation_gtf": str(annotation_gtf),
        "contrasts": str(contrasts),
        "adapter_sequence": adapter,
        "min_length": min_length,
        "max_length": max_length,
        "quality_cutoff": quality_cutoff,
        "threads": threads,
        "target_table": str(target_table) if target_table else "",
        "target_feature_sets": str(target_feature_sets) if target_feature_sets else "",
        "matched_mrna_results": str(matched_mrna_results) if matched_mrna_results else "",
        "sample_count": len(sample_rows),
        "conditions": sorted({row["condition"] for row in sample_rows if row.get("condition")}),
        "mature_fasta_records": fasta_record_count(mature_fasta) if mature_fasta and mature_fasta.exists() else None,
        "contaminant_fasta_records": fasta_record_count(contaminant_fasta) if contaminant_fasta and contaminant_fasta.exists() else None,
        "has_errors": any(issue["severity"] == "ERROR" for issue in issues),
        "validation_report": str(VALIDATION_REPORT),
        "sample_fastq_manifest": str(FASTQ_MANIFEST)
    }

    with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
    warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

    print(f"Validated small RNA-seq inputs for {len(sample_rows)} sample(s).")
    print(f"Errors: {error_count}; warnings: {warning_count}")
    print(f"Outputs written to: {OUTDIR}")

    if error_count > 0:
        raise SystemExit(f"Input validation failed with {error_count} error(s). See {VALIDATION_REPORT}")


if __name__ == "__main__":
    main()