#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
import sys
from pathlib import Path


OUTDIR = Path("validate_crispr_fastq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

MAX_FASTQ_RECORDS_TO_INSPECT = 2000
VALID_DNA_RE = re.compile(r"^[ACGTNacgtn]+$")


def add_issue(issues, severity, item, field, message):
    issues.append({
        "severity": severity,
        "item": item,
        "field": field,
        "message": message
    })


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def parse_int(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return int(value)


def parse_float(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return float(value)


def parse_list(value):
    value = clean_text(value)
    if value == "":
        return []

    parts = []
    for chunk in re.split(r"[;,]", value):
        chunk = chunk.strip()
        if chunk:
            parts.append(chunk)
    return parts


def path_from_input(inputs, key, default):
    value = clean_text(get_input_value(inputs, key, default))
    return Path(value)


def open_text(path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def guess_delimiter(path):
    suffix = path.suffix.lower()
    if suffix == ".csv":
        return ","
    return "\t"


def read_table(path, issues, item, required=True):
    if not path.exists():
        if required:
            add_issue(issues, "ERROR", item, "path", f"File does not exist: {path}")
        else:
            add_issue(issues, "WARNING", item, "path", f"Optional file does not exist: {path}")
        return [], []

    if path.is_dir():
        add_issue(issues, "ERROR", item, "path", f"Expected file but found directory: {path}")
        return [], []

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            delimiter = guess_delimiter(path)
            reader = csv.DictReader(fh, delimiter=delimiter)
            fieldnames = reader.fieldnames or []
            rows = [
                dict(row)
                for row in reader
                if any(clean_text(value) for value in row.values())
            ]
    except Exception as exc:
        add_issue(issues, "ERROR", item, "read", f"Could not read table {path}: {exc}")
        return [], []

    if not fieldnames:
        add_issue(issues, "ERROR", item, "header", f"Table has no header: {path}")

    if required and not rows:
        add_issue(issues, "ERROR", item, "rows", f"Table has no data rows: {path}")

    return fieldnames, rows


def find_column(fieldnames, candidates):
    lower_map = {field.lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate.lower() in lower_map:
            return lower_map[candidate.lower()]
    return None


def inspect_fastq(path):
    result = {
        "path": str(path),
        "exists": path.exists(),
        "inspected_reads": 0,
        "min_length": None,
        "max_length": None,
        "mean_length": None,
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
        with open_text(path) as fh:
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

    if not lengths:
        result["errors"].append("No FASTQ reads were inspected")
    else:
        result["min_length"] = min(lengths)
        result["max_length"] = max(lengths)
        result["mean_length"] = round(sum(lengths) / len(lengths), 2)

    return result


def write_issues(issues):
    report_path = OUTDIR / "validation_report.csv"

    with report_path.open("w", encoding="utf-8", newline="") as fh:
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

    return report_path


if not Path("input.json").exists():
    raise SystemExit("input.json was not found. Connect Data Input to this node.")

with Path("input.json").open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

issues = []

fastq_manifest_path = path_from_input(inputs, "FASTQ_MANIFEST", "input/fastq_manifest.tsv")
library_path = path_from_input(inputs, "LIBRARY_TABLE", "input/library/sgRNA_library.tsv")
sample_metadata_path = path_from_input(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv")
contrasts_path = path_from_input(inputs, "CONTRASTS", "input/contrasts.tsv")

negative_controls_path = path_from_input(
    inputs,
    "NEGATIVE_CONTROLS",
    "input/library/negative_control_sgrnas.txt"
)
positive_controls_path = path_from_input(
    inputs,
    "POSITIVE_CONTROLS",
    "input/library/positive_control_essential_genes.txt"
)
gene_sets_path = path_from_input(inputs, "GENE_SETS", "input/reference/gene_sets.gmt")
expected_hits_path = path_from_input(inputs, "EXPECTED_HITS", "input/reference/expected_hits.tsv")

mageck_method = clean_text(get_input_value(inputs, "MAGeCK_METHOD", "test")).lower()
normalization = clean_text(get_input_value(inputs, "NORMALIZATION", "median")).lower()

try:
    fdr_threshold = parse_float(get_input_value(inputs, "FDR_THRESHOLD", 0.05), 0.05)
except Exception:
    fdr_threshold = None
    add_issue(issues, "ERROR", "parameters", "FDR_THRESHOLD", "FDR_THRESHOLD must be numeric")

try:
    sgrna_length = parse_int(get_input_value(inputs, "SGRNA_LENGTH", 20), 20)
except Exception:
    sgrna_length = None
    add_issue(issues, "ERROR", "parameters", "SGRNA_LENGTH", "SGRNA_LENGTH must be an integer")

try:
    trim_5 = parse_int(get_input_value(inputs, "TRIM_5", 0), 0)
except Exception:
    trim_5 = None
    add_issue(issues, "ERROR", "parameters", "TRIM_5", "TRIM_5 must be an integer")

if mageck_method != "test":
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "MAGeCK_METHOD",
        "This workflow currently expects MAGeCK_METHOD=test"
    )

if normalization not in {"median", "total", "control", "none"}:
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "NORMALIZATION",
        "NORMALIZATION must be one of: median, total, control, none"
    )

if fdr_threshold is not None and not (0 < fdr_threshold <= 1):
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "FDR_THRESHOLD",
        "FDR_THRESHOLD must be > 0 and <= 1"
    )

if sgrna_length is not None and sgrna_length <= 0:
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "SGRNA_LENGTH",
        "SGRNA_LENGTH must be positive"
    )

if trim_5 is not None and trim_5 < 0:
    add_issue(
        issues,
        "ERROR",
        "parameters",
        "TRIM_5",
        "TRIM_5 must be non-negative"
    )

# -------------------------------------------------------------------
# Validate sgRNA library
# -------------------------------------------------------------------
library_fields, library_rows = read_table(
    library_path,
    issues,
    "LIBRARY_TABLE",
    required=True
)

guide_col = find_column(library_fields, ["sgRNA", "sgrna", "guide", "guide_id"])
gene_col = find_column(library_fields, ["Gene", "gene", "gene_id", "target_gene"])
sequence_col = find_column(library_fields, ["sequence", "seq", "guide_sequence", "sgRNA_sequence"])
category_col = find_column(library_fields, ["category", "type", "class"])

if library_fields:
    if guide_col is None:
        add_issue(issues, "ERROR", "LIBRARY_TABLE", "sgRNA", "Missing sgRNA/guide ID column")
    if gene_col is None:
        add_issue(issues, "ERROR", "LIBRARY_TABLE", "Gene", "Missing target gene column")
    if sequence_col is None:
        add_issue(issues, "ERROR", "LIBRARY_TABLE", "sequence", "Missing guide sequence column")

library_guides = {}
library_genes = set()
library_sequences = set()
library_categories = {}

if guide_col and gene_col and sequence_col:
    seen_guides = set()
    seen_sequences = set()

    for row_number, row in enumerate(library_rows, start=2):
        guide = clean_text(row.get(guide_col))
        gene = clean_text(row.get(gene_col))
        sequence = clean_text(row.get(sequence_col)).upper()
        category = clean_text(row.get(category_col)) if category_col else ""

        if not guide:
            add_issue(issues, "ERROR", "LIBRARY_TABLE", guide_col, f"Missing guide ID at row {row_number}")
            continue

        if guide in seen_guides:
            add_issue(issues, "ERROR", "LIBRARY_TABLE", guide_col, f"Duplicate guide ID: {guide}")

        if not gene:
            add_issue(issues, "ERROR", "LIBRARY_TABLE", gene_col, f"Missing gene for guide {guide}")

        if not sequence:
            add_issue(issues, "ERROR", "LIBRARY_TABLE", sequence_col, f"Missing sequence for guide {guide}")
        elif not VALID_DNA_RE.match(sequence):
            add_issue(issues, "ERROR", "LIBRARY_TABLE", sequence_col, f"Invalid DNA sequence for guide {guide}")
        elif sequence in seen_sequences:
            add_issue(issues, "ERROR", "LIBRARY_TABLE", sequence_col, f"Duplicate guide sequence: {sequence}")

        if sgrna_length is not None and sequence and len(sequence) != sgrna_length:
            add_issue(
                issues,
                "WARNING",
                "LIBRARY_TABLE",
                sequence_col,
                f"Guide {guide} has length {len(sequence)}, expected SGRNA_LENGTH={sgrna_length}"
            )

        seen_guides.add(guide)
        seen_sequences.add(sequence)

        library_guides[guide] = {
            "sgRNA": guide,
            "Gene": gene,
            "sequence": sequence,
            "category": category
        }
        library_genes.add(gene)
        library_sequences.add(sequence)
        library_categories[category or "unspecified"] = library_categories.get(category or "unspecified", 0) + 1

# -------------------------------------------------------------------
# Validate FASTQ manifest and inspect FASTQ files
# -------------------------------------------------------------------
fastq_fields, fastq_rows = read_table(
    fastq_manifest_path,
    issues,
    "FASTQ_MANIFEST",
    required=True
)

sample_col = find_column(fastq_fields, ["sample", "name", "sample_id"])
fastq_col = find_column(fastq_fields, ["fastq", "fastq_path", "fastq_files", "path", "read1", "r1"])

if fastq_fields:
    if sample_col is None:
        add_issue(issues, "ERROR", "FASTQ_MANIFEST", "sample", "Missing sample column")
    if fastq_col is None:
        add_issue(issues, "ERROR", "FASTQ_MANIFEST", "fastq", "Missing FASTQ path column")

fastq_samples = {}
fastq_inspection_rows = []

if sample_col and fastq_col:
    for row_number, row in enumerate(fastq_rows, start=2):
        sample = clean_text(row.get(sample_col))
        fastq_values = parse_list(row.get(fastq_col))

        if not sample:
            add_issue(issues, "ERROR", "FASTQ_MANIFEST", sample_col, f"Missing sample name at row {row_number}")
            continue

        if sample in fastq_samples:
            add_issue(issues, "ERROR", "FASTQ_MANIFEST", sample_col, f"Duplicate sample in FASTQ manifest: {sample}")

        if not fastq_values:
            add_issue(issues, "ERROR", "FASTQ_MANIFEST", fastq_col, f"No FASTQ path for sample {sample}")

        resolved_fastqs = []
        for fastq_value in fastq_values:
            fastq_path = Path(fastq_value)
            resolved_fastqs.append(str(fastq_path))

            inspection = inspect_fastq(fastq_path)

            if inspection["errors"]:
                for error in inspection["errors"]:
                    add_issue(issues, "ERROR", f"FASTQ:{sample}", str(fastq_path), error)

            fastq_inspection_rows.append({
                "sample": sample,
                "fastq": str(fastq_path),
                "exists": inspection["exists"],
                "inspected_reads": inspection["inspected_reads"],
                "min_length": inspection["min_length"],
                "max_length": inspection["max_length"],
                "mean_length": inspection["mean_length"],
                "error_count": len(inspection["errors"])
            })

        fastq_samples[sample] = {
            "sample": sample,
            "fastq": ",".join(resolved_fastqs)
        }

# -------------------------------------------------------------------
# Validate sample metadata
# -------------------------------------------------------------------
metadata_fields, metadata_rows = read_table(
    sample_metadata_path,
    issues,
    "SAMPLE_METADATA",
    required=True
)

metadata_sample_col = find_column(metadata_fields, ["sample", "name", "sample_id"])

if metadata_fields and metadata_sample_col is None:
    add_issue(issues, "ERROR", "SAMPLE_METADATA", "sample", "Missing sample column")

metadata_by_sample = {}

if metadata_sample_col:
    for row_number, row in enumerate(metadata_rows, start=2):
        sample = clean_text(row.get(metadata_sample_col))

        if not sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", metadata_sample_col, f"Missing sample name at row {row_number}")
            continue

        if sample in metadata_by_sample:
            add_issue(issues, "ERROR", "SAMPLE_METADATA", metadata_sample_col, f"Duplicate sample metadata: {sample}")

        clean_row = {field: clean_text(row.get(field)) for field in metadata_fields}
        clean_row["sample"] = sample
        metadata_by_sample[sample] = clean_row

if fastq_samples and metadata_by_sample:
    missing_metadata = sorted(set(fastq_samples) - set(metadata_by_sample))
    extra_metadata = sorted(set(metadata_by_sample) - set(fastq_samples))

    if missing_metadata:
        add_issue(
            issues,
            "ERROR",
            "SAMPLE_METADATA",
            "sample",
            "FASTQ samples missing from metadata: " + ", ".join(missing_metadata)
        )

    if extra_metadata:
        add_issue(
            issues,
            "WARNING",
            "SAMPLE_METADATA",
            "sample",
            "Metadata samples not present in FASTQ manifest: " + ", ".join(extra_metadata)
        )

# -------------------------------------------------------------------
# Validate contrasts
# -------------------------------------------------------------------
contrast_fields, contrast_rows = read_table(
    contrasts_path,
    issues,
    "CONTRASTS",
    required=True
)

contrast_name_col = find_column(contrast_fields, ["contrast_name", "contrast", "name"])
treatment_samples_col = find_column(contrast_fields, ["treatment_samples", "case_samples"])
control_samples_col = find_column(contrast_fields, ["control_samples", "baseline_samples"])
case_col = find_column(contrast_fields, ["case", "treatment", "numerator"])
control_col = find_column(contrast_fields, ["control", "denominator"])
variable_col = find_column(contrast_fields, ["variable", "group_column"])

if contrast_fields and contrast_name_col is None:
    add_issue(issues, "ERROR", "CONTRASTS", "contrast_name", "Missing contrast_name column")

contrast_manifest_rows = []

for row_number, row in enumerate(contrast_rows, start=2):
    contrast_name = clean_text(row.get(contrast_name_col)) if contrast_name_col else f"contrast_{row_number}"

    if not contrast_name:
        add_issue(issues, "ERROR", "CONTRASTS", "contrast_name", f"Missing contrast name at row {row_number}")
        continue

    treatment_samples = []
    control_samples = []

    if treatment_samples_col and control_samples_col:
        treatment_samples = parse_list(row.get(treatment_samples_col))
        control_samples = parse_list(row.get(control_samples_col))

    elif variable_col and case_col and control_col:
        variable = clean_text(row.get(variable_col))
        case_value = clean_text(row.get(case_col))
        control_value = clean_text(row.get(control_col))

        if variable not in metadata_fields:
            add_issue(
                issues,
                "ERROR",
                "CONTRASTS",
                variable_col,
                f"Contrast {contrast_name} refers to missing metadata column: {variable}"
            )
        else:
            treatment_samples = [
                sample
                for sample, metadata in metadata_by_sample.items()
                if clean_text(metadata.get(variable)) == case_value
            ]
            control_samples = [
                sample
                for sample, metadata in metadata_by_sample.items()
                if clean_text(metadata.get(variable)) == control_value
            ]

    elif case_col and control_col:
        treatment_value = clean_text(row.get(case_col))
        control_value = clean_text(row.get(control_col))

        treatment_samples = parse_list(treatment_value)
        control_samples = parse_list(control_value)

        if metadata_by_sample:
            if not all(sample in metadata_by_sample for sample in treatment_samples):
                treatment_samples = [
                    sample
                    for sample, metadata in metadata_by_sample.items()
                    if treatment_value in set(metadata.values())
                ]

            if not all(sample in metadata_by_sample for sample in control_samples):
                control_samples = [
                    sample
                    for sample, metadata in metadata_by_sample.items()
                    if control_value in set(metadata.values())
                ]
    else:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            "columns",
            "Expected treatment_samples/control_samples, variable/numerator/denominator, or case/control columns"
        )
        continue

    if not treatment_samples:
        add_issue(issues, "ERROR", "CONTRASTS", contrast_name, "No treatment samples resolved")

    if not control_samples:
        add_issue(issues, "ERROR", "CONTRASTS", contrast_name, "No control samples resolved")

    unknown_treatment = sorted(set(treatment_samples) - set(fastq_samples))
    unknown_control = sorted(set(control_samples) - set(fastq_samples))

    if unknown_treatment:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Treatment samples not present in FASTQ manifest: " + ", ".join(unknown_treatment)
        )

    if unknown_control:
        add_issue(
            issues,
            "ERROR",
            "CONTRASTS",
            contrast_name,
            "Control samples not present in FASTQ manifest: " + ", ".join(unknown_control)
        )

    contrast_manifest_rows.append({
        "contrast_name": contrast_name,
        "treatment_samples": ",".join(treatment_samples),
        "control_samples": ",".join(control_samples),
        "treatment_label": clean_text(row.get("treatment_label")) or clean_text(row.get(case_col)) or "treatment",
        "control_label": clean_text(row.get("control_label")) or clean_text(row.get(control_col)) or "control",
        "mageck_method": clean_text(row.get("mageck_method")) or mageck_method
    })

# -------------------------------------------------------------------
# Optional control/reference files
# -------------------------------------------------------------------
negative_controls = []
if negative_controls_path.exists():
    with negative_controls_path.open("r", encoding="utf-8", errors="replace") as fh:
        negative_controls = [
            line.strip()
            for line in fh
            if line.strip() and not line.startswith("#")
        ]

    missing_negative = sorted(set(negative_controls) - set(library_guides))
    if missing_negative:
        add_issue(
            issues,
            "ERROR",
            "NEGATIVE_CONTROLS",
            "sgRNA",
            "Negative-control sgRNAs not found in library: " + ", ".join(missing_negative[:20])
        )
else:
    add_issue(
        issues,
        "WARNING",
        "NEGATIVE_CONTROLS",
        "path",
        f"Optional negative-control file not found: {negative_controls_path}"
    )

positive_controls = []
if positive_controls_path.exists():
    with positive_controls_path.open("r", encoding="utf-8", errors="replace") as fh:
        positive_controls = [
            line.strip()
            for line in fh
            if line.strip() and not line.startswith("#")
        ]

    missing_positive = sorted(set(positive_controls) - library_genes)
    if missing_positive:
        add_issue(
            issues,
            "WARNING",
            "POSITIVE_CONTROLS",
            "Gene",
            "Positive-control genes not found in library: " + ", ".join(missing_positive[:20])
        )
else:
    add_issue(
        issues,
        "WARNING",
        "POSITIVE_CONTROLS",
        "path",
        f"Optional positive-control file not found: {positive_controls_path}"
    )

if gene_sets_path.exists():
    with gene_sets_path.open("r", encoding="utf-8", errors="replace") as fh:
        gene_set_count = sum(1 for line in fh if line.strip())
else:
    gene_set_count = 0
    add_issue(
        issues,
        "WARNING",
        "GENE_SETS",
        "path",
        f"Optional gene set file not found: {gene_sets_path}"
    )

if expected_hits_path.exists():
    expected_fields, expected_rows = read_table(
        expected_hits_path,
        issues,
        "EXPECTED_HITS",
        required=False
    )
    expected_hit_count = len(expected_rows)
else:
    expected_hit_count = 0
    add_issue(
        issues,
        "WARNING",
        "EXPECTED_HITS",
        "path",
        f"Optional expected-hit file not found: {expected_hits_path}"
    )

# -------------------------------------------------------------------
# Write normalized outputs
# -------------------------------------------------------------------
with (OUTDIR / "fastq_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["sample", "fastq"], delimiter="\t")
    writer.writeheader()
    for sample in sorted(fastq_samples):
        writer.writerow(fastq_samples[sample])

with (OUTDIR / "fastq_inspection_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=[
            "sample",
            "fastq",
            "exists",
            "inspected_reads",
            "min_length",
            "max_length",
            "mean_length",
            "error_count"
        ],
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(fastq_inspection_rows)

sample_output_fields = ["sample"] + [
    field for field in metadata_fields
    if field != metadata_sample_col and field != "sample"
]

with (OUTDIR / "sample_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=sample_output_fields, delimiter="\t")
    writer.writeheader()
    for sample in sorted(metadata_by_sample):
        row = {"sample": sample}
        for field in sample_output_fields:
            if field == "sample":
                continue
            row[field] = metadata_by_sample[sample].get(field, "")
        writer.writerow(row)

with (OUTDIR / "guide_library_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["sgRNA", "Gene", "sequence", "category"],
        delimiter="\t"
    )
    writer.writeheader()
    for guide in sorted(library_guides):
        writer.writerow(library_guides[guide])

with (OUTDIR / "contrast_manifest.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=[
            "contrast_name",
            "treatment_samples",
            "control_samples",
            "treatment_label",
            "control_label",
            "mageck_method"
        ],
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(contrast_manifest_rows)

with (OUTDIR / "parameter_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["parameter", "value"])
    writer.writerow(["MAGeCK_METHOD", mageck_method])
    writer.writerow(["NORMALIZATION", normalization])
    writer.writerow(["FDR_THRESHOLD", fdr_threshold])
    writer.writerow(["SGRNA_LENGTH", sgrna_length])
    writer.writerow(["TRIM_5", trim_5])

summary = {
    "inputs": {
        "FASTQ_MANIFEST": str(fastq_manifest_path),
        "LIBRARY_TABLE": str(library_path),
        "SAMPLE_METADATA": str(sample_metadata_path),
        "CONTRASTS": str(contrasts_path),
        "NEGATIVE_CONTROLS": str(negative_controls_path),
        "POSITIVE_CONTROLS": str(positive_controls_path),
        "GENE_SETS": str(gene_sets_path),
        "EXPECTED_HITS": str(expected_hits_path)
    },
    "parameters": {
        "MAGeCK_METHOD": mageck_method,
        "NORMALIZATION": normalization,
        "FDR_THRESHOLD": fdr_threshold,
        "SGRNA_LENGTH": sgrna_length,
        "TRIM_5": trim_5
    },
    "sample_count": len(fastq_samples),
    "fastq_file_count": sum(
        len(parse_list(row["fastq"]))
        for row in fastq_samples.values()
    ),
    "guide_count": len(library_guides),
    "gene_count": len(library_genes),
    "library_categories": library_categories,
    "contrast_count": len(contrast_manifest_rows),
    "negative_control_sgrna_count": len(negative_controls),
    "positive_control_gene_count": len(positive_controls),
    "gene_set_count": gene_set_count,
    "expected_hit_count": expected_hit_count,
    "outputs": {
        "validation_report": str(OUTDIR / "validation_report.csv"),
        "fastq_manifest": str(OUTDIR / "fastq_manifest.tsv"),
        "fastq_inspection_summary": str(OUTDIR / "fastq_inspection_summary.tsv"),
        "sample_manifest": str(OUTDIR / "sample_manifest.tsv"),
        "guide_library_manifest": str(OUTDIR / "guide_library_manifest.tsv"),
        "contrast_manifest": str(OUTDIR / "contrast_manifest.tsv"),
        "parameter_summary": str(OUTDIR / "parameter_summary.tsv")
    }
}

with (OUTDIR / "input_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_path = write_issues(issues)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

print(f"Validation report written to: {report_path}")
print(f"Samples: {len(fastq_samples)}")
print(f"FASTQ files: {summary['fastq_file_count']}")
print(f"Guides: {len(library_guides)}")
print(f"Contrasts: {len(contrast_manifest_rows)}")
print(f"Warnings: {warning_count}")
print(f"Errors: {error_count}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(
        f"CRISPR FASTQ input validation failed with {error_count} error(s). "
        f"See {report_path}"
    )