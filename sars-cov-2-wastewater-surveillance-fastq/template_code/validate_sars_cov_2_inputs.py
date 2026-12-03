#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("validate_sarscov2_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

VALIDATION_REPORT = OUTDIR / "validation_report.csv"
RESOLVED_INPUTS = OUTDIR / "resolved_inputs.json"
INPUT_SUMMARY = OUTDIR / "input_summary.json"
SAMPLE_SUMMARY = OUTDIR / "sample_summary.tsv"
FASTQ_PAIR_SUMMARY = OUTDIR / "fastq_pair_summary.tsv"
REFERENCE_SUMMARY = OUTDIR / "reference_summary.tsv"
MUTATION_RESOURCE_SUMMARY = OUTDIR / "mutation_resource_summary.tsv"


DEFAULTS = {
    "SAMPLE_SHEET": "input/sample_sheet.csv",
    "READS_DIR": "input/reads",
    "REFERENCE_FASTA": "input/reference/NC_045512.2.fasta",
    "GENOME_ANNOTATION_GFF": "input/reference/NC_045512.2.annotation.gff3",
    "ARTIC_PRIMER_BED": "input/reference/nCoV-2019_NCref.bed",
    "TRACKED_MUTATION_BED": "input/reference/tracked_mutation_sites.bed",
    "SIGNATURE_MUTATIONS": "input/reference/signature_mutations.tsv",
    "LINEAGE_DEFINITIONS": "input/reference/lineage_definitions.tsv",
    "TAXONOMY_MARKERS_FASTA": "input/reference/unaligned_taxonomy_markers.fasta",
}

issues = []


def add_issue(severity, source, item, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "item": str(item),
        "issue": issue
    })


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return nested_key_value(value[nested_key], default)
        return default
    return nested_key_value(value, default)


def nested_key_value(value, default):
    if value is None:
        return default
    text = str(value).strip()
    return text if text else default


def read_inputs():
    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            raw = json.load(fh)
    else:
        raw = {}

    resolved = {}
    for key, default in DEFAULTS.items():
        resolved[key] = get_input_value(raw, key, default)

    return resolved


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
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


def open_text_maybe_gzip(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_fasta(path):
    records = []
    current_name = None
    current_len = 0
    total_gc = 0
    total_bases = 0

    try:
        with open_text_maybe_gzip(path) as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_name is not None:
                        records.append({"name": current_name, "length": current_len})
                    current_name = line[1:].split()[0]
                    current_len = 0
                    continue

                seq = line.upper()
                current_len += len(seq)
                total_bases += len(seq)
                total_gc += seq.count("G") + seq.count("C")

        if current_name is not None:
            records.append({"name": current_name, "length": current_len})

    except Exception as exc:
        add_issue("ERROR", "FASTA", path, f"Could not read FASTA: {exc}")
        return [], 0, 0

    gc_fraction = round(total_gc / total_bases, 5) if total_bases else 0
    return records, total_bases, gc_fraction


def inspect_fastq(path, max_records=200):
    result = {
        "file": str(path),
        "exists": path.exists(),
        "inspected_reads": 0,
        "estimated_total_reads": "",
        "min_read_length": "",
        "max_read_length": "",
        "mean_read_length": "",
        "format_ok": "yes",
        "issue": ""
    }

    if not path.exists():
        result["format_ok"] = "no"
        result["issue"] = "FASTQ file does not exist"
        return result

    lengths = []
    line_count = 0

    try:
        with open_text_maybe_gzip(path) as fh:
            while len(lengths) < max_records:
                header = fh.readline()
                if not header:
                    break
                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()
                line_count += 4

                if not seq or not plus or not qual:
                    result["format_ok"] = "no"
                    result["issue"] = "Incomplete FASTQ record"
                    break

                header = header.rstrip("\n")
                seq = seq.rstrip("\n")
                plus = plus.rstrip("\n")
                qual = qual.rstrip("\n")

                if not header.startswith("@"):
                    result["format_ok"] = "no"
                    result["issue"] = "FASTQ header does not start with @"
                    break

                if not plus.startswith("+"):
                    result["format_ok"] = "no"
                    result["issue"] = "FASTQ separator does not start with +"
                    break

                if len(seq) != len(qual):
                    result["format_ok"] = "no"
                    result["issue"] = "Sequence and quality lengths differ"
                    break

                if re.search(r"[^ACGTNacgtn]", seq):
                    result["format_ok"] = "no"
                    result["issue"] = "Sequence contains characters outside A/C/G/T/N"
                    break

                lengths.append(len(seq))

        if lengths:
            result["inspected_reads"] = len(lengths)
            result["min_read_length"] = min(lengths)
            result["max_read_length"] = max(lengths)
            result["mean_read_length"] = round(sum(lengths) / len(lengths), 2)

        if result["format_ok"] == "yes":
            try:
                total_lines = 0
                with open_text_maybe_gzip(path) as fh:
                    for _ in fh:
                        total_lines += 1
                if total_lines % 4 != 0:
                    result["format_ok"] = "no"
                    result["issue"] = "FASTQ line count is not divisible by 4"
                else:
                    result["estimated_total_reads"] = total_lines // 4
            except Exception:
                result["estimated_total_reads"] = ""

    except Exception as exc:
        result["format_ok"] = "no"
        result["issue"] = f"Could not read FASTQ: {exc}"

    return result


def read_table(path, delimiter):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        rows = [
            {k: (v or "").strip() for k, v in row.items()}
            for row in reader
            if any((v or "").strip() for v in row.values())
        ]
        return reader.fieldnames or [], rows


def validate_sample_sheet(path, reads_dir):
    required = [
        "name",
        "reads",
        "reads2",
        "date",
        "location_name",
        "coordinates_lat",
        "coordinates_long",
    ]

    if not path.exists():
        add_issue("ERROR", "SAMPLE_SHEET", path, "Sample sheet does not exist.")
        return [], []

    try:
        fields, rows = read_table(path, ",")
    except Exception as exc:
        add_issue("ERROR", "SAMPLE_SHEET", path, f"Could not read sample sheet: {exc}")
        return [], []

    missing = [field for field in required if field not in fields]
    if missing:
        add_issue("ERROR", "SAMPLE_SHEET", path, "Missing columns: " + ", ".join(missing))

    seen = set()
    sample_rows = []
    fastq_rows = []

    for i, row in enumerate(rows, start=2):
        sample = row.get("name", "").strip()

        if not sample:
            add_issue("ERROR", "SAMPLE_SHEET", f"row {i}", "Sample name is empty.")
            continue

        if sample in seen:
            add_issue("ERROR", "SAMPLE_SHEET", sample, "Duplicate sample name.")
        seen.add(sample)

        if not re.match(r"^[A-Za-z0-9_.-]+$", sample):
            add_issue("WARNING", "SAMPLE_SHEET", sample, "Sample name contains characters outside A-Z/a-z/0-9/._-.")

        lat = row.get("coordinates_lat", "")
        lon = row.get("coordinates_long", "")

        try:
            lat_value = float(lat)
            if lat_value < -90 or lat_value > 90:
                add_issue("ERROR", "SAMPLE_SHEET", sample, "Latitude is outside [-90, 90].")
        except ValueError:
            add_issue("ERROR", "SAMPLE_SHEET", sample, "Latitude is not numeric.")

        try:
            lon_value = float(lon)
            if lon_value < -180 or lon_value > 180:
                add_issue("ERROR", "SAMPLE_SHEET", sample, "Longitude is outside [-180, 180].")
        except ValueError:
            add_issue("ERROR", "SAMPLE_SHEET", sample, "Longitude is not numeric.")

        if "T" not in row.get("date", ""):
            add_issue("WARNING", "SAMPLE_SHEET", sample, "Date is not ISO datetime-like; expected e.g. 2021-01-01T08:00:00.")

        r1_name = row.get("reads", "")
        r2_name = row.get("reads2", "")

        if not r1_name or not r2_name:
            add_issue("ERROR", "SAMPLE_SHEET", sample, "Both reads and reads2 must be provided for paired-end ARTIC data.")

        r1_path = reads_dir / r1_name
        r2_path = reads_dir / r2_name

        r1_summary = inspect_fastq(r1_path)
        r2_summary = inspect_fastq(r2_path)

        if r1_summary["format_ok"] != "yes":
            add_issue("ERROR", "FASTQ", r1_path, r1_summary["issue"])
        if r2_summary["format_ok"] != "yes":
            add_issue("ERROR", "FASTQ", r2_path, r2_summary["issue"])

        r1_reads = r1_summary.get("estimated_total_reads", "")
        r2_reads = r2_summary.get("estimated_total_reads", "")

        if r1_reads != "" and r2_reads != "" and r1_reads != r2_reads:
            add_issue("ERROR", "FASTQ", sample, "R1 and R2 read counts differ.")

        fastq_rows.append({
            "sample": sample,
            "r1": str(r1_path),
            "r2": str(r2_path),
            "r1_reads": r1_reads,
            "r2_reads": r2_reads,
            "r1_mean_length": r1_summary.get("mean_read_length", ""),
            "r2_mean_length": r2_summary.get("mean_read_length", ""),
            "r1_format_ok": r1_summary.get("format_ok", ""),
            "r2_format_ok": r2_summary.get("format_ok", ""),
        })

        sample_rows.append({
            "sample": sample,
            "date": row.get("date", ""),
            "location_name": row.get("location_name", ""),
            "coordinates_lat": row.get("coordinates_lat", ""),
            "coordinates_long": row.get("coordinates_long", ""),
            "r1": str(r1_path),
            "r2": str(r2_path),
        })

    return sample_rows, fastq_rows


def validate_bed(path, expected_name):
    rows = 0
    contigs = Counter()
    min_start = None
    max_end = None

    if not path.exists():
        add_issue("ERROR", expected_name, path, "BED file does not exist.")
        return {
            "resource": expected_name,
            "path": str(path),
            "records": 0,
            "contigs": "",
            "min_start": "",
            "max_end": ""
        }

    try:
        with path.open("r", encoding="utf-8") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                    continue

                parts = line.split("\t")
                if len(parts) < 3:
                    add_issue("ERROR", expected_name, f"{path}:{line_number}", "BED row has fewer than 3 columns.")
                    continue

                chrom = parts[0]
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    add_issue("ERROR", expected_name, f"{path}:{line_number}", "BED start/end are not integers.")
                    continue

                if start < 0 or end <= start:
                    add_issue("ERROR", expected_name, f"{path}:{line_number}", "BED interval has invalid coordinates.")
                    continue

                rows += 1
                contigs[chrom] += 1
                min_start = start if min_start is None else min(min_start, start)
                max_end = end if max_end is None else max(max_end, end)

    except Exception as exc:
        add_issue("ERROR", expected_name, path, f"Could not read BED: {exc}")

    return {
        "resource": expected_name,
        "path": str(path),
        "records": rows,
        "contigs": ";".join(sorted(contigs)),
        "min_start": min_start if min_start is not None else "",
        "max_end": max_end if max_end is not None else ""
    }


def validate_gff(path):
    rows = 0
    feature_counter = Counter()
    gene_counter = Counter()

    if not path.exists():
        add_issue("ERROR", "GENOME_ANNOTATION_GFF", path, "GFF file does not exist.")
        return {
            "resource": "GENOME_ANNOTATION_GFF",
            "path": str(path),
            "records": 0,
            "features": "",
            "genes": 0
        }

    try:
        with path.open("r", encoding="utf-8") as fh:
            for line_number, raw in enumerate(fh, start=1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue

                parts = line.split("\t")
                if len(parts) != 9:
                    add_issue("ERROR", "GENOME_ANNOTATION_GFF", f"{path}:{line_number}", "GFF row does not have 9 columns.")
                    continue

                try:
                    start = int(parts[3])
                    end = int(parts[4])
                except ValueError:
                    add_issue("ERROR", "GENOME_ANNOTATION_GFF", f"{path}:{line_number}", "GFF start/end are not integers.")
                    continue

                if start <= 0 or end < start:
                    add_issue("ERROR", "GENOME_ANNOTATION_GFF", f"{path}:{line_number}", "GFF coordinates are invalid.")
                    continue

                rows += 1
                feature_counter[parts[2]] += 1

                match = re.search(r"(?:Name|gene)=([^;]+)", parts[8])
                if match:
                    gene_counter[match.group(1)] += 1

    except Exception as exc:
        add_issue("ERROR", "GENOME_ANNOTATION_GFF", path, f"Could not read GFF: {exc}")

    if feature_counter.get("CDS", 0) == 0:
        add_issue("WARNING", "GENOME_ANNOTATION_GFF", path, "No CDS features found.")

    return {
        "resource": "GENOME_ANNOTATION_GFF",
        "path": str(path),
        "records": rows,
        "features": ";".join(f"{k}:{v}" for k, v in sorted(feature_counter.items())),
        "genes": len(gene_counter)
    }


def validate_signature_mutations(path):
    required = [
        "lineage",
        "mutation_id",
        "genome_position",
        "ref",
        "alt",
        "gene",
        "protein_change",
        "signature_weight",
    ]

    if not path.exists():
        add_issue("ERROR", "SIGNATURE_MUTATIONS", path, "Signature mutation table does not exist.")
        return [], {
            "resource": "SIGNATURE_MUTATIONS",
            "path": str(path),
            "records": 0,
            "lineages": "",
            "mutations": 0
        }

    try:
        fields, rows = read_table(path, "\t")
    except Exception as exc:
        add_issue("ERROR", "SIGNATURE_MUTATIONS", path, f"Could not read signature mutation table: {exc}")
        return [], {
            "resource": "SIGNATURE_MUTATIONS",
            "path": str(path),
            "records": 0,
            "lineages": "",
            "mutations": 0
        }

    missing = [field for field in required if field not in fields]
    if missing:
        add_issue("ERROR", "SIGNATURE_MUTATIONS", path, "Missing columns: " + ", ".join(missing))

    lineages = Counter()
    mutation_ids = set()

    for i, row in enumerate(rows, start=2):
        lineage = row.get("lineage", "")
        mut_id = row.get("mutation_id", "")
        lineages[lineage] += 1
        mutation_ids.add(mut_id)

        try:
            pos = int(row.get("genome_position", ""))
            if pos <= 0:
                add_issue("ERROR", "SIGNATURE_MUTATIONS", f"row {i}", "Genome position must be positive.")
        except ValueError:
            add_issue("ERROR", "SIGNATURE_MUTATIONS", f"row {i}", "Genome position is not an integer.")

        if row.get("ref", "") not in {"A", "C", "G", "T"}:
            add_issue("ERROR", "SIGNATURE_MUTATIONS", f"row {i}", "Reference base must be A/C/G/T.")

        if row.get("alt", "") not in {"A", "C", "G", "T"}:
            add_issue("ERROR", "SIGNATURE_MUTATIONS", f"row {i}", "Alternative base must be A/C/G/T.")

    return rows, {
        "resource": "SIGNATURE_MUTATIONS",
        "path": str(path),
        "records": len(rows),
        "lineages": ";".join(f"{k}:{v}" for k, v in sorted(lineages.items())),
        "mutations": len(mutation_ids)
    }


def validate_lineage_definitions(path, signature_rows):
    signature_lineages = {row.get("lineage", "") for row in signature_rows}

    if not path.exists():
        add_issue("ERROR", "LINEAGE_DEFINITIONS", path, "Lineage definition table does not exist.")
        return {
            "resource": "LINEAGE_DEFINITIONS",
            "path": str(path),
            "records": 0,
            "lineages": ""
        }

    try:
        fields, rows = read_table(path, "\t")
    except Exception as exc:
        add_issue("ERROR", "LINEAGE_DEFINITIONS", path, f"Could not read lineage definition table: {exc}")
        return {
            "resource": "LINEAGE_DEFINITIONS",
            "path": str(path),
            "records": 0,
            "lineages": ""
        }

    required = ["lineage", "description", "signature_mutations"]
    missing = [field for field in required if field not in fields]
    if missing:
        add_issue("ERROR", "LINEAGE_DEFINITIONS", path, "Missing columns: " + ", ".join(missing))

    lineages = set()

    for row in rows:
        lineage = row.get("lineage", "")
        if lineage:
            lineages.add(lineage)
        if lineage and lineage not in signature_lineages:
            add_issue("WARNING", "LINEAGE_DEFINITIONS", lineage, "Lineage has no rows in signature mutation table.")

    missing_lineages = sorted(signature_lineages - lineages)
    for lineage in missing_lineages:
        add_issue("WARNING", "LINEAGE_DEFINITIONS", lineage, "Signature mutation lineage is missing from lineage definition table.")

    return {
        "resource": "LINEAGE_DEFINITIONS",
        "path": str(path),
        "records": len(rows),
        "lineages": ";".join(sorted(lineages))
    }


def validate_reference_fasta(path):
    records, total_bases, gc_fraction = parse_fasta(path)

    if not path.exists():
        add_issue("ERROR", "REFERENCE_FASTA", path, "Reference FASTA does not exist.")

    if len(records) == 0:
        add_issue("ERROR", "REFERENCE_FASTA", path, "No FASTA records found.")
    elif len(records) > 1:
        add_issue("WARNING", "REFERENCE_FASTA", path, "More than one FASTA record found; expected a single SARS-CoV-2 reference genome.")

    if total_bases and not (28000 <= total_bases <= 31000):
        add_issue("WARNING", "REFERENCE_FASTA", path, "Reference length is outside the expected SARS-CoV-2 genome range.")

    return {
        "resource": "REFERENCE_FASTA",
        "path": str(path),
        "records": len(records),
        "sequence_names": ";".join(row["name"] for row in records),
        "total_bases": total_bases,
        "gc_fraction": gc_fraction
    }


def validate_taxonomy_markers(path):
    records, total_bases, gc_fraction = parse_fasta(path)

    if not path.exists():
        add_issue("ERROR", "TAXONOMY_MARKERS_FASTA", path, "Taxonomy marker FASTA does not exist.")

    if len(records) == 0:
        add_issue("WARNING", "TAXONOMY_MARKERS_FASTA", path, "No taxonomy marker records found.")

    return {
        "resource": "TAXONOMY_MARKERS_FASTA",
        "path": str(path),
        "records": len(records),
        "sequence_names": ";".join(row["name"] for row in records),
        "total_bases": total_bases,
        "gc_fraction": gc_fraction
    }


inputs = read_inputs()
paths = {key: Path(value) for key, value in inputs.items()}

with RESOLVED_INPUTS.open("w", encoding="utf-8") as fh:
    json.dump({key: str(value) for key, value in paths.items()}, fh, indent=2)

sample_rows, fastq_rows = validate_sample_sheet(
    paths["SAMPLE_SHEET"],
    paths["READS_DIR"]
)

reference_rows = [
    validate_reference_fasta(paths["REFERENCE_FASTA"]),
    validate_gff(paths["GENOME_ANNOTATION_GFF"]),
    validate_taxonomy_markers(paths["TAXONOMY_MARKERS_FASTA"]),
]

primer_summary = validate_bed(paths["ARTIC_PRIMER_BED"], "ARTIC_PRIMER_BED")
tracked_mutation_bed_summary = validate_bed(paths["TRACKED_MUTATION_BED"], "TRACKED_MUTATION_BED")
signature_rows, signature_summary = validate_signature_mutations(paths["SIGNATURE_MUTATIONS"])
lineage_summary = validate_lineage_definitions(paths["LINEAGE_DEFINITIONS"], signature_rows)

mutation_resource_rows = [
    primer_summary,
    tracked_mutation_bed_summary,
    signature_summary,
    lineage_summary,
]

write_tsv(
    SAMPLE_SUMMARY,
    sample_rows,
    ["sample", "date", "location_name", "coordinates_lat", "coordinates_long", "r1", "r2"]
)

write_tsv(
    FASTQ_PAIR_SUMMARY,
    fastq_rows,
    [
        "sample",
        "r1",
        "r2",
        "r1_reads",
        "r2_reads",
        "r1_mean_length",
        "r2_mean_length",
        "r1_format_ok",
        "r2_format_ok",
    ]
)

write_tsv(
    REFERENCE_SUMMARY,
    reference_rows,
    ["resource", "path", "records", "sequence_names", "total_bases", "gc_fraction", "features", "genes"]
)

write_tsv(
    MUTATION_RESOURCE_SUMMARY,
    mutation_resource_rows,
    ["resource", "path", "records", "contigs", "min_start", "max_end", "lineages", "mutations"]
)

write_csv(
    VALIDATION_REPORT,
    issues,
    ["severity", "source", "item", "issue"]
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "PASS" if error_count == 0 and warning_count == 0 else "WARNING" if error_count == 0 else "FAIL"

summary = {
    "status": status,
    "sample_count": len(sample_rows),
    "fastq_pairs": len(fastq_rows),
    "reference_fasta": str(paths["REFERENCE_FASTA"]),
    "reference_bases": reference_rows[0].get("total_bases", 0),
    "signature_mutation_count": signature_summary.get("mutations", 0),
    "signature_lineages": signature_summary.get("lineages", ""),
    "errors": error_count,
    "warnings": warning_count,
    "outputs": {
        "validation_report": str(VALIDATION_REPORT),
        "resolved_inputs": str(RESOLVED_INPUTS),
        "input_summary": str(INPUT_SUMMARY),
        "sample_summary": str(SAMPLE_SUMMARY),
        "fastq_pair_summary": str(FASTQ_PAIR_SUMMARY),
        "reference_summary": str(REFERENCE_SUMMARY),
        "mutation_resource_summary": str(MUTATION_RESOURCE_SUMMARY),
    }
}

with INPUT_SUMMARY.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print("SARS-CoV-2 wastewater input validation complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_rows)}")
print(f"FASTQ pairs: {len(fastq_rows)}")
print(f"Signature mutations: {signature_summary.get('mutations', 0)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Input validation failed. See {VALIDATION_REPORT}")