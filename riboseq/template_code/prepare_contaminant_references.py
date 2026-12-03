#!/usr/bin/env python3
# language: python

import csv
import json
import re
from pathlib import Path


OUTDIR = Path("prepare_contaminant_references")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")
VALIDATE_DIR = Path("validate_riboseq_inputs")

COMBINED_FASTA = OUTDIR / "combined_contaminants.fa"
SOURCE_TABLE = OUTDIR / "contaminant_sources.tsv"
SEQUENCE_TABLE = OUTDIR / "contaminant_sequences.tsv"
SUMMARY_JSON = OUTDIR / "contaminant_reference_summary.json"
STATUS_JSON = OUTDIR / "contaminant_reference_status.json"


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def split_path_value(value):
    if value is None:
        return []

    if isinstance(value, list):
        values = value
    else:
        raw = str(value).strip()
        if raw == "":
            return []
        values = re.split(r"[;,]", raw)

    paths = []
    for item in values:
        item = str(item).strip()
        if item:
            paths.append(Path(item))

    return paths


def expand_fasta_paths(paths):
    expanded = []

    for path in paths:
        if path.is_dir():
            for candidate in sorted(path.iterdir()):
                suffixes = "".join(candidate.suffixes).lower()
                if candidate.is_file() and suffixes.endswith((
                    ".fa",
                    ".fasta",
                    ".fna",
                    ".fa.gz",
                    ".fasta.gz",
                    ".fna.gz"
                )):
                    expanded.append(candidate)
        else:
            expanded.append(path)

    return expanded


def read_fasta(path):
    records = []
    header = None
    chunks = []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
                continue

            if header is None:
                raise ValueError(f"Sequence data before first FASTA header at line {line_number}")

            sequence = re.sub(r"\s+", "", line).upper()
            if not re.fullmatch(r"[ACGTUNacgtunRYKMSWBDHVrykmswbdhv.-]+", sequence):
                raise ValueError(f"Unexpected character in sequence at line {line_number}")

            chunks.append(sequence)

    if header is not None:
        records.append((header, "".join(chunks)))

    return records


def sanitize_id(text, fallback):
    text = text.strip().split()[0] if text.strip() else fallback
    text = re.sub(r"[^A-Za-z0-9_.:-]+", "_", text)
    text = text.strip("_")
    return text if text else fallback


def wrap_sequence(sequence, width=80):
    return "\n".join(sequence[i:i + width] for i in range(0, len(sequence), width))


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

contaminant_value = get_input_value(inputs, "CONTAMINANT_FASTA", "")
candidate_paths = expand_fasta_paths(split_path_value(contaminant_value))

issues = []
source_rows = []
sequence_rows = []
combined_records = []
seen_ids = set()

if not candidate_paths:
    status = {
        "contaminant_reference_available": False,
        "skip_contaminant_depletion": True,
        "reason": "No CONTAMINANT_FASTA input was provided.",
        "combined_fasta": str(COMBINED_FASTA)
    }

    COMBINED_FASTA.write_text("", encoding="utf-8")

else:
    for source_index, fasta_path in enumerate(candidate_paths, start=1):
        source_status = "PASS"
        records = []

        if not fasta_path.exists():
            source_status = "ERROR"
            issues.append(f"Contaminant FASTA does not exist: {fasta_path}")
        elif not fasta_path.is_file():
            source_status = "ERROR"
            issues.append(f"Contaminant FASTA is not a file: {fasta_path}")
        else:
            try:
                records = read_fasta(fasta_path)
            except Exception as exc:
                source_status = "ERROR"
                issues.append(f"Could not read FASTA {fasta_path}: {exc}")

        if source_status == "PASS" and not records:
            source_status = "ERROR"
            issues.append(f"No FASTA records found in contaminant reference: {fasta_path}")

        source_rows.append({
            "source_index": source_index,
            "source_fasta": str(fasta_path),
            "status": source_status,
            "sequence_count": len(records)
        })

        if source_status != "PASS":
            continue

        source_label = sanitize_id(fasta_path.stem, f"source_{source_index}")

        for record_index, (header, sequence) in enumerate(records, start=1):
            sequence = sequence.upper().replace("U", "T").replace(".", "").replace("-", "")

            if sequence == "":
                issues.append(f"Empty sequence in {fasta_path}: {header}")
                continue

            raw_id = sanitize_id(header, f"seq_{record_index}")
            normalized_id = f"{source_label}|{raw_id}"

            if normalized_id in seen_ids:
                suffix = 2
                candidate = f"{normalized_id}_{suffix}"
                while candidate in seen_ids:
                    suffix += 1
                    candidate = f"{normalized_id}_{suffix}"
                normalized_id = candidate

            seen_ids.add(normalized_id)

            gc_count = sequence.count("G") + sequence.count("C")
            gc_fraction = gc_count / len(sequence) if sequence else 0

            combined_records.append({
                "normalized_id": normalized_id,
                "source_fasta": str(fasta_path),
                "original_header": header,
                "sequence": sequence
            })

            sequence_rows.append({
                "normalized_id": normalized_id,
                "source_fasta": str(fasta_path),
                "original_header": header,
                "length": len(sequence),
                "gc_fraction": round(gc_fraction, 6)
            })

    with COMBINED_FASTA.open("w", encoding="utf-8") as out_fh:
        for record in combined_records:
            out_fh.write(f">{record['normalized_id']} {record['original_header']}\n")
            out_fh.write(wrap_sequence(record["sequence"]) + "\n")

    status = {
        "contaminant_reference_available": len(combined_records) > 0,
        "skip_contaminant_depletion": len(combined_records) == 0,
        "reason": "" if combined_records else "No valid contaminant sequences were available.",
        "combined_fasta": str(COMBINED_FASTA)
    }


with SOURCE_TABLE.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["source_index", "source_fasta", "status", "sequence_count"],
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(source_rows)

with SEQUENCE_TABLE.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["normalized_id", "source_fasta", "original_header", "length", "gc_fraction"],
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(sequence_rows)

summary = {
    "input_value": contaminant_value,
    "source_count": len(candidate_paths),
    "valid_source_count": sum(1 for row in source_rows if row["status"] == "PASS"),
    "sequence_count": len(sequence_rows),
    "total_bases": sum(int(row["length"]) for row in sequence_rows),
    "combined_fasta": str(COMBINED_FASTA),
    "source_table": str(SOURCE_TABLE),
    "sequence_table": str(SEQUENCE_TABLE),
    "issues": issues,
    "status": status
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

with STATUS_JSON.open("w", encoding="utf-8") as fh:
    json.dump(status, fh, indent=2)

print(f"Prepared contaminant references: {len(sequence_rows)} sequence(s).")
print(f"Combined FASTA: {COMBINED_FASTA}")
print(f"Outputs written to: {OUTDIR}")

if issues and len(sequence_rows) == 0:
    raise SystemExit("No valid contaminant references were prepared. See contaminant_reference_summary.json.")