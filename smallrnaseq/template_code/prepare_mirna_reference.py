#!/usr/bin/env python3

import csv
import json
import re
from pathlib import Path


OUTDIR = Path("prepare_mirna_reference")
OUTDIR.mkdir(parents=True, exist_ok=True)

FILTERED_FASTA = OUTDIR / "mature_mirna_filtered.fa"
SAF_PATH = OUTDIR / "mature_mirna_features.saf"
SUMMARY_PATH = OUTDIR / "mirna_reference_summary.tsv"
MANIFEST_PATH = OUTDIR / "mirna_reference_manifest.json"


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def read_input_json():
    input_json = Path("input.json")

    if not input_json.exists():
        raise SystemExit("input.json was not found.")

    with input_json.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def sanitize_id(raw_id):
    clean = raw_id.strip().split()[0]
    clean = re.sub(r"[^A-Za-z0-9_.:-]", "_", clean)
    return clean


def parse_fasta(path):
    records = []
    current_header = None
    current_seq = []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_header is not None:
                    records.append({
                        "header": current_header,
                        "sequence": "".join(current_seq),
                    })

                current_header = line[1:].strip()
                current_seq = []

                if not current_header:
                    raise SystemExit(
                        "Empty FASTA header at line "
                        + str(line_number)
                    )
            else:
                if current_header is None:
                    raise SystemExit(
                        "Sequence before first FASTA header at line "
                        + str(line_number)
                    )

                current_seq.append(line)

    if current_header is not None:
        records.append({
            "header": current_header,
            "sequence": "".join(current_seq),
        })

    return records


def normalize_sequence(seq, record_id):
    seq = seq.upper().replace("U", "T")
    seq = re.sub(r"\s+", "", seq)

    bad = sorted(set(seq) - set("ACGTN"))
    if bad:
        raise SystemExit(
            "Unexpected bases in "
            + record_id
            + ": "
            + ",".join(bad)
        )

    if len(seq) == 0:
        raise SystemExit("Empty sequence for " + record_id)

    return seq


def keep_record(record_id, species_prefix):
    if not species_prefix:
        return True

    if species_prefix.lower() in ("all", "none", "*"):
        return True

    return record_id.startswith(species_prefix + "-")


inputs = read_input_json()

mature_fasta = Path(
    get_input_value(
        inputs,
        "MIRBASE_MATURE_FASTA",
        "input/reference/mature.fa",
    )
)

species_prefix = str(
    get_input_value(inputs, "MIRBASE_SPECIES_PREFIX", "hsa")
).strip()

if not mature_fasta.exists():
    raise SystemExit(
        "Mature miRNA FASTA does not exist: "
        + str(mature_fasta)
    )

raw_records = parse_fasta(mature_fasta)

if not raw_records:
    raise SystemExit("Mature miRNA FASTA contains no records.")

selected = []
seen_ids = set()
duplicate_ids = []
duplicate_sequences = {}

for record in raw_records:
    raw_header = record["header"]
    record_id = sanitize_id(raw_header)

    if not keep_record(record_id, species_prefix):
        continue

    if record_id in seen_ids:
        duplicate_ids.append(record_id)
        continue

    seq = normalize_sequence(record["sequence"], record_id)

    selected.append({
        "mirna_id": record_id,
        "original_header": raw_header,
        "sequence": seq,
        "length": len(seq),
    })

    seen_ids.add(record_id)
    duplicate_sequences.setdefault(seq, []).append(record_id)

if not selected:
    raise SystemExit(
        "No miRNA records matched species prefix: "
        + species_prefix
    )

with FILTERED_FASTA.open("w", encoding="utf-8", newline="\n") as fh:
    for row in selected:
        fh.write(">" + row["mirna_id"] + "\n")
        fh.write(row["sequence"] + "\n")

with SAF_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = ["GeneID", "Chr", "Start", "End", "Strand"]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()

    for row in selected:
        writer.writerow({
            "GeneID": row["mirna_id"],
            "Chr": row["mirna_id"],
            "Start": 1,
            "End": row["length"],
            "Strand": "+",
        })

with SUMMARY_PATH.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "mirna_id",
        "length",
        "sequence",
        "original_header",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()

    for row in selected:
        writer.writerow({
            "mirna_id": row["mirna_id"],
            "length": row["length"],
            "sequence": row["sequence"],
            "original_header": row["original_header"],
        })

identical_sequence_groups = [
    ids
    for ids in duplicate_sequences.values()
    if len(ids) > 1
]

manifest = {
    "input_mature_fasta": str(mature_fasta),
    "species_prefix": species_prefix,
    "raw_record_count": len(raw_records),
    "selected_record_count": len(selected),
    "duplicate_ids_skipped": duplicate_ids,
    "identical_sequence_group_count": len(identical_sequence_groups),
    "outputs": {
        "filtered_fasta": str(FILTERED_FASTA),
        "saf": str(SAF_PATH),
        "summary": str(SUMMARY_PATH),
    },
}

with MANIFEST_PATH.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Prepared mature miRNA reference.")
print(f"Input records: {len(raw_records)}")
print(f"Selected records: {len(selected)}")
print(f"Species prefix: {species_prefix}")
print(f"Filtered FASTA: {FILTERED_FASTA}")
print(f"SAF annotation: {SAF_PATH}")