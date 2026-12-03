#!/usr/bin/env python3
# language: python

import csv
import json
import re
import shutil
from pathlib import Path


OUTDIR = Path("prepare_mageck_count_library")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALID_DNA_RE = re.compile(r"^[ACGTN]+$")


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


def parse_int(value, default):
    value = clean_text(value)
    if value == "":
        return default
    return int(value)


def read_lines(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return [
            line.strip()
            for line in fh
            if line.strip() and not line.startswith("#")
        ]


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

try:
    sgrna_length = parse_int(get_input_value(inputs, "SGRNA_LENGTH", 20), 20)
except Exception:
    raise SystemExit("SGRNA_LENGTH must be an integer")

if sgrna_length <= 0:
    raise SystemExit("SGRNA_LENGTH must be positive")

validated_library_path = Path("validate_crispr_fastq_inputs/guide_library_manifest.tsv")

negative_controls_path = Path(
    clean_text(get_input_value(
        inputs,
        "NEGATIVE_CONTROLS",
        "input/library/negative_control_sgrnas.txt"
    ))
)

positive_controls_path = Path(
    clean_text(get_input_value(
        inputs,
        "POSITIVE_CONTROLS",
        "input/library/positive_control_essential_genes.txt"
    ))
)

if not validated_library_path.exists():
    raise SystemExit(f"Validated guide library not found: {validated_library_path}")

negative_controls = set(read_lines(negative_controls_path))
positive_control_genes = set(read_lines(positive_controls_path))

library_rows = []

with validated_library_path.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    required = {"sgRNA", "Gene", "sequence"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(
            "guide_library_manifest.tsv missing columns: "
            + ", ".join(sorted(missing))
        )

    for row_number, row in enumerate(reader, start=2):
        guide = clean_text(row.get("sgRNA"))
        gene = clean_text(row.get("Gene"))
        sequence = clean_text(row.get("sequence")).upper()
        category = clean_text(row.get("category"))

        if not guide:
            raise SystemExit(f"Missing sgRNA ID at library row {row_number}")

        if not gene:
            raise SystemExit(f"Missing target gene for sgRNA {guide}")

        if not sequence:
            raise SystemExit(f"Missing guide sequence for sgRNA {guide}")

        if not VALID_DNA_RE.match(sequence):
            raise SystemExit(f"Invalid guide sequence for sgRNA {guide}: {sequence}")

        if len(sequence) != sgrna_length:
            raise SystemExit(
                f"Guide {guide} has length {len(sequence)}, "
                f"expected SGRNA_LENGTH={sgrna_length}"
            )

        is_negative_control = guide in negative_controls
        is_positive_control_gene = gene in positive_control_genes

        if not category:
            if is_negative_control:
                category = "negative_control"
            else:
                category = "targeting"

        library_rows.append({
            "sgRNA": guide,
            "Gene": gene,
            "sequence": sequence,
            "category": category,
            "is_negative_control": "yes" if is_negative_control else "no",
            "is_positive_control_gene": "yes" if is_positive_control_gene else "no"
        })

if not library_rows:
    raise SystemExit("No sgRNAs found in validated guide library.")

seen_guides = set()
seen_sequences = set()
duplicate_guides = []
duplicate_sequences = []

for row in library_rows:
    guide = row["sgRNA"]
    sequence = row["sequence"]

    if guide in seen_guides:
        duplicate_guides.append(guide)

    if sequence in seen_sequences:
        duplicate_sequences.append(sequence)

    seen_guides.add(guide)
    seen_sequences.add(sequence)

if duplicate_guides:
    raise SystemExit(
        "Duplicate sgRNA IDs in guide library: "
        + ", ".join(sorted(set(duplicate_guides))[:30])
    )

if duplicate_sequences:
    raise SystemExit(
        "Duplicate sgRNA sequences in guide library: "
        + ", ".join(sorted(set(duplicate_sequences))[:30])
    )

missing_negative_controls = sorted(negative_controls - {row["sgRNA"] for row in library_rows})
if missing_negative_controls:
    raise SystemExit(
        "Negative-control sgRNAs missing from guide library: "
        + ", ".join(missing_negative_controls[:30])
    )

missing_positive_control_genes = sorted(
    positive_control_genes - {row["Gene"] for row in library_rows}
)

# MAGeCK count expects a plain library file. Keep no header.
# Columns: sgRNA ID, sequence, target gene.
mageck_library_path = OUTDIR / "mageck_count_library.tsv"
with mageck_library_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    for row in library_rows:
        writer.writerow([row["sgRNA"], row["sequence"], row["Gene"]])

# Headered version is useful for inspection and downstream custom code.
write_tsv(
    OUTDIR / "mageck_count_library_with_header.tsv",
    library_rows,
    [
        "sgRNA",
        "Gene",
        "sequence",
        "category",
        "is_negative_control",
        "is_positive_control_gene"
    ]
)

# A simple sequence lookup table for custom counting/QC nodes.
sequence_manifest_rows = []
for row in library_rows:
    sequence_manifest_rows.append({
        "sequence": row["sequence"],
        "sgRNA": row["sgRNA"],
        "Gene": row["Gene"],
        "category": row["category"]
    })

write_tsv(
    OUTDIR / "library_sequence_manifest.tsv",
    sequence_manifest_rows,
    ["sequence", "sgRNA", "Gene", "category"]
)

category_counts = {}
gene_counts = {}

for row in library_rows:
    category = row["category"] or "unspecified"
    gene = row["Gene"]

    category_counts[category] = category_counts.get(category, 0) + 1
    gene_counts[gene] = gene_counts.get(gene, 0) + 1

gene_coverage_rows = []
for gene, guide_count in sorted(gene_counts.items()):
    gene_coverage_rows.append({
        "Gene": gene,
        "sgRNA_count": guide_count,
        "is_positive_control_gene": "yes" if gene in positive_control_genes else "no"
    })

write_tsv(
    OUTDIR / "gene_coverage_manifest.tsv",
    gene_coverage_rows,
    ["Gene", "sgRNA_count", "is_positive_control_gene"]
)

if negative_controls_path.exists():
    shutil.copyfile(
        negative_controls_path,
        OUTDIR / "negative_control_sgrnas.txt"
    )

if positive_controls_path.exists():
    shutil.copyfile(
        positive_controls_path,
        OUTDIR / "positive_control_essential_genes.txt"
    )

summary = {
    "sgrna_count": len(library_rows),
    "gene_count": len(gene_counts),
    "sgrna_length": sgrna_length,
    "category_counts": category_counts,
    "negative_control_sgrna_count": len(negative_controls),
    "positive_control_gene_count": len(positive_control_genes),
    "missing_positive_control_genes": missing_positive_control_genes,
    "outputs": {
        "mageck_count_library": str(mageck_library_path),
        "mageck_count_library_with_header": str(OUTDIR / "mageck_count_library_with_header.tsv"),
        "library_sequence_manifest": str(OUTDIR / "library_sequence_manifest.tsv"),
        "gene_coverage_manifest": str(OUTDIR / "gene_coverage_manifest.tsv"),
        "negative_control_sgrnas": str(OUTDIR / "negative_control_sgrnas.txt"),
        "positive_control_essential_genes": str(OUTDIR / "positive_control_essential_genes.txt")
    }
}

with (OUTDIR / "mageck_count_library_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

print(f"Prepared MAGeCK count library with {len(library_rows)} sgRNAs.")
print(f"Genes represented: {len(gene_counts)}")
print(f"Negative-control sgRNAs: {len(negative_controls)}")
print(f"Positive-control genes: {len(positive_control_genes)}")
print(f"Outputs written to: {OUTDIR}")