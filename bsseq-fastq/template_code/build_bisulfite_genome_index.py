#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path

INPUT_JSON = Path("input.json")
REFERENCE_MANIFEST = Path("check_reference_genome/reference_manifest.json")

OUTDIR = Path("build_bisulfite_genome_index")
REFERENCE_DIR = OUTDIR / "bismark_reference"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_json(path):
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def require_executable(name):
    exe = shutil.which(name)
    if exe is None:
        raise SystemExit(f"Required executable not found: {name}")
    return exe


def copy_or_decompress_fasta(source, destination):
    if str(source).lower().endswith(".gz"):
        with gzip.open(source, "rt", encoding="utf-8", errors="replace") as src:
            with destination.open("w", encoding="utf-8") as dst:
                shutil.copyfileobj(src, dst)
    else:
        shutil.copyfile(source, destination)


def count_fasta_contigs(path):
    count = 0
    total_bases = 0
    current_len = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_len:
                    total_bases += current_len
                current_len = 0
                count += 1
            else:
                current_len += len(line)

    if current_len:
        total_bases += current_len

    return count, total_bases


def collect_index_files(reference_dir):
    patterns = [
        "Bisulfite_Genome/**/*.bt2",
        "Bisulfite_Genome/**/*.bt2l",
        "Bisulfite_Genome/**/*.fa",
        "Bisulfite_Genome/**/*.fasta",
    ]

    files = []
    for pattern in patterns:
        files.extend(reference_dir.glob(pattern))

    return sorted(set(path for path in files if path.is_file()))


inputs = read_json(INPUT_JSON)
reference_manifest = read_json(REFERENCE_MANIFEST)

genome_fasta = Path(
    reference_manifest.get(
        "genome_fasta",
        get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"),
    )
)

if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

bismark_genome_preparation = require_executable("bismark_genome_preparation")
bowtie2_build = require_executable("bowtie2-build")

reference_fasta = REFERENCE_DIR / "genome.fa"
copy_or_decompress_fasta(genome_fasta, reference_fasta)

contig_count, total_bases = count_fasta_contigs(reference_fasta)

if contig_count == 0 or total_bases == 0:
    raise SystemExit(f"Prepared FASTA has no usable sequence records: {reference_fasta}")

existing_index_files = collect_index_files(REFERENCE_DIR)

ran_indexing = False
returncode = 0
stdout = ""
stderr = ""

if not existing_index_files:
    cmd = [
        bismark_genome_preparation,
        "--bowtie2",
        str(REFERENCE_DIR),
    ]

    result = subprocess.run(cmd, text=True, capture_output=True)
    ran_indexing = True
    returncode = result.returncode
    stdout = result.stdout
    stderr = result.stderr
else:
    cmd = [
        bismark_genome_preparation,
        "--bowtie2",
        str(REFERENCE_DIR),
    ]
    stdout = "Existing Bismark index files detected; genome preparation was not rerun.\n"
    stderr = ""

log_path = LOGS_DIR / "bismark_genome_preparation.log"
with log_path.open("w", encoding="utf-8") as log:
    log.write("COMMAND:\n")
    log.write(" ".join(cmd))
    log.write("\n\nRAN_INDEXING:\n")
    log.write(str(ran_indexing))
    log.write("\n\nSTDOUT:\n")
    log.write(stdout)
    log.write("\n\nSTDERR:\n")
    log.write(stderr)

if returncode != 0:
    raise SystemExit(f"bismark_genome_preparation failed. See {log_path}")

index_files = collect_index_files(REFERENCE_DIR)

bowtie_index_files = [
    path for path in index_files
    if path.suffix in {".bt2", ".bt2l"}
]

if not bowtie_index_files:
    raise SystemExit(
        "Bismark genome preparation finished but no Bowtie2 index files were found. "
        f"See {log_path}"
    )

index_rows = []
for path in index_files:
    index_rows.append({
        "path": str(path),
        "relative_path": str(path.relative_to(OUTDIR)),
        "size_bytes": path.stat().st_size,
    })

write_tsv(
    OUTDIR / "index_files.tsv",
    index_rows,
    ["path", "relative_path", "size_bytes"],
)

summary_rows = [
    {"metric": "status", "value": "PASS"},
    {"metric": "source_genome_fasta", "value": str(genome_fasta)},
    {"metric": "prepared_reference_fasta", "value": str(reference_fasta)},
    {"metric": "reference_dir", "value": str(REFERENCE_DIR)},
    {"metric": "contigs", "value": contig_count},
    {"metric": "total_bases", "value": total_bases},
    {"metric": "bismark_genome_preparation", "value": bismark_genome_preparation},
    {"metric": "bowtie2_build", "value": bowtie2_build},
    {"metric": "ran_indexing", "value": "yes" if ran_indexing else "no"},
    {"metric": "index_file_count", "value": len(index_files)},
    {"metric": "bowtie2_index_file_count", "value": len(bowtie_index_files)},
    {"metric": "log", "value": str(log_path)},
]

write_tsv(
    OUTDIR / "bisulfite_index_summary.tsv",
    summary_rows,
    ["metric", "value"],
)

manifest = {
    "status": "PASS",
    "source_genome_fasta": str(genome_fasta),
    "prepared_reference_fasta": str(reference_fasta),
    "reference_dir": str(REFERENCE_DIR),
    "bismark_reference_dir": str(REFERENCE_DIR),
    "contig_count": contig_count,
    "total_bases": total_bases,
    "ran_indexing": ran_indexing,
    "bismark_genome_preparation": bismark_genome_preparation,
    "bowtie2_build": bowtie2_build,
    "index_file_count": len(index_files),
    "bowtie2_index_file_count": len(bowtie_index_files),
    "outputs": {
        "index_files": str(OUTDIR / "index_files.tsv"),
        "summary": str(OUTDIR / "bisulfite_index_summary.tsv"),
        "log": str(log_path),
        "reference_dir": str(REFERENCE_DIR),
    },
}

with (OUTDIR / "bisulfite_genome_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Bisulfite genome index built successfully.")
print(f"Reference directory: {REFERENCE_DIR}")
print(f"Contigs: {contig_count}")
print(f"Total bases: {total_bases}")
print(f"Bowtie2 index files: {len(bowtie_index_files)}")
print(f"Outputs written to: {OUTDIR}")