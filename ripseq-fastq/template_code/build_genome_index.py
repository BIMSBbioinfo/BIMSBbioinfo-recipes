#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("build_genome_index")
INDEX_DIR = OUTDIR / "hisat2_index"
LOG_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)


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
        raise SystemExit("input.json was not found.")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def open_fasta_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def count_fasta_records(path):
    sequence_count = 0
    total_bases = 0
    seqnames = []
    current = None

    with open_fasta_text(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                current = line[1:].split()[0]
                sequence_count += 1
                seqnames.append(current)
            elif current is not None:
                total_bases += len(line.replace(" ", ""))

    return sequence_count, total_bases, seqnames


def copy_or_decompress_fasta(source, destination):
    if str(source).endswith(".gz"):
        with gzip.open(source, "rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copyfile(source, destination)


inputs = read_input_json()

genome_fasta = Path(get_input_value(inputs, "GENOME_FASTA", "input/reference/genome.fa"))
mapper = str(get_input_value(inputs, "MAPPER", "hisat2")).strip().lower()
threads = int(get_input_value(inputs, "THREADS", 2) or 2)

if mapper != "hisat2":
    raise SystemExit("This node currently supports only MAPPER=hisat2.")

if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

hisat2_build = shutil.which("hisat2-build")
if hisat2_build is None:
    raise SystemExit("Required executable not found: hisat2-build")

sequence_count, total_bases, seqnames = count_fasta_records(genome_fasta)

if sequence_count == 0:
    raise SystemExit(f"Genome FASTA contains no sequences: {genome_fasta}")

if total_bases == 0:
    raise SystemExit(f"Genome FASTA contains no sequence bases: {genome_fasta}")

reference_copy = OUTDIR / "genome.fa"
copy_or_decompress_fasta(genome_fasta, reference_copy)

index_prefix = INDEX_DIR / "genome"

cmd = [
    hisat2_build,
    "-p", str(threads),
    str(reference_copy),
    str(index_prefix),
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True,
)

log_path = LOG_DIR / "hisat2_build.log"
with log_path.open("w", encoding="utf-8") as fh:
    fh.write("COMMAND:\n")
    fh.write(" ".join(cmd))
    fh.write("\n\nSTDOUT:\n")
    fh.write(result.stdout)
    fh.write("\n\nSTDERR:\n")
    fh.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(f"hisat2-build failed. See {log_path}")

index_files = sorted(INDEX_DIR.glob("genome*.ht2")) + sorted(INDEX_DIR.glob("genome*.ht2l"))

if not index_files:
    raise SystemExit("hisat2-build completed but no HISAT2 index files were found.")

index_files_path = OUTDIR / "index_files.tsv"
with index_files_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["index_file"])
    for path in index_files:
        writer.writerow([str(path)])

summary_rows = [
    {"metric": "mapper", "value": mapper},
    {"metric": "genome_fasta", "value": str(genome_fasta)},
    {"metric": "reference_copy", "value": str(reference_copy)},
    {"metric": "sequence_count", "value": sequence_count},
    {"metric": "total_bases", "value": total_bases},
    {"metric": "hisat2_build", "value": hisat2_build},
    {"metric": "threads", "value": threads},
    {"metric": "index_prefix", "value": str(index_prefix)},
    {"metric": "index_file_count", "value": len(index_files)},
    {"metric": "log", "value": str(log_path)},
]

summary_path = OUTDIR / "genome_index_summary.tsv"
with summary_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["metric", "value"], delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

seqnames_path = OUTDIR / "genome_sequences.tsv"
with seqnames_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["seqname"])
    for seqname in seqnames:
        writer.writerow([seqname])

manifest = {
    "status": "PASS",
    "mapper": mapper,
    "genome_fasta": str(genome_fasta),
    "reference_copy": str(reference_copy),
    "sequence_count": sequence_count,
    "total_bases": total_bases,
    "hisat2_build": hisat2_build,
    "threads": threads,
    "index_dir": str(INDEX_DIR),
    "index_prefix": str(index_prefix),
    "index_files": [str(path) for path in index_files],
    "index_file_count": len(index_files),
    "log": str(log_path),
    "outputs": {
        "index_files": str(index_files_path),
        "summary": str(summary_path),
        "genome_sequences": str(seqnames_path),
        "manifest": str(OUTDIR / "genome_index_manifest.json"),
    },
}

with (OUTDIR / "genome_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("HISAT2 genome index built successfully.")
print(f"Reference sequences: {sequence_count}")
print(f"Index prefix: {index_prefix}")
print(f"Index files: {len(index_files)}")
print(f"Outputs written to: {OUTDIR}")