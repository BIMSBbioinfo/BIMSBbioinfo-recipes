#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("build_contaminant_index")
INDEX_DIR = OUTDIR / "contaminant_index"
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


def count_fasta_records(path):
    count = 0
    total_bases = 0
    current_seen = False

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                count += 1
                current_seen = True
            elif current_seen:
                total_bases += len(line.replace(" ", ""))

    return count, total_bases


inputs = read_input_json()

contaminant_fasta = Path(
    get_input_value(inputs, "CONTAMINANT_FASTA", "input/reference/contaminants.fa")
)

if not contaminant_fasta.exists():
    raise SystemExit(f"Contaminant FASTA does not exist: {contaminant_fasta}")

bowtie_build = shutil.which("bowtie-build")
if bowtie_build is None:
    raise SystemExit("Required executable not found: bowtie-build")

sequence_count, total_bases = count_fasta_records(contaminant_fasta)

if sequence_count == 0:
    raise SystemExit(f"Contaminant FASTA contains no sequences: {contaminant_fasta}")

if total_bases == 0:
    raise SystemExit(f"Contaminant FASTA contains no sequence bases: {contaminant_fasta}")

reference_copy = OUTDIR / "contaminants.fa"
shutil.copyfile(contaminant_fasta, reference_copy)

index_prefix = INDEX_DIR / "contaminants"

cmd = [
    bowtie_build,
    "-f",
    str(reference_copy),
    str(index_prefix),
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True,
)

log_path = LOG_DIR / "bowtie_build_contaminants.log"
with log_path.open("w", encoding="utf-8") as fh:
    fh.write("COMMAND:\n")
    fh.write(" ".join(cmd))
    fh.write("\n\nSTDOUT:\n")
    fh.write(result.stdout)
    fh.write("\n\nSTDERR:\n")
    fh.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(f"bowtie-build failed. See {log_path}")

index_files = sorted(INDEX_DIR.glob("contaminants*.ebwt"))

if not index_files:
    raise SystemExit("bowtie-build completed but no .ebwt index files were found.")

index_manifest_path = OUTDIR / "index_files.tsv"
with index_manifest_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["index_file"])
    for path in index_files:
        writer.writerow([str(path)])

summary_rows = [
    {"metric": "contaminant_fasta", "value": str(contaminant_fasta)},
    {"metric": "reference_copy", "value": str(reference_copy)},
    {"metric": "sequence_count", "value": sequence_count},
    {"metric": "total_bases", "value": total_bases},
    {"metric": "bowtie_build", "value": bowtie_build},
    {"metric": "index_prefix", "value": str(index_prefix)},
    {"metric": "index_file_count", "value": len(index_files)},
    {"metric": "log", "value": str(log_path)},
]

summary_path = OUTDIR / "contaminant_index_summary.tsv"
with summary_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["metric", "value"], delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

manifest = {
    "status": "PASS",
    "contaminant_fasta": str(contaminant_fasta),
    "reference_copy": str(reference_copy),
    "sequence_count": sequence_count,
    "total_bases": total_bases,
    "bowtie_build": bowtie_build,
    "index_dir": str(INDEX_DIR),
    "index_prefix": str(index_prefix),
    "index_files": [str(path) for path in index_files],
    "index_file_count": len(index_files),
    "log": str(log_path),
    "outputs": {
        "index_files": str(index_manifest_path),
        "summary": str(summary_path),
        "manifest": str(OUTDIR / "contaminant_index_manifest.json"),
    },
}

with (OUTDIR / "contaminant_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Contaminant Bowtie index built successfully.")
print(f"Reference sequences: {sequence_count}")
print(f"Index prefix: {index_prefix}")
print(f"Index files: {len(index_files)}")
print(f"Outputs written to: {OUTDIR}")