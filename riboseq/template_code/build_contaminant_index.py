#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path


OUTDIR = Path("build_contaminant_index")
INDEX_DIR = OUTDIR / "contaminant_index"
LOGS_DIR = OUTDIR / "logs"

PREPARE_DIR = Path("prepare_contaminant_references")
COMBINED_FASTA = PREPARE_DIR / "combined_contaminants.fa"
STATUS_JSON = PREPARE_DIR / "contaminant_reference_status.json"

INDEX_PREFIX = INDEX_DIR / "contaminants"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


def find_executable(name):
    found = shutil.which(name)
    if found:
        return found

    executable_dir = Path(sys.executable).parent
    candidate = executable_dir / name
    if candidate.exists() and candidate.is_file():
        return str(candidate)

    return None


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_skip_outputs(reason):
    index_files_path = OUTDIR / "index_files.tsv"
    manifest_path = OUTDIR / "contaminant_index_manifest.json"
    status_path = OUTDIR / "contaminant_index_status.json"

    write_tsv(
        index_files_path,
        [],
        ["index_file"]
    )

    manifest = {
        "contaminant_index_available": False,
        "skip_contaminant_depletion": True,
        "reason": reason,
        "combined_fasta": str(COMBINED_FASTA),
        "index_prefix": str(INDEX_PREFIX),
        "index_files": [],
        "index_files_tsv": str(index_files_path),
        "log": ""
    }

    with manifest_path.open("w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    with status_path.open("w", encoding="utf-8") as fh:
        json.dump({
            "status": "SKIPPED",
            "reason": reason,
            "skip_contaminant_depletion": True
        }, fh, indent=2)

    print("Contaminant index build skipped.")
    print(reason)
    print(f"Outputs written to: {OUTDIR}")


status = {}

if STATUS_JSON.exists():
    with STATUS_JSON.open("r", encoding="utf-8") as fh:
        status = json.load(fh)

if status.get("skip_contaminant_depletion", False):
    write_skip_outputs(status.get("reason", "Contaminant reference preparation requested skip."))
    sys.exit(0)

if not COMBINED_FASTA.exists():
    write_skip_outputs(f"Prepared contaminant FASTA not found: {COMBINED_FASTA}")
    sys.exit(0)

if COMBINED_FASTA.stat().st_size == 0:
    write_skip_outputs(f"Prepared contaminant FASTA is empty: {COMBINED_FASTA}")
    sys.exit(0)

bowtie_build = find_executable("bowtie-build")

if bowtie_build is None:
    raise SystemExit("Required executable not found: bowtie-build")

cmd = [
    bowtie_build,
    str(COMBINED_FASTA),
    str(INDEX_PREFIX)
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True
)

log_path = LOGS_DIR / "bowtie_build_contaminants.log"

with log_path.open("w", encoding="utf-8") as log:
    log.write("COMMAND:\n")
    log.write(" ".join(cmd))
    log.write("\n\nSTDOUT:\n")
    log.write(result.stdout)
    log.write("\n\nSTDERR:\n")
    log.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(f"bowtie-build failed. See {log_path}")

index_files = sorted(INDEX_DIR.glob("contaminants*.ebwt")) + sorted(INDEX_DIR.glob("contaminants*.ebwtl"))

if not index_files:
    raise SystemExit("bowtie-build finished but no Bowtie index files were found.")

index_file_rows = [{"index_file": str(path)} for path in index_files]

write_tsv(
    OUTDIR / "index_files.tsv",
    index_file_rows,
    ["index_file"]
)

manifest = {
    "contaminant_index_available": True,
    "skip_contaminant_depletion": False,
    "combined_fasta": str(COMBINED_FASTA),
    "index_dir": str(INDEX_DIR),
    "index_prefix": str(INDEX_PREFIX),
    "index_file_count": len(index_files),
    "index_files": [str(path) for path in index_files],
    "index_files_tsv": str(OUTDIR / "index_files.tsv"),
    "bowtie_build": bowtie_build,
    "log": str(log_path)
}

with (OUTDIR / "contaminant_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

with (OUTDIR / "contaminant_index_status.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "skip_contaminant_depletion": False,
        "index_prefix": str(INDEX_PREFIX),
        "index_file_count": len(index_files)
    }, fh, indent=2)

print("Contaminant Bowtie index built successfully.")
print(f"Index prefix: {INDEX_PREFIX}")
print(f"Index files: {len(index_files)}")
print(f"Outputs written to: {OUTDIR}")