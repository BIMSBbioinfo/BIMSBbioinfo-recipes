#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("build_bwa_reference_index")
INDEX_DIR = OUTDIR / "bwa_index"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

REFERENCE_COPY = INDEX_DIR / "reference.fasta"
INDEX_PREFIX = INDEX_DIR / "sarscov2_reference"

INDEX_FILES_TSV = OUTDIR / "index_files.tsv"
MANIFEST_JSON = OUTDIR / "bwa_reference_index_manifest.json"
ISSUES_CSV = OUTDIR / "bwa_reference_index_issues.csv"


def input_value(inputs, keys, default=None):
    for key in keys:
        if key in inputs:
            value = inputs[key]
            if isinstance(value, dict):
                for nested in ("value", "path", "input", "default"):
                    if nested in value:
                        return value[nested]
                return default
            return value
    return default


def load_reference_path():
    resource_manifest = Path("check_sarscov2_reference_resources/resource_manifest.json")
    if resource_manifest.exists():
        with resource_manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        inputs = data.get("inputs", {})
        if inputs.get("reference_fasta"):
            return Path(inputs["reference_fasta"])

    input_json = Path("input.json")
    if input_json.exists():
        with input_json.open("r", encoding="utf-8") as fh:
            inputs = json.load(fh)

        return Path(input_value(inputs, ["REFERENCE_FASTA"], "input/reference/NC_045512.2.fasta"))

    return Path("input/reference/NC_045512.2.fasta")


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_fasta_summary(path):
    contig_count = 0
    total_length = 0
    current_length = 0
    current_name = None
    contigs = []

    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current_name is not None:
                    contigs.append({
                        "contig": current_name,
                        "length": current_length,
                    })
                    total_length += current_length

                header = line[1:].strip()
                current_name = header.split(None, 1)[0]
                current_length = 0
                contig_count += 1
            else:
                current_length += len(line)

    if current_name is not None:
        contigs.append({
            "contig": current_name,
            "length": current_length,
        })
        total_length += current_length

    return {
        "contig_count": contig_count,
        "total_length": total_length,
        "contigs": contigs,
    }


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


issues = []

bwa = shutil.which("bwa")
samtools = shutil.which("samtools")

if bwa is None:
    issues.append({
        "severity": "ERROR",
        "resource": "bwa",
        "issue": "Required executable not found: bwa",
    })

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "resource": "samtools",
        "issue": "Required executable not found: samtools",
    })

reference_fasta = load_reference_path()

if not reference_fasta.exists():
    issues.append({
        "severity": "ERROR",
        "resource": "REFERENCE_FASTA",
        "issue": f"Reference FASTA does not exist: {reference_fasta}",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "resource", "issue"])
    raise SystemExit(f"BWA reference index setup failed. See {ISSUES_CSV}")

shutil.copyfile(reference_fasta, REFERENCE_COPY)

fasta_summary = read_fasta_summary(REFERENCE_COPY)
if fasta_summary["contig_count"] == 0:
    issues.append({
        "severity": "ERROR",
        "resource": "REFERENCE_FASTA",
        "issue": "Copied reference FASTA contains no contigs",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "resource", "issue"])
    raise SystemExit(f"BWA reference index setup failed. See {ISSUES_CSV}")

bwa_log = LOGS_DIR / "bwa_index.log"
bwa_cmd = [
    bwa,
    "index",
    "-p",
    str(INDEX_PREFIX),
    str(REFERENCE_COPY),
]

bwa_result = run_command(bwa_cmd, bwa_log)

if bwa_result.returncode != 0:
    issues.append({
        "severity": "ERROR",
        "resource": "bwa index",
        "issue": f"bwa index failed. See {bwa_log}",
    })

faidx_log = LOGS_DIR / "samtools_faidx.log"
faidx_cmd = [
    samtools,
    "faidx",
    str(REFERENCE_COPY),
]

faidx_result = run_command(faidx_cmd, faidx_log)

if faidx_result.returncode != 0:
    issues.append({
        "severity": "ERROR",
        "resource": "samtools faidx",
        "issue": f"samtools faidx failed. See {faidx_log}",
    })

expected_bwa_suffixes = [".amb", ".ann", ".bwt", ".pac", ".sa"]
index_rows = []

for suffix in expected_bwa_suffixes:
    path = Path(str(INDEX_PREFIX) + suffix)
    exists = path.exists()
    index_rows.append({
        "index_type": "bwa",
        "path": str(path),
        "exists": "yes" if exists else "no",
        "size_bytes": path.stat().st_size if exists else "",
    })

    if not exists:
        issues.append({
            "severity": "ERROR",
            "resource": "bwa index",
            "issue": f"Expected BWA index file was not created: {path}",
        })

fai_path = Path(str(REFERENCE_COPY) + ".fai")
index_rows.append({
    "index_type": "samtools_faidx",
    "path": str(fai_path),
    "exists": "yes" if fai_path.exists() else "no",
    "size_bytes": fai_path.stat().st_size if fai_path.exists() else "",
})

if not fai_path.exists():
    issues.append({
        "severity": "ERROR",
        "resource": "samtools faidx",
        "issue": f"Expected FASTA index file was not created: {fai_path}",
    })

write_tsv(
    INDEX_FILES_TSV,
    index_rows,
    ["index_type", "path", "exists", "size_bytes"],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "resource", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

manifest = {
    "status": status,
    "reference_input": str(reference_fasta),
    "reference_fasta": str(REFERENCE_COPY),
    "reference_fasta_index": str(fai_path),
    "bwa_index_prefix": str(INDEX_PREFIX),
    "index_dir": str(INDEX_DIR),
    "bwa": bwa,
    "samtools": samtools,
    "reference_summary": fasta_summary,
    "outputs": {
        "index_files": str(INDEX_FILES_TSV),
        "issues": str(ISSUES_CSV),
        "bwa_log": str(bwa_log),
        "samtools_faidx_log": str(faidx_log),
    },
    "warnings": warning_count,
    "errors": error_count,
}

with MANIFEST_JSON.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("BWA reference index build complete.")
print(f"Status: {status}")
print(f"Reference FASTA: {REFERENCE_COPY}")
print(f"BWA index prefix: {INDEX_PREFIX}")
print(f"Reference contigs: {fasta_summary['contig_count']}")
print(f"Reference length: {fasta_summary['total_length']}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"BWA reference index build failed. See {ISSUES_CSV}")