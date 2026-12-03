#!/usr/bin/env python3

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("build_contaminant_index")
INDEX_DIR = OUTDIR / "contaminant_index"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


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


def read_fasta_summary(fasta_path):
    records = []
    current_name = None
    current_length = 0

    with fasta_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_name is not None:
                    records.append({
                        "sequence_id": current_name,
                        "length": current_length,
                    })

                current_name = line[1:].split()[0]
                current_length = 0

                if not current_name:
                    raise SystemExit(
                        f"FASTA header without sequence name at line {line_number}"
                    )
            else:
                if current_name is None:
                    raise SystemExit(
                        f"FASTA sequence found before first header at line {line_number}"
                    )

                bad_chars = sorted(set(line.upper()) - set("ACGTUNRYKMSWBDHV.-"))
                if bad_chars:
                    raise SystemExit(
                        "Unexpected FASTA characters at line "
                        + str(line_number)
                        + ": "
                        + ",".join(bad_chars)
                    )

                current_length += len(line.replace("-", "").replace(".", ""))

    if current_name is not None:
        records.append({
            "sequence_id": current_name,
            "length": current_length,
        })

    if not records:
        raise SystemExit("Contaminant FASTA contains no records.")

    zero_length = [row["sequence_id"] for row in records if row["length"] == 0]
    if zero_length:
        raise SystemExit(
            "Contaminant FASTA contains empty sequences: "
            + ", ".join(zero_length)
        )

    return records


inputs = read_input_json()

contaminant_fasta = Path(
    get_input_value(
        inputs,
        "CONTAMINANT_FASTA",
        "input/reference/contaminants.fa",
    )
)

if not contaminant_fasta.exists():
    raise SystemExit(
        f"Contaminant FASTA does not exist: {contaminant_fasta}"
    )

bowtie_build = shutil.which("bowtie-build")
if bowtie_build is None:
    raise SystemExit(
        "Required executable not found: bowtie-build"
    )

records = read_fasta_summary(contaminant_fasta)

summary_path = OUTDIR / "contaminant_reference_summary.tsv"
with summary_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["sequence_id", "length"],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(records)

index_prefix = INDEX_DIR / "contaminants"

cmd = [
    bowtie_build,
    str(contaminant_fasta),
    str(index_prefix),
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True,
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
    raise SystemExit(
        f"bowtie-build failed. See log: {log_path}"
    )

index_files = sorted(INDEX_DIR.glob("contaminants*.ebwt"))
index_files += sorted(INDEX_DIR.glob("contaminants*.ebwtl"))

if not index_files:
    raise SystemExit(
        "bowtie-build finished but no Bowtie index files were found."
    )

index_files_path = OUTDIR / "contaminant_index_files.tsv"
with index_files_path.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["index_file"])

    for path in index_files:
        writer.writerow([str(path)])

manifest = {
    "contaminant_fasta": str(contaminant_fasta),
    "sequence_count": len(records),
    "total_bases": sum(row["length"] for row in records),
    "index_dir": str(INDEX_DIR),
    "index_prefix": str(index_prefix),
    "index_file_count": len(index_files),
    "bowtie_build": bowtie_build,
    "log": str(log_path),
    "outputs": {
        "reference_summary": str(summary_path),
        "index_files": str(index_files_path),
    },
}

manifest_path = OUTDIR / "contaminant_index_manifest.json"
with manifest_path.open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

print("Contaminant Bowtie index built successfully.")
print(f"Sequences indexed: {len(records)}")
print(f"Index prefix: {index_prefix}")
print(f"Outputs written to: {OUTDIR}")