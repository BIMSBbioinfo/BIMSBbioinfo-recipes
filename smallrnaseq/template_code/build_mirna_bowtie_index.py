#!/usr/bin/env python3

import csv
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("build_mirna_bowtie_index")
INDEX_DIR = OUTDIR / "mirna_bowtie_index"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "mirna_index_reference_summary.tsv"
INDEX_FILES_OUT = OUTDIR / "mirna_index_files.tsv"
MANIFEST_OUT = OUTDIR / "mirna_bowtie_index_manifest.json"


def read_reference_manifest():
    path = Path("prepare_mirna_reference") / "mirna_reference_manifest.json"

    if not path.exists():
        return {}

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def read_fasta_summary(fasta_path):
    records = []
    current_id = None
    current_len = 0

    with fasta_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    records.append({
                        "sequence_id": current_id,
                        "length": current_len,
                    })

                current_id = line[1:].split()[0]
                current_len = 0

                if not current_id:
                    raise SystemExit(
                        "Empty FASTA header at line "
                        + str(line_number)
                    )
            else:
                if current_id is None:
                    raise SystemExit(
                        "Sequence before first FASTA header at line "
                        + str(line_number)
                    )

                seq = line.upper().replace("U", "T")
                bad = sorted(set(seq) - set("ACGTN"))

                if bad:
                    raise SystemExit(
                        "Unexpected FASTA bases at line "
                        + str(line_number)
                        + ": "
                        + ",".join(bad)
                    )

                current_len += len(seq)

    if current_id is not None:
        records.append({
            "sequence_id": current_id,
            "length": current_len,
        })

    if not records:
        raise SystemExit("Prepared miRNA FASTA contains no records.")

    empty = [
        row["sequence_id"]
        for row in records
        if row["length"] == 0
    ]

    if empty:
        raise SystemExit(
            "Prepared miRNA FASTA contains empty records: "
            + ", ".join(empty)
        )

    return records


def find_index_files(index_prefix):
    prefix = Path(index_prefix)
    index_dir = prefix.parent
    stem = prefix.name

    files = list(index_dir.glob(stem + "*.ebwt"))
    files += list(index_dir.glob(stem + "*.ebwtl"))

    return sorted(files)


manifest = read_reference_manifest()
outputs = manifest.get("outputs", {})

fasta_path = outputs.get(
    "filtered_fasta",
    "prepare_mirna_reference/mature_mirna_filtered.fa",
)

saf_path = outputs.get(
    "saf",
    "prepare_mirna_reference/mature_mirna_features.saf",
)

fasta_path = Path(fasta_path)
saf_path = Path(saf_path)

if not fasta_path.exists():
    raise SystemExit(
        "Prepared miRNA FASTA does not exist: "
        + str(fasta_path)
    )

if not saf_path.exists():
    raise SystemExit(
        "Prepared miRNA SAF does not exist: "
        + str(saf_path)
    )

bowtie_build = shutil.which("bowtie-build")

if bowtie_build is None:
    raise SystemExit("Required executable not found: bowtie-build")

records = read_fasta_summary(fasta_path)

with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=["sequence_id", "length"],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(records)

index_prefix = INDEX_DIR / "mature_mirna"

cmd = [
    bowtie_build,
    str(fasta_path),
    str(index_prefix),
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True,
)

log_path = LOGS_DIR / "bowtie_build_mirna.log"

with log_path.open("w", encoding="utf-8") as log:
    log.write("COMMAND:\n")
    log.write(" ".join(cmd))
    log.write("\n\nRETURNCODE:\n")
    log.write(str(result.returncode))
    log.write("\n\nSTDOUT:\n")
    log.write(result.stdout)
    log.write("\n\nSTDERR:\n")
    log.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(
        "bowtie-build failed. See log: "
        + str(log_path)
    )

index_files = find_index_files(index_prefix)

if not index_files:
    raise SystemExit(
        "bowtie-build finished but no index files were found."
    )

with INDEX_FILES_OUT.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["index_file"])

    for path in index_files:
        writer.writerow([str(path)])

out_manifest = {
    "input_mirna_fasta": str(fasta_path),
    "input_mirna_saf": str(saf_path),
    "sequence_count": len(records),
    "min_length": min(row["length"] for row in records),
    "max_length": max(row["length"] for row in records),
    "index_dir": str(INDEX_DIR),
    "index_prefix": str(index_prefix),
    "index_file_count": len(index_files),
    "bowtie_build": bowtie_build,
    "log": str(log_path),
    "outputs": {
        "reference_summary": str(SUMMARY_OUT),
        "index_files": str(INDEX_FILES_OUT),
        "index_prefix": str(index_prefix),
        "saf": str(saf_path),
    },
}

with MANIFEST_OUT.open("w", encoding="utf-8") as fh:
    json.dump(out_manifest, fh, indent=2)

print("Built mature miRNA Bowtie index.")
print(f"Sequences indexed: {len(records)}")
print(f"Index prefix: {index_prefix}")
print(f"Outputs written to: {OUTDIR}")