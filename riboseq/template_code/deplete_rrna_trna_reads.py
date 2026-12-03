#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path


OUTDIR = Path("deplete_rrna_trna_reads")
TRIM_DIR = Path("trim_adapter_and_size_select_reads")
INDEX_DIR = Path("build_contaminant_index")

DEPLETED_DIR = OUTDIR / "depleted_reads"
RIBO_DEPLETED_DIR = DEPLETED_DIR / "riboseq"
RNASEQ_DEPLETED_DIR = DEPLETED_DIR / "rnaseq"
ALIGNMENT_DIR = OUTDIR / "contaminant_alignments"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, DEPLETED_DIR, RIBO_DEPLETED_DIR, RNASEQ_DEPLETED_DIR, ALIGNMENT_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_TRIMMED_MANIFEST = TRIM_DIR / "riboseq_trimmed_manifest.tsv"
RNASEQ_TRIMMED_MANIFEST = TRIM_DIR / "rnaseq_trimmed_manifest.tsv"

CONTAMINANT_INDEX_MANIFEST = INDEX_DIR / "contaminant_index_manifest.json"
CONTAMINANT_INDEX_STATUS = INDEX_DIR / "contaminant_index_status.json"

RIBO_DEPLETED_MANIFEST = OUTDIR / "riboseq_depleted_manifest.tsv"
RNASEQ_DEPLETED_MANIFEST = OUTDIR / "rnaseq_depleted_manifest.tsv"
DEPLETION_SUMMARY = OUTDIR / "depletion_summary.tsv"
DEPLETION_JSON = OUTDIR / "depletion_summary.json"


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def as_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        return int(float(str(value).strip()))
    except Exception:
        return default


def find_executable(name):
    found = shutil.which(name)
    if found:
        return found

    executable_dir = Path(sys.executable).parent
    candidate = executable_dir / name
    if candidate.exists() and candidate.is_file():
        return str(candidate)

    return None


def safe_name(value):
    safe = []
    for char in str(value):
        if char.isalnum() or char in ("_", "-", "."):
            safe.append(char)
        else:
            safe.append("_")
    return "".join(safe)


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required manifest not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            if required:
                raise SystemExit(f"Manifest has no header: {path}")
            return rows

        for row in reader:
            if any((value or "").strip() for value in row.values()):
                rows.append({key: (value or "").strip() for key, value in row.items()})

    return rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def open_fastq(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def count_fastq_reads(path):
    path = Path(path)

    if not path.exists():
        return 0

    line_count = 0
    with open_fastq(path) as fh:
        for _ in fh:
            line_count += 1

    return line_count // 4


def count_sam_alignments(path):
    path = Path(path)

    if not path.exists():
        return 0

    count = 0
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("@"):
                continue

            parts = line.rstrip("\n\r").split("\t")
            if len(parts) < 2:
                continue

            try:
                flag = int(parts[1])
            except ValueError:
                continue

            if flag & 4:
                continue

            count += 1

    return count


def load_index_manifest():
    if CONTAMINANT_INDEX_MANIFEST.exists():
        with CONTAMINANT_INDEX_MANIFEST.open("r", encoding="utf-8") as fh:
            return json.load(fh)

    if CONTAMINANT_INDEX_STATUS.exists():
        with CONTAMINANT_INDEX_STATUS.open("r", encoding="utf-8") as fh:
            status = json.load(fh)

        return {
            "contaminant_index_available": not status.get("skip_contaminant_depletion", False),
            "skip_contaminant_depletion": status.get("skip_contaminant_depletion", False),
            "index_prefix": status.get("index_prefix", ""),
            "reason": status.get("reason", "")
        }

    return {
        "contaminant_index_available": False,
        "skip_contaminant_depletion": True,
        "index_prefix": "",
        "reason": "No contaminant index manifest/status file was found."
    }


def copy_forward(entry, assay, reason):
    sample = entry["sample"]
    input_fastq = Path(entry["fastq"])

    if not input_fastq.exists():
        raise SystemExit(f"Trimmed FASTQ for sample {sample} does not exist: {input_fastq}")

    out_dir = RIBO_DEPLETED_DIR if assay == "riboseq" else RNASEQ_DEPLETED_DIR
    out_fastq = out_dir / f"{safe_name(sample)}.depleted.fastq"
    log_path = LOGS_DIR / f"{safe_name(sample)}.{assay}.depletion_skipped.log"

    shutil.copyfile(input_fastq, out_fastq)

    input_reads = count_fastq_reads(input_fastq)
    depleted_reads = count_fastq_reads(out_fastq)

    log_path.write_text(
        "\n".join([
            f"sample\t{sample}",
            f"assay\t{assay}",
            f"status\tskipped",
            f"reason\t{reason}",
            f"input_fastq\t{input_fastq}",
            f"output_fastq\t{out_fastq}",
            f"input_reads\t{input_reads}",
            f"depleted_reads\t{depleted_reads}"
        ]) + "\n",
        encoding="utf-8"
    )

    return {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "input_fastq": str(input_fastq),
        "depleted_fastq": str(out_fastq),
        "contaminant_sam": "",
        "status": "skipped_no_contaminant_index",
        "input_reads": input_reads,
        "depleted_reads": depleted_reads,
        "contaminant_reads": 0,
        "contaminant_fraction": 0,
        "log": str(log_path),
        "reason": reason
    }


def run_depletion(entry, assay, bowtie, index_prefix, threads, mismatches):
    sample = entry["sample"]
    input_fastq = Path(entry["fastq"])

    if not input_fastq.exists():
        raise SystemExit(f"Trimmed FASTQ for sample {sample} does not exist: {input_fastq}")

    out_dir = RIBO_DEPLETED_DIR if assay == "riboseq" else RNASEQ_DEPLETED_DIR
    out_fastq = out_dir / f"{safe_name(sample)}.depleted.fastq"
    sam_path = ALIGNMENT_DIR / f"{safe_name(sample)}.contaminants.sam"
    log_path = LOGS_DIR / f"{safe_name(sample)}.{assay}.bowtie_depletion.log"

    cmd = [
        bowtie,
        "-q",
        "-S",
        "-v",
        str(mismatches),
        "-k",
        "1",
        "--best",
        "-p",
        str(threads),
        "--un",
        str(out_fastq),
        str(index_prefix),
        str(input_fastq),
        str(sam_path)
    ]

    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(str(part) for part in cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    if result.returncode != 0:
        raise SystemExit(f"Contaminant depletion failed for sample {sample}. See {log_path}")

    if not out_fastq.exists():
        raise SystemExit(f"Bowtie completed but depleted FASTQ was not created for sample {sample}: {out_fastq}")

    input_reads = count_fastq_reads(input_fastq)
    depleted_reads = count_fastq_reads(out_fastq)
    contaminant_reads = input_reads - depleted_reads

    if sam_path.exists():
        sam_count = count_sam_alignments(sam_path)
        if sam_count > contaminant_reads:
            contaminant_reads = sam_count

    contaminant_fraction = contaminant_reads / input_reads if input_reads else 0

    return {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "input_fastq": str(input_fastq),
        "depleted_fastq": str(out_fastq),
        "contaminant_sam": str(sam_path),
        "status": "depleted",
        "input_reads": input_reads,
        "depleted_reads": depleted_reads,
        "contaminant_reads": contaminant_reads,
        "contaminant_fraction": round(contaminant_fraction, 6),
        "log": str(log_path),
        "reason": ""
    }


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

threads = as_int(get_input_value(inputs, "THREADS", 2), 2)
mismatches = as_int(get_input_value(inputs, "CONTAMINANT_MISMATCHES", 1), 1)

if threads < 1:
    threads = 1

if mismatches < 0:
    mismatches = 0

ribo_entries = read_tsv(RIBO_TRIMMED_MANIFEST, required=True)
rnaseq_entries = read_tsv(RNASEQ_TRIMMED_MANIFEST, required=False)

if not ribo_entries:
    raise SystemExit("No Ribo-seq trimmed reads found for contaminant depletion.")

index_manifest = load_index_manifest()
skip_depletion = bool(index_manifest.get("skip_contaminant_depletion", False))
index_prefix = str(index_manifest.get("index_prefix", "")).strip()

summary_rows = []

if skip_depletion or not index_prefix:
    reason = index_manifest.get("reason", "Contaminant depletion skipped because no contaminant index is available.")

    for entry in ribo_entries:
        summary_rows.append(copy_forward(entry, "riboseq", reason))

    for entry in rnaseq_entries:
        summary_rows.append(copy_forward(entry, "rnaseq", reason))

else:
    bowtie = find_executable("bowtie")
    if bowtie is None:
        raise SystemExit("Required executable not found: bowtie")

    for entry in ribo_entries:
        summary_rows.append(
            run_depletion(
                entry=entry,
                assay="riboseq",
                bowtie=bowtie,
                index_prefix=index_prefix,
                threads=threads,
                mismatches=mismatches
            )
        )

    for entry in rnaseq_entries:
        summary_rows.append(
            run_depletion(
                entry=entry,
                assay="rnaseq",
                bowtie=bowtie,
                index_prefix=index_prefix,
                threads=threads,
                mismatches=mismatches
            )
        )

manifest_fields = ["sample", "biological_sample", "condition", "replicate", "fastq"]

ribo_manifest_rows = [
    {
        "sample": row["sample"],
        "biological_sample": row["biological_sample"],
        "condition": row["condition"],
        "replicate": row["replicate"],
        "fastq": row["depleted_fastq"]
    }
    for row in summary_rows
    if row["assay"] == "riboseq"
]

rnaseq_manifest_rows = [
    {
        "sample": row["sample"],
        "biological_sample": row["biological_sample"],
        "condition": row["condition"],
        "replicate": row["replicate"],
        "fastq": row["depleted_fastq"]
    }
    for row in summary_rows
    if row["assay"] == "rnaseq"
]

write_tsv(RIBO_DEPLETED_MANIFEST, ribo_manifest_rows, manifest_fields)
write_tsv(RNASEQ_DEPLETED_MANIFEST, rnaseq_manifest_rows, manifest_fields)

summary_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "input_fastq",
    "depleted_fastq",
    "contaminant_sam",
    "status",
    "input_reads",
    "depleted_reads",
    "contaminant_reads",
    "contaminant_fraction",
    "log",
    "reason"
]

write_tsv(DEPLETION_SUMMARY, summary_rows, summary_fields)

total_input = sum(int(row["input_reads"]) for row in summary_rows)
total_depleted = sum(int(row["depleted_reads"]) for row in summary_rows)
total_contaminant = sum(int(row["contaminant_reads"]) for row in summary_rows)

riboseq_input = sum(int(row["input_reads"]) for row in summary_rows if row["assay"] == "riboseq")
riboseq_depleted = sum(int(row["depleted_reads"]) for row in summary_rows if row["assay"] == "riboseq")
rnaseq_input = sum(int(row["input_reads"]) for row in summary_rows if row["assay"] == "rnaseq")
rnaseq_depleted = sum(int(row["depleted_reads"]) for row in summary_rows if row["assay"] == "rnaseq")

summary_json = {
    "status": "SKIPPED" if skip_depletion or not index_prefix else "PASS",
    "contaminant_index_prefix": index_prefix,
    "threads": threads,
    "mismatches": mismatches,
    "riboseq_sample_count": len(ribo_manifest_rows),
    "rnaseq_sample_count": len(rnaseq_manifest_rows),
    "total_input_reads": total_input,
    "total_depleted_reads": total_depleted,
    "total_contaminant_reads": total_contaminant,
    "total_contaminant_fraction": round(total_contaminant / total_input, 6) if total_input else None,
    "riboseq_input_reads": riboseq_input,
    "riboseq_depleted_reads": riboseq_depleted,
    "riboseq_retained_fraction": round(riboseq_depleted / riboseq_input, 6) if riboseq_input else None,
    "rnaseq_input_reads": rnaseq_input,
    "rnaseq_depleted_reads": rnaseq_depleted,
    "rnaseq_retained_fraction": round(rnaseq_depleted / rnaseq_input, 6) if rnaseq_input else None,
    "outputs": {
        "riboseq_depleted_manifest": str(RIBO_DEPLETED_MANIFEST),
        "rnaseq_depleted_manifest": str(RNASEQ_DEPLETED_MANIFEST),
        "depletion_summary": str(DEPLETION_SUMMARY),
        "depleted_reads_dir": str(DEPLETED_DIR),
        "contaminant_alignments_dir": str(ALIGNMENT_DIR),
        "logs_dir": str(LOGS_DIR)
    }
}

with DEPLETION_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

print("rRNA/tRNA contaminant depletion complete.")
print(f"Status: {summary_json['status']}")
print(f"Ribo-seq samples: {len(ribo_manifest_rows)}")
print(f"RNA-seq samples: {len(rnaseq_manifest_rows)}")
print(f"Total input reads: {total_input}")
print(f"Total retained reads: {total_depleted}")
print(f"Outputs written to: {OUTDIR}")