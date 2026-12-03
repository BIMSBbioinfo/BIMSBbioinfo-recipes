#!/usr/bin/env python3

import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("deplete_contaminant_reads")
DEPLETED_DIR = OUTDIR / "depleted_reads"
ALIGNED_DIR = OUTDIR / "contaminant_alignments"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
DEPLETED_DIR.mkdir(parents=True, exist_ok=True)
ALIGNED_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "contaminant_depletion_summary.tsv"
MANIFEST_OUT = OUTDIR / "depleted_fastq_manifest.tsv"
JSON_OUT = OUTDIR / "deplete_contaminant_reads_summary.json"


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


def open_fastq(path):
    path = Path(path)

    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")

    return path.open("r", encoding="utf-8", errors="replace")


def count_fastq_reads(path):
    path = Path(path)

    if not path.exists():
        return 0

    n = 0

    with open_fastq(path) as fh:
        for _ in fh:
            n += 1

    return n // 4


def normalize_bool(value):
    value = str(value or "").strip().lower()

    if value in ("yes", "true", "1", "paired", "pe"):
        return "yes"

    return "no"


def load_trimmed_manifest():
    path = Path("trim_smallrna_reads") / "trimmed_fastq_manifest.tsv"

    if not path.exists():
        raise SystemExit("Trimmed FASTQ manifest not found: " + str(path))

    rows = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Trimmed FASTQ manifest has no header.")

        if "sample" not in reader.fieldnames:
            raise SystemExit("Trimmed manifest needs sample column.")

        if "fastq_1" not in reader.fieldnames:
            raise SystemExit("Trimmed manifest needs fastq_1 column.")

        for row in reader:
            sample = (row.get("sample") or "").strip()
            fastq_1 = (row.get("fastq_1") or "").strip()

            if not sample or not fastq_1:
                continue

            rows.append({
                "sample": sample,
                "condition": (row.get("condition") or "").strip(),
                "batch": (row.get("batch") or "").strip(),
                "fastq_1": fastq_1,
                "fastq_2": (row.get("fastq_2") or "").strip(),
                "paired_end": normalize_bool(row.get("paired_end")),
            })

    if not rows:
        raise SystemExit("Trimmed manifest contains no samples.")

    return rows


def load_index_prefix():
    manifest_path = (
        Path("build_contaminant_index")
        / "contaminant_index_manifest.json"
    )

    if manifest_path.exists():
        with manifest_path.open("r", encoding="utf-8") as fh:
            manifest = json.load(fh)

        prefix = manifest.get("index_prefix")
        if prefix:
            return Path(prefix)

    return (
        Path("build_contaminant_index")
        / "contaminant_index"
        / "contaminants"
    )


def check_index(index_prefix):
    index_prefix = Path(index_prefix)
    index_dir = index_prefix.parent
    stem = index_prefix.name

    files = list(index_dir.glob(stem + "*.ebwt"))
    files += list(index_dir.glob(stem + "*.ebwtl"))

    if not files:
        raise SystemExit(
            "No Bowtie index files found for prefix: "
            + str(index_prefix)
        )


def run_sample(row, bowtie, index_prefix, threads, seed_length):
    sample = row["sample"]

    if row["paired_end"] == "yes":
        raise SystemExit(
            "This node supports single-end small RNA reads only: "
            + sample
        )

    fastq = Path(row["fastq_1"])

    if not fastq.exists():
        raise SystemExit(
            "Trimmed FASTQ does not exist for sample "
            + sample
            + ": "
            + str(fastq)
        )

    depleted_fastq = DEPLETED_DIR / (sample + ".depleted.fastq")
    contaminant_sam = ALIGNED_DIR / (sample + ".contaminants.sam")
    log_path = LOGS_DIR / (sample + ".bowtie_contaminants.log")

    cmd = [
        bowtie,
        "-q",
        "-S",
        "-v",
        "1",
        "-l",
        str(seed_length),
        "-k",
        "1",
        "--best",
        "-p",
        str(threads),
        "--un",
        str(depleted_fastq),
        str(index_prefix),
        str(fastq),
        str(contaminant_sam),
    ]

    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nRETURNCODE:\n")
        log.write(str(result.returncode))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    input_reads = count_fastq_reads(fastq)

    output_exists = depleted_fastq.exists()

    if not output_exists:
        status = "failed"
        depleted_reads = 0
    else:
        status = "passed"
        depleted_reads = count_fastq_reads(depleted_fastq)

    contaminant_reads = input_reads - depleted_reads

    contaminant_percent = ""
    retained_percent = ""

    if input_reads:
        contaminant_percent = round(contaminant_reads / input_reads * 100, 4)
        retained_percent = round(depleted_reads / input_reads * 100, 4)

    summary = {
        "sample": sample,
        "input_fastq": str(fastq),
        "depleted_fastq": str(depleted_fastq),
        "contaminant_sam": str(contaminant_sam),
        "input_reads": input_reads,
        "depleted_reads": depleted_reads,
        "contaminant_reads": contaminant_reads,
        "contaminant_percent": contaminant_percent,
        "retained_percent": retained_percent,
        "bowtie_returncode": result.returncode,
        "status": status,
        "log": str(log_path),
    }

    manifest = {
        "sample": sample,
        "condition": row.get("condition", ""),
        "batch": row.get("batch", ""),
        "fastq_1": str(depleted_fastq),
        "fastq_2": "",
        "paired_end": "no",
    }

    return summary, manifest


inputs = read_input_json()

threads = int(get_input_value(inputs, "THREADS", 2))
if threads < 1:
    threads = 1

min_length = int(get_input_value(inputs, "MIN_LENGTH", 15))
seed_length = int(get_input_value(inputs, "BOWTIE_SEED_LENGTH", min_length))

if seed_length < 5:
    seed_length = 5

if seed_length > min_length:
    seed_length = min_length

bowtie = shutil.which("bowtie")
if bowtie is None:
    raise SystemExit("Required executable not found: bowtie")

index_prefix = load_index_prefix()
check_index(index_prefix)

rows = load_trimmed_manifest()

summary_rows = []
manifest_rows = []
failed = []

for row in rows:
    summary, manifest = run_sample(
        row=row,
        bowtie=bowtie,
        index_prefix=index_prefix,
        threads=threads,
        seed_length=seed_length,
    )

    summary_rows.append(summary)
    manifest_rows.append(manifest)

    if summary["status"] != "passed":
        failed.append(row["sample"])

with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "sample",
        "input_fastq",
        "depleted_fastq",
        "contaminant_sam",
        "input_reads",
        "depleted_reads",
        "contaminant_reads",
        "contaminant_percent",
        "retained_percent",
        "bowtie_returncode",
        "status",
        "log",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

with MANIFEST_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "sample",
        "condition",
        "batch",
        "fastq_1",
        "fastq_2",
        "paired_end",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

total_input = sum(row["input_reads"] for row in summary_rows)
total_depleted = sum(row["depleted_reads"] for row in summary_rows)
total_contaminant = sum(row["contaminant_reads"] for row in summary_rows)

summary_json = {
    "sample_count": len(summary_rows),
    "threads": threads,
    "bowtie_seed_length": seed_length,
    "bowtie": bowtie,
    "contaminant_index_prefix": str(index_prefix),
    "total_input_reads": total_input,
    "total_depleted_reads": total_depleted,
    "total_contaminant_reads": total_contaminant,
    "failed_samples": failed,
    "outputs": {
        "depleted_fastq_manifest": str(MANIFEST_OUT),
        "depletion_summary": str(SUMMARY_OUT),
        "depleted_reads_dir": str(DEPLETED_DIR),
        "contaminant_alignments_dir": str(ALIGNED_DIR),
        "logs_dir": str(LOGS_DIR),
    },
}

with JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

if failed:
    raise SystemExit(
        "Contaminant depletion failed for samples: "
        + ", ".join(failed)
        + ". Check logs in "
        + str(LOGS_DIR)
    )

print("Depleted contaminant reads.")
print(f"Samples: {len(summary_rows)}")
print(f"Input reads: {total_input}")
print(f"Contaminant reads: {total_contaminant}")
print(f"Retained reads: {total_depleted}")
print(f"Outputs written to: {OUTDIR}")