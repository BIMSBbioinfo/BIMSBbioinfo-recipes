#!/usr/bin/env python3

import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("align_reads_to_mirna_reference")
SAM_DIR = OUTDIR / "sam"
UNMAPPED_DIR = OUTDIR / "unmapped_reads"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
SAM_DIR.mkdir(parents=True, exist_ok=True)
UNMAPPED_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "mirna_alignment_summary.tsv"
MANIFEST_OUT = OUTDIR / "mirna_alignment_manifest.tsv"
JSON_OUT = OUTDIR / "align_reads_to_mirna_reference_summary.json"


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


def count_sam_alignments(path):
    path = Path(path)

    if not path.exists():
        return 0

    count = 0

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("@"):
                count += 1

    return count


def normalize_bool(value):
    value = str(value or "").strip().lower()

    if value in ("yes", "true", "1", "paired", "pe"):
        return "yes"

    return "no"


def load_depleted_manifest():
    path = Path("deplete_contaminant_reads") / "depleted_fastq_manifest.tsv"

    if not path.exists():
        raise SystemExit("Depleted FASTQ manifest not found: " + str(path))

    rows = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("Depleted FASTQ manifest has no header.")

        if "sample" not in reader.fieldnames:
            raise SystemExit("Depleted manifest needs sample column.")

        if "fastq_1" not in reader.fieldnames:
            raise SystemExit("Depleted manifest needs fastq_1 column.")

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
        raise SystemExit("Depleted manifest contains no samples.")

    return rows


def load_mirna_index_manifest():
    path = (
        Path("build_mirna_bowtie_index")
        / "mirna_bowtie_index_manifest.json"
    )

    if not path.exists():
        raise SystemExit("miRNA Bowtie index manifest not found: " + str(path))

    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def check_index(prefix):
    prefix = Path(prefix)
    index_dir = prefix.parent
    stem = prefix.name

    files = list(index_dir.glob(stem + "*.ebwt"))
    files += list(index_dir.glob(stem + "*.ebwtl"))

    if not files:
        raise SystemExit(
            "No Bowtie index files found for prefix: "
            + str(prefix)
        )


def run_alignment(row, bowtie, index_prefix, threads, seed_length):
    sample = row["sample"]

    if row["paired_end"] == "yes":
        raise SystemExit(
            "This node supports single-end small RNA reads only: "
            + sample
        )

    fastq = Path(row["fastq_1"])

    if not fastq.exists():
        raise SystemExit(
            "Depleted FASTQ does not exist for sample "
            + sample
            + ": "
            + str(fastq)
        )

    sam_path = SAM_DIR / (sample + ".mirna.sam")
    unmapped_path = UNMAPPED_DIR / (sample + ".mirna_unmapped.fastq")
    log_path = LOGS_DIR / (sample + ".bowtie_mirna.log")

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
        str(unmapped_path),
        str(index_prefix),
        str(fastq),
        str(sam_path),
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
    aligned_reads = count_sam_alignments(sam_path)
    unmapped_reads = count_fastq_reads(unmapped_path)

    status = "passed"
    if not sam_path.exists():
        status = "failed"

    aligned_percent = ""
    unmapped_percent = ""

    if input_reads:
        aligned_percent = round(aligned_reads / input_reads * 100, 4)
        unmapped_percent = round(unmapped_reads / input_reads * 100, 4)

    summary = {
        "sample": sample,
        "input_fastq": str(fastq),
        "sam": str(sam_path),
        "unmapped_fastq": str(unmapped_path),
        "input_reads": input_reads,
        "aligned_reads": aligned_reads,
        "unmapped_reads": unmapped_reads,
        "aligned_percent": aligned_percent,
        "unmapped_percent": unmapped_percent,
        "bowtie_returncode": result.returncode,
        "status": status,
        "log": str(log_path),
    }

    manifest = {
        "sample": sample,
        "condition": row.get("condition", ""),
        "batch": row.get("batch", ""),
        "alignment_file": str(sam_path),
        "alignment_format": "SAM",
        "unmapped_fastq": str(unmapped_path),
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

index_manifest = load_mirna_index_manifest()

index_prefix = index_manifest.get("index_prefix")
if not index_prefix:
    outputs = index_manifest.get("outputs", {})
    index_prefix = outputs.get("index_prefix")

if not index_prefix:
    raise SystemExit("miRNA index prefix missing from manifest.")

check_index(index_prefix)

rows = load_depleted_manifest()

summary_rows = []
manifest_rows = []
failed = []

for row in rows:
    summary, manifest = run_alignment(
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
        "sam",
        "unmapped_fastq",
        "input_reads",
        "aligned_reads",
        "unmapped_reads",
        "aligned_percent",
        "unmapped_percent",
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
        "alignment_file",
        "alignment_format",
        "unmapped_fastq",
        "paired_end",
    ]
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

total_input = sum(row["input_reads"] for row in summary_rows)
total_aligned = sum(row["aligned_reads"] for row in summary_rows)
total_unmapped = sum(row["unmapped_reads"] for row in summary_rows)

summary_json = {
    "sample_count": len(summary_rows),
    "threads": threads,
    "bowtie_seed_length": seed_length,
    "bowtie": bowtie,
    "mirna_index_prefix": str(index_prefix),
    "total_input_reads": total_input,
    "total_aligned_reads": total_aligned,
    "total_unmapped_reads": total_unmapped,
    "failed_samples": failed,
    "outputs": {
        "alignment_manifest": str(MANIFEST_OUT),
        "alignment_summary": str(SUMMARY_OUT),
        "sam_dir": str(SAM_DIR),
        "unmapped_reads_dir": str(UNMAPPED_DIR),
        "logs_dir": str(LOGS_DIR),
    },
}

with JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

if failed:
    raise SystemExit(
        "miRNA alignment failed for samples: "
        + ", ".join(failed)
        + ". Check logs in "
        + str(LOGS_DIR)
    )

print("Aligned reads to mature miRNA reference.")
print(f"Samples: {len(summary_rows)}")
print(f"Input reads: {total_input}")
print(f"Aligned reads: {total_aligned}")
print(f"Unmapped reads: {total_unmapped}")
print(f"Outputs written to: {OUTDIR}")