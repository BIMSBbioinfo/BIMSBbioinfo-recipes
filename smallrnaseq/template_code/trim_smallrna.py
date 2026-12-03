#!/usr/bin/env python3

import csv
import gzip
import json
import shlex
import shutil
import subprocess
from pathlib import Path


OUTDIR = Path("trim_smallrna_reads")
TRIMMED_DIR = OUTDIR / "trimmed_reads"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
TRIMMED_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_OUT = OUTDIR / "trimmed_fastq_manifest.tsv"
SUMMARY_OUT = OUTDIR / "trimming_summary.tsv"
JSON_OUT = OUTDIR / "trim_smallrna_reads_summary.json"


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


def open_fastq_text(path):
    path = Path(path)

    if str(path).endswith(".gz"):
        return gzip.open(
            path,
            "rt",
            encoding="utf-8",
            errors="replace",
        )

    return path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    )


def count_fastq_reads(path):
    path = Path(path)

    if not path.exists():
        return 0

    line_count = 0

    with open_fastq_text(path) as fh:
        for _ in fh:
            line_count += 1

    return line_count // 4


def normalize_bool(value):
    value = str(value or "").strip().lower()

    if value in ("yes", "true", "1", "paired", "pe"):
        return "yes"

    return "no"


def detect_delimiter(path):
    suffix = Path(path).suffix.lower()

    if suffix in (".tsv", ".txt"):
        return "\t"

    return ","


def first_existing_column(fieldnames, candidates):
    for candidate in candidates:
        if candidate in fieldnames:
            return candidate

    return None


def resolve_path(raw_path, reads_dir):
    raw_path = str(raw_path or "").strip()

    if not raw_path:
        return ""

    path = Path(raw_path)

    if path.exists():
        return str(path)

    candidate = Path(reads_dir) / path.name

    if candidate.exists():
        return str(candidate)

    return raw_path


def load_manifest_from_prepared():
    path = Path(
        "prepare_sample_metadata_and_design"
    ) / "sample_fastq_manifest.tsv"

    if not path.exists():
        return None

    rows = []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if reader.fieldnames is None:
            return None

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
        return None

    return rows


def load_manifest_from_sample_sheet(inputs):
    sample_sheet = Path(
        get_input_value(
            inputs,
            "SAMPLE_SHEET",
            "input/sample_sheet.csv",
        )
    )

    reads_dir = Path(
        get_input_value(
            inputs,
            "READS_DIR",
            "input/reads",
        )
    )

    if not sample_sheet.exists():
        raise SystemExit(
            "Sample sheet does not exist: "
            + str(sample_sheet)
        )

    delimiter = detect_delimiter(sample_sheet)
    rows = []

    with sample_sheet.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)

        if reader.fieldnames is None:
            raise SystemExit("Sample sheet has no header.")

        fields = list(reader.fieldnames)

        sample_col = first_existing_column(
            fields,
            ["sample", "name", "sample_id"],
        )

        condition_col = first_existing_column(
            fields,
            ["condition", "sample_type", "group"],
        )

        batch_col = first_existing_column(
            fields,
            ["batch", "batch_id", "run"],
        )

        fastq1_col = first_existing_column(
            fields,
            ["fastq_1", "read1", "fastq_path", "fastq", "file"],
        )

        fastq2_col = first_existing_column(
            fields,
            ["fastq_2", "read2"],
        )

        paired_col = first_existing_column(
            fields,
            ["paired_end", "paired", "layout"],
        )

        if sample_col is None:
            raise SystemExit("Sample sheet needs a sample column.")

        if fastq1_col is None:
            raise SystemExit("Sample sheet needs a FASTQ column.")

        for row in reader:
            sample = (row.get(sample_col) or "").strip()
            fastq_1 = (row.get(fastq1_col) or "").strip()

            if not sample or not fastq_1:
                continue

            fastq_2 = ""
            if fastq2_col is not None:
                fastq_2 = (row.get(fastq2_col) or "").strip()

            paired_end = "no"
            if paired_col is not None:
                paired_end = normalize_bool(row.get(paired_col))

            if fastq_2:
                paired_end = "yes"

            condition = ""
            if condition_col is not None:
                condition = (row.get(condition_col) or "").strip()

            batch = ""
            if batch_col is not None:
                batch = (row.get(batch_col) or "").strip()

            rows.append({
                "sample": sample,
                "condition": condition,
                "batch": batch,
                "fastq_1": resolve_path(fastq_1, reads_dir),
                "fastq_2": resolve_path(fastq_2, reads_dir),
                "paired_end": paired_end,
            })

    if not rows:
        raise SystemExit("No FASTQ rows found in sample sheet.")

    return rows


def get_cutadapt_command(inputs):
    custom = str(
        get_input_value(inputs, "CUTADAPT_COMMAND", "") or ""
    ).strip()

    if custom:
        return shlex.split(custom)

    direct = shutil.which("cutadapt")

    if direct:
        return [direct]

    conda_exe = shutil.which("conda")
    env_name = str(
        get_input_value(inputs, "CUTADAPT_ENV", "smallrna-tools")
        or "smallrna-tools"
    ).strip()

    if conda_exe:
        return [
            conda_exe,
            "run",
            "-n",
            env_name,
            "cutadapt",
        ]

    raise SystemExit(
        "cutadapt was not found. "
        "Install it or set CUTADAPT_COMMAND."
    )


def run_cutadapt(row, cutadapt_cmd, settings):
    sample = row["sample"]
    paired = row["paired_end"] == "yes"

    fastq_1 = Path(row["fastq_1"])
    fastq_2 = Path(row["fastq_2"]) if row["fastq_2"] else None

    if not fastq_1.exists():
        raise SystemExit(
            "FASTQ file does not exist for sample "
            + sample
            + ": "
            + str(fastq_1)
        )

    if paired and (fastq_2 is None or not fastq_2.exists()):
        raise SystemExit(
            "Paired-end sample lacks read2 FASTQ: "
            + sample
        )

    out_r1 = TRIMMED_DIR / (sample + ".trimmed.fastq")
    out_r2 = ""

    cmd = list(cutadapt_cmd)
    cmd.extend([
        "-a",
        settings["adapter"],
        "-q",
        str(settings["quality_cutoff"]),
        "-m",
        str(settings["min_length"]),
        "-M",
        str(settings["max_length"]),
        "--cores",
        str(settings["threads"]),
        "-o",
        str(out_r1),
    ])

    if paired:
        out_r2 = TRIMMED_DIR / (sample + ".R2.trimmed.fastq")
        cmd.extend([
            "-A",
            settings["adapter"],
            "-p",
            str(out_r2),
            str(fastq_1),
            str(fastq_2),
        ])
    else:
        cmd.append(str(fastq_1))

    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True,
    )

    log_path = LOGS_DIR / (sample + ".cutadapt.log")

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    input_reads = count_fastq_reads(fastq_1)
    trimmed_reads = count_fastq_reads(out_r1)

    status = "passed"
    if result.returncode != 0:
        status = "failed"

    retained_percent = ""
    if input_reads:
        retained_percent = round(
            trimmed_reads / input_reads * 100,
            4,
        )

    summary = {
        "sample": sample,
        "input_fastq_1": str(fastq_1),
        "input_fastq_2": str(fastq_2) if fastq_2 else "",
        "trimmed_fastq_1": str(out_r1),
        "trimmed_fastq_2": str(out_r2) if out_r2 else "",
        "paired_end": row["paired_end"],
        "input_reads": input_reads,
        "trimmed_reads": trimmed_reads,
        "retained_percent": retained_percent,
        "returncode": result.returncode,
        "status": status,
        "log": str(log_path),
    }

    manifest = {
        "sample": sample,
        "condition": row.get("condition", ""),
        "batch": row.get("batch", ""),
        "fastq_1": str(out_r1),
        "fastq_2": str(out_r2) if out_r2 else "",
        "paired_end": row["paired_end"],
    }

    return summary, manifest


inputs = read_input_json()

settings = {
    "adapter": str(
        get_input_value(
            inputs,
            "ADAPTER_SEQUENCE",
            "TGGAATTCTCGGGTGCCAAGG",
        )
    ).strip().upper(),
    "min_length": int(
        get_input_value(inputs, "MIN_LENGTH", 15)
    ),
    "max_length": int(
        get_input_value(inputs, "MAX_LENGTH", 30)
    ),
    "quality_cutoff": int(
        get_input_value(inputs, "QUALITY_CUTOFF", 20)
    ),
    "threads": int(
        get_input_value(inputs, "THREADS", 2)
    ),
}

if not settings["adapter"]:
    raise SystemExit("ADAPTER_SEQUENCE is empty.")

if settings["min_length"] <= 0:
    raise SystemExit("MIN_LENGTH must be positive.")

if settings["max_length"] < settings["min_length"]:
    raise SystemExit("MAX_LENGTH must be >= MIN_LENGTH.")

manifest = load_manifest_from_prepared()

if manifest is None:
    manifest = load_manifest_from_sample_sheet(inputs)

cutadapt_cmd = get_cutadapt_command(inputs)

summary_rows = []
manifest_rows = []
failed_samples = []

for row in manifest:
    summary, trimmed_manifest = run_cutadapt(
        row,
        cutadapt_cmd,
        settings,
    )

    summary_rows.append(summary)
    manifest_rows.append(trimmed_manifest)

    if summary["status"] != "passed":
        failed_samples.append(row["sample"])

with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as fh:
    fieldnames = [
        "sample",
        "input_fastq_1",
        "input_fastq_2",
        "trimmed_fastq_1",
        "trimmed_fastq_2",
        "paired_end",
        "input_reads",
        "trimmed_reads",
        "retained_percent",
        "returncode",
        "status",
        "log",
    ]
    writer = csv.DictWriter(
        fh,
        fieldnames=fieldnames,
        delimiter="\t",
    )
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
    writer = csv.DictWriter(
        fh,
        fieldnames=fieldnames,
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(manifest_rows)

total_input_reads = sum(
    row["input_reads"]
    for row in summary_rows
)

total_trimmed_reads = sum(
    row["trimmed_reads"]
    for row in summary_rows
)

overall_retained_percent = ""
if total_input_reads:
    overall_retained_percent = round(
        total_trimmed_reads / total_input_reads * 100,
        4,
    )

final_summary = {
    "sample_count": len(summary_rows),
    "adapter_sequence": settings["adapter"],
    "min_length": settings["min_length"],
    "max_length": settings["max_length"],
    "quality_cutoff": settings["quality_cutoff"],
    "threads": settings["threads"],
    "cutadapt_command": cutadapt_cmd,
    "total_input_reads": total_input_reads,
    "total_trimmed_reads": total_trimmed_reads,
    "overall_retained_percent": overall_retained_percent,
    "failed_samples": failed_samples,
    "outputs": {
        "trimmed_fastq_manifest": str(MANIFEST_OUT),
        "trimming_summary": str(SUMMARY_OUT),
        "trimmed_reads_dir": str(TRIMMED_DIR),
        "logs_dir": str(LOGS_DIR),
    },
}

with JSON_OUT.open("w", encoding="utf-8") as fh:
    json.dump(final_summary, fh, indent=2)

if failed_samples:
    raise SystemExit(
        "cutadapt failed for samples: "
        + ", ".join(failed_samples)
    )

print("Trimmed small RNA reads.")
print(f"Samples: {len(summary_rows)}")
print(f"Input reads: {total_input_reads}")
print(f"Trimmed reads: {total_trimmed_reads}")
print(f"Outputs written to: {OUTDIR}")