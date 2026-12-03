#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
from datetime import datetime
from pathlib import Path


OUTDIR = Path("build_longread_alignment_index")
INDEX_DIR = OUTDIR / "minimap2_index"
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
INDEX_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def get_value(data, key, default=None):
    value = data.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_key_value_table(path):
    path = Path(path)
    values = {}

    if not path.exists():
        return values

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return values

        key_cols = ["name", "key", "variable", "resource", "input"]
        value_cols = ["path", "value", "file", "location"]

        key_col = next((col for col in key_cols if col in reader.fieldnames), None)
        value_col = next((col for col in value_cols if col in reader.fieldnames), None)

        if key_col is None or value_col is None:
            return values

        for row in reader:
            key = (row.get(key_col) or "").strip()
            value = (row.get(value_col) or "").strip()
            if key and value:
                values[key] = value

    return values


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def resolve_genome_fasta():
    annotation_paths = read_key_value_table(
        "check_genome_and_transcript_annotation/annotation_paths.tsv"
    )
    validated_paths = read_key_value_table(
        "validate_longread_fastq_inputs/validated_paths.tsv"
    )
    input_summary = read_json("validate_longread_fastq_inputs/input_summary.json")
    input_json = read_json("input.json")

    candidates = [
        annotation_paths.get("GENOME_FASTA"),
        annotation_paths.get("genome_fasta"),
        annotation_paths.get("genome"),
        validated_paths.get("GENOME_FASTA"),
        validated_paths.get("genome_fasta"),
        get_value(input_summary, "GENOME_FASTA"),
        get_value(input_summary, "genome_fasta"),
        get_value(input_json, "GENOME_FASTA"),
        "input/reference/genome.fa",
    ]

    for candidate in candidates:
        if candidate:
            path = Path(str(candidate))
            if path.exists():
                return path

    return Path(str(candidates[-1]))


def read_alignment_settings():
    input_summary = read_json("validate_longread_fastq_inputs/input_summary.json")
    input_json = read_json("input.json")

    aligner = str(
        get_value(input_summary, "ALIGNER", get_value(input_json, "ALIGNER", "minimap2"))
    ).strip().lower()

    platform = str(
        get_value(input_summary, "PLATFORM", get_value(input_json, "PLATFORM", "nanopore"))
    ).strip().lower()

    read_type = str(
        get_value(input_summary, "READ_TYPE", get_value(input_json, "READ_TYPE", "direct_rna"))
    ).strip().lower()

    return aligner, platform, read_type


def minimap2_preset(platform, read_type):
    if platform in {"pacbio_hifi", "hifi", "ccs"}:
        return ["-ax", "splice:hq"]

    if platform in {"pacbio", "clr"}:
        return ["-ax", "splice"]

    if platform in {"nanopore", "ont"} and read_type in {"direct_rna", "rna"}:
        return ["-ax", "splice", "-uf", "-k14"]

    return ["-ax", "splice"]


def fasta_stats(path):
    sequence_count = 0
    total_bases = 0
    current_length = 0
    lengths = []

    with Path(path).open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if sequence_count > 0:
                    lengths.append(current_length)
                sequence_count += 1
                current_length = 0
            else:
                current_length += len(line)

    if sequence_count > 0:
        lengths.append(current_length)

    total_bases = sum(lengths)
    longest = max(lengths) if lengths else 0

    return {
        "sequence_count": sequence_count,
        "total_bases": total_bases,
        "longest_sequence_bases": longest,
    }


aligner, platform, read_type = read_alignment_settings()

if aligner != "minimap2":
    raise SystemExit(
        "This node builds a minimap2 index. Set ALIGNER to minimap2."
    )

minimap2 = shutil.which("minimap2")
if minimap2 is None:
    raise SystemExit("Required executable not found: minimap2")

genome_fasta = resolve_genome_fasta()
if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

index_path = INDEX_DIR / "genome.mmi"
log_path = LOGS_DIR / "minimap2_index_build.log"

cmd = [
    minimap2,
    "-d",
    str(index_path),
    str(genome_fasta),
]

result = subprocess.run(
    cmd,
    text=True,
    capture_output=True,
)

with log_path.open("w", encoding="utf-8") as log:
    log.write("COMMAND:\n")
    log.write(" ".join(cmd))
    log.write("\n\nSTDOUT:\n")
    log.write(result.stdout)
    log.write("\n\nSTDERR:\n")
    log.write(result.stderr)

if result.returncode != 0:
    raise SystemExit(f"minimap2 index build failed. See {log_path}")

if not index_path.exists() or index_path.stat().st_size == 0:
    raise SystemExit("minimap2 finished but the genome index file was not created.")

preset_args = minimap2_preset(platform, read_type)
stats = fasta_stats(genome_fasta)

manifest = {
    "status": "PASS",
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "aligner": aligner,
    "platform": platform,
    "read_type": read_type,
    "genome_fasta": str(genome_fasta),
    "index_path": str(index_path),
    "index_size_bytes": index_path.stat().st_size,
    "alignment_preset_args": preset_args,
    "minimap2_path": minimap2,
    "log": str(log_path),
    **stats,
}

with (OUTDIR / "alignment_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

write_tsv(
    OUTDIR / "alignment_index_manifest.tsv",
    [
        {
            "aligner": aligner,
            "platform": platform,
            "read_type": read_type,
            "genome_fasta": str(genome_fasta),
            "index_path": str(index_path),
            "index_size_bytes": index_path.stat().st_size,
            "preset_args": " ".join(preset_args),
            "log": str(log_path),
        }
    ],
    [
        "aligner",
        "platform",
        "read_type",
        "genome_fasta",
        "index_path",
        "index_size_bytes",
        "preset_args",
        "log",
    ],
)

write_tsv(
    OUTDIR / "alignment_preset.tsv",
    [
        {
            "setting": "aligner",
            "value": aligner,
        },
        {
            "setting": "platform",
            "value": platform,
        },
        {
            "setting": "read_type",
            "value": read_type,
        },
        {
            "setting": "preset_args",
            "value": " ".join(preset_args),
        },
    ],
    ["setting", "value"],
)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read alignment index</title>
</head>
<body>
  <h1>Long-read alignment index</h1>
  <ul>
    <li>Status: <code>PASS</code></li>
    <li>Aligner: <code>{aligner}</code></li>
    <li>Platform: <code>{platform}</code></li>
    <li>Read type: <code>{read_type}</code></li>
    <li>Genome FASTA: <code>{genome_fasta}</code></li>
    <li>Index: <code>{index_path}</code></li>
    <li>Preset arguments: <code>{" ".join(preset_args)}</code></li>
    <li>Genome sequences: <code>{stats["sequence_count"]}</code></li>
    <li>Total genome bases: <code>{stats["total_bases"]}</code></li>
  </ul>
  <h2>Outputs</h2>
  <ul>
    <li><a href="alignment_index_manifest.json">alignment_index_manifest.json</a></li>
    <li><a href="alignment_index_manifest.tsv">alignment_index_manifest.tsv</a></li>
    <li><a href="alignment_preset.tsv">alignment_preset.tsv</a></li>
    <li><a href="logs/minimap2_index_build.log">minimap2_index_build.log</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("Long-read alignment index built successfully.")
print(f"Genome FASTA: {genome_fasta}")
print(f"Index path: {index_path}")
print(f"Preset args: {' '.join(preset_args)}")
print(f"Outputs written to: {OUTDIR}")