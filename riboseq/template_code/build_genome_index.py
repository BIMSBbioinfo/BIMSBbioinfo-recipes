#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path


OUTDIR = Path("build_genome_index")
LOGS_DIR = OUTDIR / "logs"
HISAT2_INDEX_DIR = OUTDIR / "hisat2_index"
STAR_INDEX_DIR = OUTDIR / "star_index"

CHECK_DIR = Path("check_genome_annotation")
CHECK_SUMMARY = CHECK_DIR / "genome_annotation_summary.json"
REFERENCE_PATHS = CHECK_DIR / "reference_paths.tsv"

INPUT_JSON = Path("input.json")

OUTDIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)
HISAT2_INDEX_DIR.mkdir(parents=True, exist_ok=True)
STAR_INDEX_DIR.mkdir(parents=True, exist_ok=True)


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


def read_reference_paths():
    refs = {}

    if not REFERENCE_PATHS.exists():
        return refs

    with REFERENCE_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return refs

        for row in reader:
            name = (row.get("name") or "").strip()
            path = (row.get("path") or "").strip()
            if name and path:
                refs[name] = path

    return refs


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_command(cmd, log_path):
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
        raise SystemExit(f"Command failed. See {log_path}")

    return result


def build_hisat2_index(genome_fasta, annotation_gtf, threads):
    hisat2_build = find_executable("hisat2-build")
    if hisat2_build is None:
        raise SystemExit("Required executable not found: hisat2-build")

    index_prefix = HISAT2_INDEX_DIR / "genome"

    cmd = [
        hisat2_build,
        "-p",
        str(threads),
        str(genome_fasta),
        str(index_prefix)
    ]

    log_path = LOGS_DIR / "hisat2_build.log"
    run_command(cmd, log_path)

    index_files = sorted(HISAT2_INDEX_DIR.glob("genome*.ht2")) + sorted(HISAT2_INDEX_DIR.glob("genome*.ht2l"))

    if not index_files:
        raise SystemExit("hisat2-build finished but no HISAT2 index files were found.")

    splice_sites_path = OUTDIR / "hisat2_known_splice_sites.txt"
    splice_log_path = LOGS_DIR / "hisat2_extract_splice_sites.log"
    splice_extractor = find_executable("hisat2_extract_splice_sites.py")

    splice_sites_available = False

    if annotation_gtf.exists() and splice_extractor is not None:
        cmd = [
            splice_extractor,
            str(annotation_gtf)
        ]

        result = subprocess.run(
            cmd,
            text=True,
            capture_output=True
        )

        with splice_log_path.open("w", encoding="utf-8") as log:
            log.write("COMMAND:\n")
            log.write(" ".join(str(part) for part in cmd))
            log.write("\n\nSTDOUT:\n")
            log.write(result.stdout)
            log.write("\n\nSTDERR:\n")
            log.write(result.stderr)

        if result.returncode == 0:
            splice_sites_path.write_text(result.stdout, encoding="utf-8")
            splice_sites_available = splice_sites_path.exists() and splice_sites_path.stat().st_size > 0

    return {
        "aligner": "hisat2",
        "index_dir": str(HISAT2_INDEX_DIR),
        "index_prefix": str(index_prefix),
        "index_files": [str(path) for path in index_files],
        "index_file_count": len(index_files),
        "build_log": str(log_path),
        "hisat2_build": hisat2_build,
        "splice_sites": str(splice_sites_path) if splice_sites_available else "",
        "splice_sites_available": splice_sites_available,
        "splice_sites_log": str(splice_log_path) if splice_log_path.exists() else ""
    }


def build_star_index(genome_fasta, annotation_gtf, threads, read_length_max):
    star = find_executable("STAR")
    if star is None:
        raise SystemExit("Required executable not found: STAR")

    sjdb_overhang = max(1, int(read_length_max) - 1)

    cmd = [
        star,
        "--runThreadN",
        str(threads),
        "--runMode",
        "genomeGenerate",
        "--genomeDir",
        str(STAR_INDEX_DIR),
        "--genomeFastaFiles",
        str(genome_fasta),
        "--sjdbOverhang",
        str(sjdb_overhang)
    ]

    if annotation_gtf.exists():
        cmd.extend([
            "--sjdbGTFfile",
            str(annotation_gtf)
        ])

    log_path = LOGS_DIR / "star_genome_generate.log"
    run_command(cmd, log_path)

    expected_files = [
        STAR_INDEX_DIR / "Genome",
        STAR_INDEX_DIR / "SA",
        STAR_INDEX_DIR / "SAindex"
    ]

    index_files = [path for path in expected_files if path.exists()]
    index_files.extend(sorted(STAR_INDEX_DIR.glob("*.tab")))

    if not (STAR_INDEX_DIR / "Genome").exists():
        raise SystemExit("STAR genomeGenerate finished but Genome index file was not found.")

    return {
        "aligner": "star",
        "index_dir": str(STAR_INDEX_DIR),
        "index_prefix": str(STAR_INDEX_DIR),
        "index_files": [str(path) for path in sorted(set(index_files))],
        "index_file_count": len(set(index_files)),
        "build_log": str(log_path),
        "star": star,
        "sjdb_overhang": sjdb_overhang,
        "splice_sites": "",
        "splice_sites_available": False,
        "splice_sites_log": ""
    }


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

if CHECK_SUMMARY.exists():
    with CHECK_SUMMARY.open("r", encoding="utf-8") as fh:
        check_summary = json.load(fh)

    if check_summary.get("status") == "ERROR":
        raise SystemExit(
            "Genome annotation check reported errors. Fix that node before building the genome index."
        )

reference_paths = read_reference_paths()

genome_fasta = Path(
    reference_paths.get(
        "GENOME_FASTA",
        get_input_value(inputs, "GENOME_FASTA", "input/reference/toy_genome.fa")
    )
)

annotation_gtf = Path(
    reference_paths.get(
        "ANNOTATION_GTF",
        get_input_value(inputs, "ANNOTATION_GTF", "input/reference/toy_annotation.gtf")
    )
)

aligner = str(
    get_input_value(
        inputs,
        "ALIGNER",
        get_input_value(inputs, "MAPPER", "hisat2")
    )
).strip().lower()

threads = as_int(get_input_value(inputs, "THREADS", 2), 2)
read_length_max = as_int(get_input_value(inputs, "READ_LENGTH_MAX", 35), 35)

if threads < 1:
    threads = 1

if not genome_fasta.exists():
    raise SystemExit(f"Genome FASTA does not exist: {genome_fasta}")

if not annotation_gtf.exists():
    raise SystemExit(f"Annotation GTF does not exist: {annotation_gtf}")

if aligner in ("hisat2", "hisat"):
    manifest = build_hisat2_index(genome_fasta, annotation_gtf, threads)
elif aligner == "star":
    manifest = build_star_index(genome_fasta, annotation_gtf, threads, read_length_max)
else:
    raise SystemExit(f"Unsupported ALIGNER value: {aligner}. Supported values: hisat2, star")

index_file_rows = [{"index_file": path} for path in manifest["index_files"]]

write_tsv(
    OUTDIR / "index_files.tsv",
    index_file_rows,
    ["index_file"]
)

reference_rows = [
    {"name": "GENOME_FASTA", "path": str(genome_fasta)},
    {"name": "ANNOTATION_GTF", "path": str(annotation_gtf)},
    {"name": "ALIGNER", "path": manifest["aligner"]},
    {"name": "INDEX_PREFIX", "path": manifest["index_prefix"]},
    {"name": "INDEX_DIR", "path": manifest["index_dir"]},
    {"name": "SPLICE_SITES", "path": manifest.get("splice_sites", "")}
]

write_tsv(
    OUTDIR / "genome_index_paths.tsv",
    reference_rows,
    ["name", "path"]
)

manifest.update({
    "genome_fasta": str(genome_fasta),
    "annotation_gtf": str(annotation_gtf),
    "threads": threads,
    "read_length_max": read_length_max,
    "index_files_tsv": str(OUTDIR / "index_files.tsv"),
    "genome_index_paths": str(OUTDIR / "genome_index_paths.tsv")
})

with (OUTDIR / "genome_index_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump(manifest, fh, indent=2)

with (OUTDIR / "genome_index_status.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": "PASS",
        "aligner": manifest["aligner"],
        "index_prefix": manifest["index_prefix"],
        "index_dir": manifest["index_dir"],
        "index_file_count": manifest["index_file_count"],
        "splice_sites_available": manifest.get("splice_sites_available", False)
    }, fh, indent=2)

print("Genome index built successfully.")
print(f"Aligner: {manifest['aligner']}")
print(f"Index prefix: {manifest['index_prefix']}")
print(f"Index files: {manifest['index_file_count']}")
print(f"Outputs written to: {OUTDIR}")