#!/usr/bin/env python3
# language: python

import csv
import gzip
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path


OUTDIR = Path("align_riboseq_reads")
DEPLETION_DIR = Path("deplete_rrna_trna_reads")
INDEX_DIR = Path("build_genome_index")

BAM_DIR = OUTDIR / "bam"
RIBO_BAM_DIR = BAM_DIR / "riboseq"
RNASEQ_BAM_DIR = BAM_DIR / "rnaseq"
SAM_DIR = OUTDIR / "sam"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, BAM_DIR, RIBO_BAM_DIR, RNASEQ_BAM_DIR, SAM_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_DEPLETED_MANIFEST = DEPLETION_DIR / "riboseq_depleted_manifest.tsv"
RNASEQ_DEPLETED_MANIFEST = DEPLETION_DIR / "rnaseq_depleted_manifest.tsv"
GENOME_INDEX_MANIFEST = INDEX_DIR / "genome_index_manifest.json"

RIBO_BAM_MANIFEST = OUTDIR / "riboseq_bam_manifest.tsv"
RNASEQ_BAM_MANIFEST = OUTDIR / "rnaseq_bam_manifest.tsv"
ALIGNMENT_SUMMARY = OUTDIR / "alignment_summary.tsv"
ALIGNMENT_JSON = OUTDIR / "alignment_summary.json"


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


def run_command(cmd, log_path, append=False):
    result = subprocess.run(
        cmd,
        text=True,
        capture_output=True
    )

    mode = "a" if append else "w"
    with log_path.open(mode, encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(str(part) for part in cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)
        log.write("\n\nRETURN_CODE:\n")
        log.write(str(result.returncode))
        log.write("\n\n")

    if result.returncode != 0:
        raise SystemExit(f"Command failed. See {log_path}")

    return result


def parse_flagstat(text):
    total = ""
    mapped = ""
    mapped_percent = ""

    for line in text.splitlines():
        total_match = re.match(r"^(\d+)\s+\+\s+\d+\s+in total", line)
        if total_match:
            total = int(total_match.group(1))

        mapped_match = re.match(r"^(\d+)\s+\+\s+\d+\s+mapped\s+\(([^%]+)%", line)
        if mapped_match:
            mapped = int(mapped_match.group(1))
            mapped_percent = float(mapped_match.group(2))

    return total, mapped, mapped_percent


def run_flagstat(samtools, bam_path, log_path):
    cmd = [samtools, "flagstat", str(bam_path)]
    result = run_command(cmd, log_path, append=True)
    return parse_flagstat(result.stdout)


def load_index_manifest():
    if not GENOME_INDEX_MANIFEST.exists():
        raise SystemExit(f"Genome index manifest not found: {GENOME_INDEX_MANIFEST}")

    with GENOME_INDEX_MANIFEST.open("r", encoding="utf-8") as fh:
        manifest = json.load(fh)

    aligner = str(manifest.get("aligner", "")).strip().lower()
    if not aligner:
        raise SystemExit("Genome index manifest does not define an aligner")

    return manifest


def align_with_hisat2(entry, assay, index_manifest, tools, threads, keep_sam):
    sample = entry["sample"]
    fastq = Path(entry["fastq"])

    if not fastq.exists():
        raise SystemExit(f"Depleted FASTQ for sample {sample} does not exist: {fastq}")

    sample_safe = safe_name(sample)
    assay_bam_dir = RIBO_BAM_DIR if assay == "riboseq" else RNASEQ_BAM_DIR

    sam_path = SAM_DIR / f"{sample_safe}.{assay}.sam"
    unsorted_bam = assay_bam_dir / f"{sample_safe}.unsorted.bam"
    sorted_bam = assay_bam_dir / f"{sample_safe}.sorted.bam"
    bai_path = Path(str(sorted_bam) + ".bai")
    log_path = LOGS_DIR / f"{sample_safe}.{assay}.hisat2_alignment.log"

    index_prefix = str(index_manifest.get("index_prefix", "")).strip()
    if not index_prefix:
        raise SystemExit("HISAT2 index prefix is missing from genome index manifest")

    cmd = [
        tools["hisat2"],
        "-x",
        index_prefix,
        "-U",
        str(fastq),
        "-S",
        str(sam_path),
        "-p",
        str(threads)
    ]

    splice_sites = str(index_manifest.get("splice_sites", "")).strip()
    if splice_sites and Path(splice_sites).exists():
        cmd.extend(["--known-splicesite-infile", splice_sites])

    run_command(cmd, log_path)

    run_command(
        [
            tools["samtools"],
            "view",
            "-b",
            "-o",
            str(unsorted_bam),
            str(sam_path)
        ],
        log_path,
        append=True
    )

    run_command(
        [
            tools["samtools"],
            "sort",
            "-@",
            str(threads),
            "-o",
            str(sorted_bam),
            str(unsorted_bam)
        ],
        log_path,
        append=True
    )

    run_command(
        [
            tools["samtools"],
            "index",
            str(sorted_bam)
        ],
        log_path,
        append=True
    )

    if not sorted_bam.exists():
        raise SystemExit(f"Sorted BAM was not created for sample {sample}: {sorted_bam}")

    if not bai_path.exists():
        raise SystemExit(f"BAM index was not created for sample {sample}: {bai_path}")

    flagstat_total, flagstat_mapped, flagstat_mapped_percent = run_flagstat(
        tools["samtools"],
        sorted_bam,
        log_path
    )

    input_reads = count_fastq_reads(fastq)

    if unsorted_bam.exists():
        unsorted_bam.unlink()

    if sam_path.exists() and not keep_sam:
        sam_path.unlink()
        sam_for_manifest = ""
    else:
        sam_for_manifest = str(sam_path)

    return {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "fastq": str(fastq),
        "bam": str(sorted_bam),
        "bai": str(bai_path),
        "sam": sam_for_manifest,
        "aligner": "hisat2",
        "status": "aligned",
        "input_reads": input_reads,
        "flagstat_total": flagstat_total,
        "flagstat_mapped": flagstat_mapped,
        "flagstat_mapped_percent": flagstat_mapped_percent,
        "log": str(log_path)
    }


def align_with_star(entry, assay, index_manifest, tools, threads):
    sample = entry["sample"]
    fastq = Path(entry["fastq"])

    if not fastq.exists():
        raise SystemExit(f"Depleted FASTQ for sample {sample} does not exist: {fastq}")

    sample_safe = safe_name(sample)
    assay_bam_dir = RIBO_BAM_DIR if assay == "riboseq" else RNASEQ_BAM_DIR

    prefix_dir = SAM_DIR / f"{sample_safe}.{assay}.star_"
    sorted_bam_from_star = Path(str(prefix_dir) + "Aligned.sortedByCoord.out.bam")
    sorted_bam = assay_bam_dir / f"{sample_safe}.sorted.bam"
    bai_path = Path(str(sorted_bam) + ".bai")
    log_path = LOGS_DIR / f"{sample_safe}.{assay}.star_alignment.log"

    genome_dir = str(index_manifest.get("index_dir", "")).strip()
    if not genome_dir:
        raise SystemExit("STAR genome index directory is missing from genome index manifest")

    cmd = [
        tools["STAR"],
        "--runThreadN",
        str(threads),
        "--genomeDir",
        genome_dir,
        "--readFilesIn",
        str(fastq),
        "--outFileNamePrefix",
        str(prefix_dir),
        "--outSAMtype",
        "BAM",
        "SortedByCoordinate",
        "--outSAMattributes",
        "Standard"
    ]

    if str(fastq).endswith(".gz"):
        cmd.extend(["--readFilesCommand", "zcat"])

    run_command(cmd, log_path)

    if not sorted_bam_from_star.exists():
        raise SystemExit(f"STAR completed but sorted BAM was not created for sample {sample}")

    shutil.move(str(sorted_bam_from_star), str(sorted_bam))

    run_command(
        [
            tools["samtools"],
            "index",
            str(sorted_bam)
        ],
        log_path,
        append=True
    )

    flagstat_total, flagstat_mapped, flagstat_mapped_percent = run_flagstat(
        tools["samtools"],
        sorted_bam,
        log_path
    )

    input_reads = count_fastq_reads(fastq)

    return {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "fastq": str(fastq),
        "bam": str(sorted_bam),
        "bai": str(bai_path),
        "sam": "",
        "aligner": "star",
        "status": "aligned",
        "input_reads": input_reads,
        "flagstat_total": flagstat_total,
        "flagstat_mapped": flagstat_mapped,
        "flagstat_mapped_percent": flagstat_mapped_percent,
        "log": str(log_path)
    }


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

threads = as_int(get_input_value(inputs, "THREADS", 2), 2)
keep_sam = str(get_input_value(inputs, "KEEP_SAM", "no")).strip().lower() in ("yes", "true", "1")

if threads < 1:
    threads = 1

ribo_entries = read_tsv(RIBO_DEPLETED_MANIFEST, required=True)
rnaseq_entries = read_tsv(RNASEQ_DEPLETED_MANIFEST, required=False)

if not ribo_entries:
    raise SystemExit("No depleted Ribo-seq FASTQ entries found for alignment.")

index_manifest = load_index_manifest()
aligner = str(index_manifest.get("aligner", "")).strip().lower()

samtools = find_executable("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

tools = {"samtools": samtools}

if aligner in ("hisat2", "hisat"):
    hisat2 = find_executable("hisat2")
    if hisat2 is None:
        raise SystemExit("Required executable not found: hisat2")
    tools["hisat2"] = hisat2
elif aligner == "star":
    star = find_executable("STAR")
    if star is None:
        raise SystemExit("Required executable not found: STAR")
    tools["STAR"] = star
else:
    raise SystemExit(f"Unsupported aligner in genome index manifest: {aligner}")

summary_rows = []

for entry in ribo_entries:
    if aligner in ("hisat2", "hisat"):
        summary_rows.append(
            align_with_hisat2(entry, "riboseq", index_manifest, tools, threads, keep_sam)
        )
    else:
        summary_rows.append(
            align_with_star(entry, "riboseq", index_manifest, tools, threads)
        )

for entry in rnaseq_entries:
    if aligner in ("hisat2", "hisat"):
        summary_rows.append(
            align_with_hisat2(entry, "rnaseq", index_manifest, tools, threads, keep_sam)
        )
    else:
        summary_rows.append(
            align_with_star(entry, "rnaseq", index_manifest, tools, threads)
        )

manifest_fields = [
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "fastq",
    "bam",
    "bai",
    "aligner"
]

ribo_manifest_rows = [
    row for row in summary_rows
    if row["assay"] == "riboseq"
]

rnaseq_manifest_rows = [
    row for row in summary_rows
    if row["assay"] == "rnaseq"
]

summary_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "fastq",
    "bam",
    "bai",
    "sam",
    "aligner",
    "status",
    "input_reads",
    "flagstat_total",
    "flagstat_mapped",
    "flagstat_mapped_percent",
    "log"
]

write_tsv(RIBO_BAM_MANIFEST, ribo_manifest_rows, manifest_fields)
write_tsv(RNASEQ_BAM_MANIFEST, rnaseq_manifest_rows, manifest_fields)
write_tsv(ALIGNMENT_SUMMARY, summary_rows, summary_fields)

total_input = sum(int(row["input_reads"]) for row in summary_rows if str(row["input_reads"]) != "")
total_mapped = sum(
    int(row["flagstat_mapped"])
    for row in summary_rows
    if str(row["flagstat_mapped"]) != ""
)

ribo_input = sum(
    int(row["input_reads"])
    for row in summary_rows
    if row["assay"] == "riboseq" and str(row["input_reads"]) != ""
)

ribo_mapped = sum(
    int(row["flagstat_mapped"])
    for row in summary_rows
    if row["assay"] == "riboseq" and str(row["flagstat_mapped"]) != ""
)

rnaseq_input = sum(
    int(row["input_reads"])
    for row in summary_rows
    if row["assay"] == "rnaseq" and str(row["input_reads"]) != ""
)

rnaseq_mapped = sum(
    int(row["flagstat_mapped"])
    for row in summary_rows
    if row["assay"] == "rnaseq" and str(row["flagstat_mapped"]) != ""
)

summary_json = {
    "status": "PASS",
    "aligner": "hisat2" if aligner in ("hisat2", "hisat") else "star",
    "threads": threads,
    "keep_sam": keep_sam,
    "riboseq_sample_count": len(ribo_manifest_rows),
    "rnaseq_sample_count": len(rnaseq_manifest_rows),
    "rnaseq_branch_available": len(rnaseq_manifest_rows) > 0,
    "total_input_reads": total_input,
    "total_mapped_reads": total_mapped,
    "total_mapped_fraction": round(total_mapped / total_input, 6) if total_input else None,
    "riboseq_input_reads": ribo_input,
    "riboseq_mapped_reads": ribo_mapped,
    "riboseq_mapped_fraction": round(ribo_mapped / ribo_input, 6) if ribo_input else None,
    "rnaseq_input_reads": rnaseq_input,
    "rnaseq_mapped_reads": rnaseq_mapped,
    "rnaseq_mapped_fraction": round(rnaseq_mapped / rnaseq_input, 6) if rnaseq_input else None,
    "genome_index_manifest": str(GENOME_INDEX_MANIFEST),
    "outputs": {
        "riboseq_bam_manifest": str(RIBO_BAM_MANIFEST),
        "rnaseq_bam_manifest": str(RNASEQ_BAM_MANIFEST),
        "alignment_summary": str(ALIGNMENT_SUMMARY),
        "bam_dir": str(BAM_DIR),
        "logs_dir": str(LOGS_DIR)
    }
}

with ALIGNMENT_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

print("Ribo-seq genome alignment complete.")
print(f"Aligner: {summary_json['aligner']}")
print(f"Ribo-seq samples: {len(ribo_manifest_rows)}")
print(f"RNA-seq samples: {len(rnaseq_manifest_rows)}")
print(f"Ribo-seq mapped fraction: {summary_json['riboseq_mapped_fraction']}")
print(f"Outputs written to: {OUTDIR}")