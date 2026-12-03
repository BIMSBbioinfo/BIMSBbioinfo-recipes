#!/usr/bin/env python3

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("inspect_fastq_files")
OUTDIR.mkdir(parents=True, exist_ok=True)


def value_from_input(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ["value", "path", "input", "default"]:
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    path = Path("input.json")
    if not path.exists():
        raise SystemExit("input.json was not found")
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def open_fastq(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def resolve_path(raw_path, reads_dir):
    path = Path(raw_path)
    if path.exists():
        return path
    by_name = Path(reads_dir) / path.name
    if by_name.exists():
        return by_name
    return path


def read_manifest_from_validation():
    path = Path("validate_smallrna_inputs/sample_fastq_manifest.tsv")
    if not path.exists():
        return []

    rows = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            return []

        sample_col = None
        for candidate in ["sample", "name", "sample_id"]:
            if candidate in reader.fieldnames:
                sample_col = candidate
                break

        fastq_col = None
        for candidate in ["fastq", "fastq_1", "read1", "fastq_path", "path"]:
            if candidate in reader.fieldnames:
                fastq_col = candidate
                break

        if sample_col is None or fastq_col is None:
            return []

        for row in reader:
            sample = (row.get(sample_col) or "").strip()
            fastq = (row.get(fastq_col) or "").strip()
            if sample and fastq:
                rows.append({"sample": sample, "fastq": fastq})

    return rows


def read_manifest_from_sample_sheet(inputs):
    sample_sheet = Path(value_from_input(inputs, "SAMPLE_SHEET", "input/sample_sheet.csv"))
    reads_dir = Path(value_from_input(inputs, "READS_DIR", "input/reads"))

    if not sample_sheet.exists():
        raise SystemExit("Sample sheet does not exist: " + str(sample_sheet))

    rows = []
    with sample_sheet.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit("Sample sheet has no header")

        sample_col = None
        for candidate in ["sample", "name", "sample_id"]:
            if candidate in reader.fieldnames:
                sample_col = candidate
                break

        fastq_col = None
        for candidate in ["fastq_1", "read1", "fastq_path", "fastq", "file"]:
            if candidate in reader.fieldnames:
                fastq_col = candidate
                break

        if sample_col is None:
            raise SystemExit("Sample sheet needs a sample/name/sample_id column")
        if fastq_col is None:
            raise SystemExit("Sample sheet needs a FASTQ path column")

        for row in reader:
            sample = (row.get(sample_col) or "").strip()
            fastq = (row.get(fastq_col) or "").strip()
            if sample and fastq:
                path = resolve_path(fastq, reads_dir)
                rows.append({"sample": sample, "fastq": str(path)})

    if not rows:
        raise SystemExit("No FASTQ files found in sample sheet")

    return rows


def empty_result(sample, fastq, issue):
    summary = {
        "sample": sample,
        "fastq": str(fastq),
        "exists": "no",
        "reads": 0,
        "bases": 0,
        "min_length": "",
        "mean_length": "",
        "max_length": "",
        "quality_min_ascii": "",
        "quality_max_ascii": "",
        "adapter_reads": 0,
        "invalid_records": 1,
        "smallrna_like": "failed",
        "status": "failed",
    }
    issue_row = {
        "sample": sample,
        "fastq": str(fastq),
        "record": "NA",
        "issue": issue,
    }
    return summary, [issue_row], [], []


def inspect_one_fastq(sample, fastq, adapter):
    fastq = Path(fastq)
    if not fastq.exists():
        return empty_result(sample, fastq, "FASTQ file does not exist")

    lengths = Counter()
    base_by_position = defaultdict(Counter)
    issues = []
    reads = 0
    bases = 0
    bad_records = 0
    adapter_reads = 0
    quality_min = None
    quality_max = None
    first_lengths = []

    try:
        handle = open_fastq(fastq)
    except Exception as exc:
        return empty_result(sample, fastq, "Could not open FASTQ: " + str(exc))

    with handle:
        record = 0
        while True:
            header = handle.readline()
            if header == "":
                break

            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            record += 1

            if not seq or not plus or not qual:
                bad_records += 1
                issues.append({
                    "sample": sample,
                    "fastq": str(fastq),
                    "record": record,
                    "issue": "Incomplete FASTQ record",
                })
                break

            header = header.rstrip("\r\n")
            seq = seq.rstrip("\r\n").upper()
            plus = plus.rstrip("\r\n")
            qual = qual.rstrip("\r\n")

            if not header.startswith("@"):
                bad_records += 1
                issues.append({
                    "sample": sample,
                    "fastq": str(fastq),
                    "record": record,
                    "issue": "Header does not start with @",
                })

            if not plus.startswith("+"):
                bad_records += 1
                issues.append({
                    "sample": sample,
                    "fastq": str(fastq),
                    "record": record,
                    "issue": "Third line does not start with +",
                })

            if len(seq) != len(qual):
                bad_records += 1
                issues.append({
                    "sample": sample,
                    "fastq": str(fastq),
                    "record": record,
                    "issue": "Sequence and quality lengths differ",
                })

            bad_bases = sorted(set(seq) - set("ACGTN"))
            if bad_bases:
                bad_records += 1
                issues.append({
                    "sample": sample,
                    "fastq": str(fastq),
                    "record": record,
                    "issue": "Unexpected bases: " + ",".join(bad_bases),
                })

            reads += 1
            bases += len(seq)
            lengths[len(seq)] += 1

            if len(first_lengths) < 1000:
                first_lengths.append(len(seq))

            for position, base in enumerate(seq[:40], start=1):
                base_by_position[position][base] += 1

            if qual:
                local_min = min(ord(char) for char in qual)
                local_max = max(ord(char) for char in qual)
                quality_min = local_min if quality_min is None else min(quality_min, local_min)
                quality_max = local_max if quality_max is None else max(quality_max, local_max)

            if adapter and adapter in seq:
                adapter_reads += 1

    if reads == 0:
        bad_records += 1
        issues.append({
            "sample": sample,
            "fastq": str(fastq),
            "record": "NA",
            "issue": "FASTQ file contains no reads",
        })

    smallrna_like = "yes"
    if first_lengths:
        short_count = sum(1 for length in first_lengths if length <= 40)
        short_fraction = short_count / len(first_lengths)
        if short_fraction < 0.5:
            smallrna_like = "warning"
            issues.append({
                "sample": sample,
                "fastq": str(fastq),
                "record": "NA",
                "issue": "Few inspected reads are <= 40 nt",
            })

    status = "passed"
    if bad_records > 0 or reads == 0:
        status = "failed"

    summary = {
        "sample": sample,
        "fastq": str(fastq),
        "exists": "yes",
        "reads": reads,
        "bases": bases,
        "min_length": min(lengths) if lengths else "",
        "mean_length": round(bases / reads, 3) if reads else "",
        "max_length": max(lengths) if lengths else "",
        "quality_min_ascii": quality_min if quality_min is not None else "",
        "quality_max_ascii": quality_max if quality_max is not None else "",
        "adapter_reads": adapter_reads,
        "invalid_records": bad_records,
        "smallrna_like": smallrna_like,
        "status": status,
    }

    length_rows = []
    for length, count in sorted(lengths.items()):
        length_rows.append({
            "sample": sample,
            "fastq": str(fastq),
            "read_length": length,
            "read_count": count,
        })

    base_rows = []
    for position in sorted(base_by_position):
        total = sum(base_by_position[position].values())
        for base in ["A", "C", "G", "T", "N"]:
            count = base_by_position[position].get(base, 0)
            percent = round(count / total * 100, 4) if total else 0
            base_rows.append({
                "sample": sample,
                "fastq": str(fastq),
                "position": position,
                "base": base,
                "count": count,
                "percent": percent,
            })

    return summary, issues, length_rows, base_rows


inputs = read_input_json()
adapter = str(value_from_input(inputs, "ADAPTER_SEQUENCE", "") or "").upper()
adapter = adapter.strip()

manifest = read_manifest_from_validation()
if not manifest:
    manifest = read_manifest_from_sample_sheet(inputs)

summary_rows = []
issue_rows = []
length_rows = []
base_rows = []
seen_samples = set()

for item in manifest:
    sample = item["sample"].strip()
    fastq = item["fastq"].strip()

    if sample in seen_samples:
        issue_rows.append({
            "sample": sample,
            "fastq": fastq,
            "record": "NA",
            "issue": "Duplicate sample in FASTQ manifest",
        })

    seen_samples.add(sample)

    summary, issues, lengths, bases = inspect_one_fastq(sample, fastq, adapter)
    summary_rows.append(summary)
    issue_rows.extend(issues)
    length_rows.extend(lengths)
    base_rows.extend(bases)

summary_fields = [
    "sample",
    "fastq",
    "exists",
    "reads",
    "bases",
    "min_length",
    "mean_length",
    "max_length",
    "quality_min_ascii",
    "quality_max_ascii",
    "adapter_reads",
    "invalid_records",
    "smallrna_like",
    "status",
]

with (OUTDIR / "fastq_summary.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

issue_fields = ["sample", "fastq", "record", "issue"]
with (OUTDIR / "fastq_issues.csv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=issue_fields)
    writer.writeheader()

    if issue_rows:
        writer.writerows(issue_rows)
    else:
        writer.writerow({
            "sample": "",
            "fastq": "",
            "record": "",
            "issue": "No issues found",
        })

length_fields = ["sample", "fastq", "read_length", "read_count"]
with (OUTDIR / "read_length_distribution.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=length_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(length_rows)

base_fields = ["sample", "fastq", "position", "base", "count", "percent"]
with (OUTDIR / "base_composition_by_position.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=base_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(base_rows)

total_reads = sum(int(row["reads"]) for row in summary_rows)
failed = [row["sample"] for row in summary_rows if row["status"] != "passed"]

metadata = {
    "sample_count": len(summary_rows),
    "total_reads": total_reads,
    "failed_samples": failed,
    "adapter_sequence": adapter,
    "outputs": {
        "fastq_summary": str(OUTDIR / "fastq_summary.tsv"),
        "fastq_issues": str(OUTDIR / "fastq_issues.csv"),
        "read_length_distribution": str(OUTDIR / "read_length_distribution.tsv"),
        "base_composition_by_position": str(OUTDIR / "base_composition_by_position.tsv"),
    },
}

with (OUTDIR / "inspect_fastq_summary.json").open("w", encoding="utf-8") as handle:
    json.dump(metadata, handle, indent=2)

if failed:
    message = "FASTQ inspection found failed samples: " + ", ".join(failed)
    raise SystemExit(message)

print("Inspected " + str(len(summary_rows)) + " FASTQ file(s).")
print("Total reads: " + str(total_reads))
print("Outputs written to: " + str(OUTDIR))