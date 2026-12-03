#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("call_sarscov2_variants")
MPILEUP_DIR = OUTDIR / "mpileup"
LOGS_DIR = OUTDIR / "logs"

for directory in [OUTDIR, MPILEUP_DIR, LOGS_DIR]:
    directory.mkdir(parents=True, exist_ok=True)

VARIANT_CALLS = OUTDIR / "per_sample_variant_calls.tsv"
ALLELE_OBSERVATIONS = OUTDIR / "all_allele_observations.tsv"
TRACKED_MUTATION_CALLS = OUTDIR / "tracked_mutation_calls.tsv"
VARIANT_CALL_SUMMARY = OUTDIR / "variant_call_summary.tsv"
VARIANT_CALL_MANIFEST = OUTDIR / "variant_call_manifest.tsv"
ISSUES_CSV = OUTDIR / "variant_calling_issues.csv"
SUMMARY_JSON = OUTDIR / "call_sarscov2_variants_summary.json"
REPORT_HTML = OUTDIR / "report.html"

MIN_DEPTH = 10
MIN_ALT_COUNT = 3
MIN_ALT_FRACTION = 0.05
MIN_BASE_QUALITY = 20
MIN_MAPPING_QUALITY = 20


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_tsv(path):
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def input_value(inputs, keys, default=None):
    for key in keys:
        if key in inputs:
            value = inputs[key]
            if isinstance(value, dict):
                for nested in ("value", "path", "input", "default"):
                    if nested in value:
                        return value[nested]
                return default
            return value
    return default


def load_reference_fasta_path():
    index_manifest = Path("build_bwa_reference_index/bwa_reference_index_manifest.json")
    if index_manifest.exists():
        with index_manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        value = data.get("reference_fasta")
        if value:
            return Path(value)

    resource_manifest = Path("check_sarscov2_reference_resources/resource_manifest.json")
    if resource_manifest.exists():
        with resource_manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        value = data.get("inputs", {}).get("reference_fasta")
        if value:
            return Path(value)

    input_json = Path("input.json")
    if input_json.exists():
        with input_json.open("r", encoding="utf-8") as fh:
            inputs = json.load(fh)
        return Path(input_value(inputs, ["REFERENCE_FASTA"], "input/reference/NC_045512.2.fasta"))

    return Path("input/reference/NC_045512.2.fasta")


def read_fasta(path):
    records = {}
    name = None
    seq_parts = []

    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq_parts).upper()

                name = line[1:].split(None, 1)[0]
                seq_parts = []
            else:
                if name is None:
                    raise ValueError(f"Sequence data found before FASTA header at line {line_number}")
                seq_parts.append(line)

    if name is not None:
        records[name] = "".join(seq_parts).upper()

    return records


def load_bam_manifest():
    candidates = [
        Path("trim_artic_primers/primer_trimmed_bam_manifest.tsv"),
        Path("filter_aligned_and_unaligned_reads/aligned_bam_manifest.tsv"),
    ]

    for path in candidates:
        rows = read_tsv(path)
        if not rows:
            continue

        out = []
        for row in rows:
            sample = (row.get("sample") or "").strip()
            bam_value = (
                row.get("primer_trimmed_bam")
                or row.get("bam")
                or row.get("filtered_bam")
                or ""
            ).strip()

            if sample and bam_value:
                out.append({
                    "sample": sample,
                    "bam": Path(bam_value),
                    "source_manifest": str(path),
                })

        if out:
            return out

    return []


def parse_mutation_id(mutation_id):
    match = re.match(r"^([ACGTN])([0-9]+)([ACGTN])$", mutation_id or "")
    if not match:
        return None

    return {
        "ref": match.group(1),
        "position": int(match.group(2)),
        "alt": match.group(3),
    }


def load_tracked_mutations():
    tracked = {}

    tracked_sites_path = Path("check_sarscov2_reference_resources/tracked_mutation_sites.tsv")
    for row in read_tsv(tracked_sites_path):
        mutation_id = (row.get("mutation_id") or "").strip()
        parsed = parse_mutation_id(mutation_id)

        position = row.get("position_1based", "")
        try:
            position = int(position)
        except ValueError:
            position = parsed["position"] if parsed else None

        if position is None:
            continue

        tracked[position] = {
            "mutation_id": mutation_id,
            "position": position,
            "ref": parsed["ref"] if parsed else "",
            "alt": parsed["alt"] if parsed else "",
            "label": row.get("label", ""),
            "gene": "",
            "protein_change": "",
            "lineages": set(),
            "signature_weight": "",
        }

    signature_path = Path("check_sarscov2_reference_resources/signature_mutations.tsv")
    if not signature_path.exists():
        signature_path = Path("input/reference/signature_mutations.tsv")

    for row in read_tsv(signature_path):
        mutation_id = (row.get("mutation_id") or "").strip()
        parsed = parse_mutation_id(mutation_id)

        try:
            position = int(row.get("genome_position", ""))
        except ValueError:
            position = parsed["position"] if parsed else None

        if position is None:
            continue

        if position not in tracked:
            tracked[position] = {
                "mutation_id": mutation_id,
                "position": position,
                "ref": (row.get("ref") or (parsed["ref"] if parsed else "")).upper(),
                "alt": (row.get("alt") or (parsed["alt"] if parsed else "")).upper(),
                "label": mutation_id,
                "gene": row.get("gene", ""),
                "protein_change": row.get("protein_change", ""),
                "lineages": set(),
                "signature_weight": row.get("signature_weight", ""),
            }

        tracked[position]["lineages"].add(row.get("lineage", ""))
        if row.get("gene"):
            tracked[position]["gene"] = row.get("gene", "")
        if row.get("protein_change"):
            tracked[position]["protein_change"] = row.get("protein_change", "")
        if row.get("signature_weight"):
            tracked[position]["signature_weight"] = row.get("signature_weight", "")

    return tracked


def run_command(cmd, log_path):
    result = subprocess.run(cmd, text=True, capture_output=True)

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDOUT:\n")
        log.write(result.stdout)
        log.write("\n\nSTDERR:\n")
        log.write(result.stderr)

    return result


def parse_pileup_bases(ref_base, bases):
    counts = Counter()
    indels = Counter()
    i = 0

    while i < len(bases):
        char = bases[i]

        if char == "^":
            i += 2
            continue

        if char == "$":
            i += 1
            continue

        if char in ".,":

            counts[ref_base.upper()] += 1
            i += 1
            continue

        if char in "ACGTNacgtn":
            counts[char.upper()] += 1
            i += 1
            continue

        if char == "*":
            counts["*"] += 1
            i += 1
            continue

        if char in "+-":
            sign = char
            i += 1
            number_start = i

            while i < len(bases) and bases[i].isdigit():
                i += 1

            if number_start == i:
                continue

            length = int(bases[number_start:i])
            sequence = bases[i:i + length].upper()
            indels[f"{sign}{sequence}"] += 1
            i += length
            continue

        i += 1

    return counts, indels


def call_filter(depth, alt_count, alt_fraction):
    if depth < MIN_DEPTH:
        return "LOW_DEPTH"
    if alt_count < MIN_ALT_COUNT:
        return "LOW_ALT_COUNT"
    if alt_fraction < MIN_ALT_FRACTION:
        return "LOW_ALT_FRACTION"
    return "PASS"


def html_table(rows, fields, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"

    shown = rows[:max_rows]
    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in shown:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    suffix = ""
    if len(rows) > max_rows:
        suffix = f"<p>Showing {max_rows} of {len(rows)} rows.</p>"

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
        + suffix
    )


samtools = shutil.which("samtools")
issues = []

if samtools is None:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "Required executable not found: samtools",
    })

reference_fasta = load_reference_fasta_path()
if not reference_fasta.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(reference_fasta),
        "issue": "Reference FASTA does not exist",
    })

bam_rows = load_bam_manifest()
if not bam_rows:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": "",
        "issue": "No primer-trimmed BAM files found. Expected trim_artic_primers/primer_trimmed_bam_manifest.tsv",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"SARS-CoV-2 variant calling setup failed. See {ISSUES_CSV}")

reference_sequences = read_fasta(reference_fasta)
if not reference_sequences:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(reference_fasta),
        "issue": "Reference FASTA contains no sequences",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"SARS-CoV-2 variant calling setup failed. See {ISSUES_CSV}")

tracked_mutations = load_tracked_mutations()

variant_rows = []
allele_rows = []
tracked_rows = []
summary_rows = []
manifest_rows = []

for bam_info in bam_rows:
    sample = bam_info["sample"]
    bam = bam_info["bam"]

    if not bam.exists():
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(bam),
            "issue": "Input BAM does not exist",
        })
        continue

    mpileup_path = MPILEUP_DIR / f"{sample}.mpileup.tsv"
    log_path = LOGS_DIR / f"{sample}.samtools_mpileup.log"

    cmd = [
        samtools,
        "mpileup",
        "-aa",
        "-A",
        "-B",
        "-d",
        "0",
        "-q",
        str(MIN_MAPPING_QUALITY),
        "-Q",
        str(MIN_BASE_QUALITY),
        "-f",
        str(reference_fasta),
        str(bam),
    ]

    result = run_command(cmd, log_path)

    if result.returncode != 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "file": str(bam),
            "issue": f"samtools mpileup failed. See {log_path}",
        })
        continue

    mpileup_path.write_text(result.stdout, encoding="utf-8")

    sample_position_depth = {}
    sample_alt_calls = 0
    sample_pass_calls = 0
    sample_tracked_passing = 0
    sample_tracked_observed = 0

    observed_by_position_alt = {}

    for raw in result.stdout.splitlines():
        parts = raw.split("\t")
        if len(parts) < 5:
            continue

        contig = parts[0]
        position = int(parts[1])
        ref_base = parts[2].upper()
        reported_depth = int(parts[3])
        pileup_bases = parts[4]

        base_counts, indel_counts = parse_pileup_bases(ref_base, pileup_bases)
        callable_depth = sum(base_counts.get(base, 0) for base in ["A", "C", "G", "T", "N"])
        depth = callable_depth if callable_depth > 0 else reported_depth
        ref_count = base_counts.get(ref_base, 0)

        sample_position_depth[position] = depth

        for alt in ["A", "C", "G", "T", "N"]:
            if alt == ref_base:
                continue

            alt_count = base_counts.get(alt, 0)
            if alt_count == 0:
                continue

            alt_fraction = round(alt_count / depth, 6) if depth else 0.0
            filter_status = call_filter(depth, alt_count, alt_fraction)
            mutation_id = f"{ref_base}{position}{alt}"

            tracked_info = tracked_mutations.get(position, {})
            is_tracked = "yes" if tracked_info else "no"
            is_signature = "yes" if tracked_info.get("lineages") else "no"

            allele_row = {
                "sample": sample,
                "contig": contig,
                "position_1based": position,
                "ref": ref_base,
                "alt": alt,
                "mutation_id": mutation_id,
                "depth": depth,
                "ref_count": ref_count,
                "alt_count": alt_count,
                "alt_fraction": alt_fraction,
                "filter": filter_status,
                "is_tracked_site": is_tracked,
                "is_signature_mutation": is_signature,
                "lineages": ";".join(sorted(x for x in tracked_info.get("lineages", set()) if x)),
                "gene": tracked_info.get("gene", ""),
                "protein_change": tracked_info.get("protein_change", ""),
            }

            allele_rows.append(allele_row)
            observed_by_position_alt[(position, alt)] = allele_row
            sample_alt_calls += 1

            if filter_status == "PASS":
                variant_rows.append(allele_row)
                sample_pass_calls += 1

        for indel, count in sorted(indel_counts.items()):
            alt_fraction = round(count / depth, 6) if depth else 0.0
            allele_rows.append({
                "sample": sample,
                "contig": contig,
                "position_1based": position,
                "ref": ref_base,
                "alt": indel,
                "mutation_id": f"{ref_base}{position}{indel}",
                "depth": depth,
                "ref_count": ref_count,
                "alt_count": count,
                "alt_fraction": alt_fraction,
                "filter": call_filter(depth, count, alt_fraction),
                "is_tracked_site": "no",
                "is_signature_mutation": "no",
                "lineages": "",
                "gene": "",
                "protein_change": "",
            })

    for position, info in sorted(tracked_mutations.items()):
        expected_alt = info.get("alt", "")
        depth = sample_position_depth.get(position, 0)

        observed = observed_by_position_alt.get((position, expected_alt))
        if observed:
            alt_count = observed["alt_count"]
            alt_fraction = observed["alt_fraction"]
            filter_status = observed["filter"]
        else:
            alt_count = 0
            alt_fraction = 0.0
            filter_status = "NO_ALT_OBSERVED" if depth >= MIN_DEPTH else "LOW_DEPTH"

        if alt_count > 0:
            sample_tracked_observed += 1
        if filter_status == "PASS":
            sample_tracked_passing += 1

        tracked_rows.append({
            "sample": sample,
            "position_1based": position,
            "mutation_id": info.get("mutation_id", ""),
            "expected_ref": info.get("ref", ""),
            "expected_alt": expected_alt,
            "depth": depth,
            "alt_count": alt_count,
            "alt_fraction": alt_fraction,
            "filter": filter_status,
            "lineages": ";".join(sorted(x for x in info.get("lineages", set()) if x)),
            "gene": info.get("gene", ""),
            "protein_change": info.get("protein_change", ""),
            "signature_weight": info.get("signature_weight", ""),
        })

    summary_rows.append({
        "sample": sample,
        "bam": str(bam),
        "mpileup": str(mpileup_path),
        "positions_examined": len(sample_position_depth),
        "observed_nonreference_alleles": sample_alt_calls,
        "passing_variant_calls": sample_pass_calls,
        "tracked_mutation_sites": len(tracked_mutations),
        "tracked_mutations_observed": sample_tracked_observed,
        "tracked_mutations_passing": sample_tracked_passing,
    })

    manifest_rows.append({
        "sample": sample,
        "bam": str(bam),
        "mpileup": str(mpileup_path),
        "variant_calls": str(VARIANT_CALLS),
        "tracked_mutation_calls": str(TRACKED_MUTATION_CALLS),
        "log": str(log_path),
    })

write_tsv(
    VARIANT_CALLS,
    variant_rows,
    [
        "sample",
        "contig",
        "position_1based",
        "ref",
        "alt",
        "mutation_id",
        "depth",
        "ref_count",
        "alt_count",
        "alt_fraction",
        "filter",
        "is_tracked_site",
        "is_signature_mutation",
        "lineages",
        "gene",
        "protein_change",
    ],
)

write_tsv(
    ALLELE_OBSERVATIONS,
    allele_rows,
    [
        "sample",
        "contig",
        "position_1based",
        "ref",
        "alt",
        "mutation_id",
        "depth",
        "ref_count",
        "alt_count",
        "alt_fraction",
        "filter",
        "is_tracked_site",
        "is_signature_mutation",
        "lineages",
        "gene",
        "protein_change",
    ],
)

write_tsv(
    TRACKED_MUTATION_CALLS,
    tracked_rows,
    [
        "sample",
        "position_1based",
        "mutation_id",
        "expected_ref",
        "expected_alt",
        "depth",
        "alt_count",
        "alt_fraction",
        "filter",
        "lineages",
        "gene",
        "protein_change",
        "signature_weight",
    ],
)

write_tsv(
    VARIANT_CALL_SUMMARY,
    summary_rows,
    [
        "sample",
        "bam",
        "mpileup",
        "positions_examined",
        "observed_nonreference_alleles",
        "passing_variant_calls",
        "tracked_mutation_sites",
        "tracked_mutations_observed",
        "tracked_mutations_passing",
    ],
)

write_tsv(
    VARIANT_CALL_MANIFEST,
    manifest_rows,
    [
        "sample",
        "bam",
        "mpileup",
        "variant_calls",
        "tracked_mutation_calls",
        "log",
    ],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "sample", "file", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

summary = {
    "status": status,
    "sample_count": len(bam_rows),
    "processed_samples": len(summary_rows),
    "passing_variant_calls": len(variant_rows),
    "observed_nonreference_alleles": len(allele_rows),
    "tracked_mutation_rows": len(tracked_rows),
    "thresholds": {
        "min_depth": MIN_DEPTH,
        "min_alt_count": MIN_ALT_COUNT,
        "min_alt_fraction": MIN_ALT_FRACTION,
        "min_base_quality": MIN_BASE_QUALITY,
        "min_mapping_quality": MIN_MAPPING_QUALITY,
    },
    "samtools": samtools,
    "reference_fasta": str(reference_fasta),
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "per_sample_variant_calls": str(VARIANT_CALLS),
        "all_allele_observations": str(ALLELE_OBSERVATIONS),
        "tracked_mutation_calls": str(TRACKED_MUTATION_CALLS),
        "variant_call_summary": str(VARIANT_CALL_SUMMARY),
        "variant_call_manifest": str(VARIANT_CALL_MANIFEST),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 variant calling</title>
</head>
<body>
  <h1>SARS-CoV-2 variant calling</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Input samples: <code>{len(bam_rows)}</code></li>
    <li>Processed samples: <code>{len(summary_rows)}</code></li>
    <li>Passing variant calls: <code>{len(variant_rows)}</code></li>
    <li>Observed non-reference alleles: <code>{len(allele_rows)}</code></li>
    <li>Tracked mutation rows: <code>{len(tracked_rows)}</code></li>
    <li>Minimum depth: <code>{MIN_DEPTH}</code></li>
    <li>Minimum alternate count: <code>{MIN_ALT_COUNT}</code></li>
    <li>Minimum alternate fraction: <code>{MIN_ALT_FRACTION}</code></li>
  </ul>

  <h2>Variant Call Summary</h2>
  {html_table(summary_rows, ["sample", "positions_examined", "observed_nonreference_alleles", "passing_variant_calls", "tracked_mutations_observed", "tracked_mutations_passing"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="per_sample_variant_calls.tsv">per_sample_variant_calls.tsv</a></li>
    <li><a href="all_allele_observations.tsv">all_allele_observations.tsv</a></li>
    <li><a href="tracked_mutation_calls.tsv">tracked_mutation_calls.tsv</a></li>
    <li><a href="variant_call_summary.tsv">variant_call_summary.tsv</a></li>
    <li><a href="variant_call_manifest.tsv">variant_call_manifest.tsv</a></li>
    <li><a href="variant_calling_issues.csv">variant_calling_issues.csv</a></li>
    <li><a href="call_sarscov2_variants_summary.json">call_sarscov2_variants_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 variant calling complete.")
print(f"Status: {status}")
print(f"Input samples: {len(bam_rows)}")
print(f"Processed samples: {len(summary_rows)}")
print(f"Passing variant calls: {len(variant_rows)}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"SARS-CoV-2 variant calling failed. See {ISSUES_CSV}")