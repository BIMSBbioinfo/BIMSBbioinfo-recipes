#!/usr/bin/env python3
# language: python

import bisect
import csv
import html
import json
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("infer_p_site_offsets")
FILTER_DIR = Path("filter_aligned_reads")
CHECK_DIR = Path("check_genome_annotation")

OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_FILTERED_MANIFEST = FILTER_DIR / "riboseq_filtered_bam_manifest.tsv"
READ_LENGTH_DISTRIBUTION = FILTER_DIR / "aligned_read_length_distribution.tsv"
REFERENCE_PATHS = CHECK_DIR / "reference_paths.tsv"

OFFSET_TABLE = OUTDIR / "p_site_offsets.tsv"
SAMPLE_OFFSET_TABLE = OUTDIR / "sample_p_site_offsets.tsv"
CANDIDATE_SCORES = OUTDIR / "offset_candidate_scores.tsv"
START_PROFILE = OUTDIR / "start_codon_metagene_profile.tsv"
SUMMARY_JSON = OUTDIR / "p_site_offset_summary.json"
REPORT_HTML = OUTDIR / "p_site_offset_report.html"

DEFAULT_P_SITE_OFFSET = 12
DEFAULT_OFFSET_MIN = 8
DEFAULT_OFFSET_MAX = 18
DEFAULT_READ_LENGTH_MIN = 25
DEFAULT_READ_LENGTH_MAX = 35
DEFAULT_START_WINDOW = 30
DEFAULT_NEAR_START_WINDOW = 1
DEFAULT_MAX_ALIGNMENTS_PER_SAMPLE = 2000000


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


def read_tsv(path, required=False):
    rows = []

    if not path.exists():
        if required:
            raise SystemExit(f"Required file not found: {path}")
        return rows

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"File has no header: {path}")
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


def html_table(rows, fieldnames):
    if not rows:
        return "<p>No rows available.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fieldnames)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fieldnames
        )
        body.append(f"<tr>{cells}</tr>")

    return "<table><thead><tr>" + header + "</tr></thead><tbody>" + "".join(body) + "</tbody></table>"


def parse_gtf_attributes(text):
    attrs = {}

    for match in re.finditer(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"', text):
        attrs[match.group(1)] = match.group(2)

    if attrs:
        return attrs

    for item in text.split(";"):
        item = item.strip()
        if not item:
            continue

        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(" ", 1)
        else:
            continue

        attrs[key.strip()] = value.strip().strip('"')

    return attrs


def load_reference_paths():
    refs = {}

    if not REFERENCE_PATHS.exists():
        return refs

    for row in read_tsv(REFERENCE_PATHS, required=False):
        name = row.get("name", "").strip()
        path = row.get("path", "").strip()
        if name and path:
            refs[name] = path

    return refs


def parse_start_codons(gtf_path):
    start_codons = defaultdict(lambda: {"+": [], "-": []})
    total_start_codons = 0
    genes = set()
    transcripts = set()

    if not gtf_path.exists():
        return start_codons, total_start_codons, genes, transcripts

    with gtf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                continue

            seqname, source, feature_type, start_text, end_text, score, strand, frame, attrs_text = parts

            if feature_type != "start_codon":
                continue

            if strand not in ("+", "-"):
                continue

            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError:
                continue

            attrs = parse_gtf_attributes(attrs_text)
            gene_id = attrs.get("gene_id", "")
            transcript_id = attrs.get("transcript_id", "")

            if gene_id:
                genes.add(gene_id)
            if transcript_id:
                transcripts.add(transcript_id)

            start_position = start if strand == "+" else end
            start_codons[seqname][strand].append(start_position)
            total_start_codons += 1

    for seqname in start_codons:
        for strand in ("+", "-"):
            start_codons[seqname][strand] = sorted(set(start_codons[seqname][strand]))

    return start_codons, total_start_codons, genes, transcripts


def nearest_distance(sorted_positions, query_position):
    if not sorted_positions:
        return None

    index = bisect.bisect_left(sorted_positions, query_position)
    candidates = []

    if index < len(sorted_positions):
        candidates.append(sorted_positions[index])

    if index > 0:
        candidates.append(sorted_positions[index - 1])

    if not candidates:
        return None

    nearest = min(candidates, key=lambda pos: abs(pos - query_position))
    return query_position - nearest


def cigar_reference_length(cigar):
    if cigar == "*" or not cigar:
        return 0

    length = 0

    for size_text, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        size = int(size_text)

        if op in ("M", "D", "N", "=", "X"):
            length += size

    return length


def get_read_lengths_from_distribution():
    lengths = set()

    for row in read_tsv(READ_LENGTH_DISTRIBUTION, required=False):
        if row.get("assay") != "riboseq":
            continue

        try:
            length = int(row.get("read_length", ""))
        except ValueError:
            continue

        lengths.add(length)

    return sorted(lengths)


def inspect_bam_for_offsets(
    samtools,
    entry,
    start_codons,
    offset_min,
    offset_max,
    read_length_min,
    read_length_max,
    start_window,
    near_start_window,
    max_alignments
):
    sample = entry["sample"]
    bam_path = Path(entry["bam"])

    if not bam_path.exists():
        raise SystemExit(f"Filtered BAM for sample {sample} does not exist: {bam_path}")

    candidate_scores = defaultdict(lambda: {
        "inspected_alignments": 0,
        "window_hits": 0,
        "near_start_hits": 0,
        "exact_start_hits": 0
    })

    profile_counts = Counter()
    observed_lengths = Counter()
    inspected_alignments = 0
    usable_alignments = 0

    cmd = [samtools, "view", str(bam_path)]

    proc = subprocess.Popen(
        cmd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )

    assert proc.stdout is not None

    for line in proc.stdout:
        if inspected_alignments >= max_alignments:
            break

        parts = line.rstrip("\n\r").split("\t")
        if len(parts) < 11:
            continue

        qname = parts[0]
        flag_text = parts[1]
        seqname = parts[2]
        pos_text = parts[3]
        cigar = parts[5]
        sequence = parts[9]

        try:
            flag = int(flag_text)
            leftmost = int(pos_text)
        except ValueError:
            continue

        if flag & 4:
            continue

        if flag & 256:
            continue

        if flag & 2048:
            continue

        if seqname == "*" or sequence == "*" or cigar == "*":
            continue

        read_length = len(sequence)

        if read_length < read_length_min or read_length > read_length_max:
            continue

        reference_length = cigar_reference_length(cigar)
        if reference_length <= 0:
            continue

        strand = "-" if flag & 16 else "+"
        reference_end = leftmost + reference_length - 1

        if strand == "+":
            five_prime_position = leftmost
        else:
            five_prime_position = reference_end

        start_positions = start_codons.get(seqname, {}).get(strand, [])

        inspected_alignments += 1
        usable_alignments += 1
        observed_lengths[read_length] += 1

        if not start_positions:
            continue

        for offset in range(offset_min, offset_max + 1):
            if strand == "+":
                p_site = five_prime_position + offset
            else:
                p_site = five_prime_position - offset

            distance = nearest_distance(start_positions, p_site)
            key = (sample, read_length, offset)
            candidate_scores[key]["inspected_alignments"] += 1

            if distance is None:
                continue

            if abs(distance) <= start_window:
                candidate_scores[key]["window_hits"] += 1
                profile_counts[(sample, read_length, offset, distance)] += 1

                if abs(distance) <= near_start_window:
                    candidate_scores[key]["near_start_hits"] += 1

                if distance == 0:
                    candidate_scores[key]["exact_start_hits"] += 1

    if proc.stdout:
        proc.stdout.close()

    stderr = proc.stderr.read() if proc.stderr else ""
    return_code = proc.wait()

    if return_code != 0:
        raise SystemExit(f"samtools view failed while inferring offsets for {sample}: {stderr}")

    return candidate_scores, profile_counts, observed_lengths, inspected_alignments, usable_alignments


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

default_offset = as_int(get_input_value(inputs, "P_SITE_OFFSET", DEFAULT_P_SITE_OFFSET), DEFAULT_P_SITE_OFFSET)
offset_min = as_int(get_input_value(inputs, "P_SITE_OFFSET_MIN", DEFAULT_OFFSET_MIN), DEFAULT_OFFSET_MIN)
offset_max = as_int(get_input_value(inputs, "P_SITE_OFFSET_MAX", DEFAULT_OFFSET_MAX), DEFAULT_OFFSET_MAX)
read_length_min = as_int(get_input_value(inputs, "READ_LENGTH_MIN", DEFAULT_READ_LENGTH_MIN), DEFAULT_READ_LENGTH_MIN)
read_length_max = as_int(get_input_value(inputs, "READ_LENGTH_MAX", DEFAULT_READ_LENGTH_MAX), DEFAULT_READ_LENGTH_MAX)
start_window = as_int(get_input_value(inputs, "P_SITE_START_WINDOW", DEFAULT_START_WINDOW), DEFAULT_START_WINDOW)
near_start_window = as_int(get_input_value(inputs, "P_SITE_NEAR_START_WINDOW", DEFAULT_NEAR_START_WINDOW), DEFAULT_NEAR_START_WINDOW)
max_alignments = as_int(get_input_value(inputs, "MAX_P_SITE_ALIGNMENTS_PER_SAMPLE", DEFAULT_MAX_ALIGNMENTS_PER_SAMPLE), DEFAULT_MAX_ALIGNMENTS_PER_SAMPLE)

if offset_min > offset_max:
    offset_min, offset_max = offset_max, offset_min

if default_offset < offset_min:
    offset_min = default_offset

if default_offset > offset_max:
    offset_max = default_offset

if read_length_min > read_length_max:
    read_length_min, read_length_max = read_length_max, read_length_min

if start_window < 1:
    start_window = DEFAULT_START_WINDOW

if near_start_window < 0:
    near_start_window = DEFAULT_NEAR_START_WINDOW

if max_alignments < 1:
    max_alignments = DEFAULT_MAX_ALIGNMENTS_PER_SAMPLE

reference_paths = load_reference_paths()
gtf_path = Path(
    reference_paths.get(
        "ANNOTATION_GTF",
        get_input_value(inputs, "ANNOTATION_GTF", "input/reference/toy_annotation.gtf")
    )
)

samtools = find_executable("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

ribo_entries = read_tsv(RIBO_FILTERED_MANIFEST, required=True)

if not ribo_entries:
    raise SystemExit("No filtered Ribo-seq BAM entries found for P-site offset inference.")

start_codons, total_start_codons, start_codon_genes, start_codon_transcripts = parse_start_codons(gtf_path)
has_start_codon_annotation = total_start_codons > 0

all_candidate_scores = defaultdict(lambda: {
    "inspected_alignments": 0,
    "window_hits": 0,
    "near_start_hits": 0,
    "exact_start_hits": 0
})

all_profile_counts = Counter()
all_observed_lengths = Counter()
sample_observed_lengths = defaultdict(Counter)
sample_candidate_rows = []
total_inspected_alignments = 0
total_usable_alignments = 0

if has_start_codon_annotation:
    for entry in ribo_entries:
        candidate_scores, profile_counts, observed_lengths, inspected, usable = inspect_bam_for_offsets(
            samtools=samtools,
            entry=entry,
            start_codons=start_codons,
            offset_min=offset_min,
            offset_max=offset_max,
            read_length_min=read_length_min,
            read_length_max=read_length_max,
            start_window=start_window,
            near_start_window=near_start_window,
            max_alignments=max_alignments
        )

        total_inspected_alignments += inspected
        total_usable_alignments += usable

        for read_length, count in observed_lengths.items():
            all_observed_lengths[read_length] += count
            sample_observed_lengths[entry["sample"]][read_length] += count

        for key, values in candidate_scores.items():
            sample, read_length, offset = key
            aggregate_key = (read_length, offset)

            for metric, value in values.items():
                all_candidate_scores[aggregate_key][metric] += value

            sample_candidate_rows.append({
                "sample": sample,
                "read_length": read_length,
                "candidate_offset": offset,
                "inspected_alignments": values["inspected_alignments"],
                "window_hits": values["window_hits"],
                "near_start_hits": values["near_start_hits"],
                "exact_start_hits": values["exact_start_hits"]
            })

        all_profile_counts.update(profile_counts)

else:
    observed_lengths_from_file = get_read_lengths_from_distribution()

    for length in observed_lengths_from_file:
        if read_length_min <= length <= read_length_max:
            all_observed_lengths[length] += 1

candidate_rows = []

for (read_length, offset), values in sorted(all_candidate_scores.items()):
    inspected = values["inspected_alignments"]
    window_hits = values["window_hits"]
    near_start_hits = values["near_start_hits"]
    exact_start_hits = values["exact_start_hits"]

    candidate_rows.append({
        "read_length": read_length,
        "candidate_offset": offset,
        "inspected_alignments": inspected,
        "window_hits": window_hits,
        "near_start_hits": near_start_hits,
        "exact_start_hits": exact_start_hits,
        "window_hit_fraction": round(window_hits / inspected, 6) if inspected else 0,
        "near_start_hit_fraction": round(near_start_hits / inspected, 6) if inspected else 0,
        "exact_start_hit_fraction": round(exact_start_hits / inspected, 6) if inspected else 0
    })

read_lengths = sorted(all_observed_lengths.keys())

if not read_lengths:
    read_lengths = list(range(read_length_min, read_length_max + 1))

offset_rows = []

for read_length in read_lengths:
    candidates = [
        row for row in candidate_rows
        if int(row["read_length"]) == int(read_length)
    ]

    if candidates:
        candidates = sorted(
            candidates,
            key=lambda row: (
                int(row["near_start_hits"]),
                int(row["exact_start_hits"]),
                int(row["window_hits"]),
                -abs(int(row["candidate_offset"]) - default_offset)
            ),
            reverse=True
        )

        best = candidates[0]
        chosen_offset = int(best["candidate_offset"])
        support_reads = int(best["window_hits"])
        near_start_hits = int(best["near_start_hits"])
        exact_start_hits = int(best["exact_start_hits"])

        if support_reads > 0 and near_start_hits > 0:
            status = "inferred_from_start_codon_profile"
        elif support_reads > 0:
            status = "weak_start_codon_signal"
        else:
            chosen_offset = default_offset
            status = "fallback_default_no_start_codon_signal"
    else:
        chosen_offset = default_offset
        support_reads = 0
        near_start_hits = 0
        exact_start_hits = 0

        if has_start_codon_annotation:
            status = "fallback_default_no_candidate_hits"
        else:
            status = "fallback_default_no_start_codon_annotation"

    offset_rows.append({
        "read_length": read_length,
        "p_site_offset": chosen_offset,
        "inference_status": status,
        "support_reads": support_reads,
        "near_start_hits": near_start_hits,
        "exact_start_hits": exact_start_hits,
        "observed_aligned_reads": all_observed_lengths.get(read_length, 0)
    })

chosen_by_length = {
    int(row["read_length"]): int(row["p_site_offset"])
    for row in offset_rows
}

profile_rows = []

for (sample, read_length, offset, distance), count in sorted(all_profile_counts.items()):
    if chosen_by_length.get(int(read_length)) != int(offset):
        continue

    profile_rows.append({
        "sample": sample,
        "read_length": read_length,
        "p_site_offset": offset,
        "distance_to_start_codon": distance,
        "count": count
    })

sample_offset_rows = []

for sample in sorted(sample_observed_lengths):
    for read_length in sorted(sample_observed_lengths[sample]):
        sample_offset_rows.append({
            "sample": sample,
            "read_length": read_length,
            "p_site_offset": chosen_by_length.get(read_length, default_offset),
            "observed_aligned_reads": sample_observed_lengths[sample][read_length]
        })

if not sample_offset_rows:
    for entry in ribo_entries:
        for row in offset_rows:
            sample_offset_rows.append({
                "sample": entry["sample"],
                "read_length": row["read_length"],
                "p_site_offset": row["p_site_offset"],
                "observed_aligned_reads": 0
            })

write_tsv(
    OFFSET_TABLE,
    offset_rows,
    [
        "read_length",
        "p_site_offset",
        "inference_status",
        "support_reads",
        "near_start_hits",
        "exact_start_hits",
        "observed_aligned_reads"
    ]
)

write_tsv(
    SAMPLE_OFFSET_TABLE,
    sample_offset_rows,
    [
        "sample",
        "read_length",
        "p_site_offset",
        "observed_aligned_reads"
    ]
)

write_tsv(
    CANDIDATE_SCORES,
    candidate_rows,
    [
        "read_length",
        "candidate_offset",
        "inspected_alignments",
        "window_hits",
        "near_start_hits",
        "exact_start_hits",
        "window_hit_fraction",
        "near_start_hit_fraction",
        "exact_start_hit_fraction"
    ]
)

write_tsv(
    START_PROFILE,
    profile_rows,
    [
        "sample",
        "read_length",
        "p_site_offset",
        "distance_to_start_codon",
        "count"
    ]
)

fallback_count = sum(
    1 for row in offset_rows
    if str(row["inference_status"]).startswith("fallback")
)

weak_count = sum(
    1 for row in offset_rows
    if row["inference_status"] == "weak_start_codon_signal"
)

inferred_count = sum(
    1 for row in offset_rows
    if row["inference_status"] == "inferred_from_start_codon_profile"
)

summary = {
    "status": "PASS",
    "annotation_gtf": str(gtf_path),
    "has_start_codon_annotation": has_start_codon_annotation,
    "start_codon_count": total_start_codons,
    "start_codon_gene_count": len(start_codon_genes),
    "start_codon_transcript_count": len(start_codon_transcripts),
    "riboseq_sample_count": len(ribo_entries),
    "read_length_min": read_length_min,
    "read_length_max": read_length_max,
    "default_p_site_offset": default_offset,
    "offset_min": offset_min,
    "offset_max": offset_max,
    "start_window": start_window,
    "near_start_window": near_start_window,
    "max_alignments_per_sample": max_alignments,
    "inspected_alignments": total_inspected_alignments,
    "usable_alignments": total_usable_alignments,
    "read_lengths_with_offsets": len(offset_rows),
    "inferred_offset_count": inferred_count,
    "weak_offset_count": weak_count,
    "fallback_offset_count": fallback_count,
    "outputs": {
        "p_site_offsets": str(OFFSET_TABLE),
        "sample_p_site_offsets": str(SAMPLE_OFFSET_TABLE),
        "offset_candidate_scores": str(CANDIDATE_SCORES),
        "start_codon_metagene_profile": str(START_PROFILE),
        "report": str(REPORT_HTML)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

report_rows = [
    {"metric": "Status", "value": summary["status"]},
    {"metric": "Ribo-seq samples", "value": len(ribo_entries)},
    {"metric": "Start codons", "value": total_start_codons},
    {"metric": "Inspected alignments", "value": total_inspected_alignments},
    {"metric": "Default P-site offset", "value": default_offset},
    {"metric": "Offset search range", "value": f"{offset_min}-{offset_max}"},
    {"metric": "Inferred offsets", "value": inferred_count},
    {"metric": "Weak offsets", "value": weak_count},
    {"metric": "Fallback offsets", "value": fallback_count}
]

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>P-site offset inference report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>P-site offset inference report</h1>
  <p>P-site offsets were inferred from filtered Ribo-seq alignments and annotated start codons where possible.</p>

  <h2>Summary</h2>
  {html_table(report_rows, ["metric", "value"])}

  <h2>Chosen Offsets</h2>
  {html_table(offset_rows, ["read_length", "p_site_offset", "inference_status", "support_reads", "near_start_hits", "exact_start_hits", "observed_aligned_reads"])}
</body>
</html>
"""

REPORT_HTML.write_text(report_html, encoding="utf-8")

print("P-site offset inference complete.")
print(f"Start codons: {total_start_codons}")
print(f"Read lengths with offsets: {len(offset_rows)}")
print(f"Inferred offsets: {inferred_count}")
print(f"Fallback offsets: {fallback_count}")
print(f"Outputs written to: {OUTDIR}")