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


OUTDIR = Path("assign_reads_to_genomic_features")
FILTER_DIR = Path("filter_aligned_reads")
OFFSET_DIR = Path("infer_p_site_offsets")
CHECK_DIR = Path("check_genome_annotation")

OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_BAM_MANIFEST = FILTER_DIR / "riboseq_filtered_bam_manifest.tsv"
RNASEQ_BAM_MANIFEST = FILTER_DIR / "rnaseq_filtered_bam_manifest.tsv"
P_SITE_OFFSETS = OFFSET_DIR / "p_site_offsets.tsv"
REFERENCE_PATHS = CHECK_DIR / "reference_paths.tsv"

RIBO_GENE_COUNTS = OUTDIR / "riboseq_gene_assignment_counts.tsv"
RNASEQ_GENE_COUNTS = OUTDIR / "rnaseq_gene_assignment_counts.tsv"
FEATURE_CATEGORY_COUNTS = OUTDIR / "feature_category_counts.tsv"
RIBO_FRAME_COUNTS = OUTDIR / "riboseq_cds_frame_counts.tsv"
READ_LENGTH_FEATURE_COUNTS = OUTDIR / "read_length_feature_counts.tsv"
ASSIGNMENT_SUMMARY = OUTDIR / "assignment_summary.tsv"
SUMMARY_JSON = OUTDIR / "assign_reads_to_genomic_features_summary.json"
REPORT_HTML = OUTDIR / "feature_assignment_report.html"

DEFAULT_READ_LENGTH_MIN = 25
DEFAULT_READ_LENGTH_MAX = 35
DEFAULT_DEFAULT_P_SITE_OFFSET = 12
DEFAULT_MAX_ASSIGNMENTS_PER_SAMPLE = 5000000

FEATURE_PRIORITY = [
    "CDS",
    "five_prime_utr",
    "three_prime_utr",
    "UTR",
    "exon",
    "gene"
]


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


def as_bool(value, default=False):
    if value is None:
        return default

    text = str(value).strip().lower()
    if text in ("yes", "true", "1", "y"):
        return True
    if text in ("no", "false", "0", "n"):
        return False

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


def normalize_feature_type(feature_type):
    feature_type = feature_type.strip()
    lower = feature_type.lower()

    if lower == "cds":
        return "CDS"

    if lower in ("five_prime_utr", "5utr", "5_utr", "five_prime_utr_region"):
        return "five_prime_utr"

    if lower in ("three_prime_utr", "3utr", "3_utr", "three_prime_utr_region"):
        return "three_prime_utr"

    if lower == "utr":
        return "UTR"

    if lower == "exon":
        return "exon"

    if lower == "gene":
        return "gene"

    return feature_type


def load_reference_paths():
    refs = {}

    for row in read_tsv(REFERENCE_PATHS, required=False):
        name = row.get("name", "").strip()
        path = row.get("path", "").strip()
        if name and path:
            refs[name] = path

    return refs


def build_annotation_index(gtf_path):
    intervals = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    starts = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    max_span = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    gene_names = {}
    feature_counts = Counter()

    if not gtf_path.exists():
        raise SystemExit(f"Annotation GTF does not exist: {gtf_path}")

    with gtf_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                continue

            seqname, source, feature_type, start_text, end_text, score, strand, frame, attrs_text = parts
            feature_category = normalize_feature_type(feature_type)

            if feature_category not in FEATURE_PRIORITY:
                continue

            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError:
                continue

            if start < 1 or end < start:
                continue

            attrs = parse_gtf_attributes(attrs_text)
            gene_id = attrs.get("gene_id", "").strip()
            transcript_id = attrs.get("transcript_id", "").strip()
            gene_name = attrs.get("gene_name", "").strip()

            if not gene_id:
                continue

            if gene_name:
                gene_names.setdefault(gene_id, gene_name)

            if strand not in ("+", "-"):
                strand = "."

            interval = {
                "start": start,
                "end": end,
                "feature_category": feature_category,
                "gene_id": gene_id,
                "gene_name": gene_names.get(gene_id, gene_name),
                "transcript_id": transcript_id,
                "strand": strand
            }

            intervals[seqname][strand][feature_category].append(interval)
            intervals[seqname]["."][feature_category].append(interval)
            feature_counts[feature_category] += 1

    for seqname in intervals:
        for strand in intervals[seqname]:
            for feature_category in intervals[seqname][strand]:
                feature_intervals = sorted(
                    intervals[seqname][strand][feature_category],
                    key=lambda item: item["start"]
                )
                intervals[seqname][strand][feature_category] = feature_intervals
                starts[seqname][strand][feature_category] = [
                    item["start"] for item in feature_intervals
                ]

                if feature_intervals:
                    max_span[seqname][strand][feature_category] = max(
                        item["end"] - item["start"] + 1 for item in feature_intervals
                    )

    return intervals, starts, max_span, gene_names, feature_counts


def query_intervals(intervals, starts, max_span, seqname, strand, position, ignore_strand):
    query_strands = ["."] if ignore_strand else [strand, "."]

    for feature_category in FEATURE_PRIORITY:
        hits = []

        for query_strand in query_strands:
            feature_intervals = intervals.get(seqname, {}).get(query_strand, {}).get(feature_category, [])
            feature_starts = starts.get(seqname, {}).get(query_strand, {}).get(feature_category, [])

            if not feature_intervals:
                continue

            span_limit = max_span.get(seqname, {}).get(query_strand, {}).get(feature_category, 0)
            index = bisect.bisect_right(feature_starts, position) - 1

            while index >= 0:
                interval = feature_intervals[index]

                if span_limit and interval["start"] < position - span_limit:
                    break

                if interval["start"] <= position <= interval["end"]:
                    hits.append(interval)

                index -= 1

        if hits:
            by_gene = {}
            for hit in hits:
                by_gene.setdefault(hit["gene_id"], hit)

            if len(by_gene) == 1:
                selected = next(iter(by_gene.values()))
                return {
                    "feature_category": feature_category,
                    "assignment_status": "assigned",
                    "gene_id": selected["gene_id"],
                    "gene_name": selected.get("gene_name", ""),
                    "transcript_id": selected.get("transcript_id", ""),
                    "ambiguous_gene_count": 1
                }

            return {
                "feature_category": feature_category,
                "assignment_status": "ambiguous",
                "gene_id": ";".join(sorted(by_gene.keys())),
                "gene_name": "",
                "transcript_id": "",
                "ambiguous_gene_count": len(by_gene)
            }

    return {
        "feature_category": "intergenic",
        "assignment_status": "unassigned",
        "gene_id": "",
        "gene_name": "",
        "transcript_id": "",
        "ambiguous_gene_count": 0
    }


def cigar_reference_length(cigar):
    if cigar == "*" or not cigar:
        return 0

    length = 0

    for size_text, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        size = int(size_text)

        if op in ("M", "D", "N", "=", "X"):
            length += size

    return length


def read_p_site_offsets(default_offset):
    offsets = {}

    for row in read_tsv(P_SITE_OFFSETS, required=False):
        try:
            read_length = int(row.get("read_length", ""))
            offset = int(row.get("p_site_offset", ""))
        except ValueError:
            continue

        offsets[read_length] = offset

    return offsets


def infer_ribo_position(leftmost, reference_end, strand, read_length, offsets, default_offset):
    offset = offsets.get(read_length, default_offset)

    if strand == "+":
        p_site = leftmost + offset
    else:
        p_site = reference_end - offset

    return p_site, offset


def infer_rnaseq_position(leftmost, reference_end):
    return leftmost + ((reference_end - leftmost) // 2)


def process_bam(
    samtools,
    entry,
    assay,
    intervals,
    starts,
    max_span,
    offsets,
    default_offset,
    read_length_min,
    read_length_max,
    ignore_strand,
    max_assignments
):
    sample = entry["sample"]
    bam_path = Path(entry["bam"])

    if not bam_path.exists():
        raise SystemExit(f"Filtered BAM for sample {sample} does not exist: {bam_path}")

    gene_counts = Counter()
    feature_counts = Counter()
    frame_counts = Counter()
    read_length_feature_counts = Counter()

    inspected_alignments = 0
    assigned_alignments = 0
    ambiguous_alignments = 0
    unassigned_alignments = 0
    skipped_length = 0

    cmd = [samtools, "view", str(bam_path)]

    proc = subprocess.Popen(
        cmd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )

    assert proc.stdout is not None

    for line in proc.stdout:
        if inspected_alignments >= max_assignments:
            break

        parts = line.rstrip("\n\r").split("\t")
        if len(parts) < 11:
            continue

        try:
            flag = int(parts[1])
            leftmost = int(parts[3])
        except ValueError:
            continue

        if flag & 4:
            continue
        if flag & 256:
            continue
        if flag & 2048:
            continue

        seqname = parts[2]
        cigar = parts[5]
        sequence = parts[9]

        if seqname == "*" or cigar == "*" or sequence == "*":
            continue

        read_length = len(sequence)

        if assay == "riboseq" and (read_length < read_length_min or read_length > read_length_max):
            skipped_length += 1
            continue

        reference_length = cigar_reference_length(cigar)
        if reference_length <= 0:
            continue

        reference_end = leftmost + reference_length - 1
        strand = "-" if flag & 16 else "+"

        if assay == "riboseq":
            assignment_position, used_offset = infer_ribo_position(
                leftmost=leftmost,
                reference_end=reference_end,
                strand=strand,
                read_length=read_length,
                offsets=offsets,
                default_offset=default_offset
            )
        else:
            assignment_position = infer_rnaseq_position(leftmost, reference_end)
            used_offset = ""

        inspected_alignments += 1

        assignment = query_intervals(
            intervals=intervals,
            starts=starts,
            max_span=max_span,
            seqname=seqname,
            strand=strand,
            position=assignment_position,
            ignore_strand=ignore_strand
        )

        feature_category = assignment["feature_category"]
        status = assignment["assignment_status"]

        feature_counts[feature_category] += 1
        read_length_feature_counts[(read_length, feature_category)] += 1

        if status == "assigned":
            assigned_alignments += 1
            gene_id = assignment["gene_id"]
            gene_name = assignment["gene_name"]

            gene_counts[(gene_id, gene_name, feature_category)] += 1

            if assay == "riboseq" and feature_category == "CDS":
                frame = (assignment_position - 1) % 3
                frame_counts[(read_length, frame)] += 1

        elif status == "ambiguous":
            ambiguous_alignments += 1

        else:
            unassigned_alignments += 1

    if proc.stdout:
        proc.stdout.close()

    stderr = proc.stderr.read() if proc.stderr else ""
    return_code = proc.wait()

    if return_code != 0:
        raise SystemExit(f"samtools view failed while assigning features for {sample}: {stderr}")

    gene_rows = []
    for (gene_id, gene_name, feature_category), count in sorted(gene_counts.items()):
        gene_rows.append({
            "assay": assay,
            "sample": sample,
            "biological_sample": entry.get("biological_sample", ""),
            "condition": entry.get("condition", ""),
            "replicate": entry.get("replicate", ""),
            "gene_id": gene_id,
            "gene_name": gene_name,
            "feature_category": feature_category,
            "count": count
        })

    feature_rows = []
    for feature_category, count in sorted(feature_counts.items()):
        feature_rows.append({
            "assay": assay,
            "sample": sample,
            "feature_category": feature_category,
            "count": count
        })

    frame_rows = []
    for (read_length, frame), count in sorted(frame_counts.items()):
        frame_rows.append({
            "sample": sample,
            "read_length": read_length,
            "frame": frame,
            "count": count
        })

    read_length_feature_rows = []
    for (read_length, feature_category), count in sorted(read_length_feature_counts.items()):
        read_length_feature_rows.append({
            "assay": assay,
            "sample": sample,
            "read_length": read_length,
            "feature_category": feature_category,
            "count": count
        })

    summary_row = {
        "assay": assay,
        "sample": sample,
        "biological_sample": entry.get("biological_sample", ""),
        "condition": entry.get("condition", ""),
        "replicate": entry.get("replicate", ""),
        "bam": str(bam_path),
        "inspected_alignments": inspected_alignments,
        "assigned_alignments": assigned_alignments,
        "ambiguous_alignments": ambiguous_alignments,
        "unassigned_alignments": unassigned_alignments,
        "skipped_length_alignments": skipped_length,
        "assigned_fraction": round(assigned_alignments / inspected_alignments, 6) if inspected_alignments else 0,
        "ambiguous_fraction": round(ambiguous_alignments / inspected_alignments, 6) if inspected_alignments else 0,
        "unassigned_fraction": round(unassigned_alignments / inspected_alignments, 6) if inspected_alignments else 0
    }

    return gene_rows, feature_rows, frame_rows, read_length_feature_rows, summary_row


inputs = {}
if INPUT_JSON.exists():
    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        inputs = json.load(fh)

default_offset = as_int(get_input_value(inputs, "P_SITE_OFFSET", DEFAULT_DEFAULT_P_SITE_OFFSET), DEFAULT_DEFAULT_P_SITE_OFFSET)
read_length_min = as_int(get_input_value(inputs, "READ_LENGTH_MIN", DEFAULT_READ_LENGTH_MIN), DEFAULT_READ_LENGTH_MIN)
read_length_max = as_int(get_input_value(inputs, "READ_LENGTH_MAX", DEFAULT_READ_LENGTH_MAX), DEFAULT_READ_LENGTH_MAX)
max_assignments = as_int(
    get_input_value(inputs, "MAX_FEATURE_ASSIGNMENTS_PER_SAMPLE", DEFAULT_MAX_ASSIGNMENTS_PER_SAMPLE),
    DEFAULT_MAX_ASSIGNMENTS_PER_SAMPLE
)
ignore_strand = as_bool(get_input_value(inputs, "FEATURE_ASSIGNMENT_IGNORE_STRAND", "yes"), True)

if read_length_min > read_length_max:
    read_length_min, read_length_max = read_length_max, read_length_min

if max_assignments < 1:
    max_assignments = DEFAULT_MAX_ASSIGNMENTS_PER_SAMPLE

samtools = find_executable("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

reference_paths = load_reference_paths()
annotation_gtf = Path(
    reference_paths.get(
        "ANNOTATION_GTF",
        get_input_value(inputs, "ANNOTATION_GTF", "input/reference/toy_annotation.gtf")
    )
)

offsets = read_p_site_offsets(default_offset)

intervals, starts, max_span, gene_names, annotation_feature_counts = build_annotation_index(annotation_gtf)

ribo_entries = read_tsv(RIBO_BAM_MANIFEST, required=True)
rnaseq_entries = read_tsv(RNASEQ_BAM_MANIFEST, required=False)

if not ribo_entries:
    raise SystemExit("No filtered Ribo-seq BAM entries found for feature assignment.")

riboseq_gene_rows = []
rnaseq_gene_rows = []
feature_rows = []
frame_rows = []
read_length_feature_rows = []
summary_rows = []

for entry in ribo_entries:
    gene_rows, sample_feature_rows, sample_frame_rows, sample_length_feature_rows, summary_row = process_bam(
        samtools=samtools,
        entry=entry,
        assay="riboseq",
        intervals=intervals,
        starts=starts,
        max_span=max_span,
        offsets=offsets,
        default_offset=default_offset,
        read_length_min=read_length_min,
        read_length_max=read_length_max,
        ignore_strand=ignore_strand,
        max_assignments=max_assignments
    )

    riboseq_gene_rows.extend(gene_rows)
    feature_rows.extend(sample_feature_rows)
    frame_rows.extend(sample_frame_rows)
    read_length_feature_rows.extend(sample_length_feature_rows)
    summary_rows.append(summary_row)

for entry in rnaseq_entries:
    gene_rows, sample_feature_rows, sample_frame_rows, sample_length_feature_rows, summary_row = process_bam(
        samtools=samtools,
        entry=entry,
        assay="rnaseq",
        intervals=intervals,
        starts=starts,
        max_span=max_span,
        offsets=offsets,
        default_offset=default_offset,
        read_length_min=read_length_min,
        read_length_max=read_length_max,
        ignore_strand=ignore_strand,
        max_assignments=max_assignments
    )

    rnaseq_gene_rows.extend(gene_rows)
    feature_rows.extend(sample_feature_rows)
    read_length_feature_rows.extend(sample_length_feature_rows)
    summary_rows.append(summary_row)

gene_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "gene_id",
    "gene_name",
    "feature_category",
    "count"
]

summary_fields = [
    "assay",
    "sample",
    "biological_sample",
    "condition",
    "replicate",
    "bam",
    "inspected_alignments",
    "assigned_alignments",
    "ambiguous_alignments",
    "unassigned_alignments",
    "skipped_length_alignments",
    "assigned_fraction",
    "ambiguous_fraction",
    "unassigned_fraction"
]

write_tsv(RIBO_GENE_COUNTS, riboseq_gene_rows, gene_fields)
write_tsv(RNASEQ_GENE_COUNTS, rnaseq_gene_rows, gene_fields)

write_tsv(
    FEATURE_CATEGORY_COUNTS,
    feature_rows,
    ["assay", "sample", "feature_category", "count"]
)

write_tsv(
    RIBO_FRAME_COUNTS,
    frame_rows,
    ["sample", "read_length", "frame", "count"]
)

write_tsv(
    READ_LENGTH_FEATURE_COUNTS,
    read_length_feature_rows,
    ["assay", "sample", "read_length", "feature_category", "count"]
)

write_tsv(ASSIGNMENT_SUMMARY, summary_rows, summary_fields)

total_inspected = sum(int(row["inspected_alignments"]) for row in summary_rows)
total_assigned = sum(int(row["assigned_alignments"]) for row in summary_rows)
ribo_inspected = sum(int(row["inspected_alignments"]) for row in summary_rows if row["assay"] == "riboseq")
ribo_assigned = sum(int(row["assigned_alignments"]) for row in summary_rows if row["assay"] == "riboseq")
rnaseq_inspected = sum(int(row["inspected_alignments"]) for row in summary_rows if row["assay"] == "rnaseq")
rnaseq_assigned = sum(int(row["assigned_alignments"]) for row in summary_rows if row["assay"] == "rnaseq")

summary_json = {
    "status": "PASS",
    "annotation_gtf": str(annotation_gtf),
    "samtools": samtools,
    "ignore_strand": ignore_strand,
    "read_length_min": read_length_min,
    "read_length_max": read_length_max,
    "default_p_site_offset": default_offset,
    "p_site_offset_file": str(P_SITE_OFFSETS),
    "p_site_read_lengths": sorted(offsets.keys()),
    "max_assignments_per_sample": max_assignments,
    "riboseq_sample_count": len(ribo_entries),
    "rnaseq_sample_count": len(rnaseq_entries),
    "rnaseq_branch_available": len(rnaseq_entries) > 0,
    "annotation_feature_counts": dict(annotation_feature_counts),
    "total_inspected_alignments": total_inspected,
    "total_assigned_alignments": total_assigned,
    "total_assigned_fraction": round(total_assigned / total_inspected, 6) if total_inspected else None,
    "riboseq_inspected_alignments": ribo_inspected,
    "riboseq_assigned_alignments": ribo_assigned,
    "riboseq_assigned_fraction": round(ribo_assigned / ribo_inspected, 6) if ribo_inspected else None,
    "rnaseq_inspected_alignments": rnaseq_inspected,
    "rnaseq_assigned_alignments": rnaseq_assigned,
    "rnaseq_assigned_fraction": round(rnaseq_assigned / rnaseq_inspected, 6) if rnaseq_inspected else None,
    "outputs": {
        "riboseq_gene_assignment_counts": str(RIBO_GENE_COUNTS),
        "rnaseq_gene_assignment_counts": str(RNASEQ_GENE_COUNTS),
        "feature_category_counts": str(FEATURE_CATEGORY_COUNTS),
        "riboseq_cds_frame_counts": str(RIBO_FRAME_COUNTS),
        "read_length_feature_counts": str(READ_LENGTH_FEATURE_COUNTS),
        "assignment_summary": str(ASSIGNMENT_SUMMARY),
        "report": str(REPORT_HTML)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary_json, fh, indent=2)

report_rows = [
    {"metric": "Status", "value": summary_json["status"]},
    {"metric": "Ribo-seq samples", "value": len(ribo_entries)},
    {"metric": "RNA-seq samples", "value": len(rnaseq_entries)},
    {"metric": "Ignore strand", "value": ignore_strand},
    {"metric": "Ribo-seq inspected alignments", "value": ribo_inspected},
    {"metric": "Ribo-seq assigned alignments", "value": ribo_assigned},
    {"metric": "Ribo-seq assigned fraction", "value": summary_json["riboseq_assigned_fraction"]},
    {"metric": "RNA-seq inspected alignments", "value": rnaseq_inspected},
    {"metric": "RNA-seq assigned alignments", "value": rnaseq_assigned},
    {"metric": "RNA-seq assigned fraction", "value": summary_json["rnaseq_assigned_fraction"]}
]

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Genomic feature assignment report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Genomic feature assignment report</h1>
  <p>Filtered alignments were assigned to genomic annotation features. Ribo-seq reads were assigned by inferred P-site position.</p>

  <h2>Summary</h2>
  {html_table(report_rows, ["metric", "value"])}

  <h2>Per-sample Assignment Summary</h2>
  {html_table(summary_rows, ["assay", "sample", "inspected_alignments", "assigned_alignments", "ambiguous_alignments", "unassigned_alignments", "assigned_fraction"])}
</body>
</html>
"""

REPORT_HTML.write_text(report_html, encoding="utf-8")

print("Genomic feature assignment complete.")
print(f"Ribo-seq samples: {len(ribo_entries)}")
print(f"RNA-seq samples: {len(rnaseq_entries)}")
print(f"Ribo-seq assigned fraction: {summary_json['riboseq_assigned_fraction']}")
print(f"Outputs written to: {OUTDIR}")