#!/usr/bin/env python3
# language: python

import csv
import json
import re
import shutil
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path


OUTDIR = Path("assign_reads_to_isoforms")
LOGS_DIR = OUTDIR / "logs"

OUTDIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

BIN_SIZE = 100000
DEFAULT_MIN_OVERLAP_BASES = 30
DEFAULT_MIN_READ_EXONIC_FRACTION = 0.50
DEFAULT_JUNCTION_TOLERANCE = 5
DEFAULT_MAX_JUNCTION_CONFLICTS = 0


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def parse_int(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        parsed = int(value)
        return parsed if parsed >= 0 else default
    except Exception:
        return default


def parse_float(value, default):
    try:
        if value is None or str(value).strip() == "":
            return default
        parsed = float(value)
        return parsed if parsed >= 0 else default
    except Exception:
        return default


def safe_name(value):
    value = str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = value.strip("_")
    return value or "sample"


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"Required table does not exist: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"Table has no header: {path}")
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def read_key_value_table(path):
    path = Path(path)
    values = {}

    if not path.exists():
        return values

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return values

        key_col = None
        value_col = None

        for candidate in ["name", "key", "setting", "resource", "input", "variable"]:
            if candidate in reader.fieldnames:
                key_col = candidate
                break

        for candidate in ["path", "value", "file", "location"]:
            if candidate in reader.fieldnames:
                value_col = candidate
                break

        if key_col is None or value_col is None:
            return values

        for row in reader:
            key = (row.get(key_col) or "").strip()
            value = (row.get(value_col) or "").strip()
            if key and value:
                values[key] = value

    return values


def parse_gtf_attributes(text):
    attributes = {}

    for match in re.finditer(r'(\S+)\s+"([^"]*)"', text):
        attributes[match.group(1)] = match.group(2)

    if attributes:
        return attributes

    for item in text.split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key.strip()] = value.strip().strip('"')
        elif " " in item:
            key, value = item.split(" ", 1)
            attributes[key.strip()] = value.strip().strip('"')

    return attributes


def merge_intervals(intervals):
    if not intervals:
        return []

    intervals = sorted((int(start), int(end)) for start, end in intervals)
    merged = [intervals[0]]

    for start, end in intervals[1:]:
        last_start, last_end = merged[-1]
        if start <= last_end + 1:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))

    return merged


def intervals_length(intervals):
    return sum(end - start + 1 for start, end in intervals)


def transcript_introns(exons):
    if len(exons) < 2:
        return []

    introns = []
    sorted_exons = sorted(exons)

    for left, right in zip(sorted_exons[:-1], sorted_exons[1:]):
        intron_start = left[1] + 1
        intron_end = right[0] - 1
        if intron_start <= intron_end:
            introns.append((intron_start, intron_end))

    return introns


def load_gtf_transcripts(gtf_path):
    transcripts = {}
    gene_names = {}

    with Path(gtf_path).open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) != 9:
                continue

            seqname, source, feature, start, end, score, strand, frame, attributes_text = parts

            try:
                start = int(start)
                end = int(end)
            except ValueError:
                continue

            attributes = parse_gtf_attributes(attributes_text)
            gene_id = attributes.get("gene_id", "")
            transcript_id = attributes.get("transcript_id", "")
            gene_name = attributes.get("gene_name", gene_id)

            if gene_id and gene_name:
                gene_names[gene_id] = gene_name

            if not transcript_id:
                continue

            if transcript_id not in transcripts:
                transcripts[transcript_id] = {
                    "isoform_id": transcript_id,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "seqname": seqname,
                    "strand": strand,
                    "exons": [],
                    "source": source,
                }

            if gene_id and not transcripts[transcript_id].get("gene_id"):
                transcripts[transcript_id]["gene_id"] = gene_id

            if gene_name and not transcripts[transcript_id].get("gene_name"):
                transcripts[transcript_id]["gene_name"] = gene_name

            if feature == "exon":
                transcripts[transcript_id]["exons"].append((start, end))

    clean = {}

    for transcript_id, model in transcripts.items():
        exons = merge_intervals(model["exons"])
        if not exons:
            continue

        gene_id = model.get("gene_id", "")
        gene_name = model.get("gene_name", "") or gene_names.get(gene_id, gene_id)

        model["exons"] = exons
        model["introns"] = transcript_introns(exons)
        model["start"] = min(start for start, end in exons)
        model["end"] = max(end for start, end in exons)
        model["transcript_length"] = intervals_length(exons)
        model["gene_id"] = gene_id
        model["gene_name"] = gene_name
        clean[transcript_id] = model

    return clean


def build_transcript_index(transcripts):
    index = defaultdict(list)

    for transcript_id, model in transcripts.items():
        seqname = model["seqname"]
        start_bin = (model["start"] - 1) // BIN_SIZE
        end_bin = (model["end"] - 1) // BIN_SIZE

        for bin_id in range(start_bin, end_bin + 1):
            index[(seqname, bin_id)].append(transcript_id)

    return index


def candidate_transcripts(index, seqname, start, end):
    candidates = set()
    start_bin = (start - 1) // BIN_SIZE
    end_bin = (end - 1) // BIN_SIZE

    for bin_id in range(start_bin, end_bin + 1):
        candidates.update(index.get((seqname, bin_id), []))

    return candidates


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_cigar(pos, cigar):
    ref_pos = int(pos)
    blocks = []
    introns = []

    for length_text, op in CIGAR_RE.findall(cigar):
        length = int(length_text)

        if op in {"M", "=", "X"}:
            blocks.append((ref_pos, ref_pos + length - 1))
            ref_pos += length
        elif op == "N":
            introns.append((ref_pos, ref_pos + length - 1))
            ref_pos += length
        elif op == "D":
            ref_pos += length
        elif op in {"I", "S", "H", "P"}:
            continue

    if blocks:
        alignment_start = min(start for start, end in blocks)
        alignment_end = max(end for start, end in blocks)
    else:
        alignment_start = int(pos)
        alignment_end = int(pos)

    return {
        "blocks": blocks,
        "introns": introns,
        "alignment_start": alignment_start,
        "alignment_end": alignment_end,
        "aligned_reference_bases": intervals_length(blocks),
    }


def interval_overlap(a_start, a_end, b_start, b_end):
    start = max(a_start, b_start)
    end = min(a_end, b_end)
    if start > end:
        return 0
    return end - start + 1


def overlap_blocks_with_exons(blocks, exons):
    total = 0
    i = 0
    j = 0

    blocks = sorted(blocks)
    exons = sorted(exons)

    while i < len(blocks) and j < len(exons):
        block_start, block_end = blocks[i]
        exon_start, exon_end = exons[j]

        total += interval_overlap(block_start, block_end, exon_start, exon_end)

        if block_end < exon_end:
            i += 1
        else:
            j += 1

    return total


def intron_matches(read_intron, transcript_introns, tolerance):
    read_start, read_end = read_intron

    for tx_start, tx_end in transcript_introns:
        if abs(read_start - tx_start) <= tolerance and abs(read_end - tx_end) <= tolerance:
            return True

    return False


def score_transcript(
    alignment,
    transcript,
    min_overlap_bases,
    min_read_exonic_fraction,
    junction_tolerance,
    max_junction_conflicts,
):
    blocks = alignment["blocks"]
    read_introns = alignment["introns"]
    aligned_reference_bases = alignment["aligned_reference_bases"]

    if aligned_reference_bases <= 0:
        return None

    exonic_overlap = overlap_blocks_with_exons(blocks, transcript["exons"])
    read_exonic_fraction = exonic_overlap / aligned_reference_bases
    transcript_coverage_fraction = exonic_overlap / transcript["transcript_length"]

    junction_matches = 0
    junction_conflicts = 0

    for intron in read_introns:
        if intron_matches(intron, transcript["introns"], junction_tolerance):
            junction_matches += 1
        else:
            junction_conflicts += 1

    if exonic_overlap < min_overlap_bases:
        return None

    if read_exonic_fraction < min_read_exonic_fraction:
        return None

    if junction_conflicts > max_junction_conflicts:
        return None

    score = (
        exonic_overlap
        + 50 * junction_matches
        - 100 * junction_conflicts
        + 10 * transcript_coverage_fraction
    )

    return {
        "score": score,
        "exonic_overlap_bases": exonic_overlap,
        "read_exonic_fraction": read_exonic_fraction,
        "transcript_coverage_fraction": transcript_coverage_fraction,
        "junction_matches": junction_matches,
        "junction_conflicts": junction_conflicts,
    }


def is_primary_mapped(flag):
    flag = int(flag)

    if flag & 0x4:
        return False
    if flag & 0x100:
        return False
    if flag & 0x800:
        return False

    return True


def resolve_gtf_path():
    annotation_paths = read_key_value_table(
        "check_genome_and_transcript_annotation/annotation_paths.tsv"
    )
    validated_paths = read_key_value_table(
        "validate_longread_fastq_inputs/validated_paths.tsv"
    )
    input_summary = read_json("validate_longread_fastq_inputs/input_summary.json")
    input_json = read_json("input.json")

    candidates = [
        annotation_paths.get("ANNOTATION_GTF"),
        annotation_paths.get("GTF"),
        annotation_paths.get("annotation_gtf"),
        validated_paths.get("ANNOTATION_GTF"),
        validated_paths.get("GTF"),
        get_input_value(input_summary, "ANNOTATION_GTF"),
        get_input_value(input_summary, "GTF"),
        get_input_value(input_json, "ANNOTATION_GTF"),
        get_input_value(input_json, "GTF"),
        "input/reference/annotation.gtf",
    ]

    for candidate in candidates:
        if candidate:
            path = Path(str(candidate))
            if path.exists():
                return path

    return Path(str(candidates[-1]))


def choose_best_assignment(scored_candidates, transcripts, aligned_reference_bases):
    def rank(item):
        transcript_id, metrics = item
        transcript = transcripts[transcript_id]
        length_difference = abs(transcript["transcript_length"] - aligned_reference_bases)

        return (
            -metrics["score"],
            -metrics["junction_matches"],
            metrics["junction_conflicts"],
            -metrics["exonic_overlap_bases"],
            -metrics["transcript_coverage_fraction"],
            length_difference,
            transcript_id,
        )

    ranked = sorted(scored_candidates.items(), key=rank)
    best_transcript_id, best_metrics = ranked[0]

    best_signature = rank((best_transcript_id, best_metrics))[:6]
    equivalent = []

    for transcript_id, metrics in ranked:
        if rank((transcript_id, metrics))[:6] == best_signature:
            equivalent.append((transcript_id, metrics))

    assignment_type = "unique_best" if len(equivalent) == 1 else "ambiguous_best"

    return best_transcript_id, best_metrics, assignment_type, equivalent


def process_bam(
    sample,
    bam_path,
    transcripts,
    transcript_index,
    samtools,
    min_overlap_bases,
    min_read_exonic_fraction,
    junction_tolerance,
    max_junction_conflicts,
):
    sample_slug = safe_name(sample)
    log_path = LOGS_DIR / f"{sample_slug}.samtools_view.log"

    cmd = [
        samtools,
        "view",
        str(bam_path),
    ]

    read_assignment_rows = []
    ambiguous_rows = []
    unassigned_reasons = defaultdict(int)
    isoform_counts = {
        transcript_id: {
            "assigned_reads": 0,
            "unique_reads": 0,
            "ambiguous_best_reads": 0,
            "total_exonic_overlap_bases": 0,
            "read_exonic_fraction_sum": 0.0,
        }
        for transcript_id in transcripts
    }

    total_primary_alignments = 0
    assigned_primary_alignments = 0
    unique_best_assignments = 0
    ambiguous_best_assignments = 0
    mapq_sum = 0

    with log_path.open("w", encoding="utf-8") as log:
        log.write("COMMAND:\n")
        log.write(" ".join(cmd))
        log.write("\n\nSTDERR:\n")
        log.flush()

        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=log,
            text=True,
            encoding="utf-8",
            errors="replace",
        )

        assert proc.stdout is not None

        for raw in proc.stdout:
            line = raw.rstrip("\n")
            if not line:
                continue

            fields = line.split("\t")
            if len(fields) < 11:
                unassigned_reasons["malformed_sam_record"] += 1
                continue

            read_id = fields[0]
            flag = fields[1]
            seqname = fields[2]
            pos = fields[3]
            mapq = fields[4]
            cigar = fields[5]

            if not is_primary_mapped(flag):
                continue

            if cigar == "*":
                unassigned_reasons["missing_cigar"] += 1
                continue

            total_primary_alignments += 1

            try:
                mapq_sum += int(mapq)
            except ValueError:
                pass

            alignment = parse_cigar(int(pos), cigar)

            if not alignment["blocks"]:
                unassigned_reasons["no_aligned_blocks"] += 1
                continue

            candidates = candidate_transcripts(
                transcript_index,
                seqname,
                alignment["alignment_start"],
                alignment["alignment_end"],
            )

            if not candidates:
                unassigned_reasons["no_transcript_span_overlap"] += 1
                continue

            scored_candidates = {}

            for transcript_id in candidates:
                transcript = transcripts[transcript_id]

                if transcript["seqname"] != seqname:
                    continue

                metrics = score_transcript(
                    alignment=alignment,
                    transcript=transcript,
                    min_overlap_bases=min_overlap_bases,
                    min_read_exonic_fraction=min_read_exonic_fraction,
                    junction_tolerance=junction_tolerance,
                    max_junction_conflicts=max_junction_conflicts,
                )

                if metrics is not None:
                    scored_candidates[transcript_id] = metrics

            if not scored_candidates:
                unassigned_reasons["no_passing_isoform_match"] += 1
                continue

            best_transcript_id, best_metrics, assignment_type, equivalent = choose_best_assignment(
                scored_candidates,
                transcripts,
                alignment["aligned_reference_bases"],
            )

            transcript = transcripts[best_transcript_id]

            assigned_primary_alignments += 1
            isoform_counts[best_transcript_id]["assigned_reads"] += 1
            isoform_counts[best_transcript_id]["total_exonic_overlap_bases"] += best_metrics["exonic_overlap_bases"]
            isoform_counts[best_transcript_id]["read_exonic_fraction_sum"] += best_metrics["read_exonic_fraction"]

            if assignment_type == "unique_best":
                unique_best_assignments += 1
                isoform_counts[best_transcript_id]["unique_reads"] += 1
            else:
                ambiguous_best_assignments += 1
                isoform_counts[best_transcript_id]["ambiguous_best_reads"] += 1

                for alternative_transcript_id, alternative_metrics in equivalent:
                    alternative = transcripts[alternative_transcript_id]
                    ambiguous_rows.append({
                        "sample": sample,
                        "read_id": read_id,
                        "chosen_isoform_id": best_transcript_id,
                        "alternative_isoform_id": alternative_transcript_id,
                        "gene_id": alternative["gene_id"],
                        "gene_name": alternative["gene_name"],
                        "score": f"{alternative_metrics['score']:.6f}",
                        "exonic_overlap_bases": alternative_metrics["exonic_overlap_bases"],
                        "read_exonic_fraction": f"{alternative_metrics['read_exonic_fraction']:.6f}",
                        "transcript_coverage_fraction": f"{alternative_metrics['transcript_coverage_fraction']:.6f}",
                        "junction_matches": alternative_metrics["junction_matches"],
                        "junction_conflicts": alternative_metrics["junction_conflicts"],
                    })

            read_assignment_rows.append({
                "sample": sample,
                "read_id": read_id,
                "assignment_type": assignment_type,
                "isoform_id": best_transcript_id,
                "gene_id": transcript["gene_id"],
                "gene_name": transcript["gene_name"],
                "seqname": seqname,
                "alignment_start": alignment["alignment_start"],
                "alignment_end": alignment["alignment_end"],
                "mapq": mapq,
                "cigar": cigar,
                "aligned_reference_bases": alignment["aligned_reference_bases"],
                "exonic_overlap_bases": best_metrics["exonic_overlap_bases"],
                "read_exonic_fraction": f"{best_metrics['read_exonic_fraction']:.6f}",
                "transcript_coverage_fraction": f"{best_metrics['transcript_coverage_fraction']:.6f}",
                "junction_matches": best_metrics["junction_matches"],
                "junction_conflicts": best_metrics["junction_conflicts"],
                "assignment_score": f"{best_metrics['score']:.6f}",
            })

        returncode = proc.wait()

    if returncode != 0:
        raise RuntimeError(f"samtools view failed for sample {sample}. See {log_path}")

    mean_mapq = mapq_sum / total_primary_alignments if total_primary_alignments else 0.0

    sample_summary = {
        "sample": sample,
        "bam": str(bam_path),
        "primary_alignments": total_primary_alignments,
        "assigned_primary_alignments": assigned_primary_alignments,
        "unique_best_assignments": unique_best_assignments,
        "ambiguous_best_assignments": ambiguous_best_assignments,
        "assignment_fraction": f"{assigned_primary_alignments / total_primary_alignments:.6f}" if total_primary_alignments else "0.000000",
        "mean_mapq": f"{mean_mapq:.2f}",
        "samtools_view_log": str(log_path),
    }

    reason_rows = [
        {
            "sample": sample,
            "reason": reason,
            "count": count,
        }
        for reason, count in sorted(unassigned_reasons.items())
    ]

    count_rows = []

    for transcript_id, counts in sorted(isoform_counts.items()):
        transcript = transcripts[transcript_id]
        assigned_reads = counts["assigned_reads"]
        mean_read_exonic_fraction = (
            counts["read_exonic_fraction_sum"] / assigned_reads
            if assigned_reads
            else 0.0
        )

        count_rows.append({
            "sample": sample,
            "isoform_id": transcript_id,
            "gene_id": transcript["gene_id"],
            "gene_name": transcript["gene_name"],
            "seqname": transcript["seqname"],
            "strand": transcript["strand"],
            "transcript_start": transcript["start"],
            "transcript_end": transcript["end"],
            "transcript_length": transcript["transcript_length"],
            "assigned_reads": assigned_reads,
            "unique_reads": counts["unique_reads"],
            "ambiguous_best_reads": counts["ambiguous_best_reads"],
            "total_exonic_overlap_bases": counts["total_exonic_overlap_bases"],
            "mean_read_exonic_fraction": f"{mean_read_exonic_fraction:.6f}",
        })

    return {
        "read_assignments": read_assignment_rows,
        "ambiguous_assignments": ambiguous_rows,
        "unassigned_reasons": reason_rows,
        "isoform_counts": count_rows,
        "sample_summary": sample_summary,
    }


input_json = read_json("input.json")

min_overlap_bases = parse_int(
    get_input_value(input_json, "MIN_ISOFORM_OVERLAP_BASES", DEFAULT_MIN_OVERLAP_BASES),
    DEFAULT_MIN_OVERLAP_BASES,
)

min_read_exonic_fraction = parse_float(
    get_input_value(input_json, "MIN_READ_EXONIC_FRACTION", DEFAULT_MIN_READ_EXONIC_FRACTION),
    DEFAULT_MIN_READ_EXONIC_FRACTION,
)

junction_tolerance = parse_int(
    get_input_value(input_json, "JUNCTION_TOLERANCE", DEFAULT_JUNCTION_TOLERANCE),
    DEFAULT_JUNCTION_TOLERANCE,
)

max_junction_conflicts = parse_int(
    get_input_value(input_json, "MAX_JUNCTION_CONFLICTS", DEFAULT_MAX_JUNCTION_CONFLICTS),
    DEFAULT_MAX_JUNCTION_CONFLICTS,
)

samtools = shutil.which("samtools")
if samtools is None:
    raise SystemExit("Required executable not found: samtools")

gtf_path = resolve_gtf_path()
if not gtf_path.exists():
    raise SystemExit(f"Annotation GTF does not exist: {gtf_path}")

transcripts = load_gtf_transcripts(gtf_path)
if not transcripts:
    raise SystemExit(f"No transcript exon models could be read from GTF: {gtf_path}")

transcript_index = build_transcript_index(transcripts)

_, bam_manifest_rows = read_tsv("align_long_reads/bam_manifest.tsv")

if not bam_manifest_rows:
    raise SystemExit("BAM manifest contains no samples: align_long_reads/bam_manifest.tsv")

required_bam_cols = {"sample", "bam"}
missing_bam_cols = required_bam_cols - set(bam_manifest_rows[0].keys())
if missing_bam_cols:
    raise SystemExit(
        "BAM manifest missing columns: " + ", ".join(sorted(missing_bam_cols))
    )

all_read_assignments = []
all_ambiguous_assignments = []
all_unassigned_reasons = []
all_isoform_counts = []
sample_summaries = []
issue_rows = []

for row in bam_manifest_rows:
    sample = row["sample"].strip()
    bam_path = Path(row["bam"].strip())

    if not sample:
        issue_rows.append({
            "severity": "ERROR",
            "sample": "",
            "issue": "BAM manifest contains a row without sample ID",
        })
        continue

    if not bam_path.exists():
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"BAM file does not exist: {bam_path}",
        })
        continue

    try:
        result = process_bam(
            sample=sample,
            bam_path=bam_path,
            transcripts=transcripts,
            transcript_index=transcript_index,
            samtools=samtools,
            min_overlap_bases=min_overlap_bases,
            min_read_exonic_fraction=min_read_exonic_fraction,
            junction_tolerance=junction_tolerance,
            max_junction_conflicts=max_junction_conflicts,
        )

        all_read_assignments.extend(result["read_assignments"])
        all_ambiguous_assignments.extend(result["ambiguous_assignments"])
        all_unassigned_reasons.extend(result["unassigned_reasons"])
        all_isoform_counts.extend(result["isoform_counts"])
        sample_summaries.append(result["sample_summary"])

        if int(result["sample_summary"]["assigned_primary_alignments"]) == 0:
            issue_rows.append({
                "severity": "WARNING",
                "sample": sample,
                "issue": "No primary alignments were assigned to annotated isoforms",
            })

    except Exception as exc:
        issue_rows.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": str(exc),
        })

read_assignment_fields = [
    "sample",
    "read_id",
    "assignment_type",
    "isoform_id",
    "gene_id",
    "gene_name",
    "seqname",
    "alignment_start",
    "alignment_end",
    "mapq",
    "cigar",
    "aligned_reference_bases",
    "exonic_overlap_bases",
    "read_exonic_fraction",
    "transcript_coverage_fraction",
    "junction_matches",
    "junction_conflicts",
    "assignment_score",
]

ambiguous_fields = [
    "sample",
    "read_id",
    "chosen_isoform_id",
    "alternative_isoform_id",
    "gene_id",
    "gene_name",
    "score",
    "exonic_overlap_bases",
    "read_exonic_fraction",
    "transcript_coverage_fraction",
    "junction_matches",
    "junction_conflicts",
]

isoform_count_fields = [
    "sample",
    "isoform_id",
    "gene_id",
    "gene_name",
    "seqname",
    "strand",
    "transcript_start",
    "transcript_end",
    "transcript_length",
    "assigned_reads",
    "unique_reads",
    "ambiguous_best_reads",
    "total_exonic_overlap_bases",
    "mean_read_exonic_fraction",
]

sample_summary_fields = [
    "sample",
    "bam",
    "primary_alignments",
    "assigned_primary_alignments",
    "unique_best_assignments",
    "ambiguous_best_assignments",
    "assignment_fraction",
    "mean_mapq",
    "samtools_view_log",
]

write_tsv(OUTDIR / "read_assignments.tsv", all_read_assignments, read_assignment_fields)
write_tsv(OUTDIR / "ambiguous_read_assignments.tsv", all_ambiguous_assignments, ambiguous_fields)
write_tsv(OUTDIR / "unassigned_read_summary.tsv", all_unassigned_reasons, ["sample", "reason", "count"])
write_tsv(OUTDIR / "isoform_counts_long.tsv", all_isoform_counts, isoform_count_fields)
write_tsv(OUTDIR / "isoform_assignment_summary.tsv", all_isoform_counts, isoform_count_fields)
write_tsv(OUTDIR / "sample_assignment_summary.tsv", sample_summaries, sample_summary_fields)
write_tsv(OUTDIR / "assignment_issues.tsv", issue_rows, ["severity", "sample", "issue"])

write_tsv(
    OUTDIR / "assignment_parameters.tsv",
    [
        {"setting": "gtf_path", "value": str(gtf_path)},
        {"setting": "samtools_path", "value": samtools},
        {"setting": "min_isoform_overlap_bases", "value": min_overlap_bases},
        {"setting": "min_read_exonic_fraction", "value": min_read_exonic_fraction},
        {"setting": "junction_tolerance", "value": junction_tolerance},
        {"setting": "max_junction_conflicts", "value": max_junction_conflicts},
        {"setting": "transcript_models", "value": len(transcripts)},
    ],
    ["setting", "value"],
)

error_count = sum(1 for row in issue_rows if row["severity"] == "ERROR")
warning_count = sum(1 for row in issue_rows if row["severity"] == "WARNING")
assigned_total = sum(int(row["assigned_primary_alignments"]) for row in sample_summaries)
primary_total = sum(int(row["primary_alignments"]) for row in sample_summaries)
unique_total = sum(int(row["unique_best_assignments"]) for row in sample_summaries)
ambiguous_total = sum(int(row["ambiguous_best_assignments"]) for row in sample_summaries)

status = "ERROR" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "gtf_path": str(gtf_path),
    "sample_count": len(sample_summaries),
    "transcript_model_count": len(transcripts),
    "primary_alignment_count": primary_total,
    "assigned_primary_alignment_count": assigned_total,
    "unique_best_assignment_count": unique_total,
    "ambiguous_best_assignment_count": ambiguous_total,
    "assignment_fraction": assigned_total / primary_total if primary_total else 0,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "read_assignments": str(OUTDIR / "read_assignments.tsv"),
        "ambiguous_read_assignments": str(OUTDIR / "ambiguous_read_assignments.tsv"),
        "unassigned_read_summary": str(OUTDIR / "unassigned_read_summary.tsv"),
        "isoform_counts_long": str(OUTDIR / "isoform_counts_long.tsv"),
        "isoform_assignment_summary": str(OUTDIR / "isoform_assignment_summary.tsv"),
        "sample_assignment_summary": str(OUTDIR / "sample_assignment_summary.tsv"),
        "assignment_issues": str(OUTDIR / "assignment_issues.tsv"),
    },
}

with (OUTDIR / "assignment_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

rows_html = []
for row in sample_summaries:
    rows_html.append(
        "<tr>"
        f"<td>{row['sample']}</td>"
        f"<td>{row['primary_alignments']}</td>"
        f"<td>{row['assigned_primary_alignments']}</td>"
        f"<td>{row['unique_best_assignments']}</td>"
        f"<td>{row['ambiguous_best_assignments']}</td>"
        f"<td>{row['assignment_fraction']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Long-read isoform assignment</title>
</head>
<body>
  <h1>Long-read isoform assignment</h1>
  <ul>
    <li>Status: <code>{status}</code></li>
    <li>Samples: <code>{len(sample_summaries)}</code></li>
    <li>Transcript models: <code>{len(transcripts)}</code></li>
    <li>Primary alignments: <code>{primary_total}</code></li>
    <li>Assigned primary alignments: <code>{assigned_total}</code></li>
    <li>Unique best assignments: <code>{unique_total}</code></li>
    <li>Ambiguous best assignments: <code>{ambiguous_total}</code></li>
    <li>GTF: <code>{gtf_path}</code></li>
  </ul>

  <h2>Per-sample assignment</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Primary alignments</th>
        <th>Assigned</th>
        <th>Unique best</th>
        <th>Ambiguous best</th>
        <th>Assignment fraction</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="read_assignments.tsv">read_assignments.tsv</a></li>
    <li><a href="ambiguous_read_assignments.tsv">ambiguous_read_assignments.tsv</a></li>
    <li><a href="unassigned_read_summary.tsv">unassigned_read_summary.tsv</a></li>
    <li><a href="isoform_counts_long.tsv">isoform_counts_long.tsv</a></li>
    <li><a href="isoform_assignment_summary.tsv">isoform_assignment_summary.tsv</a></li>
    <li><a href="sample_assignment_summary.tsv">sample_assignment_summary.tsv</a></li>
    <li><a href="assignment_issues.tsv">assignment_issues.tsv</a></li>
    <li><a href="assignment_summary.json">assignment_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("Long-read isoform assignment complete.")
print(f"Status: {status}")
print(f"Samples: {len(sample_summaries)}")
print(f"Transcript models: {len(transcripts)}")
print(f"Assigned primary alignments: {assigned_total}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(
        f"Isoform assignment failed for {error_count} sample(s). "
        f"See {OUTDIR / 'assignment_issues.tsv'}"
    )

if assigned_total == 0:
    raise SystemExit(
        "No reads were assigned to annotated isoforms. "
        f"See {OUTDIR / 'assignment_issues.tsv'} and {OUTDIR / 'unassigned_read_summary.tsv'}"
    )