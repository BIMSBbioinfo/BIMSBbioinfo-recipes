#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("inspect_fastq_files")
VALIDATED_SAMPLES = Path("validate_bsseq_fastq_inputs/validated_samples.tsv")
INPUT_JSON = Path("input.json")

MAX_READS_PER_FILE = 50000
MAX_POSITION = 250

ADAPTERS = {
    "illumina_universal": "AGATCGGAAGAGC",
    "truseq_r1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "truseq_r2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    "nextera": "CTGTCTCTTATACACATCT",
    "small_fragment_adapter_r1": "GATCGGAAGAGCACACGTCT",
    "small_fragment_adapter_r2": "GATCGGAAGAGCGTCGTGTA",
}

OUTDIR.mkdir(parents=True, exist_ok=True)


def get_input_value(inputs, key, default):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def read_input_json():
    if not INPUT_JSON.exists():
        return {}

    with INPUT_JSON.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def detect_delimiter(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        header = fh.readline()

    if "\t" in header and "," not in header:
        return "\t"
    return ","


def read_table(path, delimiter=None):
    if delimiter is None:
        delimiter = detect_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        return [dict(row) for row in reader], list(reader.fieldnames or [])


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def open_fastq(path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def normalize_read_id(header):
    read_id = header.strip()
    if read_id.startswith("@"):
        read_id = read_id[1:]
    read_id = read_id.split()[0]
    if read_id.endswith("/1") or read_id.endswith("/2"):
        read_id = read_id[:-2]
    return read_id


def as_percent(value):
    if value is None or value == "":
        return ""
    return round(float(value) * 100, 3)


def find_first(row, keys, default=""):
    for key in keys:
        value = row.get(key)
        if value is not None and str(value).strip() != "":
            return str(value).strip()
    return default


def load_samples():
    if VALIDATED_SAMPLES.exists():
        rows, _ = read_table(VALIDATED_SAMPLES, delimiter="\t")
    else:
        inputs = read_input_json()
        sample_sheet = Path(get_input_value(inputs, "SAMPLE_SHEET", "input/sample_sheet.csv"))
        if not sample_sheet.exists():
            raise SystemExit(
                "Could not find validated samples or sample sheet. "
                f"Expected {VALIDATED_SAMPLES} or {sample_sheet}"
            )
        rows, _ = read_table(sample_sheet)

    samples = []

    for row in rows:
        sample = find_first(row, ["sample", "name", "sample_id"])
        condition = find_first(row, ["condition", "sample_type", "group"], "NA")
        replicate = find_first(row, ["replicate", "rep", "biological_replicate"], "")
        read1 = find_first(row, ["read1", "r1", "R1", "fastq_1", "fastq1"])
        read2 = find_first(row, ["read2", "r2", "R2", "fastq_2", "fastq2"])
        layout = find_first(row, ["library_layout", "layout"], "paired_end" if read2 else "single_end")
        library_type = find_first(row, ["library_type", "bisulfite_library_type"], "directional")

        if not sample:
            continue

        samples.append({
            "sample": sample,
            "condition": condition,
            "replicate": replicate,
            "read1": read1,
            "read2": read2,
            "library_layout": layout,
            "library_type": library_type,
        })

    if not samples:
        raise SystemExit("No samples found for FASTQ inspection.")

    return samples


def inspect_fastq_file(path, sample, mate):
    issues = []
    length_counts = Counter()
    base_counts_by_pos = defaultdict(Counter)
    quality_sum_by_pos = defaultdict(float)
    quality_count_by_pos = defaultdict(int)
    adapter_counts = Counter()
    first_read_ids = []

    read_count = 0
    total_bases = 0
    gc_bases = 0
    c_bases = 0
    n_bases = 0
    q20_bases = 0
    q30_bases = 0
    quality_total = 0
    quality_n = 0
    min_quality = None
    max_quality = None
    read_mean_qualities = []
    truncated = False

    if not path.exists():
        return {
            "summary": {
                "sample": sample,
                "mate": mate,
                "fastq_path": str(path),
                "exists": "no",
                "inspected_reads": 0,
                "inspection_limited": "no",
                "min_length": "",
                "median_length": "",
                "mean_length": "",
                "max_length": "",
                "mean_quality": "",
                "q20_fraction": "",
                "q30_fraction": "",
                "gc_fraction": "",
                "c_fraction": "",
                "n_fraction": "",
                "adapter_read_fraction": "",
                "status": "FAIL",
            },
            "length_rows": [],
            "base_rows": [],
            "quality_rows": [],
            "adapter_rows": [],
            "issues": [{
                "severity": "ERROR",
                "sample": sample,
                "mate": mate,
                "fastq_path": str(path),
                "issue": "FASTQ file does not exist",
            }],
            "first_read_ids": [],
        }

    try:
        with open_fastq(path) as fh:
            while True:
                header = fh.readline()

                if not header:
                    break

                seq = fh.readline()
                plus = fh.readline()
                qual = fh.readline()

                if not seq or not plus or not qual:
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "mate": mate,
                        "fastq_path": str(path),
                        "issue": f"Incomplete FASTQ record after read {read_count + 1}",
                    })
                    break

                header = header.rstrip("\n\r")
                seq = seq.rstrip("\n\r").upper()
                plus = plus.rstrip("\n\r")
                qual = qual.rstrip("\n\r")

                read_count += 1

                if len(first_read_ids) < 100:
                    first_read_ids.append(normalize_read_id(header))

                if not header.startswith("@"):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "mate": mate,
                        "fastq_path": str(path),
                        "issue": f"Read {read_count} header does not start with @",
                    })

                if not plus.startswith("+"):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "mate": mate,
                        "fastq_path": str(path),
                        "issue": f"Read {read_count} separator line does not start with +",
                    })

                if len(seq) != len(qual):
                    issues.append({
                        "severity": "ERROR",
                        "sample": sample,
                        "mate": mate,
                        "fastq_path": str(path),
                        "issue": f"Read {read_count} sequence and quality lengths differ",
                    })

                invalid = sorted(set(seq) - set("ACGTN"))
                if invalid:
                    issues.append({
                        "severity": "WARNING",
                        "sample": sample,
                        "mate": mate,
                        "fastq_path": str(path),
                        "issue": f"Read {read_count} contains non-ACGTN bases: {''.join(invalid)}",
                    })

                length = len(seq)
                length_counts[length] += 1
                total_bases += length
                gc_bases += seq.count("G") + seq.count("C")
                c_bases += seq.count("C")
                n_bases += seq.count("N")

                for adapter_name, adapter_seq in ADAPTERS.items():
                    if adapter_seq in seq:
                        adapter_counts[adapter_name] += 1

                qualities = [ord(ch) - 33 for ch in qual]
                if qualities:
                    local_min = min(qualities)
                    local_max = max(qualities)
                    min_quality = local_min if min_quality is None else min(min_quality, local_min)
                    max_quality = local_max if max_quality is None else max(max_quality, local_max)

                    if local_min < 0 or local_max > 93:
                        issues.append({
                            "severity": "ERROR",
                            "sample": sample,
                            "mate": mate,
                            "fastq_path": str(path),
                            "issue": f"Read {read_count} has invalid Phred+33 quality values",
                        })

                    read_mean_qualities.append(sum(qualities) / len(qualities))
                    q20_bases += sum(1 for q in qualities if q >= 20)
                    q30_bases += sum(1 for q in qualities if q >= 30)
                    quality_total += sum(qualities)
                    quality_n += len(qualities)

                for idx, base in enumerate(seq[:MAX_POSITION], start=1):
                    base_counts_by_pos[idx][base] += 1

                for idx, q in enumerate(qualities[:MAX_POSITION], start=1):
                    quality_sum_by_pos[idx] += q
                    quality_count_by_pos[idx] += 1

                if read_count >= MAX_READS_PER_FILE:
                    truncated = True
                    break

    except Exception as exc:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": f"FASTQ read failed: {exc}",
        })

    if read_count == 0:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": "No reads could be inspected",
        })

    lengths = []
    for length, count in length_counts.items():
        lengths.extend([length] * count)

    mean_length = statistics.mean(lengths) if lengths else ""
    median_length = statistics.median(lengths) if lengths else ""
    min_length = min(lengths) if lengths else ""
    max_length = max(lengths) if lengths else ""

    mean_quality = quality_total / quality_n if quality_n else ""
    q20_fraction = q20_bases / quality_n if quality_n else ""
    q30_fraction = q30_bases / quality_n if quality_n else ""
    gc_fraction = gc_bases / total_bases if total_bases else ""
    c_fraction = c_bases / total_bases if total_bases else ""
    n_fraction = n_bases / total_bases if total_bases else ""
    adapter_read_fraction = (
        sum(1 for _ in range(0))
    )

    adapter_hit_reads = 0
    if read_count > 0:
        per_adapter_total = sum(adapter_counts.values())
        adapter_hit_reads = min(per_adapter_total, read_count)

    adapter_fraction = adapter_hit_reads / read_count if read_count else ""

    if mean_quality != "" and mean_quality < 20:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": "Mean base quality is below Q20",
        })

    if adapter_fraction != "" and adapter_fraction > 0.20:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": "Adapter sequence detected in more than 20% of inspected reads",
        })

    if n_fraction != "" and n_fraction > 0.05:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": "N bases exceed 5% of inspected bases",
        })

    if median_length != "" and median_length < 30:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "mate": mate,
            "fastq_path": str(path),
            "issue": "Median read length is below 30 bp",
        })

    status = "PASS"
    if any(issue["severity"] == "ERROR" for issue in issues):
        status = "FAIL"
    elif any(issue["severity"] == "WARNING" for issue in issues):
        status = "WARNING"

    summary = {
        "sample": sample,
        "mate": mate,
        "fastq_path": str(path),
        "exists": "yes",
        "inspected_reads": read_count,
        "inspection_limited": "yes" if truncated else "no",
        "min_length": min_length,
        "median_length": round(median_length, 3) if median_length != "" else "",
        "mean_length": round(mean_length, 3) if mean_length != "" else "",
        "max_length": max_length,
        "mean_quality": round(mean_quality, 3) if mean_quality != "" else "",
        "q20_fraction": round(q20_fraction, 6) if q20_fraction != "" else "",
        "q30_fraction": round(q30_fraction, 6) if q30_fraction != "" else "",
        "gc_fraction": round(gc_fraction, 6) if gc_fraction != "" else "",
        "c_fraction": round(c_fraction, 6) if c_fraction != "" else "",
        "n_fraction": round(n_fraction, 6) if n_fraction != "" else "",
        "adapter_read_fraction": round(adapter_fraction, 6) if adapter_fraction != "" else "",
        "status": status,
    }

    length_rows = [
        {
            "sample": sample,
            "mate": mate,
            "length": length,
            "read_count": count,
        }
        for length, count in sorted(length_counts.items())
    ]

    base_rows = []
    for position in sorted(base_counts_by_pos):
        counts = base_counts_by_pos[position]
        total = sum(counts.values())
        row = {
            "sample": sample,
            "mate": mate,
            "position": position,
            "A": counts.get("A", 0),
            "C": counts.get("C", 0),
            "G": counts.get("G", 0),
            "T": counts.get("T", 0),
            "N": counts.get("N", 0),
            "other": total - sum(counts.get(base, 0) for base in "ACGTN"),
            "total": total,
        }
        for base in ["A", "C", "G", "T", "N"]:
            row[f"{base}_fraction"] = round(row[base] / total, 6) if total else ""
        base_rows.append(row)

    quality_rows = []
    for position in sorted(quality_sum_by_pos):
        count = quality_count_by_pos[position]
        quality_rows.append({
            "sample": sample,
            "mate": mate,
            "position": position,
            "mean_quality": round(quality_sum_by_pos[position] / count, 3) if count else "",
            "bases_observed": count,
        })

    adapter_rows = []
    for adapter_name, adapter_seq in ADAPTERS.items():
        count = adapter_counts.get(adapter_name, 0)
        adapter_rows.append({
            "sample": sample,
            "mate": mate,
            "adapter_name": adapter_name,
            "adapter_sequence": adapter_seq,
            "read_count": count,
            "read_fraction": round(count / read_count, 6) if read_count else "",
        })

    return {
        "summary": summary,
        "length_rows": length_rows,
        "base_rows": base_rows,
        "quality_rows": quality_rows,
        "adapter_rows": adapter_rows,
        "issues": issues,
        "first_read_ids": first_read_ids,
    }


def pair_consistency_issues(sample, r1_result, r2_result):
    issues = []

    if not r1_result or not r2_result:
        return issues

    r1_reads = int(r1_result["summary"].get("inspected_reads") or 0)
    r2_reads = int(r2_result["summary"].get("inspected_reads") or 0)

    if r1_reads != r2_reads:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "mate": "pair",
            "fastq_path": "",
            "issue": f"R1 and R2 inspected read counts differ: {r1_reads} vs {r2_reads}",
        })

    r1_ids = r1_result.get("first_read_ids", [])
    r2_ids = r2_result.get("first_read_ids", [])
    comparable = min(len(r1_ids), len(r2_ids))

    if comparable > 0:
        mismatches = sum(1 for i in range(comparable) if r1_ids[i] != r2_ids[i])
        if mismatches > 0:
            issues.append({
                "severity": "WARNING",
                "sample": sample,
                "mate": "pair",
                "fastq_path": "",
                "issue": f"{mismatches} of first {comparable} paired read IDs do not match exactly",
            })

    return issues


def svg_bar_chart(path, values, title, x_label, y_label):
    width = 900
    height = 520
    margin_left = 70
    margin_right = 30
    margin_top = 60
    margin_bottom = 80

    if not values:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="220">'
            '<text x="30" y="60">No data available</text></svg>',
            encoding="utf-8"
        )
        return

    items = sorted(values.items())
    if len(items) > 80:
        step = math.ceil(len(items) / 80)
        compressed = []
        for i in range(0, len(items), step):
            group = items[i:i + step]
            label = f"{group[0][0]}-{group[-1][0]}"
            total = sum(v for _, v in group)
            compressed.append((label, total))
        items = compressed

    max_value = max(v for _, v in items) or 1
    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom
    bar_gap = 2
    bar_width = max(2, (plot_width / len(items)) - bar_gap)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{width / 2}" y="{height - 18}" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(x_label)}</text>',
        f'<text transform="translate(18 {height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for idx, (label, value) in enumerate(items):
        x = margin_left + idx * (bar_width + bar_gap)
        h = (value / max_value) * plot_height
        y = margin_top + plot_height - h
        parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{bar_width:.2f}" height="{h:.2f}" fill="#4C78A8"/>')

        if idx % max(1, len(items) // 12) == 0:
            parts.append(
                f'<text x="{x + bar_width / 2:.2f}" y="{margin_top + plot_height + 16}" '
                f'text-anchor="middle" font-size="10" font-family="Arial">{html.escape(str(label))}</text>'
            )

    parts.append(f'<text x="{margin_left - 8}" y="{margin_top + 5}" text-anchor="end" font-size="11" font-family="Arial">{max_value}</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


def svg_line_chart(path, series, title, x_label, y_label, y_min=None, y_max=None):
    width = 900
    height = 520
    margin_left = 70
    margin_right = 160
    margin_top = 60
    margin_bottom = 70

    if not series:
        path.write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="220">'
            '<text x="30" y="60">No data available</text></svg>',
            encoding="utf-8"
        )
        return

    all_points = [point for points in series.values() for point in points]
    if not all_points:
        return

    x_values = [p[0] for p in all_points]
    y_values = [p[1] for p in all_points if p[1] is not None]

    if not y_values:
        return

    x_min = min(x_values)
    x_max = max(x_values)
    y_min = min(y_values) if y_min is None else y_min
    y_max = max(y_values) if y_max is None else y_max

    if x_min == x_max:
        x_max += 1
    if y_min == y_max:
        y_max += 1

    plot_width = width - margin_left - margin_right
    plot_height = height - margin_top - margin_bottom

    colors = ["#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2", "#9D755D"]

    def scale_x(x):
        return margin_left + ((x - x_min) / (x_max - x_min)) * plot_width

    def scale_y(y):
        return margin_top + plot_height - ((y - y_min) / (y_max - y_min)) * plot_height

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-size="20" font-family="Arial">{html.escape(title)}</text>',
        f'<text x="{width / 2}" y="{height - 18}" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(x_label)}</text>',
        f'<text transform="translate(18 {height / 2}) rotate(-90)" text-anchor="middle" font-size="13" font-family="Arial">{html.escape(y_label)}</text>',
        f'<line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{margin_top + plot_height}" stroke="#333"/>',
        f'<line x1="{margin_left}" y1="{margin_top + plot_height}" x2="{margin_left + plot_width}" y2="{margin_top + plot_height}" stroke="#333"/>',
    ]

    for idx, (label, points) in enumerate(series.items()):
        color = colors[idx % len(colors)]
        clean_points = [(x, y) for x, y in points if y is not None]
        if not clean_points:
            continue

        point_string = " ".join(f"{scale_x(x):.2f},{scale_y(y):.2f}" for x, y in clean_points)
        parts.append(f'<polyline points="{point_string}" fill="none" stroke="{color}" stroke-width="2"/>')
        legend_y = margin_top + 22 * idx
        parts.append(f'<rect x="{width - margin_right + 20}" y="{legend_y - 10}" width="12" height="12" fill="{color}"/>')
        parts.append(f'<text x="{width - margin_right + 38}" y="{legend_y}" font-size="12" font-family="Arial">{html.escape(label)}</text>')

    parts.append(f'<text x="{margin_left - 8}" y="{margin_top + 5}" text-anchor="end" font-size="11" font-family="Arial">{round(y_max, 2)}</text>')
    parts.append(f'<text x="{margin_left - 8}" y="{margin_top + plot_height}" text-anchor="end" font-size="11" font-family="Arial">{round(y_min, 2)}</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts), encoding="utf-8")


samples = load_samples()

summary_rows = []
sample_pair_rows = []
length_rows = []
base_rows = []
quality_rows = []
adapter_rows = []
issue_rows = []

results_by_sample = {}

for sample_row in samples:
    sample = sample_row["sample"]
    read1 = Path(sample_row["read1"])
    read2 = Path(sample_row["read2"]) if sample_row["read2"] else None

    r1_result = inspect_fastq_file(read1, sample, "R1")
    results_by_sample.setdefault(sample, {})["R1"] = r1_result

    summary_rows.append(r1_result["summary"])
    length_rows.extend(r1_result["length_rows"])
    base_rows.extend(r1_result["base_rows"])
    quality_rows.extend(r1_result["quality_rows"])
    adapter_rows.extend(r1_result["adapter_rows"])
    issue_rows.extend(r1_result["issues"])

    r2_result = None
    if read2:
        r2_result = inspect_fastq_file(read2, sample, "R2")
        results_by_sample.setdefault(sample, {})["R2"] = r2_result

        summary_rows.append(r2_result["summary"])
        length_rows.extend(r2_result["length_rows"])
        base_rows.extend(r2_result["base_rows"])
        quality_rows.extend(r2_result["quality_rows"])
        adapter_rows.extend(r2_result["adapter_rows"])
        issue_rows.extend(r2_result["issues"])

        pair_issues = pair_consistency_issues(sample, r1_result, r2_result)
        issue_rows.extend(pair_issues)

    sample_pair_rows.append({
        "sample": sample,
        "condition": sample_row["condition"],
        "replicate": sample_row["replicate"],
        "library_layout": sample_row["library_layout"],
        "library_type": sample_row["library_type"],
        "read1": str(read1),
        "read2": str(read2) if read2 else "",
        "r1_inspected_reads": r1_result["summary"].get("inspected_reads", ""),
        "r2_inspected_reads": r2_result["summary"].get("inspected_reads", "") if r2_result else "",
        "r1_mean_quality": r1_result["summary"].get("mean_quality", ""),
        "r2_mean_quality": r2_result["summary"].get("mean_quality", "") if r2_result else "",
        "r1_adapter_read_fraction": r1_result["summary"].get("adapter_read_fraction", ""),
        "r2_adapter_read_fraction": r2_result["summary"].get("adapter_read_fraction", "") if r2_result else "",
    })

has_errors = any(row["severity"] == "ERROR" for row in issue_rows)
has_warnings = any(row["severity"] == "WARNING" for row in issue_rows)
status = "FAIL" if has_errors else "WARNING" if has_warnings else "PASS"

write_tsv(
    OUTDIR / "fastq_qc_summary.tsv",
    summary_rows,
    [
        "sample",
        "mate",
        "fastq_path",
        "exists",
        "inspected_reads",
        "inspection_limited",
        "min_length",
        "median_length",
        "mean_length",
        "max_length",
        "mean_quality",
        "q20_fraction",
        "q30_fraction",
        "gc_fraction",
        "c_fraction",
        "n_fraction",
        "adapter_read_fraction",
        "status",
    ],
)

write_tsv(
    OUTDIR / "sample_pair_summary.tsv",
    sample_pair_rows,
    [
        "sample",
        "condition",
        "replicate",
        "library_layout",
        "library_type",
        "read1",
        "read2",
        "r1_inspected_reads",
        "r2_inspected_reads",
        "r1_mean_quality",
        "r2_mean_quality",
        "r1_adapter_read_fraction",
        "r2_adapter_read_fraction",
    ],
)

write_tsv(
    OUTDIR / "read_length_distribution.tsv",
    length_rows,
    ["sample", "mate", "length", "read_count"],
)

write_tsv(
    OUTDIR / "base_composition_by_position.tsv",
    base_rows,
    [
        "sample",
        "mate",
        "position",
        "A",
        "C",
        "G",
        "T",
        "N",
        "other",
        "total",
        "A_fraction",
        "C_fraction",
        "G_fraction",
        "T_fraction",
        "N_fraction",
    ],
)

write_tsv(
    OUTDIR / "quality_by_position.tsv",
    quality_rows,
    ["sample", "mate", "position", "mean_quality", "bases_observed"],
)

write_tsv(
    OUTDIR / "adapter_summary.tsv",
    adapter_rows,
    ["sample", "mate", "adapter_name", "adapter_sequence", "read_count", "read_fraction"],
)

write_csv(
    OUTDIR / "fastq_qc_issues.csv",
    issue_rows,
    ["severity", "sample", "mate", "fastq_path", "issue"],
)

length_totals = Counter()
for row in length_rows:
    length_totals[int(row["length"])] += int(row["read_count"])

svg_bar_chart(
    OUTDIR / "read_length_distribution.svg",
    length_totals,
    "Read Length Distribution",
    "Read length",
    "Inspected reads",
)

quality_series = defaultdict(list)
for row in quality_rows:
    label = row["mate"]
    quality_series[label].append((int(row["position"]), float(row["mean_quality"])))

svg_line_chart(
    OUTDIR / "mean_quality_by_position.svg",
    dict(sorted(quality_series.items())),
    "Mean Base Quality by Position",
    "Position",
    "Mean Phred quality",
    y_min=0,
    y_max=45,
)

base_aggregate = defaultdict(Counter)
for row in base_rows:
    position = int(row["position"])
    for base in ["A", "C", "G", "T", "N"]:
        base_aggregate[position][base] += int(row[base])

base_series = defaultdict(list)
for position in sorted(base_aggregate):
    total = sum(base_aggregate[position].values())
    if total == 0:
        continue
    for base in ["A", "C", "G", "T", "N"]:
        base_series[base].append((position, base_aggregate[position][base] / total))

svg_line_chart(
    OUTDIR / "base_composition_by_position.svg",
    dict(base_series),
    "Base Composition by Position",
    "Position",
    "Base fraction",
    y_min=0,
    y_max=1,
)

inspection_summary = {
    "status": status,
    "sample_count": len(samples),
    "fastq_file_count": len(summary_rows),
    "max_reads_per_file": MAX_READS_PER_FILE,
    "total_inspected_reads": sum(int(row.get("inspected_reads") or 0) for row in summary_rows),
    "warning_count": sum(1 for row in issue_rows if row["severity"] == "WARNING"),
    "error_count": sum(1 for row in issue_rows if row["severity"] == "ERROR"),
    "outputs": {
        "fastq_qc_summary": str(OUTDIR / "fastq_qc_summary.tsv"),
        "sample_pair_summary": str(OUTDIR / "sample_pair_summary.tsv"),
        "read_length_distribution": str(OUTDIR / "read_length_distribution.tsv"),
        "base_composition_by_position": str(OUTDIR / "base_composition_by_position.tsv"),
        "quality_by_position": str(OUTDIR / "quality_by_position.tsv"),
        "adapter_summary": str(OUTDIR / "adapter_summary.tsv"),
        "issues": str(OUTDIR / "fastq_qc_issues.csv"),
        "report": str(OUTDIR / "report.html"),
    },
}

with (OUTDIR / "inspection_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(inspection_summary, fh, indent=2)

summary_table_rows = []
for row in summary_rows:
    summary_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['mate']))}</td>"
        f"<td>{html.escape(str(row['inspected_reads']))}</td>"
        f"<td>{html.escape(str(row['median_length']))}</td>"
        f"<td>{html.escape(str(row['mean_quality']))}</td>"
        f"<td>{html.escape(str(as_percent(row['q30_fraction'])))}</td>"
        f"<td>{html.escape(str(as_percent(row['adapter_read_fraction'])))}</td>"
        f"<td>{html.escape(str(row['status']))}</td>"
        "</tr>"
    )

issue_table_rows = []
for row in issue_rows[:200]:
    issue_table_rows.append(
        "<tr>"
        f"<td>{html.escape(str(row['severity']))}</td>"
        f"<td>{html.escape(str(row['sample']))}</td>"
        f"<td>{html.escape(str(row['mate']))}</td>"
        f"<td>{html.escape(str(row['issue']))}</td>"
        "</tr>"
    )

if not issue_table_rows:
    issue_table_rows.append("<tr><td colspan=\"4\">No issues detected.</td></tr>")

report_html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>BS-seq FASTQ inspection</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.35; }}
    table {{ border-collapse: collapse; margin: 1rem 0; width: 100%; }}
    th, td {{ border: 1px solid #ddd; padding: 0.45rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
    img {{ max-width: 100%; border: 1px solid #ddd; margin: 1rem 0; }}
  </style>
</head>
<body>
  <h1>BS-seq FASTQ inspection</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>
  <ul>
    <li>Samples: <code>{len(samples)}</code></li>
    <li>FASTQ files: <code>{len(summary_rows)}</code></li>
    <li>Total inspected reads: <code>{inspection_summary["total_inspected_reads"]}</code></li>
    <li>Maximum inspected reads per file: <code>{MAX_READS_PER_FILE}</code></li>
    <li>Warnings: <code>{inspection_summary["warning_count"]}</code></li>
    <li>Errors: <code>{inspection_summary["error_count"]}</code></li>
  </ul>

  <h2>Plots</h2>
  <p><a href="read_length_distribution.svg">Read length distribution</a></p>
  <p><a href="mean_quality_by_position.svg">Mean quality by position</a></p>
  <p><a href="base_composition_by_position.svg">Base composition by position</a></p>

  <h2>FASTQ summary</h2>
  <table>
    <thead>
      <tr>
        <th>Sample</th>
        <th>Mate</th>
        <th>Inspected reads</th>
        <th>Median length</th>
        <th>Mean quality</th>
        <th>Q30 bases (%)</th>
        <th>Adapter reads (%)</th>
        <th>Status</th>
      </tr>
    </thead>
    <tbody>
      {''.join(summary_table_rows)}
    </tbody>
  </table>

  <h2>Issues</h2>
  <table>
    <thead>
      <tr>
        <th>Severity</th>
        <th>Sample</th>
        <th>Mate</th>
        <th>Issue</th>
      </tr>
    </thead>
    <tbody>
      {''.join(issue_table_rows)}
    </tbody>
  </table>

  <h2>Output tables</h2>
  <ul>
    <li><a href="fastq_qc_summary.tsv">fastq_qc_summary.tsv</a></li>
    <li><a href="sample_pair_summary.tsv">sample_pair_summary.tsv</a></li>
    <li><a href="read_length_distribution.tsv">read_length_distribution.tsv</a></li>
    <li><a href="base_composition_by_position.tsv">base_composition_by_position.tsv</a></li>
    <li><a href="quality_by_position.tsv">quality_by_position.tsv</a></li>
    <li><a href="adapter_summary.tsv">adapter_summary.tsv</a></li>
    <li><a href="fastq_qc_issues.csv">fastq_qc_issues.csv</a></li>
    <li><a href="inspection_summary.json">inspection_summary.json</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report_html, encoding="utf-8")

print("BS-seq FASTQ inspection complete.")
print(f"Status: {status}")
print(f"Samples: {len(samples)}")
print(f"FASTQ files: {len(summary_rows)}")
print(f"Total inspected reads: {inspection_summary['total_inspected_reads']}")
print(f"Outputs written to: {OUTDIR}")

if has_errors:
    raise SystemExit(f"FASTQ inspection failed. See {OUTDIR / 'fastq_qc_issues.csv'}")