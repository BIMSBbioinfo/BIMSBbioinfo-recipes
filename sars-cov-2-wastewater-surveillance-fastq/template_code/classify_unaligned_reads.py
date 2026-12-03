#!/usr/bin/env python3
# language: python

import csv
import gzip
import html
import json
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("classify_unaligned_reads")
OUTDIR.mkdir(parents=True, exist_ok=True)

CLASSIFICATION_SUMMARY = OUTDIR / "classification_summary.tsv"
PER_SAMPLE_COUNTS = OUTDIR / "per_sample_taxonomy_counts.tsv"
MARKER_MATCH_DETAILS = OUTDIR / "marker_match_details.tsv"
MARKER_INDEX_SUMMARY = OUTDIR / "marker_index_summary.tsv"
ISSUES_CSV = OUTDIR / "classification_issues.csv"
SUMMARY_JSON = OUTDIR / "classify_unaligned_reads_summary.json"
REPORT_HTML = OUTDIR / "report.html"

KMER_SIZE = 21
MIN_UNIQUE_KMER_HITS = 2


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
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]


def open_fastq(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_fasta(path):
    records = []
    name = None
    description = ""
    seq_parts = []

    with path.open("r", encoding="utf-8") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records.append({
                        "name": name,
                        "description": description,
                        "sequence": "".join(seq_parts).upper(),
                    })

                header = line[1:].strip()
                parts = header.split(None, 1)
                name = parts[0]
                description = parts[1] if len(parts) > 1 else ""
                seq_parts = []
            else:
                if name is None:
                    raise ValueError(f"Sequence data found before FASTA header at line {line_number}")
                seq_parts.append(line)

    if name is not None:
        records.append({
            "name": name,
            "description": description,
            "sequence": "".join(seq_parts).upper(),
        })

    return records


def reverse_complement(seq):
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def clean_taxon_from_header(name, description):
    text = f"{name} {description}".strip()

    for token in text.replace(";", " ").split():
        if token.startswith("taxon="):
            return token.split("=", 1)[1].replace("_", " ")

    if "|" in name:
        parts = [part.strip() for part in name.split("|") if part.strip()]
        if len(parts) >= 2:
            return parts[1].replace("_", " ")

    if name.endswith("_marker"):
        return name[:-7].replace("_", " ")

    if name.endswith("-marker"):
        return name[:-7].replace("_", " ")

    return name.replace("_", " ")


def build_marker_index(marker_records, kmer_size):
    marker_rows = []
    kmer_to_markers = defaultdict(set)

    for record in marker_records:
        marker_id = record["name"]
        taxon = clean_taxon_from_header(record["name"], record["description"])
        seq = record["sequence"].upper()

        valid_kmers = set()

        for source_seq in [seq, reverse_complement(seq)]:
            for i in range(0, len(source_seq) - kmer_size + 1):
                kmer = source_seq[i:i + kmer_size]
                if "N" in kmer:
                    continue
                if set(kmer) <= set("ACGT"):
                    valid_kmers.add(kmer)

        for kmer in valid_kmers:
            kmer_to_markers[kmer].add((marker_id, taxon))

        marker_rows.append({
            "marker": marker_id,
            "taxon": taxon,
            "description": record["description"],
            "length": len(seq),
            "kmer_size": kmer_size,
            "unique_kmers": len(valid_kmers),
        })

    return kmer_to_markers, marker_rows


def read_fastq_records(path):
    with open_fastq(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break

            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()

            if not seq or not plus or not qual:
                yield {
                    "header": header.strip(),
                    "sequence": "",
                    "valid": False,
                }
                break

            yield {
                "header": header.strip(),
                "sequence": seq.strip().upper(),
                "valid": header.startswith("@") and plus.startswith("+") and len(seq.strip()) == len(qual.strip()),
            }


def classify_sequence(seq, kmer_to_markers, kmer_size):
    marker_hits = Counter()
    taxon_hits = Counter()
    informative_kmers = 0

    if len(seq) < kmer_size:
        return {
            "classification": "unclassified",
            "taxon": "unclassified",
            "marker": "",
            "unique_kmer_hits": 0,
            "informative_kmers": 0,
            "ambiguous": "no",
        }

    observed = set()

    for i in range(0, len(seq) - kmer_size + 1):
        kmer = seq[i:i + kmer_size]
        if "N" in kmer:
            continue
        if set(kmer) <= set("ACGT"):
            observed.add(kmer)

    for kmer in observed:
        matches = kmer_to_markers.get(kmer)
        if not matches:
            continue

        informative_kmers += 1
        for marker_id, taxon in matches:
            marker_hits[(marker_id, taxon)] += 1
            taxon_hits[taxon] += 1

    if not marker_hits:
        return {
            "classification": "unclassified",
            "taxon": "unclassified",
            "marker": "",
            "unique_kmer_hits": 0,
            "informative_kmers": informative_kmers,
            "ambiguous": "no",
        }

    best_marker, best_hits = marker_hits.most_common(1)[0]
    best_marker_id, best_taxon = best_marker

    tied_markers = [
        marker
        for marker, count in marker_hits.items()
        if count == best_hits
    ]

    if best_hits < MIN_UNIQUE_KMER_HITS:
        return {
            "classification": "unclassified",
            "taxon": "unclassified",
            "marker": best_marker_id,
            "unique_kmer_hits": best_hits,
            "informative_kmers": informative_kmers,
            "ambiguous": "no",
        }

    ambiguous = "yes" if len(tied_markers) > 1 else "no"

    if ambiguous == "yes":
        tied_taxa = sorted({taxon for _, taxon in tied_markers})
        if len(tied_taxa) > 1:
            return {
                "classification": "ambiguous",
                "taxon": ";".join(tied_taxa),
                "marker": ";".join(sorted(marker for marker, _ in tied_markers)),
                "unique_kmer_hits": best_hits,
                "informative_kmers": informative_kmers,
                "ambiguous": "yes",
            }

    return {
        "classification": "classified",
        "taxon": best_taxon,
        "marker": best_marker_id,
        "unique_kmer_hits": best_hits,
        "informative_kmers": informative_kmers,
        "ambiguous": ambiguous,
    }


def load_taxonomy_marker_fasta():
    resource_manifest = Path("check_sarscov2_reference_resources/resource_manifest.json")
    if resource_manifest.exists():
        with resource_manifest.open("r", encoding="utf-8") as fh:
            data = json.load(fh)

        marker_path = data.get("inputs", {}).get("taxonomy_markers_fasta")
        if marker_path:
            return Path(marker_path)

    input_json = Path("input.json")
    if input_json.exists():
        with input_json.open("r", encoding="utf-8") as fh:
            inputs = json.load(fh)

        marker_path = input_value(
            inputs,
            ["TAXONOMY_MARKERS_FASTA"],
            "input/reference/unaligned_taxonomy_markers.fasta",
        )
        return Path(marker_path)

    return Path("input/reference/unaligned_taxonomy_markers.fasta")


def html_table(rows, fields):
    if not rows:
        return "<p>No rows.</p>"

    header = "".join(f"<th>{html.escape(field)}</th>" for field in fields)
    body = []

    for row in rows:
        cells = "".join(
            f"<td>{html.escape(str(row.get(field, '')))}</td>"
            for field in fields
        )
        body.append(f"<tr>{cells}</tr>")

    return (
        '<table border="1" cellspacing="0" cellpadding="4">'
        f"<tr>{header}</tr>"
        + "".join(body)
        + "</table>"
    )


issues = []

unaligned_manifest_path = Path("filter_aligned_and_unaligned_reads/unaligned_read_manifest.tsv")
if not unaligned_manifest_path.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(unaligned_manifest_path),
        "issue": "Unaligned read manifest does not exist",
    })

marker_fasta = load_taxonomy_marker_fasta()
if not marker_fasta.exists():
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(marker_fasta),
        "issue": "Taxonomy marker FASTA does not exist",
    })

if issues:
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Unaligned-read classification setup failed. See {ISSUES_CSV}")

marker_records = read_fasta(marker_fasta)

if not marker_records:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(marker_fasta),
        "issue": "Taxonomy marker FASTA contains no records",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Unaligned-read classification setup failed. See {ISSUES_CSV}")

kmer_to_markers, marker_index_rows = build_marker_index(marker_records, KMER_SIZE)

if not kmer_to_markers:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "file": str(marker_fasta),
        "issue": "No usable marker k-mers could be generated",
    })
    write_csv(ISSUES_CSV, issues, ["severity", "sample", "file", "issue"])
    raise SystemExit(f"Unaligned-read classification setup failed. See {ISSUES_CSV}")

write_tsv(
    MARKER_INDEX_SUMMARY,
    marker_index_rows,
    ["marker", "taxon", "description", "length", "kmer_size", "unique_kmers"],
)

manifest_rows = read_tsv(unaligned_manifest_path)
summary_rows = []
taxon_count_rows = []
marker_detail_rows = []

for row in manifest_rows:
    sample = (row.get("sample") or "").strip()

    fastq_fields = [
        ("R1", row.get("r1_unaligned_fastq", "")),
        ("R2", row.get("r2_unaligned_fastq", "")),
        ("singletons", row.get("singletons_unaligned_fastq", "")),
        ("other", row.get("other_unaligned_fastq", "")),
    ]

    sample_taxon_counts = Counter()
    sample_class_counts = Counter()
    sample_marker_counts = Counter()
    sample_total_reads = 0
    sample_invalid_records = 0

    for read_group, fastq_value in fastq_fields:
        fastq_value = (fastq_value or "").strip()
        if not fastq_value:
            continue

        fastq_path = Path(fastq_value)

        if not fastq_path.exists():
            issues.append({
                "severity": "WARNING",
                "sample": sample,
                "file": str(fastq_path),
                "issue": "Unaligned FASTQ listed in manifest does not exist",
            })
            continue

        file_total = 0
        file_invalid = 0
        file_taxon_counts = Counter()
        file_class_counts = Counter()

        for record in read_fastq_records(fastq_path):
            file_total += 1
            sample_total_reads += 1

            if not record["valid"]:
                file_invalid += 1
                sample_invalid_records += 1
                sample_class_counts["invalid_fastq_record"] += 1
                file_class_counts["invalid_fastq_record"] += 1
                continue

            result = classify_sequence(record["sequence"], kmer_to_markers, KMER_SIZE)

            classification = result["classification"]
            taxon = result["taxon"]
            marker = result["marker"]

            sample_class_counts[classification] += 1
            file_class_counts[classification] += 1
            sample_taxon_counts[taxon] += 1
            file_taxon_counts[taxon] += 1

            if marker:
                sample_marker_counts[marker] += 1

            if classification in {"classified", "ambiguous"}:
                marker_detail_rows.append({
                    "sample": sample,
                    "read_group": read_group,
                    "read_id": record["header"].split()[0].lstrip("@"),
                    "classification": classification,
                    "taxon": taxon,
                    "marker": marker,
                    "unique_kmer_hits": result["unique_kmer_hits"],
                    "informative_kmers": result["informative_kmers"],
                    "ambiguous": result["ambiguous"],
                })

        summary_rows.append({
            "sample": sample,
            "read_group": read_group,
            "fastq": str(fastq_path),
            "reads_inspected": file_total,
            "invalid_fastq_records": file_invalid,
            "classified_reads": file_class_counts.get("classified", 0),
            "ambiguous_reads": file_class_counts.get("ambiguous", 0),
            "unclassified_reads": file_class_counts.get("unclassified", 0),
            "top_taxon": file_taxon_counts.most_common(1)[0][0] if file_taxon_counts else "",
            "top_taxon_reads": file_taxon_counts.most_common(1)[0][1] if file_taxon_counts else "",
        })

    if sample_total_reads == 0:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": "",
            "issue": "No unaligned reads were available for classification",
        })

    for taxon, count in sorted(sample_taxon_counts.items()):
        fraction = round(count / sample_total_reads, 5) if sample_total_reads else ""
        taxon_count_rows.append({
            "sample": sample,
            "taxon": taxon,
            "read_count": count,
            "read_fraction": fraction,
            "total_unaligned_reads": sample_total_reads,
        })

    if "classified" not in sample_class_counts and sample_total_reads > 0:
        issues.append({
            "severity": "WARNING",
            "sample": sample,
            "file": "",
            "issue": "No unaligned reads matched taxonomy markers",
        })

write_tsv(
    CLASSIFICATION_SUMMARY,
    summary_rows,
    [
        "sample",
        "read_group",
        "fastq",
        "reads_inspected",
        "invalid_fastq_records",
        "classified_reads",
        "ambiguous_reads",
        "unclassified_reads",
        "top_taxon",
        "top_taxon_reads",
    ],
)

write_tsv(
    PER_SAMPLE_COUNTS,
    taxon_count_rows,
    [
        "sample",
        "taxon",
        "read_count",
        "read_fraction",
        "total_unaligned_reads",
    ],
)

write_tsv(
    MARKER_MATCH_DETAILS,
    marker_detail_rows,
    [
        "sample",
        "read_group",
        "read_id",
        "classification",
        "taxon",
        "marker",
        "unique_kmer_hits",
        "informative_kmers",
        "ambiguous",
    ],
)

write_csv(
    ISSUES_CSV,
    issues,
    ["severity", "sample", "file", "issue"],
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

total_reads = sum(int(row["reads_inspected"]) for row in summary_rows)
total_classified = sum(int(row["classified_reads"]) for row in summary_rows)
total_ambiguous = sum(int(row["ambiguous_reads"]) for row in summary_rows)
total_unclassified = sum(int(row["unclassified_reads"]) for row in summary_rows)

status = "PASS"
if warning_count:
    status = "WARNING"
if error_count:
    status = "FAIL"

run_summary = {
    "status": status,
    "samples": len({row.get("sample", "") for row in manifest_rows if row.get("sample", "")}),
    "marker_fasta": str(marker_fasta),
    "marker_count": len(marker_records),
    "kmer_size": KMER_SIZE,
    "min_unique_kmer_hits": MIN_UNIQUE_KMER_HITS,
    "total_reads_inspected": total_reads,
    "classified_reads": total_classified,
    "ambiguous_reads": total_ambiguous,
    "unclassified_reads": total_unclassified,
    "warnings": warning_count,
    "errors": error_count,
    "outputs": {
        "classification_summary": str(CLASSIFICATION_SUMMARY),
        "per_sample_taxonomy_counts": str(PER_SAMPLE_COUNTS),
        "marker_match_details": str(MARKER_MATCH_DETAILS),
        "marker_index_summary": str(MARKER_INDEX_SUMMARY),
        "issues": str(ISSUES_CSV),
        "report": str(REPORT_HTML),
    },
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(run_summary, fh, indent=2)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>SARS-CoV-2 unaligned-read classification</title>
</head>
<body>
  <h1>SARS-CoV-2 unaligned-read classification</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <ul>
    <li>Samples: <code>{run_summary["samples"]}</code></li>
    <li>Markers: <code>{len(marker_records)}</code></li>
    <li>K-mer size: <code>{KMER_SIZE}</code></li>
    <li>Reads inspected: <code>{total_reads}</code></li>
    <li>Classified reads: <code>{total_classified}</code></li>
    <li>Ambiguous reads: <code>{total_ambiguous}</code></li>
    <li>Unclassified reads: <code>{total_unclassified}</code></li>
    <li>Warnings: <code>{warning_count}</code></li>
    <li>Errors: <code>{error_count}</code></li>
  </ul>

  <h2>Per-sample Taxonomy Counts</h2>
  {html_table(taxon_count_rows, ["sample", "taxon", "read_count", "read_fraction", "total_unaligned_reads"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="classification_summary.tsv">classification_summary.tsv</a></li>
    <li><a href="per_sample_taxonomy_counts.tsv">per_sample_taxonomy_counts.tsv</a></li>
    <li><a href="marker_match_details.tsv">marker_match_details.tsv</a></li>
    <li><a href="marker_index_summary.tsv">marker_index_summary.tsv</a></li>
    <li><a href="classification_issues.csv">classification_issues.csv</a></li>
    <li><a href="classify_unaligned_reads_summary.json">classify_unaligned_reads_summary.json</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(report, encoding="utf-8")

print("SARS-CoV-2 unaligned-read classification complete.")
print(f"Status: {status}")
print(f"Reads inspected: {total_reads}")
print(f"Classified reads: {total_classified}")
print(f"Outputs written to: {OUTDIR}")

if error_count:
    raise SystemExit(f"Unaligned-read classification failed. See {ISSUES_CSV}")