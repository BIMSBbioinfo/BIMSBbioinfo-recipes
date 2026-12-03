#!/usr/bin/env python3
# language: python

import csv
import json
import shutil
from datetime import datetime
from pathlib import Path


OUTDIR = Path("build_isoform_count_matrix")
OUTDIR.mkdir(parents=True, exist_ok=True)

ASSIGNMENT_COUNTS = Path("assign_reads_to_isoforms/isoform_counts_long.tsv")
PREPARED_METADATA = Path("prepare_sample_metadata/sample_metadata.tsv")
PREPARED_COLDATA = Path("prepare_sample_metadata/coldata.tsv")
PREPARED_CONTRASTS = Path("prepare_sample_metadata/contrasts.tsv")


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


def write_tsv(path, rows, fieldnames):
    with Path(path).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def parse_count(value, sample, isoform_id, column):
    try:
        numeric = float(value)
    except Exception:
        raise SystemExit(
            f"Invalid numeric value in {column} for sample {sample}, isoform {isoform_id}: {value}"
        )

    if numeric < 0:
        raise SystemExit(
            f"Negative count in {column} for sample {sample}, isoform {isoform_id}: {value}"
        )

    rounded = int(round(numeric))
    if abs(numeric - rounded) > 1e-8:
        raise SystemExit(
            f"Non-integer count in {column} for sample {sample}, isoform {isoform_id}: {value}"
        )

    return rounded


def copy_if_exists(source, destination):
    source = Path(source)
    destination = Path(destination)

    if source.exists():
        shutil.copyfile(source, destination)
        return str(destination)

    return ""


metadata_path = PREPARED_METADATA if PREPARED_METADATA.exists() else PREPARED_COLDATA
_, metadata_rows = read_tsv(metadata_path)

if not metadata_rows:
    raise SystemExit("Prepared sample metadata contains no samples.")

if "sample" not in metadata_rows[0]:
    raise SystemExit(f"Prepared metadata must contain a sample column: {metadata_path}")

sample_order = []
seen_samples = set()

for row in metadata_rows:
    sample = row["sample"].strip()
    if not sample:
        continue
    if sample in seen_samples:
        raise SystemExit(f"Duplicate sample in prepared metadata: {sample}")
    sample_order.append(sample)
    seen_samples.add(sample)

if not sample_order:
    raise SystemExit("No valid samples found in prepared metadata.")

_, assignment_rows = read_tsv(ASSIGNMENT_COUNTS)

required_assignment_cols = {
    "sample",
    "isoform_id",
    "gene_id",
    "gene_name",
    "assigned_reads",
    "unique_reads",
    "ambiguous_best_reads",
}

missing_assignment_cols = required_assignment_cols - set(assignment_rows[0].keys())
if missing_assignment_cols:
    raise SystemExit(
        "Isoform assignment table missing columns: "
        + ", ".join(sorted(missing_assignment_cols))
    )

isoform_metadata = {}
assigned_counts = {}
unique_counts = {}
ambiguous_counts = {}

for row in assignment_rows:
    sample = row["sample"].strip()
    isoform_id = row["isoform_id"].strip()

    if not sample or not isoform_id:
        continue

    if sample not in seen_samples:
        continue

    if isoform_id not in isoform_metadata:
        isoform_metadata[isoform_id] = {
            "isoform_id": isoform_id,
            "gene_id": row.get("gene_id", ""),
            "gene_name": row.get("gene_name", ""),
            "seqname": row.get("seqname", ""),
            "strand": row.get("strand", ""),
            "transcript_start": row.get("transcript_start", ""),
            "transcript_end": row.get("transcript_end", ""),
            "transcript_length": row.get("transcript_length", ""),
        }

    assigned_counts.setdefault(isoform_id, {})[sample] = parse_count(
        row.get("assigned_reads", "0"),
        sample,
        isoform_id,
        "assigned_reads",
    )

    unique_counts.setdefault(isoform_id, {})[sample] = parse_count(
        row.get("unique_reads", "0"),
        sample,
        isoform_id,
        "unique_reads",
    )

    ambiguous_counts.setdefault(isoform_id, {})[sample] = parse_count(
        row.get("ambiguous_best_reads", "0"),
        sample,
        isoform_id,
        "ambiguous_best_reads",
    )

if not isoform_metadata:
    raise SystemExit("No isoform count rows matched the prepared sample metadata.")

isoform_ids = sorted(
    isoform_metadata,
    key=lambda isoform_id: (
        isoform_metadata[isoform_id].get("gene_id", ""),
        isoform_id,
    ),
)

matrix_fields = [
    "isoform_id",
    "gene_id",
    "gene_name",
    "transcript_length",
] + sample_order

metadata_fields = [
    "isoform_id",
    "gene_id",
    "gene_name",
    "seqname",
    "strand",
    "transcript_start",
    "transcript_end",
    "transcript_length",
]

raw_matrix_rows = []
unique_matrix_rows = []
ambiguous_matrix_rows = []
cpm_matrix_rows = []
isoform_metadata_rows = []

sample_totals = {sample: 0 for sample in sample_order}

for isoform_id in isoform_ids:
    for sample in sample_order:
        sample_totals[sample] += assigned_counts.get(isoform_id, {}).get(sample, 0)

for isoform_id in isoform_ids:
    meta = isoform_metadata[isoform_id]

    raw_row = {
        "isoform_id": isoform_id,
        "gene_id": meta.get("gene_id", ""),
        "gene_name": meta.get("gene_name", ""),
        "transcript_length": meta.get("transcript_length", ""),
    }

    unique_row = dict(raw_row)
    ambiguous_row = dict(raw_row)
    cpm_row = dict(raw_row)

    for sample in sample_order:
        assigned = assigned_counts.get(isoform_id, {}).get(sample, 0)
        unique = unique_counts.get(isoform_id, {}).get(sample, 0)
        ambiguous = ambiguous_counts.get(isoform_id, {}).get(sample, 0)

        raw_row[sample] = assigned
        unique_row[sample] = unique
        ambiguous_row[sample] = ambiguous

        total = sample_totals.get(sample, 0)
        cpm_row[sample] = f"{assigned / total * 1000000:.6f}" if total > 0 else "0.000000"

    raw_matrix_rows.append(raw_row)
    unique_matrix_rows.append(unique_row)
    ambiguous_matrix_rows.append(ambiguous_row)
    cpm_matrix_rows.append(cpm_row)

    isoform_metadata_rows.append({
        "isoform_id": isoform_id,
        "gene_id": meta.get("gene_id", ""),
        "gene_name": meta.get("gene_name", ""),
        "seqname": meta.get("seqname", ""),
        "strand": meta.get("strand", ""),
        "transcript_start": meta.get("transcript_start", ""),
        "transcript_end": meta.get("transcript_end", ""),
        "transcript_length": meta.get("transcript_length", ""),
    })

raw_counts_path = OUTDIR / "isoform_counts.tsv"
unique_counts_path = OUTDIR / "unique_isoform_counts.tsv"
ambiguous_counts_path = OUTDIR / "ambiguous_isoform_counts.tsv"
cpm_counts_path = OUTDIR / "isoform_counts_cpm.tsv"
metadata_out_path = OUTDIR / "isoform_metadata.tsv"

write_tsv(raw_counts_path, raw_matrix_rows, matrix_fields)
write_tsv(unique_counts_path, unique_matrix_rows, matrix_fields)
write_tsv(ambiguous_counts_path, ambiguous_matrix_rows, matrix_fields)
write_tsv(cpm_counts_path, cpm_matrix_rows, matrix_fields)
write_tsv(metadata_out_path, isoform_metadata_rows, metadata_fields)

sample_metadata_out = copy_if_exists(metadata_path, OUTDIR / "sample_metadata.tsv")
coldata_out = copy_if_exists(PREPARED_COLDATA, OUTDIR / "coldata.tsv")
contrasts_out = copy_if_exists(PREPARED_CONTRASTS, OUTDIR / "contrasts.tsv")

sample_summary_rows = []
for sample in sample_order:
    detected_isoforms = sum(
        1 for isoform_id in isoform_ids
        if assigned_counts.get(isoform_id, {}).get(sample, 0) > 0
    )
    unique_total = sum(
        unique_counts.get(isoform_id, {}).get(sample, 0)
        for isoform_id in isoform_ids
    )
    ambiguous_total = sum(
        ambiguous_counts.get(isoform_id, {}).get(sample, 0)
        for isoform_id in isoform_ids
    )

    sample_summary_rows.append({
        "sample": sample,
        "total_assigned_reads": sample_totals[sample],
        "unique_isoform_reads": unique_total,
        "ambiguous_best_isoform_reads": ambiguous_total,
        "detected_isoforms": detected_isoforms,
    })

write_tsv(
    OUTDIR / "sample_count_summary.tsv",
    sample_summary_rows,
    [
        "sample",
        "total_assigned_reads",
        "unique_isoform_reads",
        "ambiguous_best_isoform_reads",
        "detected_isoforms",
    ],
)

detected_isoforms_total = sum(
    1 for row in raw_matrix_rows
    if sum(int(row[sample]) for sample in sample_order) > 0
)

zero_isoforms_total = len(raw_matrix_rows) - detected_isoforms_total

summary_rows = [
    {"metric": "sample_count", "value": len(sample_order)},
    {"metric": "isoform_count", "value": len(raw_matrix_rows)},
    {"metric": "detected_isoforms", "value": detected_isoforms_total},
    {"metric": "zero_count_isoforms", "value": zero_isoforms_total},
    {"metric": "total_assigned_reads", "value": sum(sample_totals.values())},
]

write_tsv(OUTDIR / "count_matrix_summary.tsv", summary_rows, ["metric", "value"])

output_paths = [
    {"name": "ISOFORM_COUNTS", "path": str(raw_counts_path)},
    {"name": "UNIQUE_ISOFORM_COUNTS", "path": str(unique_counts_path)},
    {"name": "AMBIGUOUS_ISOFORM_COUNTS", "path": str(ambiguous_counts_path)},
    {"name": "ISOFORM_COUNTS_CPM", "path": str(cpm_counts_path)},
    {"name": "ISOFORM_METADATA", "path": str(metadata_out_path)},
    {"name": "SAMPLE_METADATA", "path": sample_metadata_out},
    {"name": "COLDATA", "path": coldata_out},
    {"name": "CONTRASTS", "path": contrasts_out},
]

write_tsv(OUTDIR / "output_paths.tsv", output_paths, ["name", "path"])

summary = {
    "status": "PASS",
    "created_at": datetime.now().isoformat(timespec="seconds"),
    "input_isoform_assignments": str(ASSIGNMENT_COUNTS),
    "input_sample_metadata": str(metadata_path),
    "sample_count": len(sample_order),
    "isoform_count": len(raw_matrix_rows),
    "detected_isoforms": detected_isoforms_total,
    "zero_count_isoforms": zero_isoforms_total,
    "sample_order": sample_order,
    "outputs": {
        "isoform_counts": str(raw_counts_path),
        "unique_isoform_counts": str(unique_counts_path),
        "ambiguous_isoform_counts": str(ambiguous_counts_path),
        "isoform_counts_cpm": str(cpm_counts_path),
        "isoform_metadata": str(metadata_out_path),
        "sample_metadata": sample_metadata_out,
        "coldata": coldata_out,
        "contrasts": contrasts_out,
        "sample_count_summary": str(OUTDIR / "sample_count_summary.tsv"),
        "count_matrix_summary": str(OUTDIR / "count_matrix_summary.tsv"),
        "output_paths": str(OUTDIR / "output_paths.tsv"),
    },
}

with (OUTDIR / "count_matrix_summary.json").open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

rows_html = []
for row in sample_summary_rows:
    rows_html.append(
        "<tr>"
        f"<td>{row['sample']}</td>"
        f"<td>{row['total_assigned_reads']}</td>"
        f"<td>{row['unique_isoform_reads']}</td>"
        f"<td>{row['ambiguous_best_isoform_reads']}</td>"
        f"<td>{row['detected_isoforms']}</td>"
        "</tr>"
    )

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Isoform count matrix</title>
</head>
<body>
  <h1>Isoform count matrix</h1>
  <ul>
    <li>Status: <code>PASS</code></li>
    <li>Samples: <code>{len(sample_order)}</code></li>
    <li>Isoforms: <code>{len(raw_matrix_rows)}</code></li>
    <li>Detected isoforms: <code>{detected_isoforms_total}</code></li>
    <li>Total assigned reads: <code>{sum(sample_totals.values())}</code></li>
  </ul>

  <h2>Per-sample counts</h2>
  <table border="1" cellpadding="4" cellspacing="0">
    <thead>
      <tr>
        <th>Sample</th>
        <th>Total assigned reads</th>
        <th>Unique isoform reads</th>
        <th>Ambiguous best isoform reads</th>
        <th>Detected isoforms</th>
      </tr>
    </thead>
    <tbody>
      {''.join(rows_html)}
    </tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="isoform_counts.tsv">isoform_counts.tsv</a></li>
    <li><a href="unique_isoform_counts.tsv">unique_isoform_counts.tsv</a></li>
    <li><a href="ambiguous_isoform_counts.tsv">ambiguous_isoform_counts.tsv</a></li>
    <li><a href="isoform_counts_cpm.tsv">isoform_counts_cpm.tsv</a></li>
    <li><a href="isoform_metadata.tsv">isoform_metadata.tsv</a></li>
    <li><a href="sample_count_summary.tsv">sample_count_summary.tsv</a></li>
    <li><a href="count_matrix_summary.tsv">count_matrix_summary.tsv</a></li>
    <li><a href="count_matrix_summary.json">count_matrix_summary.json</a></li>
    <li><a href="output_paths.tsv">output_paths.tsv</a></li>
  </ul>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(html, encoding="utf-8")

print("Isoform count matrix built.")
print(f"Samples: {len(sample_order)}")
print(f"Isoforms: {len(raw_matrix_rows)}")
print(f"Detected isoforms: {detected_isoforms_total}")
print(f"Raw count matrix: {raw_counts_path}")
print(f"Outputs written to: {OUTDIR}")