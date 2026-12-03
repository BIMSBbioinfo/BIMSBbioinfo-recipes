#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


OUTDIR = Path("prepare_sample_metadata")
VALIDATE_DIR = Path("validate_riboseq_inputs")
OUTDIR.mkdir(parents=True, exist_ok=True)

INPUT_JSON = Path("input.json")

RIBO_MANIFEST = VALIDATE_DIR / "riboseq_fastq_manifest.tsv"
RNASEQ_MANIFEST = VALIDATE_DIR / "rnaseq_fastq_manifest.tsv"
VALIDATED_SAMPLE_MANIFEST = VALIDATE_DIR / "sample_manifest.tsv"
VALIDATED_CONTRASTS = VALIDATE_DIR / "contrast_manifest.tsv"

COLDATA_ALL = OUTDIR / "coldata.tsv"
SAMPLE_METADATA_OUT = OUTDIR / "sample_metadata.tsv"
RIBO_COLDATA = OUTDIR / "riboseq_coldata.tsv"
RNASEQ_COLDATA = OUTDIR / "rnaseq_coldata.tsv"
CONTRASTS_OUT = OUTDIR / "contrasts.tsv"
MATCHED_SAMPLES = OUTDIR / "matched_riboseq_rnaseq_samples.tsv"
CONDITION_SUMMARY = OUTDIR / "condition_summary.tsv"
DESIGN_ISSUES = OUTDIR / "design_issues.csv"
SUMMARY_JSON = OUTDIR / "metadata_summary.json"
BRANCH_STATUS_JSON = OUTDIR / "assay_branch_status.json"
REPORT_HTML = OUTDIR / "sample_metadata_report.html"


def get_input_value(inputs, key, default=""):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def normalize_column_name(name):
    name = (name or "").strip().lower()
    name = re.sub(r"[^a-z0-9]+", "_", name)
    return name.strip("_")


def canonical_assay(value):
    value = normalize_column_name(value)

    if value in ("ribo", "riboseq", "ribo_seq", "rpf", "footprint", "footprints"):
        return "riboseq"

    if value in ("rna", "rnaseq", "rna_seq", "mrna", "transcriptome"):
        return "rnaseq"

    return value


def detect_delimiter(path):
    with path.open("r", encoding="utf-8-sig", errors="replace") as fh:
        first = fh.readline()
    return "\t" if "\t" in first else ","


def read_table(path, required=False):
    rows = []
    path = Path(path)

    if not path.exists():
        if required:
            raise SystemExit(f"Required table does not exist: {path}")
        return rows

    delimiter = detect_delimiter(path)

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)

        if not reader.fieldnames:
            if required:
                raise SystemExit(f"Required table has no header: {path}")
            return rows

        for raw_row in reader:
            row = {
                normalize_column_name(key): (value or "").strip()
                for key, value in raw_row.items()
            }

            if any(row.values()):
                rows.append(row)

    return rows


def sample_from_row(row):
    return (
        row.get("sample")
        or row.get("sample_id")
        or row.get("name")
        or row.get("library")
        or row.get("library_id")
        or ""
    ).strip()


def biological_sample_from_row(row, sample):
    return (
        row.get("biological_sample")
        or row.get("biosample")
        or row.get("subject")
        or row.get("donor")
        or row.get("replicate_id")
        or sample
    ).strip()


def condition_from_row(row):
    return (
        row.get("condition")
        or row.get("sample_type")
        or row.get("group")
        or row.get("treatment")
        or row.get("class")
        or ""
    ).strip()


def replicate_from_row(row):
    return (
        row.get("replicate")
        or row.get("rep")
        or row.get("biological_replicate")
        or ""
    ).strip()


def batch_from_row(row):
    return (
        row.get("batch")
        or row.get("batch_id")
        or row.get("lane")
        or ""
    ).strip()


def fastq_from_row(row):
    return (
        row.get("fastq")
        or row.get("fastq_path")
        or row.get("path")
        or row.get("fastq_1")
        or row.get("r1")
        or row.get("read1")
        or ""
    ).strip()


def read_manifest(path, assay, required=False):
    rows = read_table(path, required=required)
    manifest_rows = []

    for i, row in enumerate(rows, start=2):
        sample = sample_from_row(row)
        if not sample:
            raise SystemExit(f"{assay} manifest row {i} has no sample name")

        manifest_rows.append({
            "sample": sample,
            "biological_sample": biological_sample_from_row(row, sample),
            "assay": assay,
            "condition": condition_from_row(row),
            "replicate": replicate_from_row(row),
            "batch": batch_from_row(row),
            "fastq": fastq_from_row(row),
            "source": str(path)
        })

    return manifest_rows


def read_metadata(path):
    rows = read_table(path, required=True)
    metadata = {}

    for i, row in enumerate(rows, start=2):
        sample = sample_from_row(row)
        if not sample:
            raise SystemExit(f"Sample metadata row {i} has no sample name")

        metadata[sample] = {
            "sample": sample,
            "biological_sample": biological_sample_from_row(row, sample),
            "assay": canonical_assay(row.get("assay", "")),
            "condition": condition_from_row(row),
            "replicate": replicate_from_row(row),
            "batch": batch_from_row(row),
            "source": str(path)
        }

    return metadata


def read_contrasts(path, required=True):
    rows = read_table(path, required=required)
    contrasts = []

    for i, row in enumerate(rows, start=2):
        contrast_name = (
            row.get("contrast_name")
            or row.get("contrast")
            or row.get("name")
            or ""
        ).strip()

        variable = (
            row.get("variable")
            or row.get("factor")
            or row.get("column")
            or "condition"
        ).strip()

        numerator = (
            row.get("numerator")
            or row.get("case")
            or row.get("treatment")
            or row.get("treated")
            or row.get("treatment_label")
            or ""
        ).strip()

        denominator = (
            row.get("denominator")
            or row.get("control")
            or row.get("baseline")
            or row.get("reference")
            or row.get("control_label")
            or ""
        ).strip()

        if not contrast_name and numerator and denominator:
            contrast_name = f"{numerator}_vs_{denominator}"

        contrasts.append({
            "contrast_name": contrast_name,
            "variable": normalize_column_name(variable),
            "numerator": numerator,
            "denominator": denominator,
            "source_row": i
        })

    return contrasts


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


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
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


if not INPUT_JSON.exists():
    raise SystemExit("input.json was not found.")

with INPUT_JSON.open("r", encoding="utf-8") as fh:
    inputs = json.load(fh)

sample_metadata_path = Path(get_input_value(inputs, "SAMPLE_METADATA", "input/sample_metadata.tsv"))
contrast_path = Path(get_input_value(inputs, "CONTRASTS", "input/contrasts.tsv"))

if VALIDATED_SAMPLE_MANIFEST.exists():
    sample_metadata_path = VALIDATED_SAMPLE_MANIFEST

if VALIDATED_CONTRASTS.exists():
    contrast_path = VALIDATED_CONTRASTS

ribo_manifest_path = RIBO_MANIFEST
if not ribo_manifest_path.exists():
    ribo_manifest_path = Path(get_input_value(inputs, "RIBO_FASTQ_MANIFEST", "input/riboseq_fastq_manifest.tsv"))

rnaseq_manifest_path = RNASEQ_MANIFEST
if not rnaseq_manifest_path.exists():
    fallback = str(get_input_value(inputs, "RNASEQ_FASTQ_MANIFEST", "")).strip()
    rnaseq_manifest_path = Path(fallback) if fallback else RNASEQ_MANIFEST

ribo_manifest = read_manifest(ribo_manifest_path, "riboseq", required=True)
rnaseq_manifest = read_manifest(rnaseq_manifest_path, "rnaseq", required=False)
metadata_by_sample = read_metadata(sample_metadata_path)
contrasts = read_contrasts(contrast_path, required=True)

issues = []

if not ribo_manifest:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "issue": "No Ribo-seq samples were found in the validated manifest"
    })

if not contrasts:
    issues.append({
        "severity": "ERROR",
        "sample": "",
        "issue": "No contrasts were found"
    })

manifest_rows = ribo_manifest + rnaseq_manifest
manifest_by_sample = {}

for row in manifest_rows:
    sample = row["sample"]
    if sample in manifest_by_sample:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "Sample appears more than once across assay manifests"
        })
    manifest_by_sample[sample] = row

prepared_rows = []
seen_samples = set()

for manifest_row in manifest_rows:
    sample = manifest_row["sample"]
    metadata_row = metadata_by_sample.get(sample, {})

    if not metadata_row:
        issues.append({
            "severity": "WARN",
            "sample": sample,
            "issue": "Sample is present in FASTQ manifest but absent from sample metadata; manifest values were used"
        })

    assay = canonical_assay(metadata_row.get("assay") or manifest_row["assay"])
    biological_sample = metadata_row.get("biological_sample") or manifest_row["biological_sample"] or sample
    condition = metadata_row.get("condition") or manifest_row["condition"]
    replicate = metadata_row.get("replicate") or manifest_row["replicate"]
    batch = metadata_row.get("batch") or manifest_row["batch"]

    if not condition:
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": "Missing condition"
        })

    if assay not in ("riboseq", "rnaseq"):
        issues.append({
            "severity": "ERROR",
            "sample": sample,
            "issue": f"Unsupported or missing assay value: {assay}"
        })

    prepared_rows.append({
        "sample": sample,
        "biological_sample": biological_sample,
        "assay": assay,
        "condition": condition,
        "replicate": replicate,
        "batch": batch,
        "fastq": manifest_row.get("fastq", ""),
        "source_manifest": manifest_row.get("source", ""),
        "source_metadata": metadata_row.get("source", "")
    })

    seen_samples.add(sample)

for sample in sorted(set(metadata_by_sample) - seen_samples):
    issues.append({
        "severity": "WARN",
        "sample": sample,
        "issue": "Sample metadata row is not present in the validated FASTQ manifests and was omitted"
    })

ribo_rows = [row for row in prepared_rows if row["assay"] == "riboseq"]
rnaseq_rows = [row for row in prepared_rows if row["assay"] == "rnaseq"]

ribo_conditions = sorted({row["condition"] for row in ribo_rows if row["condition"]})
rnaseq_conditions = sorted({row["condition"] for row in rnaseq_rows if row["condition"]})

condition_counts = Counter(row["condition"] for row in ribo_rows if row["condition"])
for condition in ribo_conditions:
    if condition_counts[condition] < 2:
        issues.append({
            "severity": "WARN",
            "sample": "",
            "issue": f"Ribo-seq condition has fewer than 2 samples: {condition}"
        })

metadata_columns = set()
for row in prepared_rows:
    metadata_columns.update(row.keys())

for contrast in contrasts:
    if not contrast["contrast_name"]:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast row {contrast['source_row']} is missing contrast_name"
        })

    if not contrast["variable"]:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} is missing variable"
        })

    if not contrast["numerator"]:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} is missing numerator/case"
        })

    if not contrast["denominator"]:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} is missing denominator/control"
        })

    variable = contrast["variable"]

    if variable not in metadata_columns:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} uses unknown metadata variable: {variable}"
        })
        continue

    values = sorted({row.get(variable, "") for row in ribo_rows if row.get(variable, "")})

    if contrast["numerator"] and contrast["numerator"] not in values:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} numerator not present in Ribo-seq {variable}: {contrast['numerator']}"
        })

    if contrast["denominator"] and contrast["denominator"] not in values:
        issues.append({
            "severity": "ERROR",
            "sample": "",
            "issue": f"Contrast {contrast['contrast_name']} denominator not present in Ribo-seq {variable}: {contrast['denominator']}"
        })

rnaseq_by_bio_condition = defaultdict(list)
for row in rnaseq_rows:
    key = (row["biological_sample"], row["condition"])
    rnaseq_by_bio_condition[key].append(row)

matched_rows = []
for ribo_row in ribo_rows:
    key = (ribo_row["biological_sample"], ribo_row["condition"])
    matches = rnaseq_by_bio_condition.get(key, [])

    if len(matches) == 1:
        match_status = "matched"
        rnaseq_sample = matches[0]["sample"]
    elif len(matches) == 0:
        match_status = "missing_rnaseq"
        rnaseq_sample = ""
    else:
        match_status = "ambiguous_rnaseq"
        rnaseq_sample = ";".join(row["sample"] for row in matches)
        issues.append({
            "severity": "WARN",
            "sample": ribo_row["sample"],
            "issue": "Multiple RNA-seq samples match this Ribo-seq biological_sample and condition"
        })

    matched_rows.append({
        "biological_sample": ribo_row["biological_sample"],
        "condition": ribo_row["condition"],
        "ribo_sample": ribo_row["sample"],
        "rnaseq_sample": rnaseq_sample,
        "match_status": match_status
    })

matched_count = sum(1 for row in matched_rows if row["match_status"] == "matched")
rnaseq_branch_available = len(rnaseq_rows) > 0
translation_efficiency_possible = rnaseq_branch_available and matched_count == len(ribo_rows)

if rnaseq_branch_available and matched_count < len(ribo_rows):
    issues.append({
        "severity": "WARN",
        "sample": "",
        "issue": "Matched RNA-seq inputs are present, but not every Ribo-seq sample has a one-to-one RNA-seq match"
    })

condition_summary_rows = []
for assay in ("riboseq", "rnaseq"):
    assay_rows = [row for row in prepared_rows if row["assay"] == assay]
    counts = Counter(row["condition"] for row in assay_rows if row["condition"])

    for condition in sorted(counts):
        condition_summary_rows.append({
            "assay": assay,
            "condition": condition,
            "sample_count": counts[condition]
        })

coldata_fields = [
    "sample",
    "biological_sample",
    "assay",
    "condition",
    "replicate",
    "batch",
    "fastq",
    "source_manifest",
    "source_metadata"
]

contrast_fields = [
    "contrast_name",
    "variable",
    "numerator",
    "denominator"
]

write_tsv(COLDATA_ALL, prepared_rows, coldata_fields)
write_tsv(SAMPLE_METADATA_OUT, prepared_rows, coldata_fields)
write_tsv(RIBO_COLDATA, ribo_rows, coldata_fields)
write_tsv(RNASEQ_COLDATA, rnaseq_rows, coldata_fields)
write_tsv(CONTRASTS_OUT, contrasts, contrast_fields)
write_tsv(
    MATCHED_SAMPLES,
    matched_rows,
    ["biological_sample", "condition", "ribo_sample", "rnaseq_sample", "match_status"]
)
write_tsv(
    CONDITION_SUMMARY,
    condition_summary_rows,
    ["assay", "condition", "sample_count"]
)
write_csv(
    DESIGN_ISSUES,
    issues,
    ["severity", "sample", "issue"]
)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARN")

summary = {
    "status": "PASS" if error_count == 0 else "ERROR",
    "sample_metadata_input": str(sample_metadata_path),
    "contrasts_input": str(contrast_path),
    "riboseq_sample_count": len(ribo_rows),
    "rnaseq_sample_count": len(rnaseq_rows),
    "condition_count": len(ribo_conditions),
    "riboseq_conditions": ribo_conditions,
    "rnaseq_conditions": rnaseq_conditions,
    "contrast_count": len(contrasts),
    "rnaseq_branch_available": rnaseq_branch_available,
    "matched_rnaseq_pairs": matched_count,
    "translation_efficiency_possible": translation_efficiency_possible,
    "error_count": error_count,
    "warning_count": warning_count,
    "outputs": {
        "coldata": str(COLDATA_ALL),
        "sample_metadata": str(SAMPLE_METADATA_OUT),
        "riboseq_coldata": str(RIBO_COLDATA),
        "rnaseq_coldata": str(RNASEQ_COLDATA),
        "contrasts": str(CONTRASTS_OUT),
        "matched_samples": str(MATCHED_SAMPLES),
        "condition_summary": str(CONDITION_SUMMARY),
        "issues": str(DESIGN_ISSUES)
    }
}

with SUMMARY_JSON.open("w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=2)

branch_status = {
    "rnaseq_branch_available": rnaseq_branch_available,
    "translation_efficiency_possible": translation_efficiency_possible,
    "riboseq_sample_count": len(ribo_rows),
    "rnaseq_sample_count": len(rnaseq_rows),
    "matched_rnaseq_pairs": matched_count,
    "matched_samples": str(MATCHED_SAMPLES),
    "rnaseq_coldata": str(RNASEQ_COLDATA),
    "riboseq_coldata": str(RIBO_COLDATA)
}

with BRANCH_STATUS_JSON.open("w", encoding="utf-8") as fh:
    json.dump(branch_status, fh, indent=2)

report_rows = [
    {"metric": "Status", "value": summary["status"]},
    {"metric": "Ribo-seq samples", "value": len(ribo_rows)},
    {"metric": "RNA-seq samples", "value": len(rnaseq_rows)},
    {"metric": "Ribo-seq conditions", "value": ", ".join(ribo_conditions)},
    {"metric": "Contrasts", "value": len(contrasts)},
    {"metric": "Matched RNA-seq pairs", "value": matched_count},
    {"metric": "Translation efficiency possible", "value": translation_efficiency_possible},
    {"metric": "Errors", "value": error_count},
    {"metric": "Warnings", "value": warning_count}
]

html_report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Ribo-seq sample metadata report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; }}
    table {{ border-collapse: collapse; width: 100%; margin-bottom: 2rem; }}
    th, td {{ border: 1px solid #ccc; padding: 0.35rem 0.5rem; font-size: 0.9rem; }}
    th {{ background: #f2f2f2; }}
    code {{ background: #f6f6f6; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>Ribo-seq sample metadata report</h1>
  <p>Sample design and contrast files were normalized for downstream Ribo-seq analysis.</p>

  <h2>Summary</h2>
  {html_table(report_rows, ["metric", "value"])}

  <h2>Condition Summary</h2>
  {html_table(condition_summary_rows, ["assay", "condition", "sample_count"])}

  <h2>Matched Ribo-seq and RNA-seq Samples</h2>
  {html_table(matched_rows, ["biological_sample", "condition", "ribo_sample", "rnaseq_sample", "match_status"])}
</body>
</html>
"""

REPORT_HTML.write_text(html_report, encoding="utf-8")

print("Prepared Ribo-seq sample metadata.")
print(f"Status: {summary['status']}")
print(f"Ribo-seq samples: {len(ribo_rows)}")
print(f"RNA-seq samples: {len(rnaseq_rows)}")
print(f"Translation-efficiency branch possible: {translation_efficiency_possible}")
print(f"Outputs written to: {OUTDIR}")

if error_count > 0:
    raise SystemExit(f"Sample metadata preparation found {error_count} error(s). See {DESIGN_ISSUES}")