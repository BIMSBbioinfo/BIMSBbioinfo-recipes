#!/usr/bin/env python3
# language: python

import csv
import json
import re
from pathlib import Path
from html import escape


OUTDIR = Path("check_matched_rnaseq_branch")
OUTDIR.mkdir(parents=True, exist_ok=True)

STATUS_JSON = OUTDIR / "rnaseq_branch_status.json"
SUMMARY_TSV = OUTDIR / "rnaseq_branch_summary.tsv"
ISSUES_CSV = OUTDIR / "rnaseq_branch_issues.csv"
MATCHED_OUT = OUTDIR / "checked_matched_riboseq_rnaseq_samples.tsv"
MANIFEST_OUT = OUTDIR / "checked_rnaseq_fastq_manifest.tsv"
REPORT_HTML = OUTDIR / "report_index.html"


def read_json(path):
    path = Path(path)
    if not path.exists():
        return {}

    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)

    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default

    return value


def clean_string(value):
    if value is None:
        return ""
    return str(value).strip()


def is_empty_value(value):
    value = clean_string(value)
    return value == "" or value.lower() in {"none", "null", "na", "n/a", "false", "0"}


def path_from_input(inputs, keys):
    for key in keys:
        value = get_input_value(inputs, key, None)
        if not is_empty_value(value):
            return Path(clean_string(value))
    return None


def read_table(path):
    path = Path(path)
    if not path.exists():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
        fh.seek(0)

        delimiter = "\t" if "\t" in first else ","
        reader = csv.DictReader(fh, delimiter=delimiter)

        if reader.fieldnames is None:
            return []

        return [dict(row) for row in reader]


def write_tsv(rows, path, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)

    if not fieldnames:
        fieldnames = ["message"]

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def write_csv(rows, path, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=fieldnames,
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def choose_col(rows, candidates):
    if not rows:
        return None

    columns = list(rows[0].keys())
    lowered = {col.lower(): col for col in columns}

    for candidate in candidates:
        if candidate in columns:
            return candidate
        if candidate.lower() in lowered:
            return lowered[candidate.lower()]

    return None


def sample_set(rows):
    col = choose_col(rows, ["sample", "sample_id", "name"])
    if col is None:
        return set()

    return {
        clean_string(row.get(col))
        for row in rows
        if clean_string(row.get(col))
    }


def condition_map(rows):
    sample_col = choose_col(rows, ["sample", "sample_id", "name"])
    condition_col = choose_col(rows, ["condition", "sample_type", "group", "treatment"])

    if sample_col is None or condition_col is None:
        return {}

    out = {}
    for row in rows:
        sample = clean_string(row.get(sample_col))
        condition = clean_string(row.get(condition_col))
        if sample and condition:
            out[sample] = condition

    return out


def biological_sample_map(rows):
    sample_col = choose_col(rows, ["sample", "sample_id", "name"])
    bio_col = choose_col(rows, ["biological_sample", "pair_id", "matched_pair", "sample_base"])

    if sample_col is None:
        return {}

    out = {}
    for row in rows:
        sample = clean_string(row.get(sample_col))
        if not sample:
            continue

        if bio_col is not None and clean_string(row.get(bio_col)):
            bio = clean_string(row.get(bio_col))
        else:
            bio = normalize_sample_base(sample)

        out[sample] = bio

    return out


def normalize_sample_base(sample):
    sample = clean_string(sample)
    sample = re.sub(r"(_RIBO|_RPF|_RNA|_RNASEQ)$", "", sample, flags=re.IGNORECASE)
    return sample


def add_issue(issues, severity, source, issue):
    issues.append({
        "severity": severity,
        "source": source,
        "issue": issue,
    })


def build_matches_from_existing_table(rows, issues):
    if not rows:
        return []

    ribo_col = choose_col(rows, ["riboseq_sample", "ribo_sample", "rpf_sample", "riboseq", "ribo"])
    rna_col = choose_col(rows, ["rnaseq_sample", "rna_sample", "mrna_sample", "rnaseq", "rna"])
    pair_col = choose_col(rows, ["pair_id", "biological_sample", "matched_pair", "sample"])
    condition_col = choose_col(rows, ["condition", "sample_type", "group", "treatment"])

    if ribo_col is None or rna_col is None:
        add_issue(
            issues,
            "ERROR",
            "matched_riboseq_rnaseq_samples.tsv",
            "Matched sample table exists but does not contain recognizable Ribo-seq and RNA-seq sample columns."
        )
        return []

    matches = []
    for index, row in enumerate(rows, start=1):
        ribo_sample = clean_string(row.get(ribo_col))
        rna_sample = clean_string(row.get(rna_col))

        if not ribo_sample or not rna_sample:
            add_issue(
                issues,
                "ERROR",
                "matched_riboseq_rnaseq_samples.tsv",
                f"Matched sample row {index} has an empty Ribo-seq or RNA-seq sample."
            )
            continue

        pair_id = clean_string(row.get(pair_col)) if pair_col else normalize_sample_base(ribo_sample)
        condition = clean_string(row.get(condition_col)) if condition_col else ""

        matches.append({
            "pair_id": pair_id or normalize_sample_base(ribo_sample),
            "riboseq_sample": ribo_sample,
            "rnaseq_sample": rna_sample,
            "condition": condition,
            "source": "prepare_sample_metadata/matched_riboseq_rnaseq_samples.tsv",
        })

    return matches


def infer_matches_from_coldata(ribo_rows, rna_rows):
    ribo_sample_col = choose_col(ribo_rows, ["sample", "sample_id", "name"])
    rna_sample_col = choose_col(rna_rows, ["sample", "sample_id", "name"])

    if ribo_sample_col is None or rna_sample_col is None:
        return []

    ribo_bio = biological_sample_map(ribo_rows)
    rna_bio = biological_sample_map(rna_rows)
    ribo_conditions = condition_map(ribo_rows)

    rna_by_bio = {}
    for sample, bio in rna_bio.items():
        rna_by_bio.setdefault(bio, []).append(sample)

    matches = []
    for ribo_sample, bio in ribo_bio.items():
        candidates = rna_by_bio.get(bio, [])

        if not candidates:
            continue

        rna_sample = candidates[0]
        matches.append({
            "pair_id": bio,
            "riboseq_sample": ribo_sample,
            "rnaseq_sample": rna_sample,
            "condition": ribo_conditions.get(ribo_sample, ""),
            "source": "inferred_from_coldata",
        })

    return matches


def infer_matches_from_sample_names(ribo_rows, rna_rows):
    ribo_samples = sorted(sample_set(ribo_rows))
    rna_samples = sorted(sample_set(rna_rows))
    rna_by_base = {}

    for rna_sample in rna_samples:
        rna_by_base.setdefault(normalize_sample_base(rna_sample), []).append(rna_sample)

    ribo_conditions = condition_map(ribo_rows)

    matches = []
    for ribo_sample in ribo_samples:
        base = normalize_sample_base(ribo_sample)
        candidates = rna_by_base.get(base, [])

        if not candidates:
            continue

        matches.append({
            "pair_id": base,
            "riboseq_sample": ribo_sample,
            "rnaseq_sample": candidates[0],
            "condition": ribo_conditions.get(ribo_sample, ""),
            "source": "inferred_from_sample_names",
        })

    return matches


def validate_manifest(rows, issues):
    if not rows:
        add_issue(
            issues,
            "ERROR",
            "RNA-seq FASTQ manifest",
            "RNA-seq branch is enabled but the RNA-seq FASTQ manifest has no rows."
        )
        return set()

    sample_col = choose_col(rows, ["sample", "sample_id", "name"])
    fastq_col = choose_col(rows, ["fastq", "fastq1", "r1", "read1", "path", "fastq_path"])

    if sample_col is None:
        add_issue(
            issues,
            "ERROR",
            "RNA-seq FASTQ manifest",
            "Manifest does not contain a recognizable sample column."
        )
        return set()

    if fastq_col is None:
        add_issue(
            issues,
            "WARNING",
            "RNA-seq FASTQ manifest",
            "Manifest does not contain a recognizable FASTQ path column."
        )

    samples = set()
    seen = set()

    for index, row in enumerate(rows, start=1):
        sample = clean_string(row.get(sample_col))

        if not sample:
            add_issue(
                issues,
                "ERROR",
                "RNA-seq FASTQ manifest",
                f"Manifest row {index} has an empty sample name."
            )
            continue

        if sample in seen:
            add_issue(
                issues,
                "ERROR",
                "RNA-seq FASTQ manifest",
                f"Duplicate RNA-seq sample in manifest: {sample}"
            )
        seen.add(sample)
        samples.add(sample)

        if fastq_col is not None:
            fastq_path = clean_string(row.get(fastq_col))
            if not fastq_path:
                add_issue(
                    issues,
                    "ERROR",
                    "RNA-seq FASTQ manifest",
                    f"Sample {sample} has an empty FASTQ path."
                )
            elif not Path(fastq_path).exists():
                add_issue(
                    issues,
                    "WARNING",
                    "RNA-seq FASTQ manifest",
                    f"FASTQ path for sample {sample} does not exist from current working directory: {fastq_path}"
                )

    return samples


def html_table(rows, columns):
    if not rows:
        return "<p>No rows.</p>"

    header = "".join(f"<th>{escape(col)}</th>" for col in columns)
    body = []

    for row in rows:
        body.append(
            "<tr>"
            + "".join(f"<td>{escape(str(row.get(col, '')))}</td>" for col in columns)
            + "</tr>"
        )

    return (
        "<table>\n<thead><tr>"
        + header
        + "</tr></thead>\n<tbody>\n"
        + "\n".join(body)
        + "\n</tbody></table>"
    )


inputs = read_json("input.json")
validated_optional = read_json("validate_riboseq_inputs/optional_branch_status.json")

input_rnaseq_manifest = path_from_input(
    inputs,
    ["RNASEQ_FASTQ_MANIFEST", "RNA_FASTQ_MANIFEST", "MRNA_FASTQ_MANIFEST"]
)

validated_rnaseq_manifest = Path("validate_riboseq_inputs/rnaseq_fastq_manifest.tsv")
prepared_rnaseq_coldata = Path("prepare_sample_metadata/rnaseq_coldata.tsv")
prepared_riboseq_coldata = Path("prepare_sample_metadata/riboseq_coldata.tsv")
prepared_matches = Path("prepare_sample_metadata/matched_riboseq_rnaseq_samples.tsv")
prepared_contrasts = Path("prepare_sample_metadata/contrasts.tsv")

issues = []

rnaseq_manifest_path = None
if validated_rnaseq_manifest.exists():
    rnaseq_manifest_path = validated_rnaseq_manifest
elif input_rnaseq_manifest is not None:
    rnaseq_manifest_path = input_rnaseq_manifest

rnaseq_manifest_rows = read_table(rnaseq_manifest_path) if rnaseq_manifest_path else []
rnaseq_coldata_rows = read_table(prepared_rnaseq_coldata)
riboseq_coldata_rows = read_table(prepared_riboseq_coldata)
matched_rows = read_table(prepared_matches)
contrast_rows = read_table(prepared_contrasts)

rnaseq_declared = bool(validated_optional.get("rnaseq_branch_enabled", False))
rnaseq_detected = (
    rnaseq_declared
    or rnaseq_manifest_path is not None
    or bool(rnaseq_manifest_rows)
    or bool(rnaseq_coldata_rows)
    or bool(matched_rows)
)

if not rnaseq_detected:
    status = "SKIPPED"
    ready_for_te = False
    message = "No matched RNA-seq input was detected. The Ribo-seq workflow can continue without translation-efficiency analysis."

    summary_rows = [
        {"metric": "status", "value": status},
        {"metric": "message", "value": message},
        {"metric": "rnaseq_input_detected", "value": "false"},
        {"metric": "ready_for_translation_efficiency", "value": "false"},
        {"metric": "rnaseq_manifest_rows", "value": 0},
        {"metric": "rnaseq_coldata_samples", "value": 0},
        {"metric": "matched_pair_count", "value": 0},
        {"metric": "issues_count", "value": 0},
    ]

    write_tsv(summary_rows, SUMMARY_TSV, ["metric", "value"])
    write_csv([], ISSUES_CSV, ["severity", "source", "issue"])
    write_tsv([], MATCHED_OUT, ["pair_id", "riboseq_sample", "rnaseq_sample", "condition", "source"])
    write_tsv([], MANIFEST_OUT, ["sample", "fastq"])

    payload = {
        "status": status,
        "message": message,
        "rnaseq_input_detected": False,
        "ready_for_translation_efficiency": False,
        "rnaseq_manifest": str(rnaseq_manifest_path) if rnaseq_manifest_path else "",
        "rnaseq_manifest_rows": 0,
        "rnaseq_coldata_samples": 0,
        "matched_pair_count": 0,
        "issues_count": 0,
    }

else:
    rnaseq_manifest_samples = validate_manifest(rnaseq_manifest_rows, issues)

    if not prepared_riboseq_coldata.exists():
        add_issue(
            issues,
            "ERROR",
            "prepare_sample_metadata",
            "Ribo-seq coldata is missing: prepare_sample_metadata/riboseq_coldata.tsv"
        )

    if not prepared_rnaseq_coldata.exists():
        add_issue(
            issues,
            "ERROR",
            "prepare_sample_metadata",
            "RNA-seq coldata is missing: prepare_sample_metadata/rnaseq_coldata.tsv"
        )

    if not prepared_contrasts.exists():
        add_issue(
            issues,
            "WARNING",
            "prepare_sample_metadata",
            "Contrast table is missing. Translation efficiency may not have a contrast definition."
        )

    ribo_samples = sample_set(riboseq_coldata_rows)
    rna_samples = sample_set(rnaseq_coldata_rows)

    if not ribo_samples:
        add_issue(
            issues,
            "ERROR",
            "prepare_sample_metadata/riboseq_coldata.tsv",
            "No Ribo-seq samples were detected in riboseq_coldata.tsv."
        )

    if not rna_samples:
        add_issue(
            issues,
            "ERROR",
            "prepare_sample_metadata/rnaseq_coldata.tsv",
            "No RNA-seq samples were detected in rnaseq_coldata.tsv."
        )

    if rnaseq_manifest_samples and rna_samples:
        missing_in_coldata = sorted(rnaseq_manifest_samples - rna_samples)
        missing_in_manifest = sorted(rna_samples - rnaseq_manifest_samples)

        for sample in missing_in_coldata:
            add_issue(
                issues,
                "ERROR",
                "RNA-seq sample matching",
                f"RNA-seq sample is present in FASTQ manifest but missing from RNA-seq coldata: {sample}"
            )

        for sample in missing_in_manifest:
            add_issue(
                issues,
                "WARNING",
                "RNA-seq sample matching",
                f"RNA-seq sample is present in coldata but missing from RNA-seq FASTQ manifest: {sample}"
            )

    matches = build_matches_from_existing_table(matched_rows, issues)

    if not matches:
        matches = infer_matches_from_coldata(riboseq_coldata_rows, rnaseq_coldata_rows)

    if not matches:
        matches = infer_matches_from_sample_names(riboseq_coldata_rows, rnaseq_coldata_rows)

    if not matches:
        add_issue(
            issues,
            "ERROR",
            "matched sample pairs",
            "No matched Ribo-seq/RNA-seq sample pairs could be found or inferred."
        )

    ribo_conditions = condition_map(riboseq_coldata_rows)
    rna_conditions = condition_map(rnaseq_coldata_rows)

    checked_matches = []
    seen_pairs = set()

    for match in matches:
        pair_id = clean_string(match.get("pair_id"))
        ribo_sample = clean_string(match.get("riboseq_sample"))
        rna_sample = clean_string(match.get("rnaseq_sample"))
        condition = clean_string(match.get("condition"))
        source = clean_string(match.get("source"))

        if not pair_id:
            pair_id = normalize_sample_base(ribo_sample)

        key = (ribo_sample, rna_sample)
        if key in seen_pairs:
            add_issue(
                issues,
                "WARNING",
                "matched sample pairs",
                f"Duplicate matched pair found for Ribo-seq sample {ribo_sample} and RNA-seq sample {rna_sample}."
            )
            continue

        seen_pairs.add(key)

        if ribo_sample not in ribo_samples:
            add_issue(
                issues,
                "ERROR",
                "matched sample pairs",
                f"Matched Ribo-seq sample is not present in riboseq_coldata.tsv: {ribo_sample}"
            )

        if rna_sample not in rna_samples:
            add_issue(
                issues,
                "ERROR",
                "matched sample pairs",
                f"Matched RNA-seq sample is not present in rnaseq_coldata.tsv: {rna_sample}"
            )

        ribo_condition = ribo_conditions.get(ribo_sample, "")
        rna_condition = rna_conditions.get(rna_sample, "")

        if not condition:
            condition = ribo_condition or rna_condition

        if ribo_condition and rna_condition and ribo_condition != rna_condition:
            add_issue(
                issues,
                "WARNING",
                "matched sample pairs",
                f"Condition mismatch for pair {pair_id}: Ribo-seq={ribo_condition}, RNA-seq={rna_condition}"
            )

        checked_matches.append({
            "pair_id": pair_id,
            "riboseq_sample": ribo_sample,
            "rnaseq_sample": rna_sample,
            "condition": condition,
            "riboseq_condition": ribo_condition,
            "rnaseq_condition": rna_condition,
            "source": source,
        })

    error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
    warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")

    ready_for_te = error_count == 0 and len(checked_matches) > 0
    status = "READY" if ready_for_te else "WARNING"

    if ready_for_te:
        message = "Matched RNA-seq branch is available and ready for translation-efficiency analysis."
    else:
        message = "Matched RNA-seq input was detected, but issues prevent confident translation-efficiency analysis."

    write_tsv(
        checked_matches,
        MATCHED_OUT,
        [
            "pair_id",
            "riboseq_sample",
            "rnaseq_sample",
            "condition",
            "riboseq_condition",
            "rnaseq_condition",
            "source",
        ],
    )

    if rnaseq_manifest_rows:
        write_tsv(rnaseq_manifest_rows, MANIFEST_OUT)

    summary_rows = [
        {"metric": "status", "value": status},
        {"metric": "message", "value": message},
        {"metric": "rnaseq_input_detected", "value": "true"},
        {"metric": "ready_for_translation_efficiency", "value": str(ready_for_te).lower()},
        {"metric": "rnaseq_manifest", "value": str(rnaseq_manifest_path) if rnaseq_manifest_path else ""},
        {"metric": "rnaseq_manifest_rows", "value": len(rnaseq_manifest_rows)},
        {"metric": "riboseq_coldata_samples", "value": len(ribo_samples)},
        {"metric": "rnaseq_coldata_samples", "value": len(rna_samples)},
        {"metric": "matched_pair_count", "value": len(checked_matches)},
        {"metric": "contrast_count", "value": len(contrast_rows)},
        {"metric": "issues_count", "value": len(issues)},
        {"metric": "error_count", "value": error_count},
        {"metric": "warning_count", "value": warning_count},
    ]

    write_tsv(summary_rows, SUMMARY_TSV, ["metric", "value"])
    write_csv(issues, ISSUES_CSV, ["severity", "source", "issue"])

    payload = {
        "status": status,
        "message": message,
        "rnaseq_input_detected": True,
        "ready_for_translation_efficiency": ready_for_te,
        "rnaseq_manifest": str(rnaseq_manifest_path) if rnaseq_manifest_path else "",
        "rnaseq_manifest_rows": len(rnaseq_manifest_rows),
        "riboseq_coldata_samples": len(ribo_samples),
        "rnaseq_coldata_samples": len(rna_samples),
        "matched_pair_count": len(checked_matches),
        "contrast_count": len(contrast_rows),
        "issues_count": len(issues),
        "error_count": error_count,
        "warning_count": warning_count,
        "outputs": {
            "summary": str(SUMMARY_TSV),
            "issues": str(ISSUES_CSV),
            "checked_matches": str(MATCHED_OUT),
            "checked_rnaseq_manifest": str(MANIFEST_OUT),
            "report": str(REPORT_HTML),
        },
    }

with STATUS_JSON.open("w", encoding="utf-8") as fh:
    json.dump(payload, fh, indent=2)

issue_rows = read_table(ISSUES_CSV)
match_rows = read_table(MATCHED_OUT)
summary_rows_for_html = read_table(SUMMARY_TSV)

html = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Check Matched RNA-seq Branch</title>
  <style>
    body {{ font-family: Arial, Helvetica, sans-serif; margin: 32px; color: #222; }}
    table {{ border-collapse: collapse; margin: 1rem 0; }}
    th, td {{ border: 1px solid #ddd; padding: 6px 8px; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 2px 4px; }}
    .READY {{ color: #1b7f3a; font-weight: 700; }}
    .WARNING {{ color: #9a6a00; font-weight: 700; }}
    .SKIPPED {{ color: #555; font-weight: 700; }}
  </style>
</head>
<body>
  <h1>Check Matched RNA-seq Branch</h1>
  <p>Status: <span class="{escape(payload['status'])}">{escape(payload['status'])}</span></p>
  <p>{escape(payload['message'])}</p>

  <h2>Summary</h2>
  {html_table(summary_rows_for_html, ["metric", "value"])}

  <h2>Matched Samples</h2>
  {html_table(match_rows, ["pair_id", "riboseq_sample", "rnaseq_sample", "condition", "source"])}

  <h2>Issues</h2>
  {html_table(issue_rows, ["severity", "source", "issue"])}

  <h2>Output Files</h2>
  <ul>
    <li><a href="rnaseq_branch_status.json">rnaseq_branch_status.json</a></li>
    <li><a href="rnaseq_branch_summary.tsv">rnaseq_branch_summary.tsv</a></li>
    <li><a href="rnaseq_branch_issues.csv">rnaseq_branch_issues.csv</a></li>
    <li><a href="checked_matched_riboseq_rnaseq_samples.tsv">checked_matched_riboseq_rnaseq_samples.tsv</a></li>
    <li><a href="checked_rnaseq_fastq_manifest.tsv">checked_rnaseq_fastq_manifest.tsv</a></li>
  </ul>
</body>
</html>
"""

REPORT_HTML.write_text(html, encoding="utf-8")

print(f"Matched RNA-seq branch status: {payload['status']}")
print(payload["message"])
print(f"Ready for translation efficiency: {payload['ready_for_translation_efficiency']}")
print(f"Outputs written to: {OUTDIR}")