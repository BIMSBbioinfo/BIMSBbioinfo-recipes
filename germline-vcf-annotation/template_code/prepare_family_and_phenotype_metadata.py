#!/usr/bin/env python3
# language: python

import csv
import html
import json
import re
from collections import defaultdict
from pathlib import Path


OUTDIR = Path("prepare_family_and_phenotype_metadata")
OUTDIR.mkdir(parents=True, exist_ok=True)

VALIDATED_PATHS = Path("validate_germline_vcf_inputs/validated_paths.tsv")
INPUT_JSON = Path("input.json")

DEFAULT_INPUTS = {
    "SAMPLE_METADATA": "input/sample_metadata.tsv",
    "PEDIGREE": "input/pedigree.ped",
    "PHENOTYPES": "input/phenotypes.tsv",
}


def get_input_value(inputs, key, default=None):
    value = inputs.get(key, default)
    if isinstance(value, dict):
        for nested_key in ("value", "path", "input", "default"):
            if nested_key in value:
                return value[nested_key]
        return default
    return value


def normalize_path(value):
    if value is None:
        return None
    value = str(value).strip()
    if value == "" or value.lower() in {"none", "null", "na", "n/a"}:
        return None
    return Path(value)


def load_paths():
    paths = dict(DEFAULT_INPUTS)

    if INPUT_JSON.exists():
        with INPUT_JSON.open("r", encoding="utf-8") as fh:
            raw_inputs = json.load(fh)
        for key, default in DEFAULT_INPUTS.items():
            paths[key] = get_input_value(raw_inputs, key, default)

    if VALIDATED_PATHS.exists():
        with VALIDATED_PATHS.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                name = (row.get("name") or "").strip()
                path = (row.get("path") or "").strip()
                if name in DEFAULT_INPUTS and path:
                    paths[name] = path

    return {key: normalize_path(value) for key, value in paths.items()}


def read_tsv(path, required=True):
    if path is None or not path.exists():
        if required:
            raise SystemExit(f"Required file does not exist: {path}")
        return [], []

    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"File has no header: {path}")
        rows = [
            dict(row)
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]

    return reader.fieldnames, rows


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def add_issue(issues, severity, section, item, message):
    issues.append({
        "severity": severity,
        "section": section,
        "item": item,
        "message": message,
    })


def clean(value):
    return (value or "").strip()


def normalize_sex(value):
    value = clean(value).lower()
    if value in {"1", "m", "male"}:
        return "male"
    if value in {"2", "f", "female"}:
        return "female"
    if value in {"0", "", ".", "unknown", "na", "n/a"}:
        return "unknown"
    return value


def normalize_affected(value):
    value = clean(value).lower()
    if value in {"2", "affected", "case", "yes", "true"}:
        return "affected"
    if value in {"1", "unaffected", "control", "no", "false"}:
        return "unaffected"
    if value in {"0", "", ".", "unknown", "na", "n/a"}:
        return "unknown"
    return value


def split_terms(value):
    value = clean(value)
    if not value:
        return []
    parts = re.split(r"[;,| ]+", value)
    return [part.strip() for part in parts if part.strip()]


def validate_hpo(term):
    return bool(re.fullmatch(r"HP:[0-9]{7}", term))


def parse_pedigree(path, issues):
    rows = []
    if path is None or not path.exists():
        add_issue(issues, "ERROR", "pedigree", "PEDIGREE", f"PED file does not exist: {path}")
        return rows

    seen = set()
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_number, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            parts = re.split(r"\s+", line)
            if len(parts) < 6:
                add_issue(issues, "ERROR", "pedigree", f"line_{line_number}", "PED row has fewer than 6 columns")
                continue

            family_id, sample, father, mother, sex_code, affected_code = parts[:6]

            if sample in seen:
                add_issue(issues, "ERROR", "pedigree", sample, "Duplicate sample in pedigree")
            seen.add(sample)

            rows.append({
                "family_id": family_id,
                "sample": sample,
                "father": father,
                "mother": mother,
                "ped_sex": normalize_sex(sex_code),
                "ped_affected_status": normalize_affected(affected_code),
                "sex_code": sex_code,
                "affected_code": affected_code,
            })

    return rows


def infer_role(sample, row, father, mother):
    explicit_role = clean(row.get("role"))
    if explicit_role:
        return explicit_role
    if father == "0" and mother == "0":
        return "founder"
    if normalize_affected(row.get("affected_status")) == "affected":
        return "proband"
    return "relative"


def infer_family_structure(members):
    affected = [row for row in members if row["affected_status"] == "affected"]
    founders = [row for row in members if row["father"] == "0" and row["mother"] == "0"]
    children = [row for row in members if row["father"] != "0" or row["mother"] != "0"]

    has_trio = any(row["father"] != "0" and row["mother"] != "0" for row in children)
    has_unaffected_parent = any(
        row["role"] in {"mother", "father", "founder"} and row["affected_status"] == "unaffected"
        for row in members
    )

    if has_trio and len(members) >= 3:
        return "trio_or_family"
    if affected and has_unaffected_parent:
        return "partial_family"
    if len(members) == 1:
        return "singleton"
    if founders and children:
        return "family"
    return "cohort_or_unknown_family"


def candidate_inheritance_models(members):
    affected = [row for row in members if row["affected_status"] == "affected"]
    unaffected = [row for row in members if row["affected_status"] == "unaffected"]
    has_child_with_parents = any(row["father"] != "0" and row["mother"] != "0" for row in members)
    has_male_affected = any(row["affected_status"] == "affected" and row["sex"] == "male" for row in members)

    models = ["dominant", "recessive"]
    if affected and unaffected and has_child_with_parents:
        models.append("de_novo")
        models.append("compound_heterozygous")
    if has_male_affected:
        models.append("x_linked")

    return sorted(set(models))


paths = load_paths()
issues = []

metadata_fields, metadata_rows = read_tsv(paths["SAMPLE_METADATA"], required=True)
required_metadata = {"sample", "family_id", "affected_status", "sex"}
missing_metadata = required_metadata - set(metadata_fields)
if missing_metadata:
    raise SystemExit("Sample metadata missing columns: " + ", ".join(sorted(missing_metadata)))

pedigree_rows = parse_pedigree(paths["PEDIGREE"], issues)
phenotype_fields, phenotype_rows = read_tsv(paths["PHENOTYPES"], required=False)

metadata_by_sample = {}
for row_number, row in enumerate(metadata_rows, start=2):
    sample = clean(row.get("sample"))
    if not sample:
        add_issue(issues, "ERROR", "sample_metadata", f"row_{row_number}", "Missing sample ID")
        continue
    if sample in metadata_by_sample:
        add_issue(issues, "ERROR", "sample_metadata", sample, "Duplicate sample ID")
    metadata_by_sample[sample] = row

pedigree_by_sample = {}
for row in pedigree_rows:
    sample = row["sample"]
    pedigree_by_sample[sample] = row
    if sample not in metadata_by_sample:
        add_issue(issues, "WARNING", "pedigree", sample, "Pedigree sample is not present in sample metadata")

for sample in sorted(set(metadata_by_sample) - set(pedigree_by_sample)):
    add_issue(issues, "WARNING", "pedigree", sample, "Sample metadata entry is missing from pedigree")

phenotype_by_sample = defaultdict(list)
long_phenotype_rows = []

for row in phenotype_rows:
    sample = clean(row.get("sample"))
    hpo_id = clean(row.get("hpo_id"))
    hpo_label = clean(row.get("hpo_label"))
    onset = clean(row.get("onset"))
    evidence = clean(row.get("evidence"))

    if not sample:
        add_issue(issues, "WARNING", "phenotypes", "row", "Phenotype row without sample ID")
        continue
    if sample not in metadata_by_sample:
        add_issue(issues, "WARNING", "phenotypes", sample, "Phenotype sample is not present in sample metadata")
    if hpo_id and not validate_hpo(hpo_id):
        add_issue(issues, "WARNING", "phenotypes", sample, f"Unexpected HPO ID format: {hpo_id}")

    if hpo_id:
        phenotype_by_sample[sample].append(hpo_id)
        long_phenotype_rows.append({
            "sample": sample,
            "hpo_id": hpo_id,
            "hpo_label": hpo_label,
            "onset": onset,
            "evidence": evidence,
            "source": "phenotypes_file",
        })

for sample, row in metadata_by_sample.items():
    for term in split_terms(row.get("phenotype_terms")):
        if not validate_hpo(term):
            add_issue(issues, "WARNING", "sample_metadata", sample, f"Unexpected HPO ID format in phenotype_terms: {term}")
            continue
        if term not in phenotype_by_sample[sample]:
            phenotype_by_sample[sample].append(term)
            long_phenotype_rows.append({
                "sample": sample,
                "hpo_id": term,
                "hpo_label": "",
                "onset": "",
                "evidence": "sample_metadata",
                "source": "sample_metadata",
            })

prepared_samples = []
for sample, row in metadata_by_sample.items():
    pedigree = pedigree_by_sample.get(sample, {})
    family_id = clean(row.get("family_id") or pedigree.get("family_id"))
    father = clean(pedigree.get("father") or "0")
    mother = clean(pedigree.get("mother") or "0")
    sex = normalize_sex(row.get("sex") or pedigree.get("ped_sex"))
    affected_status = normalize_affected(row.get("affected_status") or pedigree.get("ped_affected_status"))
    role = infer_role(sample, row, father, mother)

    if pedigree:
        ped_family = clean(pedigree.get("family_id"))
        if ped_family and family_id and ped_family != family_id:
            add_issue(issues, "ERROR", "family_consistency", sample, f"Metadata family {family_id} differs from PED family {ped_family}")

        ped_sex = clean(pedigree.get("ped_sex"))
        if ped_sex != "unknown" and sex != "unknown" and ped_sex != sex:
            add_issue(issues, "WARNING", "family_consistency", sample, f"Metadata sex {sex} differs from PED sex {ped_sex}")

        ped_affected = clean(pedigree.get("ped_affected_status"))
        if ped_affected != "unknown" and affected_status != "unknown" and ped_affected != affected_status:
            add_issue(issues, "WARNING", "family_consistency", sample, f"Metadata affected status {affected_status} differs from PED status {ped_affected}")

    prepared_samples.append({
        "sample": sample,
        "family_id": family_id,
        "role": role,
        "affected_status": affected_status,
        "sex": sex,
        "father": father,
        "mother": mother,
        "is_founder": "yes" if father == "0" and mother == "0" else "no",
        "is_proband": "yes" if affected_status == "affected" else "no",
        "phenotype_terms": ";".join(sorted(set(phenotype_by_sample.get(sample, [])))),
        "phenotype_count": len(set(phenotype_by_sample.get(sample, []))),
    })

prepared_samples.sort(key=lambda row: (row["family_id"], row["is_proband"] != "yes", row["sample"]))

family_members = defaultdict(list)
for row in prepared_samples:
    family_members[row["family_id"]].append(row)

family_summary_rows = []
inheritance_model_rows = []
proband_rows = []

for family_id, members in sorted(family_members.items()):
    affected = [row for row in members if row["affected_status"] == "affected"]
    unaffected = [row for row in members if row["affected_status"] == "unaffected"]
    probands = [row for row in members if row["is_proband"] == "yes"]

    family_structure = infer_family_structure(members)
    models = candidate_inheritance_models(members)

    family_summary_rows.append({
        "family_id": family_id,
        "sample_count": len(members),
        "affected_count": len(affected),
        "unaffected_count": len(unaffected),
        "proband_count": len(probands),
        "family_structure": family_structure,
        "candidate_inheritance_models": ";".join(models),
        "samples": ",".join(row["sample"] for row in members),
        "affected_samples": ",".join(row["sample"] for row in affected),
        "proband_samples": ",".join(row["sample"] for row in probands),
    })

    for model in models:
        inheritance_model_rows.append({
            "family_id": family_id,
            "inheritance_model": model,
            "enabled": "yes",
            "reason": family_structure,
        })

    for row in probands:
        proband_rows.append({
            "family_id": family_id,
            "sample": row["sample"],
            "role": row["role"],
            "sex": row["sex"],
            "phenotype_terms": row["phenotype_terms"],
            "phenotype_count": row["phenotype_count"],
        })

issue_rows = issues
if not issue_rows:
    issue_rows = [{
        "severity": "PASS",
        "section": "ALL",
        "item": "",
        "message": "No family or phenotype metadata preparation issues found",
    }]

status = "FAIL" if any(row["severity"] == "ERROR" for row in issues) else (
    "WARNING" if any(row["severity"] == "WARNING" for row in issues) else "PASS"
)

write_tsv(
    OUTDIR / "prepared_sample_metadata.tsv",
    prepared_samples,
    [
        "sample",
        "family_id",
        "role",
        "affected_status",
        "sex",
        "father",
        "mother",
        "is_founder",
        "is_proband",
        "phenotype_terms",
        "phenotype_count",
    ],
)

write_tsv(
    OUTDIR / "prepared_pedigree.tsv",
    pedigree_rows,
    [
        "family_id",
        "sample",
        "father",
        "mother",
        "ped_sex",
        "ped_affected_status",
        "sex_code",
        "affected_code",
    ],
)

write_tsv(
    OUTDIR / "sample_phenotypes.tsv",
    sorted(long_phenotype_rows, key=lambda row: (row["sample"], row["hpo_id"], row["source"])),
    ["sample", "hpo_id", "hpo_label", "onset", "evidence", "source"],
)

write_tsv(
    OUTDIR / "proband_phenotypes.tsv",
    proband_rows,
    ["family_id", "sample", "role", "sex", "phenotype_terms", "phenotype_count"],
)

write_tsv(
    OUTDIR / "family_summary.tsv",
    family_summary_rows,
    [
        "family_id",
        "sample_count",
        "affected_count",
        "unaffected_count",
        "proband_count",
        "family_structure",
        "candidate_inheritance_models",
        "samples",
        "affected_samples",
        "proband_samples",
    ],
)

write_tsv(
    OUTDIR / "inheritance_model_config.tsv",
    inheritance_model_rows,
    ["family_id", "inheritance_model", "enabled", "reason"],
)

write_csv(
    OUTDIR / "metadata_issues.csv",
    issue_rows,
    ["severity", "section", "item", "message"],
)

summary = {
    "status": status,
    "sample_count": len(prepared_samples),
    "family_count": len(family_summary_rows),
    "proband_count": len(proband_rows),
    "phenotype_row_count": len(long_phenotype_rows),
    "candidate_inheritance_model_rows": len(inheritance_model_rows),
    "errors": sum(1 for row in issues if row["severity"] == "ERROR"),
    "warnings": sum(1 for row in issues if row["severity"] == "WARNING"),
}

with (OUTDIR / "metadata_manifest.json").open("w", encoding="utf-8") as fh:
    json.dump({
        "status": status,
        "summary": summary,
        "inputs": {key: str(value) if value is not None else "" for key, value in paths.items()},
        "outputs": {
            "prepared_sample_metadata": str(OUTDIR / "prepared_sample_metadata.tsv"),
            "prepared_pedigree": str(OUTDIR / "prepared_pedigree.tsv"),
            "sample_phenotypes": str(OUTDIR / "sample_phenotypes.tsv"),
            "proband_phenotypes": str(OUTDIR / "proband_phenotypes.tsv"),
            "family_summary": str(OUTDIR / "family_summary.tsv"),
            "inheritance_model_config": str(OUTDIR / "inheritance_model_config.tsv"),
            "metadata_issues": str(OUTDIR / "metadata_issues.csv"),
            "report": str(OUTDIR / "report.html"),
        },
    }, fh, indent=2)

issue_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['severity'])}</td>"
    f"<td>{html.escape(row['section'])}</td>"
    f"<td>{html.escape(row['item'])}</td>"
    f"<td>{html.escape(row['message'])}</td>"
    "</tr>"
    for row in issue_rows
)

family_html = "".join(
    "<tr>"
    f"<td>{html.escape(row['family_id'])}</td>"
    f"<td>{row['sample_count']}</td>"
    f"<td>{row['affected_count']}</td>"
    f"<td>{html.escape(row['family_structure'])}</td>"
    f"<td>{html.escape(row['candidate_inheritance_models'])}</td>"
    "</tr>"
    for row in family_summary_rows
)

report = f"""<!doctype html>
<html>
<head>
  <meta charset="utf-8">
  <title>Prepared family and phenotype metadata</title>
</head>
<body>
  <h1>Prepared family and phenotype metadata</h1>
  <p>Status: <strong>{html.escape(status)}</strong></p>

  <h2>Summary</h2>
  <ul>
    <li>Samples: <code>{len(prepared_samples)}</code></li>
    <li>Families: <code>{len(family_summary_rows)}</code></li>
    <li>Probands or affected focal samples: <code>{len(proband_rows)}</code></li>
    <li>Phenotype rows: <code>{len(long_phenotype_rows)}</code></li>
    <li>Candidate inheritance model rows: <code>{len(inheritance_model_rows)}</code></li>
  </ul>

  <h2>Families</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Family</th><th>Samples</th><th>Affected</th><th>Structure</th><th>Candidate models</th></tr>
    </thead>
    <tbody>{family_html}</tbody>
  </table>

  <h2>Outputs</h2>
  <ul>
    <li><a href="prepared_sample_metadata.tsv">prepared_sample_metadata.tsv</a></li>
    <li><a href="prepared_pedigree.tsv">prepared_pedigree.tsv</a></li>
    <li><a href="sample_phenotypes.tsv">sample_phenotypes.tsv</a></li>
    <li><a href="proband_phenotypes.tsv">proband_phenotypes.tsv</a></li>
    <li><a href="family_summary.tsv">family_summary.tsv</a></li>
    <li><a href="inheritance_model_config.tsv">inheritance_model_config.tsv</a></li>
    <li><a href="metadata_issues.csv">metadata_issues.csv</a></li>
  </ul>

  <h2>Issues</h2>
  <table border="1" cellspacing="0" cellpadding="4">
    <thead>
      <tr><th>Severity</th><th>Section</th><th>Item</th><th>Message</th></tr>
    </thead>
    <tbody>{issue_html}</tbody>
  </table>
</body>
</html>
"""

(OUTDIR / "report.html").write_text(report, encoding="utf-8")

print("Prepared family and phenotype metadata.")
print(f"Status: {status}")
print(f"Samples: {len(prepared_samples)}")
print(f"Families: {len(family_summary_rows)}")
print(f"Probands: {len(proband_rows)}")
print(f"Outputs written to: {OUTDIR}")

if status == "FAIL":
    raise SystemExit(f"Family and phenotype metadata preparation failed. See {OUTDIR / 'metadata_issues.csv'}")