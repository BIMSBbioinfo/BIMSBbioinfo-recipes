#!/usr/bin/env python3
# language: python

import csv
import json
import math
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_offtarget_and_selectivity_evidence_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/chembl")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

issues = []


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    value = clean(x)
    return value == "" or value.lower() in {"nan", "none", "null", "na", "inf", "-inf"}


def add_issue(severity, check_name, item="", message=""):
    issues.append({
        "severity": severity,
        "check_name": check_name,
        "item": item,
        "message": message,
    })


def read_tsv(path):
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: clean(row.get(key, "")) for key in fieldnames})


def write_csv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: clean(row.get(key, "")) for key in fieldnames})


def write_json(path, obj):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2)


def html_escape(x):
    x = clean(x)
    return x.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def table_html(rows, fieldnames, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"
    shown = rows[:max_rows]
    header = "<tr>" + "".join(f"<th>{html_escape(c)}</th>" for c in fieldnames) + "</tr>"
    body = []
    for row in shown:
        body.append("<tr>" + "".join(f"<td>{html_escape(row.get(c, ''))}</td>" for c in fieldnames) + "</tr>")
    return "<table><thead>" + header + "</thead><tbody>" + "\n".join(body) + "</tbody></table>"


def build_url(resource, params):
    query = urllib.parse.urlencode(params, safe=",")
    return f"https://www.ebi.ac.uk/chembl/api/data/{resource}.json?{query}"


def fetch_json(url, timeout=60):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "target-to-compound-identification-workflow/1.0",
            "Accept": "application/json",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_collection(resource, record_key, params, max_pages=60):
    rows = []
    audit = []
    url = build_url(resource, params)
    pages = 0

    while url and pages < max_pages:
        pages += 1
        try:
            data = fetch_json(url)
            page_rows = data.get(record_key, [])
            rows.extend(page_rows)

            audit.append({
                "resource": resource,
                "url": url,
                "fetch_status": "success",
                "rows_returned": len(page_rows),
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": "",
            })

            next_url = data.get("page_meta", {}).get("next")
            if next_url:
                url = next_url if next_url.startswith("http") else urllib.parse.urljoin("https://www.ebi.ac.uk", next_url)
            else:
                url = ""

            time.sleep(0.05)

        except Exception as exc:
            audit.append({
                "resource": resource,
                "url": url,
                "fetch_status": "failed",
                "rows_returned": 0,
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": str(exc),
            })
            break

    if url and pages >= max_pages:
        audit.append({
            "resource": resource,
            "url": url,
            "fetch_status": "page_limit_reached",
            "rows_returned": 0,
            "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "message": f"Stopped after {max_pages} pages.",
        })

    return rows, audit


def parse_float(x):
    try:
        if is_blank(x):
            return None
        value = float(clean(x))
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    except Exception:
        return None


def parse_int(x, default=None):
    value = parse_float(x)
    if value is None:
        return default
    return int(value)


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        value = float(x)
        if math.isnan(value) or math.isinf(value):
            return ""
        return f"{value:.{digits}f}"
    except Exception:
        return ""


def normalize_potency_nm(value, units):
    parsed = parse_float(value)
    if parsed is None or parsed <= 0:
        return None

    unit = clean(units).lower()
    if unit == "nm":
        return parsed
    if unit in {"um", "µm", "μm"}:
        return parsed * 1000
    if unit == "pm":
        return parsed * 0.001
    return None


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def split_setting_values(x):
    value = clean(x)
    if is_blank(value):
        return []
    for sep in [";", "|", ","]:
        value = value.replace(sep, "\n")
    return [v.strip() for v in value.splitlines() if v.strip()]


def setting_value(rows, key, default=""):
    for row in rows:
        if clean(row.get("setting")) == key:
            return clean(row.get("value"))
    return default


def passes_selectivity_activity_filter(row, allowed_types, allowed_units, allowed_relations):
    if allowed_types and clean(row.get("standard_type")) not in allowed_types:
        return False
    if allowed_units and clean(row.get("standard_units")) not in allowed_units:
        return False
    if allowed_relations and clean(row.get("standard_relation")) not in allowed_relations:
        return False
    return True


compound_path = processed_dir / "compound_structures_properties.tsv"
target_path = processed_dir / "chembl_target_metadata.tsv"
settings_path = processed_dir / "selectivity_settings_validated.tsv"

if not compound_path.exists():
    add_issue("ERROR", "compound_structures_properties_available", str(compound_path), "Run Retrieve Compound Structures and Properties before this node.")

if not target_path.exists():
    add_issue("ERROR", "chembl_target_metadata_available", str(target_path), "Run Retrieve ChEMBL Target Metadata before this node.")

if not settings_path.exists():
    add_issue("ERROR", "selectivity_settings_available", str(settings_path), "Run Validate Target-to-compound Inputs before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "compound_selectivity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Off-target selectivity retrieval failed before reading inputs.")

compound_rows = read_tsv(compound_path)
target_rows = read_tsv(target_path)
settings_rows = read_tsv(settings_path)

requested_target_ids = set(clean(row.get("target_chembl_id")) for row in target_rows if not is_blank(row.get("target_chembl_id")))
requested_target_names = set(clean(row.get("pref_name")) for row in target_rows if not is_blank(row.get("pref_name")))

allowed_types = split_setting_values(setting_value(settings_rows, "selectivity_activity_types", "IC50;Ki;Kd;EC50"))
allowed_units = split_setting_values(setting_value(settings_rows, "selectivity_units", "nM;uM;pM"))
allowed_relations = split_setting_values(setting_value(settings_rows, "selectivity_relation", "=;<=;<"))
potent_offtarget_nm = parse_float(setting_value(settings_rows, "selectivity_potent_offtarget_nM", "1000")) or 1000.0
fold_margin = parse_float(setting_value(settings_rows, "selectivity_fold_margin", "10")) or 10.0
unknown_label = setting_value(settings_rows, "unknown_selectivity_label", "unknown_selectivity") or "unknown_selectivity"
max_offtarget_rows = parse_int(setting_value(settings_rows, "max_offtarget_rows_per_compound", "100"), 100) or 100

compound_ids = unique_preserve(row.get("molecule_chembl_id") for row in compound_rows if not is_blank(row.get("molecule_chembl_id")))

activity_rows_raw = []
fetch_audit = []

for molecule_id in compound_ids:
    rows, audit = fetch_collection(
        "activity",
        "activities",
        {
            "molecule_chembl_id": molecule_id,
            "limit": 1000,
        },
        max_pages=60,
    )
    activity_rows_raw.extend(rows)
    fetch_audit.extend(audit)

offtarget_rows = []
seen = set()

for activity in activity_rows_raw:
    molecule_id = clean(activity.get("molecule_chembl_id"))
    target_id = clean(activity.get("target_chembl_id"))
    target_name = clean(activity.get("target_pref_name"))

    if target_id in requested_target_ids or target_name in requested_target_names:
        continue

    potency_nm = normalize_potency_nm(activity.get("standard_value"), activity.get("standard_units"))

    row = {
        "compound_candidate_id": "",
        "molecule_chembl_id": molecule_id,
        "activity_id": clean(activity.get("activity_id")),
        "assay_chembl_id": clean(activity.get("assay_chembl_id")),
        "assay_type": clean(activity.get("assay_type")),
        "assay_description": clean(activity.get("assay_description")),
        "offtarget_chembl_id": target_id,
        "offtarget_name": target_name,
        "offtarget_organism": clean(activity.get("target_organism")),
        "standard_type": clean(activity.get("standard_type")),
        "standard_relation": clean(activity.get("standard_relation")),
        "standard_value": clean(activity.get("standard_value")),
        "standard_units": clean(activity.get("standard_units")),
        "standard_value_nM": number_string(potency_nm),
        "pchembl_value": clean(activity.get("pchembl_value")),
        "activity_comment": clean(activity.get("activity_comment")),
        "data_validity_comment": clean(activity.get("data_validity_comment")),
        "document_chembl_id": clean(activity.get("document_chembl_id")),
        "passes_selectivity_activity_filter": "",
        "potent_offtarget_flag": "",
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    row["passes_selectivity_activity_filter"] = "TRUE" if passes_selectivity_activity_filter(row, allowed_types, allowed_units, allowed_relations) else "FALSE"
    row["potent_offtarget_flag"] = "TRUE" if potency_nm is not None and potency_nm <= potent_offtarget_nm else "FALSE"

    key = "|".join([
        molecule_id,
        row["activity_id"],
        row["assay_chembl_id"],
        row["offtarget_chembl_id"],
        row["standard_type"],
        row["standard_value"],
    ])
    if key in seen:
        continue
    seen.add(key)

    offtarget_rows.append(row)

candidate_by_molecule = {
    clean(row.get("molecule_chembl_id")): row
    for row in compound_rows
}

for row in offtarget_rows:
    candidate = candidate_by_molecule.get(row["molecule_chembl_id"], {})
    row["compound_candidate_id"] = clean(candidate.get("compound_candidate_id"))

filtered_by_molecule = {}
all_by_molecule = {}

for row in offtarget_rows:
    molecule_id = row["molecule_chembl_id"]
    all_by_molecule.setdefault(molecule_id, []).append(row)
    if row["passes_selectivity_activity_filter"] == "TRUE":
        filtered_by_molecule.setdefault(molecule_id, []).append(row)

summary_rows = []

for compound in compound_rows:
    molecule_id = clean(compound.get("molecule_chembl_id"))
    all_rows = all_by_molecule.get(molecule_id, [])
    filtered_rows = filtered_by_molecule.get(molecule_id, [])

    filtered_rows = sorted(
        filtered_rows,
        key=lambda row: (
            parse_float(row.get("standard_value_nM")) if parse_float(row.get("standard_value_nM")) is not None else 1e99,
            row.get("activity_id", ""),
        ),
    )

    retained_rows = filtered_rows[:max_offtarget_rows]
    best = retained_rows[0] if retained_rows else {}

    on_target = parse_float(compound.get("best_standard_potency_nM"))
    best_offtarget = parse_float(best.get("standard_value_nM"))

    selectivity_ratio = None
    if on_target is not None and on_target > 0 and best_offtarget is not None:
        selectivity_ratio = best_offtarget / on_target

    potent_offtargets = sum(1 for row in retained_rows if row.get("potent_offtarget_flag") == "TRUE")
    unique_targets = unique_preserve(row.get("offtarget_name") for row in retained_rows)

    if not all_rows:
        selectivity_label = unknown_label
        selectivity_score = 0.50
    elif not retained_rows:
        selectivity_label = "offtarget_records_not_filterable"
        selectivity_score = 0.45
    elif selectivity_ratio is not None and selectivity_ratio >= fold_margin and potent_offtargets == 0:
        selectivity_label = "measured_selectivity_favorable"
        selectivity_score = 1.00
    elif potent_offtargets > 0:
        selectivity_label = "potent_offtarget_detected"
        selectivity_score = 0.20
    else:
        selectivity_label = "measured_selectivity_unclear"
        selectivity_score = 0.60

    summary_rows.append({
        "compound_candidate_id": clean(compound.get("compound_candidate_id")),
        "molecule_chembl_id": molecule_id,
        "compound_pref_name": clean(compound.get("compound_pref_name")),
        "target_chembl_id": clean(compound.get("target_chembl_id")),
        "target_pref_name": clean(compound.get("target_pref_name")),
        "on_target_best_potency_nM": clean(compound.get("best_standard_potency_nM")),
        "offtarget_activity_records_total": len(all_rows),
        "offtarget_activity_records_filtered": len(filtered_rows),
        "offtarget_activity_records_retained": len(retained_rows),
        "potent_offtarget_count": potent_offtargets,
        "unique_offtarget_count": len(unique_targets),
        "best_offtarget_chembl_id": clean(best.get("offtarget_chembl_id")),
        "best_offtarget_name": clean(best.get("offtarget_name")),
        "best_offtarget_potency_nM": clean(best.get("standard_value_nM")),
        "best_offtarget_activity_type": clean(best.get("standard_type")),
        "best_offtarget_document_chembl_id": clean(best.get("document_chembl_id")),
        "selectivity_ratio_best_offtarget_over_target": number_string(selectivity_ratio),
        "selectivity_label": selectivity_label,
        "selectivity_evidence_score": number_string(selectivity_score),
        "selectivity_evidence_note": (
            "No off-target measurements retrieved." if selectivity_label == unknown_label
            else "Off-target measurements retrieved and evaluated by configured thresholds."
        ),
        "top_offtarget_names": "; ".join(unique_targets[:20]),
    })

retained_offtarget_rows = []
for molecule_id, rows in filtered_by_molecule.items():
    rows = sorted(
        rows,
        key=lambda row: (
            parse_float(row.get("standard_value_nM")) if parse_float(row.get("standard_value_nM")) is not None else 1e99,
            row.get("activity_id", ""),
        ),
    )
    retained_offtarget_rows.extend(rows[:max_offtarget_rows])

if not summary_rows:
    add_issue("ERROR", "selectivity_summary_created", "compound_structures_properties.tsv", "No selectivity summary rows were created.")

unknown_count = sum(1 for row in summary_rows if row["selectivity_label"] == unknown_label)
if unknown_count > 0:
    add_issue("WARNING", "unknown_selectivity_present", "compound_selectivity_summary.tsv", f"{unknown_count} compounds have no retrieved off-target measurements.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "offtarget_fetch_complete", "chembl_api", "One or more ChEMBL off-target activity requests failed or hit the page limit.")

offtarget_fields = [
    "compound_candidate_id",
    "molecule_chembl_id",
    "activity_id",
    "assay_chembl_id",
    "assay_type",
    "assay_description",
    "offtarget_chembl_id",
    "offtarget_name",
    "offtarget_organism",
    "standard_type",
    "standard_relation",
    "standard_value",
    "standard_units",
    "standard_value_nM",
    "pchembl_value",
    "activity_comment",
    "data_validity_comment",
    "document_chembl_id",
    "passes_selectivity_activity_filter",
    "potent_offtarget_flag",
    "retrieved_at",
]

summary_fields = [
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "target_chembl_id",
    "target_pref_name",
    "on_target_best_potency_nM",
    "offtarget_activity_records_total",
    "offtarget_activity_records_filtered",
    "offtarget_activity_records_retained",
    "potent_offtarget_count",
    "unique_offtarget_count",
    "best_offtarget_chembl_id",
    "best_offtarget_name",
    "best_offtarget_potency_nM",
    "best_offtarget_activity_type",
    "best_offtarget_document_chembl_id",
    "selectivity_ratio_best_offtarget_over_target",
    "selectivity_label",
    "selectivity_evidence_score",
    "selectivity_evidence_note",
    "top_offtarget_names",
]

fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "compound_offtarget_activities.tsv", retained_offtarget_rows, offtarget_fields)
write_tsv(processed_dir / "compound_selectivity_summary.tsv", summary_rows, summary_fields)
write_tsv(processed_dir / "compound_selectivity_fetch_audit.tsv", fetch_audit, fetch_fields)

write_tsv(cached_dir / "compound_offtarget_activities.tsv", retained_offtarget_rows, offtarget_fields)
write_tsv(cached_dir / "compound_selectivity_summary.tsv", summary_rows, summary_fields)
write_tsv(cached_dir / "compound_selectivity_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "compound_selectivity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "candidate_compounds": len(compound_rows),
    "compounds_with_any_offtarget_records": sum(1 for row in summary_rows if int(row["offtarget_activity_records_total"]) > 0),
    "compounds_with_filtered_offtarget_records": sum(1 for row in summary_rows if int(row["offtarget_activity_records_filtered"]) > 0),
    "unknown_selectivity_compounds": unknown_count,
    "potent_offtarget_detected_compounds": sum(1 for row in summary_rows if row["selectivity_label"] == "potent_offtarget_detected"),
    "measured_selectivity_favorable_compounds": sum(1 for row in summary_rows if row["selectivity_label"] == "measured_selectivity_favorable"),
    "retained_offtarget_activity_rows": len(retained_offtarget_rows),
    "warnings": warning_count,
    "errors": error_count,
}

summary_table = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "compound_selectivity_retrieval_summary.tsv", summary_table, ["metric", "value"])
write_json(processed_dir / "compound_selectivity_retrieval_summary.json", summary)

preview_fields = [
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "on_target_best_potency_nM",
    "best_offtarget_name",
    "best_offtarget_potency_nM",
    "selectivity_ratio_best_offtarget_over_target",
    "selectivity_label",
    "selectivity_evidence_score",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Off-target and selectivity evidence</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Off-target and selectivity evidence</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_table, ["metric", "value"])}
<h2>Selectivity summary preview</h2>
{table_html(summary_rows, preview_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_selectivity_report.html").write_text(html, encoding="utf-8")

print("Off-target and selectivity evidence retrieval complete.")
print("Status:", status)
print("Candidate compounds:", len(compound_rows))
print("Compounds with any off-target records:", summary["compounds_with_any_offtarget_records"])
print("Compounds with filtered off-target records:", summary["compounds_with_filtered_offtarget_records"])
print("Unknown selectivity compounds:", unknown_count)
print("Potent off-target detected compounds:", summary["potent_offtarget_detected_compounds"])
print("Measured selectivity favorable compounds:", summary["measured_selectivity_favorable_compounds"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Off-target selectivity retrieval failed. See data/processed/compound_selectivity_retrieval_issues.csv")