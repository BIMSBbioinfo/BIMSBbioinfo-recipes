#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_target_activities_and_assays_v1.0"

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
    return value == "" or value.lower() in {"nan", "none", "null", "na"}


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


def fetch_collection(resource, record_key, params, max_pages=100):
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


def chunks(values, size):
    for i in range(0, len(values), size):
        yield values[i:i + size]


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def parse_float(x):
    try:
        if is_blank(x):
            return None
        return float(clean(x))
    except Exception:
        return None


def number_string(x, digits=6):
    try:
        if x is None:
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def first_nonblank(*values):
    for value in values:
        if not is_blank(value):
            return clean(value)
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


target_path = processed_dir / "chembl_target_metadata.tsv"

if not target_path.exists():
    add_issue("ERROR", "chembl_target_metadata_available", str(target_path), "Run Retrieve ChEMBL Target Metadata before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_activity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target activity retrieval failed before reading inputs.")

target_rows = read_tsv(target_path)
target_ids = sorted(set(clean(row.get("target_chembl_id")) for row in target_rows if not is_blank(row.get("target_chembl_id"))))

if not target_ids:
    add_issue("ERROR", "target_chembl_ids_present", str(target_path), "No target_chembl_id values are available.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_activity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target activity retrieval failed after reading target metadata.")

target_meta_by_id = {clean(row.get("target_chembl_id")): row for row in target_rows}

activity_rows_raw = []
assay_rows_raw = []
fetch_audit = []

for target_id in target_ids:
    rows, audit = fetch_collection(
        "activity",
        "activities",
        {
            "target_chembl_id": target_id,
            "limit": 1000,
        },
        max_pages=150,
    )
    activity_rows_raw.extend(rows)
    fetch_audit.extend(audit)

assay_ids = sorted(unique_preserve([row.get("assay_chembl_id") for row in activity_rows_raw]))

for assay_chunk in chunks(assay_ids, 20):
    rows, audit = fetch_collection(
        "assay",
        "assays",
        {
            "assay_chembl_id__in": ",".join(assay_chunk),
            "limit": 1000,
        },
        max_pages=30,
    )
    assay_rows_raw.extend(rows)
    fetch_audit.extend(audit)

assay_by_id = {}
for assay in assay_rows_raw:
    assay_id = clean(assay.get("assay_chembl_id"))
    if assay_id:
        assay_by_id[assay_id] = assay

activity_rows = []
seen = set()

for activity in activity_rows_raw:
    activity_id = clean(activity.get("activity_id"))
    target_id = clean(activity.get("target_chembl_id"))
    assay_id = clean(activity.get("assay_chembl_id"))
    molecule_id = clean(activity.get("molecule_chembl_id"))
    standard_type = clean(activity.get("standard_type"))
    standard_value = clean(activity.get("standard_value"))

    key = "|".join([activity_id, target_id, assay_id, molecule_id, standard_type, standard_value])
    if key in seen:
        continue
    seen.add(key)

    assay = assay_by_id.get(assay_id, {})
    target_meta = target_meta_by_id.get(target_id, {})
    potency_nm = normalize_potency_nm(activity.get("standard_value"), activity.get("standard_units"))

    activity_confidence = clean(activity.get("target_confidence_score"))
    assay_confidence = clean(assay.get("confidence_score"))
    effective_confidence = first_nonblank(activity_confidence, assay_confidence)
    confidence_source = ""
    if not is_blank(activity_confidence):
        confidence_source = "activity.target_confidence_score"
    elif not is_blank(assay_confidence):
        confidence_source = "assay.confidence_score"

    activity_rows.append({
        "query_id": clean(target_meta.get("query_id")),
        "target_identifier": clean(target_meta.get("target_identifier")),
        "requested_species": clean(target_meta.get("requested_species")),
        "desired_mechanism": clean(target_meta.get("desired_mechanism")),
        "desired_action_type": clean(target_meta.get("desired_action_type")),
        "target_chembl_id": target_id,
        "target_pref_name": first_nonblank(activity.get("target_pref_name"), target_meta.get("pref_name")),
        "target_type": clean(target_meta.get("target_type")),
        "target_organism": first_nonblank(activity.get("target_organism"), target_meta.get("organism")),
        "molecule_chembl_id": molecule_id,
        "activity_id": activity_id,
        "assay_chembl_id": assay_id,
        "assay_type": first_nonblank(activity.get("assay_type"), assay.get("assay_type")),
        "assay_description": first_nonblank(activity.get("assay_description"), assay.get("description")),
        "assay_category": clean(assay.get("assay_category")),
        "bao_format": clean(assay.get("bao_format")),
        "assay_organism": clean(assay.get("assay_organism")),
        "assay_tax_id": clean(assay.get("assay_tax_id")),
        "assay_tissue": clean(assay.get("assay_tissue")),
        "assay_cell_type": clean(assay.get("assay_cell_type")),
        "assay_subcellular_fraction": clean(assay.get("assay_subcellular_fraction")),
        "assay_confidence_score": assay_confidence,
        "assay_confidence_description": clean(assay.get("confidence_description")),
        "target_confidence_score": effective_confidence,
        "target_confidence_score_source": confidence_source,
        "standard_type": standard_type,
        "standard_relation": clean(activity.get("standard_relation")),
        "standard_value": standard_value,
        "standard_units": clean(activity.get("standard_units")),
        "standard_value_nM": number_string(potency_nm),
        "pchembl_value": clean(activity.get("pchembl_value")),
        "activity_comment": clean(activity.get("activity_comment")),
        "data_validity_comment": clean(activity.get("data_validity_comment")),
        "document_chembl_id": clean(activity.get("document_chembl_id")),
        "src_id": clean(activity.get("src_id")),
        "activity_source": "chembl_activity_api",
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })

activity_rows = sorted(
    activity_rows,
    key=lambda row: (
        row.get("target_chembl_id", ""),
        row.get("molecule_chembl_id", ""),
        row.get("standard_type", ""),
        parse_float(row.get("standard_value_nM")) if parse_float(row.get("standard_value_nM")) is not None else 1e99,
        row.get("activity_id", ""),
    ),
)

assay_rows = []
for assay in assay_rows_raw:
    assay_rows.append({
        "assay_chembl_id": clean(assay.get("assay_chembl_id")),
        "assay_type": clean(assay.get("assay_type")),
        "assay_category": clean(assay.get("assay_category")),
        "description": clean(assay.get("description")),
        "bao_format": clean(assay.get("bao_format")),
        "assay_organism": clean(assay.get("assay_organism")),
        "assay_tax_id": clean(assay.get("assay_tax_id")),
        "assay_tissue": clean(assay.get("assay_tissue")),
        "assay_cell_type": clean(assay.get("assay_cell_type")),
        "assay_subcellular_fraction": clean(assay.get("assay_subcellular_fraction")),
        "confidence_score": clean(assay.get("confidence_score")),
        "confidence_description": clean(assay.get("confidence_description")),
        "target_chembl_id": clean(assay.get("target_chembl_id")),
    })

if not activity_rows:
    add_issue("ERROR", "target_activity_records_found", ";".join(target_ids), "No ChEMBL activity records were returned for the resolved target.")

if activity_rows and not any(not is_blank(row.get("standard_value_nM")) for row in activity_rows):
    add_issue("WARNING", "standardized_potency_available", ";".join(target_ids), "Activity records were retrieved, but no standard potency could be normalized to nM.")

if assay_ids and len(assay_rows) == 0:
    add_issue("WARNING", "assay_metadata_available", "chembl_assay_api", "Activity records have assay IDs, but no assay metadata was retrieved.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "chembl_activity_fetch_complete", "chembl_api", "One or more ChEMBL activity or assay requests failed or hit the page limit.")

activity_fields = [
    "query_id",
    "target_identifier",
    "requested_species",
    "desired_mechanism",
    "desired_action_type",
    "target_chembl_id",
    "target_pref_name",
    "target_type",
    "target_organism",
    "molecule_chembl_id",
    "activity_id",
    "assay_chembl_id",
    "assay_type",
    "assay_description",
    "assay_category",
    "bao_format",
    "assay_organism",
    "assay_tax_id",
    "assay_tissue",
    "assay_cell_type",
    "assay_subcellular_fraction",
    "assay_confidence_score",
    "assay_confidence_description",
    "target_confidence_score",
    "target_confidence_score_source",
    "standard_type",
    "standard_relation",
    "standard_value",
    "standard_units",
    "standard_value_nM",
    "pchembl_value",
    "activity_comment",
    "data_validity_comment",
    "document_chembl_id",
    "src_id",
    "activity_source",
    "retrieved_at",
]

assay_fields = [
    "assay_chembl_id",
    "assay_type",
    "assay_category",
    "description",
    "bao_format",
    "assay_organism",
    "assay_tax_id",
    "assay_tissue",
    "assay_cell_type",
    "assay_subcellular_fraction",
    "confidence_score",
    "confidence_description",
    "target_chembl_id",
]

fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "target_activities_raw.tsv", activity_rows, activity_fields)
write_tsv(processed_dir / "target_assays.tsv", assay_rows, assay_fields)
write_tsv(processed_dir / "target_activity_fetch_audit.tsv", fetch_audit, fetch_fields)

write_tsv(cached_dir / "target_activities_raw.tsv", activity_rows, activity_fields)
write_tsv(cached_dir / "target_assays.tsv", assay_rows, assay_fields)
write_tsv(cached_dir / "target_activity_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "target_activity_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "target_ids": ";".join(target_ids),
    "activity_rows": len(activity_rows),
    "unique_compounds": len(set(row["molecule_chembl_id"] for row in activity_rows if row["molecule_chembl_id"])),
    "assay_ids": len(assay_ids),
    "assay_rows": len(assay_rows),
    "activity_rows_with_standardized_nM": sum(1 for row in activity_rows if not is_blank(row.get("standard_value_nM"))),
    "activity_rows_with_pchembl": sum(1 for row in activity_rows if not is_blank(row.get("pchembl_value"))),
    "activity_rows_with_confidence_metadata": sum(1 for row in activity_rows if not is_blank(row.get("target_confidence_score"))),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "target_activity_retrieval_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "target_activity_retrieval_summary.json", summary)

preview_fields = [
    "target_chembl_id",
    "target_pref_name",
    "molecule_chembl_id",
    "activity_id",
    "assay_type",
    "assay_confidence_score",
    "target_confidence_score",
    "standard_type",
    "standard_relation",
    "standard_value_nM",
    "pchembl_value",
    "document_chembl_id",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Target activities and assays</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Target activities and assays</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Activity preview</h2>
{table_html(activity_rows, preview_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "target_activities_and_assays_report.html").write_text(html, encoding="utf-8")

print("Target activities and assays retrieval complete.")
print("Status:", status)
print("Target IDs:", summary["target_ids"])
print("Activity rows:", len(activity_rows))
print("Unique compounds:", summary["unique_compounds"])
print("Assay rows:", len(assay_rows))
print("Rows with standardized nM:", summary["activity_rows_with_standardized_nM"])
print("Rows with confidence metadata:", summary["activity_rows_with_confidence_metadata"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Target activity retrieval failed. See data/processed/target_activity_retrieval_issues.csv")