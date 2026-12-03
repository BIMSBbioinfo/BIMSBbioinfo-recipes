#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_target_mechanism_annotations_v1.0"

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


def fetch_collection(resource, record_key, params, max_pages=80):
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


def split_terms(x):
    value = clean(x)
    if is_blank(value):
        return []
    for sep in [";", "|", ","]:
        value = value.replace(sep, "\n")
    return [term.strip().upper() for term in value.splitlines() if term.strip()]


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def first_nonblank(*values):
    for value in values:
        if not is_blank(value):
            return clean(value)
    return ""


def parse_float(x):
    try:
        if is_blank(x):
            return None
        return float(clean(x))
    except Exception:
        return None


def term_matches(text, terms):
    text_upper = clean(text).upper()
    return any(term and term in text_upper for term in terms)


def mechanism_vocab_for_request(mechanism_terms, desired_mechanism):
    desired = clean(desired_mechanism).lower()
    for row in mechanism_terms:
        if clean(row.get("desired_mechanism")).lower() == desired:
            return {
                "preferred": split_terms(row.get("preferred_action_terms")),
                "compatible": split_terms(row.get("compatible_action_terms")),
                "cautionary": split_terms(row.get("cautionary_action_terms")),
                "excluded": split_terms(row.get("excluded_action_terms")),
            }
    return {
        "preferred": [],
        "compatible": [],
        "cautionary": [],
        "excluded": [],
    }


def classify_mechanism(row, vocab):
    action_type = clean(row.get("action_type")).upper()
    moa = clean(row.get("mechanism_of_action")).upper()
    comment = clean(row.get("mechanism_comment")).upper()
    text = " ".join([action_type, moa, comment])

    if not any(vocab.values()):
        return "not_evaluated", "0.50"

    if term_matches(text, vocab["excluded"]):
        return "excluded", "0.00"
    if term_matches(text, vocab["preferred"]):
        return "preferred", "1.00"
    if term_matches(text, vocab["compatible"]):
        return "compatible", "0.75"
    if term_matches(text, vocab["cautionary"]):
        return "cautionary", "0.25"

    return "unmatched", "0.40"


target_path = processed_dir / "chembl_target_metadata.tsv"
mechanism_terms_path = processed_dir / "mechanism_terms_validated.tsv"

if not target_path.exists():
    add_issue("ERROR", "chembl_target_metadata_available", str(target_path), "Run Retrieve ChEMBL Target Metadata before this node.")

if not mechanism_terms_path.exists():
    add_issue("ERROR", "mechanism_terms_available", str(mechanism_terms_path), "Run Validate Target-to-compound Inputs before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_mechanism_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target mechanism retrieval failed before reading inputs.")

target_rows = read_tsv(target_path)
mechanism_terms = read_tsv(mechanism_terms_path)

target_ids = sorted(set(clean(row.get("target_chembl_id")) for row in target_rows if not is_blank(row.get("target_chembl_id"))))
target_meta_by_id = {clean(row.get("target_chembl_id")): row for row in target_rows}

if not target_ids:
    add_issue("ERROR", "target_chembl_ids_present", str(target_path), "No target_chembl_id values are available.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_mechanism_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target mechanism retrieval failed after reading target metadata.")

desired_mechanisms = unique_preserve(row.get("desired_mechanism") for row in target_rows)
desired_mechanism = desired_mechanisms[0] if desired_mechanisms else ""
vocab = mechanism_vocab_for_request(mechanism_terms, desired_mechanism)

mechanism_rows_raw = []
fetch_audit = []

for target_id in target_ids:
    rows, audit = fetch_collection(
        "mechanism",
        "mechanisms",
        {
            "target_chembl_id": target_id,
            "limit": 1000,
        },
        max_pages=80,
    )
    mechanism_rows_raw.extend(rows)
    fetch_audit.extend(audit)

mechanism_rows = []
seen = set()

for mech in mechanism_rows_raw:
    target_id = clean(mech.get("target_chembl_id"))
    molecule_id = clean(mech.get("molecule_chembl_id"))
    action_type = clean(mech.get("action_type"))
    mechanism_of_action = clean(mech.get("mechanism_of_action"))

    key = "|".join([
        target_id,
        molecule_id,
        action_type,
        mechanism_of_action,
        clean(mech.get("record_id")),
        clean(mech.get("mechanism_of_action")),
    ])
    if key in seen:
        continue
    seen.add(key)

    target_meta = target_meta_by_id.get(target_id, {})
    base_row = {
        "query_id": clean(target_meta.get("query_id")),
        "target_identifier": clean(target_meta.get("target_identifier")),
        "requested_species": clean(target_meta.get("requested_species")),
        "desired_mechanism": clean(target_meta.get("desired_mechanism")),
        "desired_action_type": clean(target_meta.get("desired_action_type")),
        "target_chembl_id": target_id,
        "target_pref_name": clean(target_meta.get("pref_name")),
        "target_type": clean(target_meta.get("target_type")),
        "target_organism": clean(target_meta.get("organism")),
        "molecule_chembl_id": molecule_id,
        "molecule_pref_name": first_nonblank(mech.get("molecule_pref_name"), mech.get("pref_name")),
        "mechanism_of_action": mechanism_of_action,
        "action_type": action_type,
        "direct_interaction": clean(mech.get("direct_interaction")),
        "molecular_mechanism": clean(mech.get("molecular_mechanism")),
        "disease_efficacy": clean(mech.get("disease_efficacy")),
        "mechanism_comment": clean(mech.get("mechanism_comment")),
        "selectivity_comment": clean(mech.get("selectivity_comment")),
        "binding_site_name": clean(mech.get("binding_site_name")),
        "variant_sequence": clean(mech.get("variant_sequence")),
        "max_phase": clean(mech.get("max_phase")),
        "mechanism_source": "chembl_mechanism_api",
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    match_class, match_score = classify_mechanism(base_row, vocab)
    base_row["mechanism_match_class"] = match_class
    base_row["mechanism_match_score"] = match_score

    mechanism_rows.append(base_row)

mechanism_rows = sorted(
    mechanism_rows,
    key=lambda row: (
        row.get("target_chembl_id", ""),
        row.get("mechanism_match_class", ""),
        row.get("molecule_chembl_id", ""),
    ),
)

compound_summary = {}

for row in mechanism_rows:
    molecule_id = clean(row.get("molecule_chembl_id"))
    if not molecule_id:
        continue

    entry = compound_summary.setdefault(
        molecule_id,
        {
            "molecule_chembl_id": molecule_id,
            "molecule_pref_name": clean(row.get("molecule_pref_name")),
            "target_chembl_ids": [],
            "target_names": [],
            "action_types": [],
            "mechanisms_of_action": [],
            "mechanism_match_classes": [],
            "best_mechanism_match_score": 0.0,
            "max_phase": "",
            "selectivity_comments": [],
        },
    )

    entry["target_chembl_ids"].append(row.get("target_chembl_id"))
    entry["target_names"].append(row.get("target_pref_name"))
    entry["action_types"].append(row.get("action_type"))
    entry["mechanisms_of_action"].append(row.get("mechanism_of_action"))
    entry["mechanism_match_classes"].append(row.get("mechanism_match_class"))

    score = parse_float(row.get("mechanism_match_score"))
    if score is not None:
        entry["best_mechanism_match_score"] = max(entry["best_mechanism_match_score"], score)

    current_phase = parse_float(entry.get("max_phase"))
    row_phase = parse_float(row.get("max_phase"))
    if row_phase is not None and (current_phase is None or row_phase > current_phase):
        entry["max_phase"] = str(int(row_phase)) if row_phase.is_integer() else str(row_phase)

    if not is_blank(row.get("selectivity_comment")):
        entry["selectivity_comments"].append(row.get("selectivity_comment"))

compound_rows = []
for molecule_id, entry in compound_summary.items():
    classes = unique_preserve(entry["mechanism_match_classes"])
    if "preferred" in classes:
        best_class = "preferred"
    elif "compatible" in classes:
        best_class = "compatible"
    elif "unmatched" in classes:
        best_class = "unmatched"
    elif "cautionary" in classes:
        best_class = "cautionary"
    elif "excluded" in classes:
        best_class = "excluded"
    else:
        best_class = "not_evaluated"

    compound_rows.append({
        "molecule_chembl_id": molecule_id,
        "molecule_pref_name": entry["molecule_pref_name"],
        "target_chembl_ids": ";".join(unique_preserve(entry["target_chembl_ids"])),
        "target_names": "; ".join(unique_preserve(entry["target_names"])),
        "action_types": ";".join(unique_preserve(entry["action_types"])),
        "mechanisms_of_action": " | ".join(unique_preserve(entry["mechanisms_of_action"])),
        "mechanism_match_classes": ";".join(classes),
        "best_mechanism_match_class": best_class,
        "best_mechanism_match_score": f"{entry['best_mechanism_match_score']:.2f}",
        "max_phase": entry["max_phase"],
        "selectivity_comments": " | ".join(unique_preserve(entry["selectivity_comments"])[:20]),
    })

compound_rows = sorted(
    compound_rows,
    key=lambda row: (
        -float(row.get("best_mechanism_match_score", "0") or "0"),
        row.get("molecule_chembl_id", ""),
    ),
)

if not mechanism_rows:
    add_issue("WARNING", "target_mechanism_records_found", ";".join(target_ids), "No ChEMBL mechanism records were returned for the resolved target. Compounds can still be ranked from assay activity, but mechanism evidence will be missing.")

if any(row.get("mechanism_match_class") == "excluded" for row in mechanism_rows):
    add_issue("WARNING", "excluded_mechanism_records_present", desired_mechanism, "Some target mechanism records match excluded terms for the requested mechanism.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "chembl_mechanism_fetch_complete", "chembl_api", "One or more ChEMBL mechanism requests failed or hit the page limit.")

mechanism_fields = [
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
    "molecule_pref_name",
    "mechanism_of_action",
    "action_type",
    "direct_interaction",
    "molecular_mechanism",
    "disease_efficacy",
    "mechanism_comment",
    "selectivity_comment",
    "binding_site_name",
    "variant_sequence",
    "max_phase",
    "mechanism_match_class",
    "mechanism_match_score",
    "mechanism_source",
    "retrieved_at",
]

compound_fields = [
    "molecule_chembl_id",
    "molecule_pref_name",
    "target_chembl_ids",
    "target_names",
    "action_types",
    "mechanisms_of_action",
    "mechanism_match_classes",
    "best_mechanism_match_class",
    "best_mechanism_match_score",
    "max_phase",
    "selectivity_comments",
]

fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "target_mechanism_annotations.tsv", mechanism_rows, mechanism_fields)
write_tsv(processed_dir / "target_mechanism_compounds.tsv", compound_rows, compound_fields)
write_tsv(processed_dir / "target_mechanism_fetch_audit.tsv", fetch_audit, fetch_fields)

write_tsv(cached_dir / "target_mechanism_annotations.tsv", mechanism_rows, mechanism_fields)
write_tsv(cached_dir / "target_mechanism_compounds.tsv", compound_rows, compound_fields)
write_tsv(cached_dir / "target_mechanism_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "target_mechanism_retrieval_issues.csv", issues, ["severity", "check_name", "item", "message"])

match_counts = {}
for row in mechanism_rows:
    cls = clean(row.get("mechanism_match_class"))
    match_counts[cls] = match_counts.get(cls, 0) + 1

summary = {
    "status": status,
    "node_version": node_version,
    "target_ids": ";".join(target_ids),
    "desired_mechanism": desired_mechanism,
    "mechanism_rows": len(mechanism_rows),
    "mechanism_compounds": len(compound_rows),
    "preferred_mechanism_rows": match_counts.get("preferred", 0),
    "compatible_mechanism_rows": match_counts.get("compatible", 0),
    "cautionary_mechanism_rows": match_counts.get("cautionary", 0),
    "excluded_mechanism_rows": match_counts.get("excluded", 0),
    "unmatched_mechanism_rows": match_counts.get("unmatched", 0),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "target_mechanism_retrieval_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "target_mechanism_retrieval_summary.json", summary)

preview_mechanism_fields = [
    "molecule_chembl_id",
    "molecule_pref_name",
    "target_chembl_id",
    "action_type",
    "mechanism_of_action",
    "max_phase",
    "mechanism_match_class",
    "mechanism_match_score",
]

preview_compound_fields = [
    "molecule_chembl_id",
    "molecule_pref_name",
    "action_types",
    "mechanisms_of_action",
    "best_mechanism_match_class",
    "best_mechanism_match_score",
    "max_phase",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Target mechanism annotations</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Target mechanism annotations</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Mechanism compounds</h2>
{table_html(compound_rows, preview_compound_fields, max_rows=120)}
<h2>Mechanism records</h2>
{table_html(mechanism_rows, preview_mechanism_fields, max_rows=160)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "target_mechanism_annotations_report.html").write_text(html, encoding="utf-8")

print("Target mechanism annotation retrieval complete.")
print("Status:", status)
print("Target IDs:", summary["target_ids"])
print("Desired mechanism:", desired_mechanism)
print("Mechanism rows:", len(mechanism_rows))
print("Mechanism compounds:", len(compound_rows))
print("Preferred mechanism rows:", summary["preferred_mechanism_rows"])
print("Compatible mechanism rows:", summary["compatible_mechanism_rows"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Target mechanism annotation retrieval failed. See data/processed/target_mechanism_retrieval_issues.csv")