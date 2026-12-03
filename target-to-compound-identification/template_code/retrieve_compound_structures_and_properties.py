#!/usr/bin/env python3
# language: python

import csv
import json
import math
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_compound_structures_and_properties_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_chembl_dir = Path("data/cached/chembl")
cached_pubchem_dir = Path("data/cached/pubchem")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_chembl_dir.mkdir(parents=True, exist_ok=True)
cached_pubchem_dir.mkdir(parents=True, exist_ok=True)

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


def first_nonblank(*values):
    for value in values:
        if not is_blank(value):
            return clean(value)
    return ""


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def build_chembl_url(resource, params):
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


def fetch_chembl_collection(resource, record_key, params, max_pages=20):
    rows = []
    audit = []
    url = build_chembl_url(resource, params)
    pages = 0

    while url and pages < max_pages:
        pages += 1
        try:
            data = fetch_json(url)
            page_rows = data.get(record_key, [])
            rows.extend(page_rows)
            audit.append({
                "source": "chembl",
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
                "source": "chembl",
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
            "source": "chembl",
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


def read_setting_value(rows, key, default=""):
    for row in rows:
        if clean(row.get("setting")) == key:
            return clean(row.get("value"))
    return default


def best_candidates_for_property_retrieval(candidate_rows, max_compounds):
    def sort_key(row):
        potency = parse_float(row.get("best_standard_potency_nM"))
        pchembl = parse_float(row.get("best_pchembl_value"))
        mechanism = parse_float(row.get("mechanism_match_score"))
        activity_count = parse_float(row.get("activity_record_count"))
        standardized_count = parse_float(row.get("standardized_potency_record_count"))

        return (
            potency if potency is not None else 1e99,
            -(pchembl if pchembl is not None else -1),
            -(mechanism if mechanism is not None else -1),
            -(standardized_count if standardized_count is not None else 0),
            -(activity_count if activity_count is not None else 0),
            clean(row.get("molecule_chembl_id")),
        )

    return sorted(candidate_rows, key=sort_key)[:max_compounds]


def pubchem_properties_by_cids(cids):
    if not cids:
        return {}, []

    props = [
        "MolecularFormula",
        "MolecularWeight",
        "CanonicalSMILES",
        "IsomericSMILES",
        "InChI",
        "InChIKey",
        "XLogP",
        "TPSA",
        "HBondDonorCount",
        "HBondAcceptorCount",
        "RotatableBondCount",
        "HeavyAtomCount",
        "Charge",
        "Complexity",
    ]

    out = {}
    audit = []

    for cid_chunk in chunks(cids, 80):
        cid_string = ",".join(cid_chunk)
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
            + urllib.parse.quote(cid_string)
            + "/property/"
            + ",".join(props)
            + "/JSON"
        )

        try:
            data = fetch_json(url, timeout=60)
            rows = data.get("PropertyTable", {}).get("Properties", [])
            for row in rows:
                cid = clean(row.get("CID"))
                if cid:
                    out[cid] = row

            audit.append({
                "source": "pubchem",
                "resource": "compound_property",
                "url": url,
                "fetch_status": "success",
                "rows_returned": len(rows),
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": "",
            })
            time.sleep(0.1)

        except Exception as exc:
            audit.append({
                "source": "pubchem",
                "resource": "compound_property",
                "url": url,
                "fetch_status": "failed",
                "rows_returned": 0,
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": str(exc),
            })

    return out, audit


candidate_path = processed_dir / "deduplicated_target_compounds.tsv"
report_settings_path = processed_dir / "report_settings_validated.tsv"

if not candidate_path.exists():
    add_issue("ERROR", "deduplicated_target_compounds_available", str(candidate_path), "Run Standardize and Deduplicate Compounds before this node.")

if not report_settings_path.exists():
    add_issue("ERROR", "report_settings_available", str(report_settings_path), "Run Validate Target-to-compound Inputs before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "compound_structure_property_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Compound structure/property retrieval failed before reading inputs.")

candidate_rows_all = read_tsv(candidate_path)
report_settings = read_tsv(report_settings_path)

max_compounds = parse_int(read_setting_value(report_settings, "output_top_n", "25"), 25) or 25
max_compounds = max(1, min(max_compounds * 4, 250))

candidate_rows = best_candidates_for_property_retrieval(candidate_rows_all, max_compounds)

chembl_ids = unique_preserve(row.get("molecule_chembl_id") for row in candidate_rows if not is_blank(row.get("molecule_chembl_id")))

molecule_rows_raw = []
fetch_audit = []

for chembl_chunk in chunks(chembl_ids, 20):
    rows, audit = fetch_chembl_collection(
        "molecule",
        "molecules",
        {"molecule_chembl_id__in": ",".join(chembl_chunk), "limit": 1000},
        max_pages=20,
    )
    molecule_rows_raw.extend(rows)
    fetch_audit.extend(audit)

molecule_by_id = {}
for mol in molecule_rows_raw:
    chembl_id = clean(mol.get("molecule_chembl_id")).upper()
    if chembl_id:
        molecule_by_id[chembl_id] = mol

pubchem_cids = []
chembl_pubchem_by_id = {}

for mol in molecule_rows_raw:
    chembl_id = clean(mol.get("molecule_chembl_id")).upper()
    cids = []
    for xref in mol.get("cross_references", []) or []:
        src = clean(xref.get("xref_src")).lower()
        xref_id = clean(xref.get("xref_id"))
        if src == "pubchem" and xref_id:
            cids.append(xref_id)
    cids = unique_preserve(cids)
    chembl_pubchem_by_id[chembl_id] = cids
    pubchem_cids.extend(cids)

pubchem_cids = unique_preserve(pubchem_cids)
pubchem_by_cid, pubchem_audit = pubchem_properties_by_cids(pubchem_cids)
fetch_audit.extend(pubchem_audit)

property_rows = []

for row in candidate_rows:
    chembl_id = clean(row.get("molecule_chembl_id")).upper()
    mol = molecule_by_id.get(chembl_id, {})
    structures = mol.get("molecule_structures") or {}
    props = mol.get("molecule_properties") or {}
    cids = chembl_pubchem_by_id.get(chembl_id, [])
    pubchem = pubchem_by_cid.get(cids[0], {}) if cids else {}

    canonical_smiles = first_nonblank(
        structures.get("canonical_smiles"),
        pubchem.get("CanonicalSMILES"),
    )
    standard_inchi = first_nonblank(
        structures.get("standard_inchi"),
        pubchem.get("InChI"),
    )
    standard_inchikey = first_nonblank(
        structures.get("standard_inchi_key"),
        pubchem.get("InChIKey"),
    )

    property_rows.append({
        **row,
        "primary_pubchem_cid": cids[0] if cids else "",
        "pubchem_cids": ";".join(cids),
        "compound_pref_name": first_nonblank(row.get("molecule_pref_name"), mol.get("pref_name"), chembl_id),
        "chembl_molecule_type": clean(mol.get("molecule_type")),
        "chembl_max_phase": first_nonblank(mol.get("max_phase"), row.get("max_clinical_phase")),
        "chembl_therapeutic_flag": clean(mol.get("therapeutic_flag")),
        "chembl_first_approval": clean(mol.get("first_approval")),
        "chembl_black_box_warning": clean(mol.get("black_box_warning")),
        "chembl_molecule_properties_available": "TRUE" if props else "FALSE",
        "canonical_smiles": canonical_smiles,
        "isomeric_smiles": first_nonblank(pubchem.get("IsomericSMILES"), canonical_smiles),
        "standard_inchi": standard_inchi,
        "standard_inchikey": standard_inchikey,
        "molecular_formula": first_nonblank(props.get("full_molformula"), pubchem.get("MolecularFormula")),
        "molecular_weight": first_nonblank(props.get("full_mwt"), props.get("mw_freebase"), pubchem.get("MolecularWeight")),
        "clogp": first_nonblank(props.get("alogp"), pubchem.get("XLogP")),
        "tpsa": first_nonblank(props.get("psa"), pubchem.get("TPSA")),
        "hbd": first_nonblank(props.get("hbd"), pubchem.get("HBondDonorCount")),
        "hba": first_nonblank(props.get("hba"), pubchem.get("HBondAcceptorCount")),
        "rotatable_bonds": first_nonblank(props.get("rtb"), pubchem.get("RotatableBondCount")),
        "heavy_atom_count": first_nonblank(props.get("heavy_atoms"), pubchem.get("HeavyAtomCount")),
        "qed": clean(props.get("qed_weighted")),
        "pubchem_charge": clean(pubchem.get("Charge")),
        "pubchem_complexity": clean(pubchem.get("Complexity")),
        "structure_source": "chembl" if not is_blank(structures.get("canonical_smiles")) else ("pubchem" if not is_blank(pubchem.get("CanonicalSMILES")) else "missing"),
        "property_source": "chembl" if props else ("pubchem" if pubchem else "missing"),
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })

if not property_rows:
    add_issue("ERROR", "compound_property_rows_created", str(candidate_path), "No compound property rows were created.")

missing_structure = sum(1 for row in property_rows if is_blank(row.get("canonical_smiles")))
if missing_structure > 0:
    add_issue("WARNING", "compound_structures_available", "candidate_compounds", f"{missing_structure} retained candidates lack canonical SMILES.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "compound_property_fetch_complete", "public_apis", "One or more ChEMBL/PubChem property requests failed or hit a page limit.")

fields = list(property_rows[0].keys()) if property_rows else list(candidate_rows[0].keys()) if candidate_rows else []
fetch_fields = ["source", "resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "compound_structures_properties.tsv", property_rows, fields)
write_tsv(cached_chembl_dir / "compound_structures_properties.tsv", property_rows, fields)
write_tsv(processed_dir / "compound_structure_property_fetch_audit.tsv", fetch_audit, fetch_fields)
write_tsv(cached_chembl_dir / "compound_structure_property_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "compound_structure_property_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "deduplicated_input_compounds": len(candidate_rows_all),
    "compounds_selected_for_property_retrieval": len(candidate_rows),
    "chembl_ids_queried": len(chembl_ids),
    "chembl_molecule_records": len(molecule_rows_raw),
    "pubchem_cids_queried": len(pubchem_cids),
    "property_rows": len(property_rows),
    "rows_with_smiles": sum(1 for row in property_rows if not is_blank(row.get("canonical_smiles"))),
    "rows_with_inchikey": sum(1 for row in property_rows if not is_blank(row.get("standard_inchikey"))),
    "rows_with_pubchem_cid": sum(1 for row in property_rows if not is_blank(row.get("primary_pubchem_cid"))),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "compound_structure_property_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_structure_property_summary.json", summary)

preview_fields = [
    "compound_candidate_id",
    "molecule_chembl_id",
    "compound_pref_name",
    "primary_pubchem_cid",
    "canonical_smiles",
    "standard_inchikey",
    "molecular_weight",
    "clogp",
    "tpsa",
    "best_standard_potency_nM",
    "mechanism_match_class",
    "structure_source",
    "property_source",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound structures and properties</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound structures and properties</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Compound property preview</h2>
{table_html(property_rows, preview_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_structures_properties_report.html").write_text(html, encoding="utf-8")

print("Compound structure and property retrieval complete.")
print("Status:", status)
print("Deduplicated input compounds:", len(candidate_rows_all))
print("Compounds selected for property retrieval:", len(candidate_rows))
print("ChEMBL IDs queried:", len(chembl_ids))
print("ChEMBL molecule records:", len(molecule_rows_raw))
print("PubChem CIDs queried:", len(pubchem_cids))
print("Rows with SMILES:", summary["rows_with_smiles"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, data/cached/pubchem/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Compound structure/property retrieval failed. See data/processed/compound_structure_property_issues.csv")