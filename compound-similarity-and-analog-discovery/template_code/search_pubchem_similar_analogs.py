#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
import urllib.error
from pathlib import Path

node_version = "search_pubchem_similar_analogs_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/pubchem")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    value = clean(x)
    return value == "" or value.lower() in {"nan", "none", "null", "na"}


def bool_value(x, default=False):
    if is_blank(x):
        return default
    return clean(x).lower() in {"true", "t", "yes", "y", "1"}


def int_value(x, default=0):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def number_value(x, default=None):
    try:
        if is_blank(x):
            return default
        return float(clean(x))
    except Exception:
        return default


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


def write_json(path, obj):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2)


def html_escape(x):
    x = clean(x)
    return (
        x.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def table_html(rows, fieldnames=None, max_rows=100):
    if not rows:
        return "<p>No rows.</p>"
    shown = rows[:max_rows]
    if fieldnames is None:
        fieldnames = list(shown[0].keys())
    header = "<tr>" + "".join(f"<th>{html_escape(c)}</th>" for c in fieldnames) + "</tr>"
    body = []
    for row in shown:
        body.append("<tr>" + "".join(f"<td>{html_escape(row.get(c, ''))}</td>" for c in fieldnames) + "</tr>")
    return "<table><thead>" + header + "</thead><tbody>" + "\n".join(body) + "</tbody></table>"


issues = []


def add_issue(severity, check_name, item="", message=""):
    issues.append({
        "severity": severity,
        "check_name": check_name,
        "item": item,
        "message": message,
    })


def load_parameters(path):
    if not Path(path).exists():
        return {}
    rows = read_tsv(path)
    out = {}
    for row in rows:
        key = clean(row.get("parameter"))
        value = clean(row.get("value"))
        if key:
            out[key] = value
    return out


def get_param(params, key, default=""):
    value = params.get(key, "")
    return clean(value) if not is_blank(value) else default


def threshold_to_percent(value):
    threshold = number_value(value, 0.70)
    if threshold is None:
        return 70
    if threshold <= 1:
        threshold = threshold * 100
    return max(0, min(100, int(round(threshold))))


def fetch_json(url, timeout=60):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "compound-similarity-analog-discovery-workflow/1.0",
            "Accept": "application/json",
        }
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        text = response.read().decode("utf-8")
        return json.loads(text)


def fetch_pubchem(url, cache_name, audit_rows, source, query_id, query_name):
    try:
        data = fetch_json(url)
        cache_path = cached_dir / cache_name
        write_json(cache_path, data)

        audit_rows.append({
            "source": source,
            "query_id": query_id,
            "query_name": query_name,
            "request_url": url,
            "fetch_status": "success",
            "records_returned": records_returned_count(data),
            "raw_cache_file": str(cache_path),
            "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "message": "",
        })

        return data, ""
    except urllib.error.HTTPError as exc:
        msg = f"HTTP {exc.code}: {clean(exc.reason)}"
    except urllib.error.URLError as exc:
        msg = f"URL error: {clean(exc.reason)}"
    except Exception as exc:
        msg = str(exc)

    audit_rows.append({
        "source": source,
        "query_id": query_id,
        "query_name": query_name,
        "request_url": url,
        "fetch_status": "failed",
        "records_returned": "0",
        "raw_cache_file": "",
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "message": msg,
    })

    return None, msg


def records_returned_count(data):
    if not isinstance(data, dict):
        return "0"
    props = data.get("PropertyTable", {}).get("Properties", [])
    if props:
        return str(len(props))
    cids = data.get("IdentifierList", {}).get("CID", [])
    if cids:
        return str(len(cids))
    return "0"


def pubchem_property_fields():
    return [
        "CanonicalSMILES",
        "IsomericSMILES",
        "InChI",
        "InChIKey",
        "IUPACName",
        "MolecularFormula",
        "MolecularWeight",
        "XLogP",
        "ExactMass",
        "MonoisotopicMass",
        "TPSA",
        "Complexity",
        "Charge",
        "HBondDonorCount",
        "HBondAcceptorCount",
        "RotatableBondCount",
        "HeavyAtomCount",
        "IsotopeAtomCount",
        "AtomStereoCount",
        "DefinedAtomStereoCount",
        "UndefinedAtomStereoCount",
        "BondStereoCount",
        "DefinedBondStereoCount",
        "UndefinedBondStereoCount",
        "CovalentUnitCount",
    ]


def pubchem_similarity_url(search_input_type, search_value, threshold_percent, max_records, max_seconds, output_mode):
    options = urllib.parse.urlencode({
        "Threshold": threshold_percent,
        "MaxRecords": max_records,
        "MaxSeconds": max_seconds,
    })

    if search_input_type == "cid":
        input_part = "cid/" + urllib.parse.quote(clean(search_value), safe="")
    else:
        input_part = "smiles/" + urllib.parse.quote(clean(search_value), safe="")

    if output_mode == "property":
        fields = ",".join(pubchem_property_fields())
        return (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/"
            + input_part
            + "/property/"
            + fields
            + "/JSON?"
            + options
        )

    return (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/"
        + input_part
        + "/cids/JSON?"
        + options
    )


def pubchem_property_url(cids):
    fields = ",".join(pubchem_property_fields())
    cid_text = ",".join(clean(cid) for cid in cids)
    return (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        + urllib.parse.quote(cid_text, safe=",")
        + "/property/"
        + fields
        + "/JSON"
    )


def extract_properties(data):
    if not isinstance(data, dict):
        return []
    return data.get("PropertyTable", {}).get("Properties", []) or []


def extract_cids(data):
    if not isinstance(data, dict):
        return []
    cids = data.get("IdentifierList", {}).get("CID", []) or []
    return [clean(x) for x in cids if not is_blank(x)]


def chunk_list(values, chunk_size):
    for start in range(0, len(values), chunk_size):
        yield values[start:start + chunk_size]


query_path = processed_dir / "standardized_query_structure.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not query_path.exists():
    add_issue("ERROR", "standardized_query_available", str(query_path), "Run Standardize Query Structure before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "pubchem_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("PubChem similar analog search failed before reading inputs.")

query_rows = read_tsv(query_path)
params = load_parameters(params_path)

if len(query_rows) != 1:
    add_issue("ERROR", "one_standardized_query_row", str(query_path), f"Expected one standardized query row; observed {len(query_rows)}.")

enable_search = bool_value(get_param(params, "ENABLE_PUBCHEM_SIMILARITY_SEARCH", "TRUE"), True)
max_analogs_per_source = int_value(get_param(params, "MAX_ANALOGS_PER_SOURCE", "100"), 100)
similarity_threshold_percent = threshold_to_percent(get_param(params, "SIMILARITY_THRESHOLD", "0.70"))
pubchem_max_seconds = int_value(get_param(params, "PUBCHEM_MAX_SECONDS", "30"), 30)

if max_analogs_per_source <= 0:
    add_issue("ERROR", "max_analogs_per_source_valid", "MAX_ANALOGS_PER_SOURCE", "MAX_ANALOGS_PER_SOURCE must be greater than zero.")

if pubchem_max_seconds <= 0:
    pubchem_max_seconds = 30

if similarity_threshold_percent < 1 or similarity_threshold_percent > 100:
    add_issue("ERROR", "pubchem_similarity_threshold_valid", "SIMILARITY_THRESHOLD", "PubChem threshold must be between 1 and 100.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "pubchem_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("PubChem similar analog search failed because parameters are invalid.")

candidate_rows = []
self_match_rows = []
fetch_audit_rows = []

if enable_search:
    query = query_rows[0]

    query_id = clean(query.get("query_id"))
    query_name = clean(query.get("query_name"))
    query_pubchem_cid = clean(query.get("pubchem_cid"))
    query_smiles = clean(query.get("standardized_canonical_smiles")) or clean(query.get("standardized_isomeric_smiles"))
    query_inchikey = clean(query.get("standardized_inchikey")) or clean(query.get("rdkit_inchikey"))

    if not is_blank(query_pubchem_cid):
        search_input_type = "cid"
        search_value = query_pubchem_cid
    elif not is_blank(query_smiles):
        search_input_type = "smiles"
        search_value = query_smiles
    else:
        add_issue("ERROR", "pubchem_search_input_available", str(query_path), "No PubChem CID or standardized SMILES available for PubChem search.")
        search_input_type = ""
        search_value = ""

    properties = []

    if search_input_type:
        property_url = pubchem_similarity_url(
            search_input_type,
            search_value,
            similarity_threshold_percent,
            max_analogs_per_source,
            pubchem_max_seconds,
            "property",
        )

        data, message = fetch_pubchem(
            property_url,
            "pubchem_similarity_property_response.json",
            fetch_audit_rows,
            "pubchem_fastsimilarity_2d_property",
            query_id,
            query_name,
        )

        properties = extract_properties(data)

        if not properties:
            cids_url = pubchem_similarity_url(
                search_input_type,
                search_value,
                similarity_threshold_percent,
                max_analogs_per_source,
                pubchem_max_seconds,
                "cids",
            )

            cids_data, cids_message = fetch_pubchem(
                cids_url,
                "pubchem_similarity_cids_response.json",
                fetch_audit_rows,
                "pubchem_fastsimilarity_2d_cids",
                query_id,
                query_name,
            )

            cids = extract_cids(cids_data)

            if cids:
                cids = cids[:max_analogs_per_source]
                for chunk_index, cid_chunk in enumerate(chunk_list(cids, 100), start=1):
                    prop_url = pubchem_property_url(cid_chunk)
                    prop_data, prop_message = fetch_pubchem(
                        prop_url,
                        f"pubchem_similarity_properties_chunk_{chunk_index:03d}.json",
                        fetch_audit_rows,
                        "pubchem_properties_for_similarity_cids",
                        query_id,
                        query_name,
                    )
                    properties.extend(extract_properties(prop_data))

        seen_cids = set()

        for rec in properties:
            cid = clean(rec.get("CID"))
            if is_blank(cid) or cid in seen_cids:
                continue
            seen_cids.add(cid)

            analog_inchikey = clean(rec.get("InChIKey"))
            is_query_compound = "FALSE"

            if query_pubchem_cid and cid == query_pubchem_cid:
                is_query_compound = "TRUE"
            if query_inchikey and analog_inchikey and query_inchikey == analog_inchikey:
                is_query_compound = "TRUE"

            row = {
                "analog_source": "pubchem_similarity",
                "query_id": query_id,
                "query_name": query_name,
                "query_pubchem_cid": query_pubchem_cid,
                "query_standardized_inchikey": query_inchikey,
                "query_standardized_smiles": query_smiles,
                "pubchem_search_input_type": search_input_type,
                "public_similarity_threshold_percent": str(similarity_threshold_percent),
                "public_similarity_score_available": "FALSE",
                "public_similarity_fraction": "",
                "public_similarity_percent": "",
                "public_similarity_note": "PubChem fastsimilarity_2d returned hits above threshold; per-hit scores are not reused. Local RDKit similarity is computed downstream.",
                "analog_pubchem_cid": cid,
                "analog_pref_name": clean(rec.get("IUPACName")),
                "analog_canonical_smiles": clean(rec.get("CanonicalSMILES")),
                "analog_isomeric_smiles": clean(rec.get("IsomericSMILES")),
                "analog_standard_inchi": clean(rec.get("InChI")),
                "analog_standard_inchikey": analog_inchikey,
                "analog_full_molformula": clean(rec.get("MolecularFormula")),
                "analog_full_mwt": clean(rec.get("MolecularWeight")),
                "analog_exact_mass": clean(rec.get("ExactMass")),
                "analog_monoisotopic_mass": clean(rec.get("MonoisotopicMass")),
                "analog_alogp": clean(rec.get("XLogP")),
                "analog_psa": clean(rec.get("TPSA")),
                "analog_complexity": clean(rec.get("Complexity")),
                "analog_formal_charge": clean(rec.get("Charge")),
                "analog_hbd": clean(rec.get("HBondDonorCount")),
                "analog_hba": clean(rec.get("HBondAcceptorCount")),
                "analog_rtb": clean(rec.get("RotatableBondCount")),
                "analog_heavy_atoms": clean(rec.get("HeavyAtomCount")),
                "analog_isotope_atom_count": clean(rec.get("IsotopeAtomCount")),
                "analog_atom_stereo_count": clean(rec.get("AtomStereoCount")),
                "analog_defined_atom_stereo_count": clean(rec.get("DefinedAtomStereoCount")),
                "analog_undefined_atom_stereo_count": clean(rec.get("UndefinedAtomStereoCount")),
                "analog_bond_stereo_count": clean(rec.get("BondStereoCount")),
                "analog_defined_bond_stereo_count": clean(rec.get("DefinedBondStereoCount")),
                "analog_undefined_bond_stereo_count": clean(rec.get("UndefinedBondStereoCount")),
                "analog_covalent_unit_count": clean(rec.get("CovalentUnitCount")),
                "is_query_compound": is_query_compound,
                "candidate_status": "self_match_reference" if is_query_compound == "TRUE" else "candidate",
                "retrieval_url": property_url,
                "retrieval_date": time.strftime("%Y-%m-%d"),
            }

            if is_query_compound == "TRUE":
                self_match_rows.append(row)
            else:
                candidate_rows.append(row)

        if len(candidate_rows) == 0:
            add_issue(
                "WARNING",
                "pubchem_similarity_candidates_found",
                "pubchem_similarity",
                "No non-query PubChem similar analog candidates were returned or the PubChem request timed out."
            )
else:
    add_issue("WARNING", "pubchem_similarity_search_enabled", "ENABLE_PUBCHEM_SIMILARITY_SEARCH", "PubChem similarity search is disabled by input parameters.")

candidate_fields = [
    "analog_source",
    "query_id",
    "query_name",
    "query_pubchem_cid",
    "query_standardized_inchikey",
    "query_standardized_smiles",
    "pubchem_search_input_type",
    "public_similarity_threshold_percent",
    "public_similarity_score_available",
    "public_similarity_fraction",
    "public_similarity_percent",
    "public_similarity_note",
    "analog_pubchem_cid",
    "analog_pref_name",
    "analog_canonical_smiles",
    "analog_isomeric_smiles",
    "analog_standard_inchi",
    "analog_standard_inchikey",
    "analog_full_molformula",
    "analog_full_mwt",
    "analog_exact_mass",
    "analog_monoisotopic_mass",
    "analog_alogp",
    "analog_psa",
    "analog_complexity",
    "analog_formal_charge",
    "analog_hbd",
    "analog_hba",
    "analog_rtb",
    "analog_heavy_atoms",
    "analog_isotope_atom_count",
    "analog_atom_stereo_count",
    "analog_defined_atom_stereo_count",
    "analog_undefined_atom_stereo_count",
    "analog_bond_stereo_count",
    "analog_defined_bond_stereo_count",
    "analog_undefined_bond_stereo_count",
    "analog_covalent_unit_count",
    "is_query_compound",
    "candidate_status",
    "retrieval_url",
    "retrieval_date",
]

fetch_fields = [
    "source",
    "query_id",
    "query_name",
    "request_url",
    "fetch_status",
    "records_returned",
    "raw_cache_file",
    "retrieved_at",
    "message",
]

candidate_rows = sorted(
    candidate_rows,
    key=lambda row: (
        clean(row.get("analog_pubchem_cid")),
        clean(row.get("analog_standard_inchikey")),
    )
)

write_tsv(processed_dir / "pubchem_similar_analog_candidates.tsv", candidate_rows, candidate_fields)
write_tsv(processed_dir / "pubchem_similarity_self_matches.tsv", self_match_rows, candidate_fields)
write_tsv(processed_dir / "pubchem_similar_analog_fetch_audit.tsv", fetch_audit_rows, fetch_fields)
write_tsv(cached_dir / "pubchem_similar_analog_candidates.tsv", candidate_rows, candidate_fields)
write_tsv(processed_dir / "pubchem_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "source": "pubchem_similarity",
    "search_enabled": enable_search,
    "query_name": query_rows[0].get("query_name", "") if query_rows else "",
    "public_similarity_threshold_percent": similarity_threshold_percent,
    "max_analogs_per_source": max_analogs_per_source,
    "pubchem_max_seconds": pubchem_max_seconds,
    "fetch_attempts": len(fetch_audit_rows),
    "fetch_successes": sum(1 for row in fetch_audit_rows if row["fetch_status"] == "success"),
    "candidate_rows": len(candidate_rows),
    "self_match_rows": len(self_match_rows),
    "public_similarity_score_available": False,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "pubchem_similar_analog_search_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "pubchem_similar_analog_search_summary.json", summary)

preview_fields = [
    "analog_pubchem_cid",
    "analog_pref_name",
    "public_similarity_threshold_percent",
    "analog_full_mwt",
    "analog_alogp",
    "analog_psa",
    "analog_hbd",
    "analog_hba",
    "analog_rtb",
    "analog_canonical_smiles",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>PubChem similar analog search</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>PubChem similar analog search</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Analog candidates</h2>
{table_html(candidate_rows, preview_fields, max_rows=80)}
<h2>Fetch audit</h2>
{table_html(fetch_audit_rows, fetch_fields)}
<h2>Self matches</h2>
{table_html(self_match_rows, preview_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "pubchem_similar_analog_search_report.html").write_text(html, encoding="utf-8")

print("PubChem similar analog search complete.")
print("Status:", status)
print("Query:", summary["query_name"])
print("Public similarity threshold percent:", similarity_threshold_percent)
print("Candidate rows:", len(candidate_rows))
print("Self-match rows:", len(self_match_rows))
print("Fetch attempts:", len(fetch_audit_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/pubchem/, and outputs/.")

if status == "FAIL":
    raise SystemExit("PubChem similar analog search failed. See data/processed/pubchem_similar_analog_search_issues.csv")