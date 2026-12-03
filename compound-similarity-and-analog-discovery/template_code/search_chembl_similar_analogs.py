#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "search_chembl_similar_analogs_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/chembl")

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
        return json.loads(response.read().decode("utf-8"))


def absolute_chembl_url(next_url):
    if is_blank(next_url):
        return ""
    if next_url.startswith("http://") or next_url.startswith("https://"):
        return next_url
    return "https://www.ebi.ac.uk" + next_url


def molecule_structures(mol):
    return mol.get("molecule_structures") or {}


def molecule_properties(mol):
    return mol.get("molecule_properties") or {}


def molecule_synonyms(mol):
    syns = mol.get("molecule_synonyms") or []
    names = []
    for syn in syns:
        value = clean(syn.get("molecule_synonym") if isinstance(syn, dict) else syn)
        if value and value not in names:
            names.append(value)
    return ";".join(names[:20])


def molecule_cross_references(mol):
    refs = mol.get("cross_references") or []
    values = []
    for ref in refs:
        if isinstance(ref, dict):
            source = clean(ref.get("xref_src"))
            ref_id = clean(ref.get("xref_id"))
            if source or ref_id:
                values.append(source + ":" + ref_id)
    return ";".join(values[:30])


def normalize_similarity(raw):
    value = number_value(raw, None)
    if value is None:
        return "", ""
    if value > 1:
        return f"{value / 100:.6f}", f"{value:.2f}"
    return f"{value:.6f}", f"{value * 100:.2f}"


query_path = processed_dir / "standardized_query_structure.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not query_path.exists():
    add_issue("ERROR", "standardized_query_available", str(query_path), "Run Standardize Query Structure before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "chembl_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("ChEMBL similar analog search failed before reading inputs.")

query_rows = read_tsv(query_path)
params = load_parameters(params_path)

if len(query_rows) != 1:
    add_issue("ERROR", "one_standardized_query_row", str(query_path), f"Expected one standardized query row; observed {len(query_rows)}.")

enable_search = bool_value(get_param(params, "ENABLE_CHEMBL_SIMILARITY_SEARCH", "TRUE"), True)
max_analogs_per_source = int_value(get_param(params, "MAX_ANALOGS_PER_SOURCE", "100"), 100)
similarity_threshold_raw = get_param(params, "SIMILARITY_THRESHOLD", "0.70")
similarity_threshold_percent = threshold_to_percent(similarity_threshold_raw)

if max_analogs_per_source <= 0:
    add_issue("ERROR", "max_analogs_per_source_valid", "MAX_ANALOGS_PER_SOURCE", "MAX_ANALOGS_PER_SOURCE must be greater than zero.")

if similarity_threshold_percent < 70:
    add_issue(
        "WARNING",
        "chembl_similarity_threshold_supported_range",
        "SIMILARITY_THRESHOLD",
        "ChEMBL similarity search is normally used with thresholds of 70-100%. Raising public ChEMBL threshold to 70% for this source."
    )
    similarity_threshold_percent = 70

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "chembl_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("ChEMBL similar analog search failed because parameters are invalid.")

candidate_rows = []
self_match_rows = []
fetch_audit_rows = []

if enable_search:
    query = query_rows[0]

    query_id = clean(query.get("query_id"))
    query_name = clean(query.get("query_name"))
    query_smiles = clean(query.get("standardized_canonical_smiles")) or clean(query.get("standardized_isomeric_smiles"))
    query_chembl_id = clean(query.get("chembl_id")).upper()
    query_inchikey = clean(query.get("standardized_inchikey")) or clean(query.get("rdkit_inchikey"))

    if is_blank(query_smiles):
        add_issue("ERROR", "query_smiles_available", str(query_path), "Standardized query SMILES is missing.")
    else:
        encoded_smiles = urllib.parse.quote(query_smiles, safe="")
        base_url = (
            "https://www.ebi.ac.uk/chembl/api/data/similarity/"
            + encoded_smiles
            + "/"
            + str(similarity_threshold_percent)
            + ".json"
        )
        next_url = base_url + "?limit=" + str(min(max_analogs_per_source, 100))
        page_number = 0
        seen_chembl_ids = set()

        while next_url and len(candidate_rows) + len(self_match_rows) < max_analogs_per_source:
            page_number += 1

            try:
                data = fetch_json(next_url)
                raw_page_path = cached_dir / f"chembl_similarity_raw_page_{page_number:03d}.json"
                write_json(raw_page_path, data)

                molecules = data.get("molecules", [])
                page_meta = data.get("page_meta", {}) or {}

                fetch_audit_rows.append({
                    "source": "chembl_similarity",
                    "query_id": query_id,
                    "query_name": query_name,
                    "request_url": next_url,
                    "page_number": str(page_number),
                    "fetch_status": "success",
                    "records_returned": str(len(molecules)),
                    "raw_cache_file": str(raw_page_path),
                    "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "message": "",
                })

                for mol in molecules:
                    analog_chembl_id = clean(mol.get("molecule_chembl_id")).upper()
                    if is_blank(analog_chembl_id):
                        continue
                    if analog_chembl_id in seen_chembl_ids:
                        continue
                    seen_chembl_ids.add(analog_chembl_id)

                    structures = molecule_structures(mol)
                    props = molecule_properties(mol)

                    analog_smiles = clean(structures.get("canonical_smiles"))
                    analog_standard_inchikey = clean(structures.get("standard_inchi_key"))
                    similarity_raw = clean(mol.get("similarity"))
                    similarity_fraction, similarity_percent = normalize_similarity(similarity_raw)

                    is_query_compound = "FALSE"
                    if query_chembl_id and analog_chembl_id == query_chembl_id:
                        is_query_compound = "TRUE"
                    if query_inchikey and analog_standard_inchikey and query_inchikey == analog_standard_inchikey:
                        is_query_compound = "TRUE"

                    out = {
                        "analog_source": "chembl_similarity",
                        "query_id": query_id,
                        "query_name": query_name,
                        "query_chembl_id": query_chembl_id,
                        "query_standardized_inchikey": query_inchikey,
                        "query_standardized_smiles": query_smiles,
                        "public_similarity_threshold_percent": str(similarity_threshold_percent),
                        "public_similarity_raw": similarity_raw,
                        "public_similarity_fraction": similarity_fraction,
                        "public_similarity_percent": similarity_percent,
                        "analog_chembl_id": analog_chembl_id,
                        "analog_pref_name": clean(mol.get("pref_name")),
                        "analog_synonyms": molecule_synonyms(mol),
                        "analog_canonical_smiles": analog_smiles,
                        "analog_standard_inchi": clean(structures.get("standard_inchi")),
                        "analog_standard_inchikey": analog_standard_inchikey,
                        "analog_molecule_type": clean(mol.get("molecule_type")),
                        "analog_max_phase": clean(mol.get("max_phase")),
                        "analog_therapeutic_flag": clean(mol.get("therapeutic_flag")),
                        "analog_natural_product": clean(mol.get("natural_product")),
                        "analog_prodrug": clean(mol.get("prodrug")),
                        "analog_first_approval": clean(mol.get("first_approval")),
                        "analog_oral": clean(mol.get("oral")),
                        "analog_parenteral": clean(mol.get("parenteral")),
                        "analog_topical": clean(mol.get("topical")),
                        "analog_black_box_warning": clean(mol.get("black_box_warning")),
                        "analog_full_molformula": clean(props.get("full_molformula")),
                        "analog_full_mwt": clean(props.get("full_mwt")),
                        "analog_mw_freebase": clean(props.get("mw_freebase")),
                        "analog_alogp": clean(props.get("alogp")),
                        "analog_psa": clean(props.get("psa")),
                        "analog_hba": clean(props.get("hba")),
                        "analog_hbd": clean(props.get("hbd")),
                        "analog_rtb": clean(props.get("rtb")),
                        "analog_ro3_pass": clean(props.get("ro3_pass")),
                        "analog_num_ro5_violations": clean(props.get("num_ro5_violations")),
                        "analog_heavy_atoms": clean(props.get("heavy_atoms")),
                        "analog_qed_weighted": clean(props.get("qed_weighted")),
                        "analog_full_mwt_available": str(not is_blank(props.get("full_mwt"))).upper(),
                        "cross_references": molecule_cross_references(mol),
                        "is_query_compound": is_query_compound,
                        "candidate_status": "self_match_reference" if is_query_compound == "TRUE" else "candidate",
                        "retrieval_url": next_url,
                        "retrieval_date": time.strftime("%Y-%m-%d"),
                    }

                    if is_query_compound == "TRUE":
                        self_match_rows.append(out)
                    else:
                        candidate_rows.append(out)

                    if len(candidate_rows) + len(self_match_rows) >= max_analogs_per_source:
                        break

                next_url = absolute_chembl_url(clean(page_meta.get("next")))

            except Exception as exc:
                fetch_audit_rows.append({
                    "source": "chembl_similarity",
                    "query_id": query_id,
                    "query_name": query_name,
                    "request_url": next_url,
                    "page_number": str(page_number),
                    "fetch_status": "failed",
                    "records_returned": "0",
                    "raw_cache_file": "",
                    "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "message": str(exc),
                })
                add_issue("ERROR", "chembl_similarity_fetch", next_url, str(exc))
                break

        if len(candidate_rows) == 0:
            add_issue("WARNING", "chembl_similarity_candidates_found", "chembl_similarity", "No non-query ChEMBL similar analog candidates were returned.")
else:
    add_issue("WARNING", "chembl_similarity_search_enabled", "ENABLE_CHEMBL_SIMILARITY_SEARCH", "ChEMBL similarity search is disabled by input parameters.")

candidate_fields = [
    "analog_source",
    "query_id",
    "query_name",
    "query_chembl_id",
    "query_standardized_inchikey",
    "query_standardized_smiles",
    "public_similarity_threshold_percent",
    "public_similarity_raw",
    "public_similarity_fraction",
    "public_similarity_percent",
    "analog_chembl_id",
    "analog_pref_name",
    "analog_synonyms",
    "analog_canonical_smiles",
    "analog_standard_inchi",
    "analog_standard_inchikey",
    "analog_molecule_type",
    "analog_max_phase",
    "analog_therapeutic_flag",
    "analog_natural_product",
    "analog_prodrug",
    "analog_first_approval",
    "analog_oral",
    "analog_parenteral",
    "analog_topical",
    "analog_black_box_warning",
    "analog_full_molformula",
    "analog_full_mwt",
    "analog_mw_freebase",
    "analog_alogp",
    "analog_psa",
    "analog_hba",
    "analog_hbd",
    "analog_rtb",
    "analog_ro3_pass",
    "analog_num_ro5_violations",
    "analog_heavy_atoms",
    "analog_qed_weighted",
    "analog_full_mwt_available",
    "cross_references",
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
    "page_number",
    "fetch_status",
    "records_returned",
    "raw_cache_file",
    "retrieved_at",
    "message",
]

candidate_rows = sorted(
    candidate_rows,
    key=lambda row: (
        -number_value(row.get("public_similarity_fraction"), 0),
        clean(row.get("analog_chembl_id")),
    )
)

write_tsv(processed_dir / "chembl_similar_analog_candidates.tsv", candidate_rows, candidate_fields)
write_tsv(processed_dir / "chembl_similarity_self_matches.tsv", self_match_rows, candidate_fields)
write_tsv(processed_dir / "chembl_similar_analog_fetch_audit.tsv", fetch_audit_rows, fetch_fields)
write_tsv(cached_dir / "chembl_similar_analog_candidates.tsv", candidate_rows, candidate_fields)
write_tsv(processed_dir / "chembl_similar_analog_search_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

similarity_values = [number_value(row.get("public_similarity_fraction"), None) for row in candidate_rows]
similarity_values = [x for x in similarity_values if x is not None]

summary = {
    "status": status,
    "node_version": node_version,
    "source": "chembl_similarity",
    "search_enabled": enable_search,
    "query_name": query_rows[0].get("query_name", "") if query_rows else "",
    "public_similarity_threshold_percent": similarity_threshold_percent,
    "max_analogs_per_source": max_analogs_per_source,
    "fetch_pages": len(fetch_audit_rows),
    "fetch_success_pages": sum(1 for row in fetch_audit_rows if row["fetch_status"] == "success"),
    "candidate_rows": len(candidate_rows),
    "self_match_rows": len(self_match_rows),
    "highest_public_similarity": round(max(similarity_values), 6) if similarity_values else "",
    "lowest_public_similarity": round(min(similarity_values), 6) if similarity_values else "",
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "chembl_similar_analog_search_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "chembl_similar_analog_search_summary.json", summary)

preview_fields = [
    "analog_chembl_id",
    "analog_pref_name",
    "public_similarity_fraction",
    "analog_molecule_type",
    "analog_max_phase",
    "analog_full_mwt",
    "analog_alogp",
    "analog_psa",
    "analog_canonical_smiles",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>ChEMBL similar analog search</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>ChEMBL similar analog search</h1>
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

(outputs_dir / "chembl_similar_analog_search_report.html").write_text(html, encoding="utf-8")

print("ChEMBL similar analog search complete.")
print("Status:", status)
print("Query:", summary["query_name"])
print("Public similarity threshold percent:", similarity_threshold_percent)
print("Candidate rows:", len(candidate_rows))
print("Self-match rows:", len(self_match_rows))
print("Fetch pages:", len(fetch_audit_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("ChEMBL similar analog search failed. See data/processed/chembl_similar_analog_search_issues.csv")