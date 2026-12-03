#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path

node_version = "merge_and_deduplicate_analog_candidates_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_candidates")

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
    path = Path(path)
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8", newline="") as handle:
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


def first_nonblank(*values):
    for value in values:
        if not is_blank(value):
            return clean(value)
    return ""


def split_semicolon(x):
    return [clean(v) for v in clean(x).split(";") if not is_blank(v)]


def unique_join(values):
    out = []
    for value in values:
        for part in split_semicolon(value):
            if part not in out:
                out.append(part)
    return ";".join(out)


def source_priority(source):
    priorities = {
        "chembl_similarity": 1,
        "pubchem_similarity": 2,
        "chembl_substructure": 3,
    }
    return priorities.get(clean(source), 99)


def candidate_key(row):
    inchikey = first_nonblank(row.get("analog_standard_inchikey"), row.get("standardized_inchikey"))
    if not is_blank(inchikey):
        return "inchikey:" + inchikey

    chembl_id = clean(row.get("analog_chembl_id")).upper()
    if not is_blank(chembl_id):
        return "chembl:" + chembl_id

    pubchem_cid = clean(row.get("analog_pubchem_cid"))
    if not is_blank(pubchem_cid):
        return "pubchem:" + pubchem_cid

    smiles = first_nonblank(row.get("analog_canonical_smiles"), row.get("analog_isomeric_smiles"))
    if not is_blank(smiles):
        return "smiles:" + smiles

    return ""


def candidate_sort_key(row):
    source = clean(row.get("analog_source"))
    public_similarity = number_value(row.get("public_similarity_fraction"), -1)
    chembl_id = clean(row.get("analog_chembl_id"))
    pubchem_cid = clean(row.get("analog_pubchem_cid"))
    return (
        source_priority(source),
        -public_similarity,
        chembl_id == "",
        pubchem_cid == "",
        chembl_id,
        pubchem_cid,
    )


def merge_group(group_key, rows, row_number):
    rows_sorted = sorted(rows, key=candidate_sort_key)
    primary = rows_sorted[0]

    sources = []
    for row in rows_sorted:
        source = clean(row.get("analog_source"))
        if source and source not in sources:
            sources.append(source)

    chembl_ids = []
    pubchem_cids = []
    public_similarities = []
    source_rows = []

    for row in rows_sorted:
        source = clean(row.get("analog_source"))
        chembl_id = clean(row.get("analog_chembl_id")).upper()
        pubchem_cid = clean(row.get("analog_pubchem_cid"))

        if chembl_id and chembl_id not in chembl_ids:
            chembl_ids.append(chembl_id)
        if pubchem_cid and pubchem_cid not in pubchem_cids:
            pubchem_cids.append(pubchem_cid)

        sim = clean(row.get("public_similarity_fraction"))
        if sim:
            public_similarities.append(sim)

        source_rows.append(source + ":" + first_nonblank(chembl_id, pubchem_cid, row.get("analog_standard_inchikey")))

    best_public_similarity = ""
    numeric_sims = [number_value(x, None) for x in public_similarities]
    numeric_sims = [x for x in numeric_sims if x is not None]
    if numeric_sims:
        best_public_similarity = f"{max(numeric_sims):.6f}"

    preferred_smiles = first_nonblank(
        primary.get("analog_canonical_smiles"),
        primary.get("analog_isomeric_smiles")
    )

    out = {
        "analog_candidate_id": f"ANALOG{row_number:05d}",
        "deduplication_key": group_key,
        "analog_source_count": str(len(sources)),
        "analog_sources": ";".join(sources),
        "source_records_collapsed": str(len(rows_sorted)),
        "source_record_keys": ";".join(source_rows),
        "best_public_similarity_fraction": best_public_similarity,
        "has_chembl_similarity_hit": str("chembl_similarity" in sources).upper(),
        "has_pubchem_similarity_hit": str("pubchem_similarity" in sources).upper(),
        "has_chembl_substructure_hit": str("chembl_substructure" in sources).upper(),
        "analog_chembl_ids": ";".join(chembl_ids),
        "analog_pubchem_cids": ";".join(pubchem_cids),
        "primary_chembl_id": first_nonblank(primary.get("analog_chembl_id"), chembl_ids[0] if chembl_ids else ""),
        "primary_pubchem_cid": first_nonblank(primary.get("analog_pubchem_cid"), pubchem_cids[0] if pubchem_cids else ""),
        "analog_pref_name": first_nonblank(primary.get("analog_pref_name"), primary.get("analog_synonyms")),
        "analog_synonyms": unique_join([row.get("analog_synonyms", "") for row in rows_sorted]),
        "analog_canonical_smiles": preferred_smiles,
        "analog_isomeric_smiles": first_nonblank(primary.get("analog_isomeric_smiles"), preferred_smiles),
        "analog_standard_inchi": first_nonblank(primary.get("analog_standard_inchi"), primary.get("standard_inchi")),
        "analog_standard_inchikey": first_nonblank(primary.get("analog_standard_inchikey"), primary.get("standard_inchikey")),
        "analog_molecule_type": first_nonblank(primary.get("analog_molecule_type")),
        "analog_max_phase": first_nonblank(primary.get("analog_max_phase")),
        "analog_therapeutic_flag": first_nonblank(primary.get("analog_therapeutic_flag")),
        "analog_first_approval": first_nonblank(primary.get("analog_first_approval")),
        "analog_black_box_warning": first_nonblank(primary.get("analog_black_box_warning")),
        "analog_full_molformula": first_nonblank(primary.get("analog_full_molformula")),
        "analog_full_mwt": first_nonblank(primary.get("analog_full_mwt"), primary.get("analog_molecular_weight")),
        "analog_mw_freebase": first_nonblank(primary.get("analog_mw_freebase")),
        "analog_alogp": first_nonblank(primary.get("analog_alogp"), primary.get("analog_xlogp")),
        "analog_psa": first_nonblank(primary.get("analog_psa"), primary.get("analog_tpsa")),
        "analog_hba": first_nonblank(primary.get("analog_hba")),
        "analog_hbd": first_nonblank(primary.get("analog_hbd")),
        "analog_rtb": first_nonblank(primary.get("analog_rtb")),
        "analog_heavy_atoms": first_nonblank(primary.get("analog_heavy_atoms")),
        "analog_qed_weighted": first_nonblank(primary.get("analog_qed_weighted")),
        "cross_references": unique_join([row.get("cross_references", "") for row in rows_sorted]),
        "candidate_status": "candidate",
        "retrieval_dates": unique_join([row.get("retrieval_date", "") for row in rows_sorted]),
    }

    return out, rows_sorted


def flatten_raw_rows(source_name, rows):
    out = []
    for row_number, row in enumerate(rows, start=1):
        row_out = dict(row)
        row_out["raw_source_file"] = source_name
        row_out["raw_source_row_number"] = str(row_number)
        out.append(row_out)
    return out


params_path = processed_dir / "analog_discovery_effective_parameters.tsv"
query_path = processed_dir / "standardized_query_structure.tsv"

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if not query_path.exists():
    add_issue("ERROR", "standardized_query_available", str(query_path), "Run Standardize Query Structure before this node.")

source_files = {
    "chembl_similarity": processed_dir / "chembl_similar_analog_candidates.tsv",
    "pubchem_similarity": processed_dir / "pubchem_similar_analog_candidates.tsv",
    "chembl_substructure": processed_dir / "chembl_substructure_analog_candidates.tsv",
}

for source, path in source_files.items():
    if not path.exists():
        add_issue("WARNING", "source_candidate_file_available", str(path), f"{source} candidate file is missing. Continuing with available sources.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "analog_candidate_merge_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog candidate merge failed before reading inputs.")

params = load_parameters(params_path)
query_rows = read_tsv(query_path)
query = query_rows[0] if query_rows else {}

max_total_candidates = int_value(get_param(params, "MAX_TOTAL_ANALOG_CANDIDATES", "250"), 250)
query_inchikey = first_nonblank(query.get("standardized_inchikey"), query.get("rdkit_inchikey"))
query_chembl_id = clean(query.get("chembl_id")).upper()
query_pubchem_cid = clean(query.get("pubchem_cid"))

all_raw_rows = []
source_counts = {}

for source, path in source_files.items():
    rows = read_tsv(path)
    source_counts[source] = len(rows)
    all_raw_rows.extend(flatten_raw_rows(source, rows))

if len(all_raw_rows) == 0:
    add_issue("ERROR", "candidate_rows_available", "analog sources", "No analog candidate rows were available from any source.")

candidate_raw_rows = []
self_match_rows = []
unkeyed_rows = []

for row in all_raw_rows:
    is_self = clean(row.get("is_query_compound")).upper() == "TRUE"

    if query_inchikey and clean(row.get("analog_standard_inchikey")) == query_inchikey:
        is_self = True
    if query_chembl_id and clean(row.get("analog_chembl_id")).upper() == query_chembl_id:
        is_self = True
    if query_pubchem_cid and clean(row.get("analog_pubchem_cid")) == query_pubchem_cid:
        is_self = True

    key = candidate_key(row)

    row_out = dict(row)
    row_out["deduplication_key"] = key

    if is_self:
        self_match_rows.append(row_out)
    elif is_blank(key):
        unkeyed_rows.append(row_out)
    else:
        candidate_raw_rows.append(row_out)

for row in unkeyed_rows:
    add_issue(
        "WARNING",
        "candidate_has_deduplication_key",
        first_nonblank(row.get("analog_chembl_id"), row.get("analog_pubchem_cid"), row.get("analog_pref_name")),
        "Candidate lacked InChIKey, external ID, and SMILES; it was omitted."
    )

groups = {}
for row in candidate_raw_rows:
    groups.setdefault(row["deduplication_key"], []).append(row)

merged_rows = []
duplicate_audit_rows = []

for group_index, group_key in enumerate(sorted(groups.keys()), start=1):
    merged, source_rows = merge_group(group_key, groups[group_key], group_index)
    merged_rows.append(merged)

    for source_rank, source_row in enumerate(source_rows, start=1):
        duplicate_audit_rows.append({
            "analog_candidate_id": merged["analog_candidate_id"],
            "deduplication_key": group_key,
            "source_rank": str(source_rank),
            "analog_source": clean(source_row.get("analog_source")),
            "analog_chembl_id": clean(source_row.get("analog_chembl_id")),
            "analog_pubchem_cid": clean(source_row.get("analog_pubchem_cid")),
            "analog_standard_inchikey": clean(source_row.get("analog_standard_inchikey")),
            "analog_pref_name": clean(source_row.get("analog_pref_name")),
            "public_similarity_fraction": clean(source_row.get("public_similarity_fraction")),
            "raw_source_file": clean(source_row.get("raw_source_file")),
            "raw_source_row_number": clean(source_row.get("raw_source_row_number")),
        })

merged_rows = sorted(
    merged_rows,
    key=lambda row: (
        -int_value(row.get("analog_source_count"), 0),
        -number_value(row.get("best_public_similarity_fraction"), -1),
        clean(row.get("primary_chembl_id")) == "",
        clean(row.get("primary_pubchem_cid")) == "",
        clean(row.get("analog_candidate_id")),
    )
)

if max_total_candidates > 0 and len(merged_rows) > max_total_candidates:
    retained_rows = merged_rows[:max_total_candidates]
    overflow_rows = merged_rows[max_total_candidates:]
    add_issue(
        "WARNING",
        "max_total_candidate_cap_applied",
        "MAX_TOTAL_ANALOG_CANDIDATES",
        f"Retained {len(retained_rows)} candidates and wrote {len(overflow_rows)} overflow candidates."
    )
else:
    retained_rows = merged_rows
    overflow_rows = []

candidate_fields = [
    "analog_candidate_id",
    "deduplication_key",
    "analog_source_count",
    "analog_sources",
    "source_records_collapsed",
    "source_record_keys",
    "best_public_similarity_fraction",
    "has_chembl_similarity_hit",
    "has_pubchem_similarity_hit",
    "has_chembl_substructure_hit",
    "analog_chembl_ids",
    "analog_pubchem_cids",
    "primary_chembl_id",
    "primary_pubchem_cid",
    "analog_pref_name",
    "analog_synonyms",
    "analog_canonical_smiles",
    "analog_isomeric_smiles",
    "analog_standard_inchi",
    "analog_standard_inchikey",
    "analog_molecule_type",
    "analog_max_phase",
    "analog_therapeutic_flag",
    "analog_first_approval",
    "analog_black_box_warning",
    "analog_full_molformula",
    "analog_full_mwt",
    "analog_mw_freebase",
    "analog_alogp",
    "analog_psa",
    "analog_hba",
    "analog_hbd",
    "analog_rtb",
    "analog_heavy_atoms",
    "analog_qed_weighted",
    "cross_references",
    "candidate_status",
    "retrieval_dates",
]

raw_fields = sorted(set().union(*(row.keys() for row in all_raw_rows))) if all_raw_rows else ["raw_source_file"]
duplicate_fields = [
    "analog_candidate_id",
    "deduplication_key",
    "source_rank",
    "analog_source",
    "analog_chembl_id",
    "analog_pubchem_cid",
    "analog_standard_inchikey",
    "analog_pref_name",
    "public_similarity_fraction",
    "raw_source_file",
    "raw_source_row_number",
]

write_tsv(processed_dir / "merged_analog_candidates.tsv", retained_rows, candidate_fields)
write_tsv(processed_dir / "all_merged_analog_candidates_before_cap.tsv", merged_rows, candidate_fields)
write_tsv(processed_dir / "analog_candidate_overflow_due_to_cap.tsv", overflow_rows, candidate_fields)
write_tsv(processed_dir / "analog_candidate_duplicate_audit.tsv", duplicate_audit_rows, duplicate_fields)
write_tsv(processed_dir / "analog_candidate_raw_source_rows.tsv", all_raw_rows, raw_fields)
write_tsv(processed_dir / "analog_candidate_self_matches.tsv", self_match_rows, raw_fields)
write_tsv(cached_dir / "merged_analog_candidates.tsv", retained_rows, candidate_fields)
write_tsv(processed_dir / "analog_candidate_merge_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "source_rows_chembl_similarity": source_counts.get("chembl_similarity", 0),
    "source_rows_pubchem_similarity": source_counts.get("pubchem_similarity", 0),
    "source_rows_chembl_substructure": source_counts.get("chembl_substructure", 0),
    "raw_candidate_rows": len(all_raw_rows),
    "raw_candidate_rows_after_self_match_removal": len(candidate_raw_rows),
    "self_match_rows": len(self_match_rows),
    "unkeyed_rows_omitted": len(unkeyed_rows),
    "deduplicated_candidates_before_cap": len(merged_rows),
    "retained_candidates": len(retained_rows),
    "overflow_candidates": len(overflow_rows),
    "duplicate_source_records_collapsed": len(candidate_raw_rows) - len(merged_rows),
    "max_total_analog_candidates": max_total_candidates,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_candidate_merge_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_candidate_merge_summary.json", summary)

preview_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "analog_source_count",
    "analog_sources",
    "best_public_similarity_fraction",
    "primary_chembl_id",
    "primary_pubchem_cid",
    "analog_full_mwt",
    "analog_alogp",
    "analog_canonical_smiles",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Merged analog candidates</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Merged analog candidates</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Retained candidates</h2>
{table_html(retained_rows, preview_fields, max_rows=100)}
<h2>Duplicate/source audit</h2>
{table_html(duplicate_audit_rows, duplicate_fields, max_rows=100)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_candidate_merge_report.html").write_text(html, encoding="utf-8")

print("Analog candidate merge and deduplication complete.")
print("Status:", status)
print("Raw candidate rows:", len(all_raw_rows))
print("Self-match rows:", len(self_match_rows))
print("Deduplicated candidates before cap:", len(merged_rows))
print("Retained candidates:", len(retained_rows))
print("Duplicate source records collapsed:", len(candidate_raw_rows) - len(merged_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_candidates/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog candidate merge and deduplication failed. See data/processed/analog_candidate_merge_issues.csv")