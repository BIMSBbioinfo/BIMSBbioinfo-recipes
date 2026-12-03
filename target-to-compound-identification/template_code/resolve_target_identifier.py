#!/usr/bin/env python3
# language: python

import csv
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "resolve_target_identifier_v1.0"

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


def fetch_json(url, timeout=45):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "target-to-compound-identification-workflow/1.0",
            "Accept": "application/json",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_collection(resource, record_key, params, max_pages=20):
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


def normalize_id_type(x):
    value = clean(x).lower()
    aliases = {
        "hgnc_symbol": "gene_symbol",
        "uniprot_accession": "uniprot",
        "target_chembl_id": "chembl_target_id",
    }
    return aliases.get(value, value)


def split_synonyms(target):
    synonyms = []
    for item in target.get("target_synonyms", []) or []:
        synonym = clean(item.get("synonyms"))
        syn_type = clean(item.get("syn_type"))
        if synonym:
            synonyms.append(f"{synonym} ({syn_type})" if syn_type else synonym)
    return synonyms


def extract_components(target):
    components = target.get("target_components", []) or []
    accessions = []
    component_ids = []
    component_descriptions = []
    component_synonyms = []
    gene_symbols = []
    ensembl_gene_ids = []

    for component in components:
        accession = clean(component.get("accession"))
        component_id = clean(component.get("component_id"))
        description = clean(component.get("component_description"))

        if accession:
            accessions.append(accession)
        if component_id:
            component_ids.append(component_id)
        if description:
            component_descriptions.append(description)

        for syn in component.get("target_component_synonyms", []) or []:
            synonym = clean(syn.get("component_synonym"))
            syn_type = clean(syn.get("syn_type"))
            if synonym:
                component_synonyms.append(f"{synonym} ({syn_type})" if syn_type else synonym)
                if syn_type.upper() in {"GENE_SYMBOL", "HGNC_SYMBOL"}:
                    gene_symbols.append(synonym)

        for xref in component.get("target_component_xrefs", []) or []:
            xref_id = clean(xref.get("xref_id"))
            xref_src = clean(xref.get("xref_src_db")).lower()
            if xref_id.startswith("ENSG") or "ensembl" in xref_src:
                ensembl_gene_ids.append(xref_id)

    return {
        "component_count": len(components),
        "component_ids": ";".join(sorted(set(component_ids))),
        "component_accessions": ";".join(sorted(set(accessions))),
        "component_descriptions": "; ".join(sorted(set(component_descriptions))),
        "component_gene_symbols": ";".join(sorted(set(gene_symbols))),
        "component_ensembl_gene_ids": ";".join(sorted(set(ensembl_gene_ids))),
        "component_synonyms": "; ".join(sorted(set(component_synonyms))[:30]),
    }


def target_match_score(target_row, query_id, id_type, species):
    score = 0
    reasons = []

    chembl_id = target_row.get("target_chembl_id", "")
    pref_name = target_row.get("pref_name", "")
    organism = target_row.get("organism", "")
    target_type = target_row.get("target_type", "")
    accessions = target_row.get("component_accessions", "")
    gene_symbols = target_row.get("component_gene_symbols", "")
    ensembl_gene_ids = target_row.get("component_ensembl_gene_ids", "")
    synonyms = target_row.get("target_synonyms_joined", "") + ";" + target_row.get("component_synonyms", "")

    q_upper = query_id.upper()
    searchable = ";".join([chembl_id, pref_name, accessions, gene_symbols, ensembl_gene_ids, synonyms]).upper()

    if clean(organism).lower() == clean(species).lower():
        score += 40
        reasons.append("species_match")

    if id_type == "chembl_target_id" and chembl_id.upper() == q_upper:
        score += 60
        reasons.append("exact_chembl_target_id")
    elif id_type == "uniprot" and q_upper in [x.upper() for x in accessions.split(";") if x]:
        score += 55
        reasons.append("component_uniprot_match")
    elif id_type == "ensembl_gene_id" and q_upper in [x.upper() for x in ensembl_gene_ids.split(";") if x]:
        score += 55
        reasons.append("component_ensembl_match")
    elif id_type == "gene_symbol" and re.search(rf"(^|[;\\s(]){re.escape(q_upper)}($|[;\\s)])", searchable):
        score += 50
        reasons.append("symbol_or_synonym_match")
    elif q_upper in searchable:
        score += 25
        reasons.append("text_match")

    if target_type == "SINGLE PROTEIN":
        score += 15
        reasons.append("single_protein_target")
    elif target_type in {"PROTEIN COMPLEX", "PROTEIN FAMILY"}:
        score += 5
        reasons.append("broader_target_type")

    return score, ";".join(reasons)


query_path = processed_dir / "target_query_validated.tsv"

if not query_path.exists():
    add_issue("ERROR", "validated_target_query_available", str(query_path), "Run Validate Target-to-compound Inputs before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target identifier resolution failed before reading inputs.")

query_rows = read_tsv(query_path)
if len(query_rows) != 1:
    add_issue("ERROR", "single_target_query", str(query_path), f"Expected exactly one query row; observed {len(query_rows)}.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "target_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Target identifier resolution failed after reading inputs.")

query = query_rows[0]
target_identifier = clean(query.get("target_identifier"))
identifier_type = normalize_id_type(query.get("identifier_type"))
species = clean(query.get("species"))

fetch_audit = []
raw_targets = []

if identifier_type == "chembl_target_id":
    rows, audit = fetch_collection(
        "target",
        "targets",
        {"target_chembl_id": target_identifier.upper(), "limit": 1000},
    )
    raw_targets.extend(rows)
    fetch_audit.extend(audit)
else:
    rows, audit = fetch_collection(
        "target/search",
        "targets",
        {"q": target_identifier, "limit": 1000},
    )
    raw_targets.extend(rows)
    fetch_audit.extend(audit)

    rows2, audit2 = fetch_collection(
        "target",
        "targets",
        {"pref_name__icontains": target_identifier, "limit": 1000},
    )
    raw_targets.extend(rows2)
    fetch_audit.extend(audit2)

seen_targets = set()
candidate_rows = []

for target in raw_targets:
    target_chembl_id = clean(target.get("target_chembl_id"))
    if not target_chembl_id or target_chembl_id in seen_targets:
        continue
    seen_targets.add(target_chembl_id)

    components = extract_components(target)
    target_synonyms = split_synonyms(target)

    row = {
        "query_id": clean(query.get("query_id")),
        "target_identifier": target_identifier,
        "identifier_type": identifier_type,
        "requested_species": species,
        "desired_mechanism": clean(query.get("desired_mechanism")),
        "desired_action_type": clean(query.get("desired_action_type")),
        "target_chembl_id": target_chembl_id,
        "pref_name": clean(target.get("pref_name")),
        "organism": clean(target.get("organism")),
        "target_type": clean(target.get("target_type")),
        "tax_id": clean(target.get("tax_id")),
        "species_group_flag": clean(target.get("species_group_flag")),
        "target_synonyms_joined": "; ".join(target_synonyms[:30]),
        "target_resolution_source": "chembl_target_api",
    }
    row.update(components)

    score, reasons = target_match_score(row, target_identifier, identifier_type, species)
    row["target_resolution_score"] = score
    row["target_resolution_reasons"] = reasons
    row["is_requested_species"] = "TRUE" if clean(row["organism"]).lower() == clean(species).lower() else "FALSE"

    candidate_rows.append(row)

candidate_rows = sorted(
    candidate_rows,
    key=lambda row: (
        -float(row.get("target_resolution_score", 0)),
        0 if row.get("target_type") == "SINGLE PROTEIN" else 1,
        row.get("target_chembl_id", ""),
    ),
)

for i, row in enumerate(candidate_rows, start=1):
    row["target_resolution_rank"] = i
    row["selected_for_activity_retrieval"] = "FALSE"

selected_rows = []
if candidate_rows:
    best_score = float(candidate_rows[0].get("target_resolution_score", 0))
    selected_rows = [
        row for row in candidate_rows
        if row.get("is_requested_species") == "TRUE" and float(row.get("target_resolution_score", 0)) >= max(40, best_score - 10)
    ]

    single_protein_selected = [row for row in selected_rows if row.get("target_type") == "SINGLE PROTEIN"]
    if single_protein_selected:
        selected_rows = single_protein_selected

    if not selected_rows:
        selected_rows = [candidate_rows[0]]

    for row in selected_rows:
        row["selected_for_activity_retrieval"] = "TRUE"

if not candidate_rows:
    add_issue("ERROR", "target_candidates_found", target_identifier, "No ChEMBL target candidates were found.")

if selected_rows and any(row.get("is_requested_species") != "TRUE" for row in selected_rows):
    add_issue("WARNING", "selected_target_species", target_identifier, "Selected target does not exactly match the requested species.")

if len(selected_rows) > 1:
    add_issue("WARNING", "multiple_selected_targets", target_identifier, f"{len(selected_rows)} ChEMBL targets were selected for activity retrieval.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "chembl_target_fetch_complete", "chembl_api", "One or more ChEMBL target requests failed or hit the page limit.")

fields = [
    "query_id",
    "target_identifier",
    "identifier_type",
    "requested_species",
    "desired_mechanism",
    "desired_action_type",
    "target_resolution_rank",
    "selected_for_activity_retrieval",
    "target_chembl_id",
    "pref_name",
    "organism",
    "target_type",
    "tax_id",
    "species_group_flag",
    "component_count",
    "component_ids",
    "component_accessions",
    "component_gene_symbols",
    "component_ensembl_gene_ids",
    "component_descriptions",
    "target_synonyms_joined",
    "component_synonyms",
    "target_resolution_score",
    "target_resolution_reasons",
    "is_requested_species",
    "target_resolution_source",
]

fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "target_resolution_candidates.tsv", candidate_rows, fields)
write_tsv(processed_dir / "resolved_target.tsv", selected_rows, fields)
write_tsv(cached_dir / "target_resolution_candidates.tsv", candidate_rows, fields)
write_tsv(cached_dir / "resolved_target.tsv", selected_rows, fields)
write_tsv(processed_dir / "target_resolution_fetch_audit.tsv", fetch_audit, fetch_fields)
write_tsv(cached_dir / "target_resolution_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "target_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "target_identifier": target_identifier,
    "identifier_type": identifier_type,
    "requested_species": species,
    "candidate_targets": len(candidate_rows),
    "selected_targets": len(selected_rows),
    "selected_target_ids": ";".join([row["target_chembl_id"] for row in selected_rows]),
    "selected_target_names": "; ".join([row["pref_name"] for row in selected_rows]),
    "selected_target_types": "; ".join(sorted(set(row["target_type"] for row in selected_rows))),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "target_resolution_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "target_resolution_summary.json", summary)

preview_fields = [
    "target_resolution_rank",
    "selected_for_activity_retrieval",
    "target_chembl_id",
    "pref_name",
    "organism",
    "target_type",
    "component_accessions",
    "component_gene_symbols",
    "target_resolution_score",
    "target_resolution_reasons",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Target identifier resolution</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Target identifier resolution</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Selected ChEMBL target records</h2>
{table_html(selected_rows, preview_fields)}
<h2>Candidate ChEMBL target records</h2>
{table_html(candidate_rows, preview_fields, max_rows=100)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "target_resolution_report.html").write_text(html, encoding="utf-8")

print("Target identifier resolution complete.")
print("Status:", status)
print("Target:", target_identifier)
print("Species:", species)
print("Candidate ChEMBL targets:", len(candidate_rows))
print("Selected ChEMBL targets:", len(selected_rows))
print("Selected target IDs:", summary["selected_target_ids"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Target identifier resolution failed. See data/processed/target_resolution_issues.csv")