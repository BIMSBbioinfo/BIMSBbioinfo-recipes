#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "retrieve_chembl_target_metadata_v1.0"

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


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        value = clean(value)
        if value and value not in seen:
            out.append(value)
            seen.add(value)
    return out


def extract_component_rows(target, selected_row):
    components = target.get("target_components", []) or []
    rows = []

    for component in components:
        component_id = clean(component.get("component_id"))
        accession = clean(component.get("accession"))
        description = clean(component.get("component_description"))

        synonyms = []
        gene_symbols = []
        for syn in component.get("target_component_synonyms", []) or []:
            synonym = clean(syn.get("component_synonym"))
            syn_type = clean(syn.get("syn_type"))
            if synonym:
                synonyms.append(f"{synonym} ({syn_type})" if syn_type else synonym)
                if syn_type.upper() in {"GENE_SYMBOL", "HGNC_SYMBOL"}:
                    gene_symbols.append(synonym)

        xrefs = []
        ensembl_ids = []
        hgnc_ids = []
        for xref in component.get("target_component_xrefs", []) or []:
            xref_id = clean(xref.get("xref_id"))
            src = clean(xref.get("xref_src_db"))
            if xref_id or src:
                xrefs.append(f"{src}:{xref_id}" if src else xref_id)
            if xref_id.startswith("ENSG") or "ensembl" in src.lower():
                ensembl_ids.append(xref_id)
            if "hgnc" in src.lower():
                hgnc_ids.append(xref_id)

        rows.append({
            "query_id": clean(selected_row.get("query_id")),
            "target_identifier": clean(selected_row.get("target_identifier")),
            "identifier_type": clean(selected_row.get("identifier_type")),
            "requested_species": clean(selected_row.get("requested_species")),
            "desired_mechanism": clean(selected_row.get("desired_mechanism")),
            "desired_action_type": clean(selected_row.get("desired_action_type")),
            "target_chembl_id": clean(selected_row.get("target_chembl_id")),
            "target_pref_name": clean(target.get("pref_name")),
            "target_type": clean(target.get("target_type")),
            "organism": clean(target.get("organism")),
            "tax_id": clean(target.get("tax_id")),
            "component_id": component_id,
            "accession": accession,
            "component_description": description,
            "component_gene_symbols": ";".join(unique_preserve(gene_symbols)),
            "component_ensembl_gene_ids": ";".join(unique_preserve(ensembl_ids)),
            "component_hgnc_ids": ";".join(unique_preserve(hgnc_ids)),
            "component_synonyms": "; ".join(unique_preserve(synonyms)[:50]),
            "component_xrefs": "; ".join(unique_preserve(xrefs)[:80]),
        })

    return rows


def target_synonym_text(target):
    values = []
    for syn in target.get("target_synonyms", []) or []:
        synonym = clean(syn.get("synonyms"))
        syn_type = clean(syn.get("syn_type"))
        if synonym:
            values.append(f"{synonym} ({syn_type})" if syn_type else synonym)
    return "; ".join(unique_preserve(values)[:80])


resolved_path = processed_dir / "resolved_target.tsv"

if not resolved_path.exists():
    add_issue("ERROR", "resolved_target_available", str(resolved_path), "Run Resolve Target Identifier before this node.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "chembl_target_metadata_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("ChEMBL target metadata retrieval failed before reading inputs.")

resolved_rows = read_tsv(resolved_path)

if not resolved_rows:
    add_issue("ERROR", "resolved_target_nonempty", str(resolved_path), "No resolved target rows were found.")

selected_target_ids = sorted(set(clean(row.get("target_chembl_id")) for row in resolved_rows if not is_blank(row.get("target_chembl_id"))))

if not selected_target_ids:
    add_issue("ERROR", "resolved_target_ids_present", str(resolved_path), "No ChEMBL target IDs are available.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "chembl_target_metadata_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("ChEMBL target metadata retrieval failed after reading inputs.")

selected_by_target = {
    clean(row.get("target_chembl_id")): row
    for row in resolved_rows
    if not is_blank(row.get("target_chembl_id"))
}

target_rows_raw = []
fetch_audit = []

for target_id in selected_target_ids:
    rows, audit = fetch_collection(
        "target",
        "targets",
        {"target_chembl_id": target_id, "limit": 1000},
    )
    target_rows_raw.extend(rows)
    fetch_audit.extend(audit)

metadata_rows = []
component_rows = []
seen_targets = set()

for target in target_rows_raw:
    target_id = clean(target.get("target_chembl_id"))
    if not target_id or target_id in seen_targets:
        continue
    seen_targets.add(target_id)

    selected_row = selected_by_target.get(target_id, {})
    components = extract_component_rows(target, selected_row)
    component_rows.extend(components)

    accessions = unique_preserve([row.get("accession") for row in components])
    gene_symbols = unique_preserve(
        symbol
        for row in components
        for symbol in clean(row.get("component_gene_symbols")).split(";")
        if clean(symbol)
    )
    ensembl_ids = unique_preserve(
        ens
        for row in components
        for ens in clean(row.get("component_ensembl_gene_ids")).split(";")
        if clean(ens)
    )
    component_descriptions = unique_preserve([row.get("component_description") for row in components])

    metadata_rows.append({
        "query_id": clean(selected_row.get("query_id")),
        "target_identifier": clean(selected_row.get("target_identifier")),
        "identifier_type": clean(selected_row.get("identifier_type")),
        "requested_species": clean(selected_row.get("requested_species")),
        "desired_mechanism": clean(selected_row.get("desired_mechanism")),
        "desired_action_type": clean(selected_row.get("desired_action_type")),
        "target_chembl_id": target_id,
        "pref_name": clean(target.get("pref_name")),
        "organism": clean(target.get("organism")),
        "target_type": clean(target.get("target_type")),
        "tax_id": clean(target.get("tax_id")),
        "species_group_flag": clean(target.get("species_group_flag")),
        "component_count": len(components),
        "component_accessions": ";".join(accessions),
        "component_gene_symbols": ";".join(gene_symbols),
        "component_ensembl_gene_ids": ";".join(ensembl_ids),
        "component_descriptions": "; ".join(component_descriptions),
        "target_synonyms": target_synonym_text(target),
        "selected_for_activity_retrieval": clean(selected_row.get("selected_for_activity_retrieval", "TRUE")),
        "target_resolution_rank": clean(selected_row.get("target_resolution_rank")),
        "target_resolution_score": clean(selected_row.get("target_resolution_score")),
        "target_resolution_reasons": clean(selected_row.get("target_resolution_reasons")),
        "metadata_source": "chembl_target_api",
        "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    })

if not metadata_rows:
    add_issue("ERROR", "target_metadata_found", ";".join(selected_target_ids), "No target metadata rows were returned from ChEMBL.")

if component_rows and any(is_blank(row.get("accession")) for row in component_rows):
    add_issue("WARNING", "target_component_accession_present", ";".join(selected_target_ids), "One or more target components lacks a UniProt accession.")

if metadata_rows and any(row.get("organism") != row.get("requested_species") for row in metadata_rows):
    add_issue("WARNING", "target_metadata_species_match", ";".join(selected_target_ids), "One or more metadata rows does not match the requested species.")

if any(row.get("fetch_status") in {"failed", "page_limit_reached"} for row in fetch_audit):
    add_issue("WARNING", "chembl_target_metadata_fetch_complete", "chembl_api", "One or more ChEMBL target metadata requests failed or hit the page limit.")

metadata_fields = [
    "query_id",
    "target_identifier",
    "identifier_type",
    "requested_species",
    "desired_mechanism",
    "desired_action_type",
    "target_chembl_id",
    "pref_name",
    "organism",
    "target_type",
    "tax_id",
    "species_group_flag",
    "component_count",
    "component_accessions",
    "component_gene_symbols",
    "component_ensembl_gene_ids",
    "component_descriptions",
    "target_synonyms",
    "selected_for_activity_retrieval",
    "target_resolution_rank",
    "target_resolution_score",
    "target_resolution_reasons",
    "metadata_source",
    "retrieved_at",
]

component_fields = [
    "query_id",
    "target_identifier",
    "identifier_type",
    "requested_species",
    "desired_mechanism",
    "desired_action_type",
    "target_chembl_id",
    "target_pref_name",
    "target_type",
    "organism",
    "tax_id",
    "component_id",
    "accession",
    "component_description",
    "component_gene_symbols",
    "component_ensembl_gene_ids",
    "component_hgnc_ids",
    "component_synonyms",
    "component_xrefs",
]

fetch_fields = ["resource", "url", "fetch_status", "rows_returned", "retrieved_at", "message"]

write_tsv(processed_dir / "chembl_target_metadata.tsv", metadata_rows, metadata_fields)
write_tsv(processed_dir / "chembl_target_components.tsv", component_rows, component_fields)
write_tsv(processed_dir / "chembl_target_metadata_fetch_audit.tsv", fetch_audit, fetch_fields)

write_tsv(cached_dir / "chembl_target_metadata.tsv", metadata_rows, metadata_fields)
write_tsv(cached_dir / "chembl_target_components.tsv", component_rows, component_fields)
write_tsv(cached_dir / "chembl_target_metadata_fetch_audit.tsv", fetch_audit, fetch_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "chembl_target_metadata_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "selected_targets": len(selected_target_ids),
    "metadata_rows": len(metadata_rows),
    "component_rows": len(component_rows),
    "target_ids": ";".join(selected_target_ids),
    "target_names": "; ".join(row.get("pref_name", "") for row in metadata_rows),
    "target_types": "; ".join(sorted(set(row.get("target_type", "") for row in metadata_rows if row.get("target_type", "")))),
    "component_accessions": ";".join(unique_preserve(row.get("accession") for row in component_rows)),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "chembl_target_metadata_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "chembl_target_metadata_summary.json", summary)

preview_metadata_fields = [
    "target_chembl_id",
    "pref_name",
    "organism",
    "target_type",
    "component_count",
    "component_accessions",
    "component_gene_symbols",
    "component_descriptions",
]

preview_component_fields = [
    "target_chembl_id",
    "target_pref_name",
    "component_id",
    "accession",
    "component_description",
    "component_gene_symbols",
    "component_ensembl_gene_ids",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>ChEMBL target metadata</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.45;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px;margin-bottom:24px}}
th,td{{border:1px solid #d1d5db;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>ChEMBL target metadata</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Target metadata</h2>
{table_html(metadata_rows, preview_metadata_fields)}
<h2>Target components</h2>
{table_html(component_rows, preview_component_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "chembl_target_metadata_report.html").write_text(html, encoding="utf-8")

print("ChEMBL target metadata retrieval complete.")
print("Status:", status)
print("Selected targets:", len(selected_target_ids))
print("Metadata rows:", len(metadata_rows))
print("Component rows:", len(component_rows))
print("Target IDs:", summary["target_ids"])
print("Target names:", summary["target_names"])
print("Component accessions:", summary["component_accessions"])
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/chembl/, and outputs/.")

if status == "FAIL":
    raise SystemExit("ChEMBL target metadata retrieval failed. See data/processed/chembl_target_metadata_issues.csv")