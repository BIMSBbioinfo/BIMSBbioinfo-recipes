#!/usr/bin/env python3
# language: python

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "resolve_query_structure_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/query_structure")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")

    rdkit_available = True
except Exception:
    Chem = None
    Crippen = None
    Descriptors = None
    rdMolDescriptors = None
    rdkit_available = False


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


def number_string(x, digits=4):
    try:
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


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


def fetch_json(url, timeout=20):
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "compound-analog-discovery-workflow/1.0"}
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def pubchem_fetch_by_cid(cid):
    fields = [
        "CanonicalSMILES",
        "IsomericSMILES",
        "MolecularFormula",
        "MolecularWeight",
        "XLogP",
        "TPSA",
        "HBondDonorCount",
        "HBondAcceptorCount",
        "RotatableBondCount",
        "HeavyAtomCount",
        "Charge",
        "IUPACName",
    ]

    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        + urllib.parse.quote(clean(cid))
        + "/property/"
        + ",".join(fields)
        + "/JSON"
    )

    data = fetch_json(url)
    records = data.get("PropertyTable", {}).get("Properties", [])
    if not records:
        raise RuntimeError("PubChem returned no property records.")

    rec = records[0]
    smiles = clean(rec.get("IsomericSMILES")) or clean(rec.get("CanonicalSMILES"))

    return {
        "fetch_source": "pubchem",
        "fetch_url": url,
        "fetched_smiles": smiles,
        "database_iupac_name": clean(rec.get("IUPACName")),
        "database_formula": clean(rec.get("MolecularFormula")),
        "database_molecular_weight": clean(rec.get("MolecularWeight")),
        "database_clogp": clean(rec.get("XLogP")),
        "database_tpsa": clean(rec.get("TPSA")),
        "database_hbd": clean(rec.get("HBondDonorCount")),
        "database_hba": clean(rec.get("HBondAcceptorCount")),
        "database_rotatable_bonds": clean(rec.get("RotatableBondCount")),
        "database_heavy_atom_count": clean(rec.get("HeavyAtomCount")),
        "database_formal_charge": clean(rec.get("Charge")),
    }


def chembl_fetch_by_id(chembl_id):
    chembl_id = clean(chembl_id).upper()
    url = "https://www.ebi.ac.uk/chembl/api/data/molecule/" + urllib.parse.quote(chembl_id) + ".json"

    data = fetch_json(url)
    structures = data.get("molecule_structures") or {}
    props = data.get("molecule_properties") or {}

    return {
        "fetch_source": "chembl",
        "fetch_url": url,
        "fetched_smiles": clean(structures.get("canonical_smiles")),
        "database_pref_name": clean(data.get("pref_name")),
        "database_molecule_type": clean(data.get("molecule_type")),
        "database_max_phase": clean(data.get("max_phase")),
        "database_formula": clean(props.get("full_molformula")),
        "database_molecular_weight": clean(props.get("full_mwt")),
        "database_clogp": clean(props.get("alogp")),
        "database_tpsa": clean(props.get("psa")),
        "database_hbd": clean(props.get("hbd")),
        "database_hba": clean(props.get("hba")),
        "database_rotatable_bonds": clean(props.get("rtb")),
        "database_heavy_atom_count": clean(props.get("heavy_atoms")),
        "database_formal_charge": clean(props.get("formal_charge")),
    }


def rdkit_check(smiles):
    out = {
        "rdkit_parse_status": "not_checked",
        "rdkit_canonical_smiles": "",
        "rdkit_inchi": "",
        "rdkit_inchikey": "",
        "rdkit_molecular_formula": "",
        "rdkit_molecular_weight": "",
        "rdkit_exact_molecular_weight": "",
        "rdkit_clogp": "",
        "rdkit_tpsa": "",
        "rdkit_hbd": "",
        "rdkit_hba": "",
        "rdkit_rotatable_bonds": "",
        "rdkit_heavy_atom_count": "",
        "rdkit_formal_charge": "",
        "rdkit_message": "",
    }

    if not rdkit_available:
        out["rdkit_parse_status"] = "rdkit_not_available"
        out["rdkit_message"] = "RDKit is required for query structure validation."
        return out

    if is_blank(smiles):
        out["rdkit_parse_status"] = "missing_smiles"
        out["rdkit_message"] = "No resolved SMILES available."
        return out

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        out["rdkit_parse_status"] = "invalid_smiles"
        out["rdkit_message"] = "RDKit could not parse resolved SMILES."
        return out

    try:
        inchi = Chem.MolToInchi(mol)
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        inchi = ""
        inchikey = ""

    out.update({
        "rdkit_parse_status": "valid",
        "rdkit_canonical_smiles": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
        "rdkit_inchi": inchi,
        "rdkit_inchikey": inchikey,
        "rdkit_molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "rdkit_molecular_weight": number_string(Descriptors.MolWt(mol)),
        "rdkit_exact_molecular_weight": number_string(Descriptors.ExactMolWt(mol)),
        "rdkit_clogp": number_string(Crippen.MolLogP(mol)),
        "rdkit_tpsa": number_string(rdMolDescriptors.CalcTPSA(mol)),
        "rdkit_hbd": str(rdMolDescriptors.CalcNumHBD(mol)),
        "rdkit_hba": str(rdMolDescriptors.CalcNumHBA(mol)),
        "rdkit_rotatable_bonds": str(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "rdkit_heavy_atom_count": str(mol.GetNumHeavyAtoms()),
        "rdkit_formal_charge": str(Chem.GetFormalCharge(mol)),
        "rdkit_message": "",
    })

    return out


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

query_path = processed_dir / "query_compound_input.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not query_path.exists():
    add_issue("ERROR", "query_input_available", str(query_path), "Run Validate Query Compound Input before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for query structure validation.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "query_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Query structure resolution failed before reading inputs.")

query_rows = read_tsv(query_path)
params = load_parameters(params_path)

if len(query_rows) != 1:
    add_issue("ERROR", "one_query_row", str(query_path), f"Expected exactly one query row; observed {len(query_rows)}.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "query_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Query structure resolution failed because query input is invalid.")

query = query_rows[0]

query_id_col = get_param(params, "QUERY_ID_COLUMN", "query_id")
query_name_col = get_param(params, "QUERY_NAME_COLUMN", "query_name")
query_input_type_col = get_param(params, "QUERY_INPUT_TYPE_COLUMN", "query_input_type")
query_value_col = get_param(params, "QUERY_VALUE_COLUMN", "query_value")
query_smiles_col = get_param(params, "QUERY_SMILES_COLUMN", "query_smiles")
pubchem_cid_col = get_param(params, "PUBCHEM_CID_COLUMN", "pubchem_cid")
chembl_id_col = get_param(params, "CHEMBL_ID_COLUMN", "chembl_id")
fetch_database_properties = bool_value(get_param(params, "FETCH_DATABASE_PROPERTIES", "TRUE"), True)

query_id = clean(query.get(query_id_col)) or clean(query.get("query_id_normalized"))
query_name = clean(query.get(query_name_col)) or clean(query.get("query_name_normalized"))
query_input_type = clean(query.get(query_input_type_col)).lower() or clean(query.get("query_input_type_normalized")).lower()
query_value = clean(query.get(query_value_col)) or clean(query.get("query_value_normalized"))
query_smiles = clean(query.get(query_smiles_col))
pubchem_cid = clean(query.get(pubchem_cid_col))
chembl_id = clean(query.get(chembl_id_col)).upper()

resolved_smiles = ""
structure_source = ""
resolution_status = "unresolved"
resolution_message = ""
database_annotations = {}
fetch_rows = []

if query_input_type == "smiles" and not is_blank(query_value):
    resolved_smiles = query_value
    structure_source = "query_value_smiles"
    resolution_status = "resolved_from_query_value"
    resolution_message = "Used query_value because query_input_type is smiles."
elif not is_blank(query_smiles):
    resolved_smiles = query_smiles
    structure_source = "query_smiles"
    resolution_status = "resolved_from_query_smiles"
    resolution_message = "Used query_smiles column."

if fetch_database_properties or is_blank(resolved_smiles):
    fetch_candidates = []

    if not is_blank(pubchem_cid):
        fetch_candidates.append(("pubchem", pubchem_cid, "pubchem_cid"))
    if not is_blank(chembl_id):
        fetch_candidates.append(("chembl", chembl_id, "chembl_id"))
    if query_input_type == "pubchem_cid" and not is_blank(query_value) and query_value not in [pubchem_cid]:
        fetch_candidates.insert(0, ("pubchem", query_value, "query_value"))
    if query_input_type == "chembl_id" and not is_blank(query_value) and query_value.upper() not in [chembl_id]:
        fetch_candidates.insert(0, ("chembl", query_value.upper(), "query_value"))

    seen_fetch = set()
    for source, identifier, source_field in fetch_candidates:
        key = (source, identifier)
        if key in seen_fetch:
            continue
        seen_fetch.add(key)

        try:
            if source == "pubchem":
                fetched = pubchem_fetch_by_cid(identifier)
            else:
                fetched = chembl_fetch_by_id(identifier)

            fetch_rows.append({
                "query_id": query_id,
                "query_name": query_name,
                "source": source,
                "identifier": identifier,
                "source_field": source_field,
                "fetch_status": "success" if not is_blank(fetched.get("fetched_smiles")) else "success_no_smiles",
                "retrieved_smiles": fetched.get("fetched_smiles", ""),
                "url": fetched.get("fetch_url", ""),
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": "",
            })

            for key_name, value in fetched.items():
                if not is_blank(value) and key_name not in {"fetched_smiles", "fetch_source", "fetch_url"}:
                    database_annotations[key_name] = value

            if is_blank(resolved_smiles) and not is_blank(fetched.get("fetched_smiles")):
                resolved_smiles = fetched["fetched_smiles"]
                structure_source = source
                resolution_status = "resolved_from_" + source
                resolution_message = "Fetched query structure from " + source + "."

        except Exception as exc:
            fetch_rows.append({
                "query_id": query_id,
                "query_name": query_name,
                "source": source,
                "identifier": identifier,
                "source_field": source_field,
                "fetch_status": "failed",
                "retrieved_smiles": "",
                "url": "",
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                "message": str(exc),
            })

if is_blank(resolved_smiles):
    resolution_status = "unresolved"
    structure_source = "none"
    resolution_message = "No usable SMILES could be resolved from query input or identifiers."

rdkit_values = rdkit_check(resolved_smiles)

if rdkit_values["rdkit_parse_status"] != "valid":
    add_issue("ERROR", "query_smiles_rdkit_valid", query_id, rdkit_values["rdkit_message"])
else:
    resolution_status = "resolved_validated"

resolved_row = dict(query)
resolved_row.update({
    "query_id": query_id,
    "query_name": query_name,
    "query_input_type": query_input_type,
    "query_value": query_value,
    "query_smiles": query_smiles,
    "pubchem_cid": pubchem_cid,
    "chembl_id": chembl_id,
    "resolved_smiles": resolved_smiles,
    "structure_source": structure_source,
    "structure_resolution_status": resolution_status,
    "structure_resolution_message": resolution_message,
    "rdkit_available": str(rdkit_available).upper(),
})

resolved_row.update(database_annotations)
resolved_row.update(rdkit_values)

resolved_fields = list(dict.fromkeys(
    list(query.keys()) +
    [
        "query_id",
        "query_name",
        "query_input_type",
        "query_value",
        "query_smiles",
        "pubchem_cid",
        "chembl_id",
        "resolved_smiles",
        "structure_source",
        "structure_resolution_status",
        "structure_resolution_message",
        "rdkit_available",
        "database_iupac_name",
        "database_pref_name",
        "database_molecule_type",
        "database_max_phase",
        "database_formula",
        "database_molecular_weight",
        "database_clogp",
        "database_tpsa",
        "database_hbd",
        "database_hba",
        "database_rotatable_bonds",
        "database_heavy_atom_count",
        "database_formal_charge",
        "rdkit_parse_status",
        "rdkit_canonical_smiles",
        "rdkit_inchi",
        "rdkit_inchikey",
        "rdkit_molecular_formula",
        "rdkit_molecular_weight",
        "rdkit_exact_molecular_weight",
        "rdkit_clogp",
        "rdkit_tpsa",
        "rdkit_hbd",
        "rdkit_hba",
        "rdkit_rotatable_bonds",
        "rdkit_heavy_atom_count",
        "rdkit_formal_charge",
        "rdkit_message",
    ]
))

fetch_fields = [
    "query_id",
    "query_name",
    "source",
    "identifier",
    "source_field",
    "fetch_status",
    "retrieved_smiles",
    "url",
    "retrieved_at",
    "message",
]

write_tsv(processed_dir / "resolved_query_structure.tsv", [resolved_row], resolved_fields)
write_tsv(cached_dir / "resolved_query_structure.tsv", [resolved_row], resolved_fields)
write_tsv(processed_dir / "query_structure_fetch_audit.tsv", fetch_rows, fetch_fields)
write_tsv(processed_dir / "query_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "query_id": query_id,
    "query_name": query_name,
    "query_input_type": query_input_type,
    "structure_source": structure_source,
    "structure_resolution_status": resolution_status,
    "rdkit_parse_status": rdkit_values.get("rdkit_parse_status", ""),
    "pubchem_cid": pubchem_cid,
    "chembl_id": chembl_id,
    "fetch_database_properties": fetch_database_properties,
    "fetch_attempts": len(fetch_rows),
    "fetch_successes": sum(1 for row in fetch_rows if row["fetch_status"] == "success"),
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "query_structure_resolution_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "query_structure_resolution_summary.json", summary)

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Query structure resolution</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Query structure resolution</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Resolved query structure</h2>
{table_html([resolved_row])}
<h2>Fetch audit</h2>
{table_html(fetch_rows, fetch_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "query_structure_resolution_report.html").write_text(html, encoding="utf-8")

print("Query structure resolution complete.")
print("Status:", status)
print("Query:", query_name)
print("Structure source:", structure_source)
print("RDKit parse status:", rdkit_values.get("rdkit_parse_status", ""))
print("Fetch attempts:", len(fetch_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/query_structure/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Query structure resolution failed. See data/processed/query_structure_resolution_issues.csv")