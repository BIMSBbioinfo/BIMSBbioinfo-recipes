#!/usr/bin/env python3
# language: python

import csv
import json
import math
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "resolve_missing_structures_and_properties_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_structures")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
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
    return clean(x) == "" or clean(x).lower() in {"nan", "none", "null"}


def bool_value(x, default=False):
    if is_blank(x):
        return default
    return clean(x).lower() in {"true", "t", "yes", "y", "1"}


def numeric_value(x, default=None):
    try:
        if is_blank(x):
            return default
        return float(x)
    except Exception:
        return default


def path_value(x):
    if x is None:
        return ""
    if isinstance(x, dict):
        for key in ["value", "path", "input", "default"]:
            if key in x:
                return path_value(x[key])
        return ""
    if isinstance(x, list):
        return ",".join(path_value(v) for v in x)
    return clean(x).replace("\\", "/")


def read_input_value(config, key, default=""):
    value = path_value(config.get(key))
    return value if not is_blank(value) else default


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
            writer.writerow({key: row.get(key, "") for key in fieldnames})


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


def fetch_json(url, timeout=12):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "compound-library-characterization-workflow/1.0"
        }
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def pubchem_fetch_by_cid(cid):
    cid = clean(cid)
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
    ]
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        + urllib.parse.quote(cid)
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
        "source": "pubchem",
        "url": url,
        "resolved_smiles": smiles,
        "external_formula": clean(rec.get("MolecularFormula")),
        "external_molecular_weight": clean(rec.get("MolecularWeight")),
        "external_clogp": clean(rec.get("XLogP")),
        "external_tpsa": clean(rec.get("TPSA")),
        "external_hbd": clean(rec.get("HBondDonorCount")),
        "external_hba": clean(rec.get("HBondAcceptorCount")),
        "external_rotatable_bonds": clean(rec.get("RotatableBondCount")),
        "external_heavy_atom_count": clean(rec.get("HeavyAtomCount")),
        "external_formal_charge": clean(rec.get("Charge")),
    }


def chembl_fetch_by_id(chembl_id):
    chembl_id = clean(chembl_id).upper()
    url = "https://www.ebi.ac.uk/chembl/api/data/molecule/" + urllib.parse.quote(chembl_id) + ".json"
    data = fetch_json(url)
    structures = data.get("molecule_structures") or {}
    props = data.get("molecule_properties") or {}
    smiles = clean(structures.get("canonical_smiles"))
    return {
        "source": "chembl",
        "url": url,
        "resolved_smiles": smiles,
        "external_formula": clean(props.get("full_molformula")),
        "external_molecular_weight": clean(props.get("full_mwt")),
        "external_clogp": clean(props.get("alogp")),
        "external_tpsa": clean(props.get("psa")),
        "external_hbd": clean(props.get("hbd")),
        "external_hba": clean(props.get("hba")),
        "external_rotatable_bonds": clean(props.get("rtb")),
        "external_heavy_atom_count": clean(props.get("heavy_atoms")),
        "external_formal_charge": clean(props.get("formal_charge")),
        "external_pref_name": clean(data.get("pref_name")),
        "external_max_phase": clean(data.get("max_phase")),
        "external_molecule_type": clean(data.get("molecule_type")),
    }


def rdkit_properties(smiles):
    empty = {
        "rdkit_parse_status": "not_checked",
        "rdkit_canonical_smiles_preview": "",
        "molecular_formula": "",
        "molecular_weight": "",
        "exact_molecular_weight": "",
        "clogp": "",
        "tpsa": "",
        "hbd": "",
        "hba": "",
        "rotatable_bonds": "",
        "ring_count": "",
        "aromatic_ring_count": "",
        "heavy_atom_count": "",
        "formal_charge": "",
        "fraction_csp3": "",
    }

    if not rdkit_available:
        empty["rdkit_parse_status"] = "rdkit_not_available"
        return empty

    if is_blank(smiles):
        empty["rdkit_parse_status"] = "missing_smiles"
        return empty

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        empty["rdkit_parse_status"] = "invalid_smiles"
        return empty

    return {
        "rdkit_parse_status": "valid",
        "rdkit_canonical_smiles_preview": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
        "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": f"{Descriptors.MolWt(mol):.4f}",
        "exact_molecular_weight": f"{Descriptors.ExactMolWt(mol):.4f}",
        "clogp": f"{Crippen.MolLogP(mol):.4f}",
        "tpsa": f"{rdMolDescriptors.CalcTPSA(mol):.4f}",
        "hbd": str(rdMolDescriptors.CalcNumHBD(mol)),
        "hba": str(rdMolDescriptors.CalcNumHBA(mol)),
        "rotatable_bonds": str(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "ring_count": str(rdMolDescriptors.CalcNumRings(mol)),
        "aromatic_ring_count": str(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "heavy_atom_count": str(mol.GetNumHeavyAtoms()),
        "formal_charge": str(Chem.GetFormalCharge(mol)),
        "fraction_csp3": f"{rdMolDescriptors.CalcFractionCSP3(mol):.4f}",
    }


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


def get_setting(config, params, key, default=""):
    from_input = read_input_value(config, key, "")
    if not is_blank(from_input):
        return from_input
    from_params = params.get(key, "")
    if not is_blank(from_params):
        return from_params
    return default


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as handle:
    config = json.load(handle)

effective_parameter_path = processed_dir / "compound_library_effective_parameters.tsv"
selection_parameter_path = Path(read_input_value(config, "SELECTION_PARAMETERS_FILE", "input/selection_parameters.tsv"))

params = {}
if selection_parameter_path.exists():
    params.update(load_parameters(selection_parameter_path))
if effective_parameter_path.exists():
    params.update(load_parameters(effective_parameter_path))

library_input_mode = get_setting(config, params, "LIBRARY_INPUT_MODE", "compound_file").lower()
compound_library_file = get_setting(config, params, "COMPOUND_LIBRARY_FILE", "input/compound_library.tsv")
compound_id_col = get_setting(config, params, "COMPOUND_ID_COLUMN", "compound_id")
compound_name_col = get_setting(config, params, "COMPOUND_NAME_COLUMN", "compound_name")
smiles_col = get_setting(config, params, "SMILES_COLUMN", "smiles")
pubchem_col = get_setting(config, params, "PUBCHEM_CID_COLUMN", "pubchem_cid")
chembl_col = get_setting(config, params, "CHEMBL_ID_COLUMN", "chembl_id")
inventory_status_col = get_setting(config, params, "INVENTORY_STATUS_COLUMN", "inventory_status")
structure_source_priority = get_setting(config, params, "STRUCTURE_SOURCE_PRIORITY", "user_smiles;pubchem;chembl;sdf")
max_missing_structure_fraction = numeric_value(get_setting(config, params, "MAX_MISSING_STRUCTURE_FRACTION", "0.20"), 0.20)
enable_public_fetch = bool_value(get_setting(config, params, "ENABLE_PUBLIC_FETCH", "TRUE"), True)
fetch_database_properties = bool_value(get_setting(config, params, "FETCH_DATABASE_PROPERTIES", "FALSE"), False)

priority = [clean(x).lower() for x in structure_source_priority.split(";") if clean(x)]

if library_input_mode != "compound_file":
    add_issue(
        "WARNING",
        "public_query_mode_not_resolved_here",
        "LIBRARY_INPUT_MODE",
        "This node expects a compound table. Public-query retrieval should create data/processed/compound_library_input.tsv before this node."
    )

validated_library_path = processed_dir / "compound_library_input.tsv"
library_path = validated_library_path if validated_library_path.exists() else Path(compound_library_file)

if not library_path.exists():
    add_issue("ERROR", "compound_library_available", str(library_path), "Compound library table is missing.")

if not rdkit_available:
    add_issue(
        "WARNING",
        "rdkit_available",
        "python_environment",
        "RDKit is not available. SMILES can be carried forward, but local structure validation and descriptor calculation are skipped."
    )

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Compound structure resolution failed before reading compounds.")

compound_rows = read_tsv(library_path)

required_cols = [compound_id_col, compound_name_col, smiles_col, pubchem_col, chembl_col, inventory_status_col]
missing_cols = [col for col in required_cols if col not in compound_rows[0]]
if missing_cols:
    add_issue("ERROR", "required_columns_present", str(library_path), "Missing columns: " + ", ".join(missing_cols))

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Compound structure resolution failed because required columns are missing.")

resolved_rows = []
property_rows = []
fetch_rows = []

for row_number, row in enumerate(compound_rows, start=1):
    compound_id = clean(row.get(compound_id_col))
    compound_name = clean(row.get(compound_name_col))
    user_smiles = clean(row.get(smiles_col))
    pubchem_cid = clean(row.get(pubchem_col))
    chembl_id = clean(row.get(chembl_col)).upper()
    inventory_status = clean(row.get(inventory_status_col)).lower()

    resolved_smiles = ""
    structure_source = ""
    resolution_status = "unresolved"
    resolution_message = ""
    external = {}

    candidates = []

    if "user_smiles" in priority and not is_blank(user_smiles):
        candidates.append(("user_smiles", user_smiles, "user_provided_smiles"))

    public_sources = [source for source in priority if source in {"pubchem", "chembl"}]
    for source in public_sources:
        if source == "pubchem" and not is_blank(pubchem_cid):
            candidates.append(("pubchem", pubchem_cid, "pubchem_cid"))
        if source == "chembl" and not is_blank(chembl_id):
            candidates.append(("chembl", chembl_id, "chembl_id"))

    for source, value, source_field in candidates:
        if source == "user_smiles":
            resolved_smiles = value
            structure_source = "user_smiles"
            resolution_status = "resolved_from_user_smiles"
            resolution_message = "Used user-provided SMILES."
            break

        if source in {"pubchem", "chembl"} and not enable_public_fetch:
            fetch_rows.append({
                "compound_id": compound_id,
                "compound_name": compound_name,
                "source": source,
                "identifier": value,
                "source_field": source_field,
                "attempted": "FALSE",
                "fetch_status": "skipped_public_fetch_disabled",
                "message": "ENABLE_PUBLIC_FETCH is FALSE.",
                "url": "",
                "retrieved_smiles": "",
                "retrieved_at": "",
            })
            continue

        try:
            if source == "pubchem":
                fetched = pubchem_fetch_by_cid(value)
            else:
                fetched = chembl_fetch_by_id(value)

            fetch_rows.append({
                "compound_id": compound_id,
                "compound_name": compound_name,
                "source": source,
                "identifier": value,
                "source_field": source_field,
                "attempted": "TRUE",
                "fetch_status": "success" if not is_blank(fetched.get("resolved_smiles")) else "success_no_smiles",
                "message": "",
                "url": fetched.get("url", ""),
                "retrieved_smiles": fetched.get("resolved_smiles", ""),
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            })

            if not is_blank(fetched.get("resolved_smiles")):
                resolved_smiles = fetched.get("resolved_smiles", "")
                structure_source = source
                resolution_status = "resolved_from_" + source
                resolution_message = "Fetched missing structure from " + source + "."
                external.update(fetched)
                break

            external.update(fetched)
        except Exception as exc:
            fetch_rows.append({
                "compound_id": compound_id,
                "compound_name": compound_name,
                "source": source,
                "identifier": value,
                "source_field": source_field,
                "attempted": "TRUE",
                "fetch_status": "failed",
                "message": str(exc),
                "url": "",
                "retrieved_smiles": "",
                "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            })

    if is_blank(resolved_smiles):
        if is_blank(user_smiles) and is_blank(pubchem_cid) and is_blank(chembl_id):
            resolution_message = "No SMILES, PubChem CID, or ChEMBL ID available."
        else:
            resolution_message = "Structure could not be resolved from available fields."
        structure_source = "none"

    props = rdkit_properties(resolved_smiles)

    if not is_blank(resolved_smiles):
        if props["rdkit_parse_status"] == "valid":
            final_status = "resolved_validated"
        elif props["rdkit_parse_status"] == "rdkit_not_available":
            final_status = "resolved_not_rdkit_validated"
        else:
            final_status = "resolved_invalid_smiles"
            add_issue("WARNING", "invalid_resolved_smiles", compound_id, "Resolved SMILES could not be parsed by RDKit.")
    else:
        final_status = "unresolved"
        add_issue("WARNING", "unresolved_structure", compound_id, resolution_message)

    out = dict(row)
    out.update({
        "row_number": row_number,
        "compound_id": compound_id,
        "compound_name": compound_name,
        "inventory_status": inventory_status,
        "original_smiles": user_smiles,
        "pubchem_cid": pubchem_cid,
        "chembl_id": chembl_id,
        "resolved_smiles": resolved_smiles,
        "structure_source": structure_source,
        "structure_resolution_status": final_status,
        "structure_resolution_message": resolution_message,
        "rdkit_available": str(rdkit_available).upper(),
    })
    out.update(external)
    out.update(props)
    resolved_rows.append(out)

    property_rows.append({
        "compound_id": compound_id,
        "compound_name": compound_name,
        "resolved_smiles": resolved_smiles,
        "structure_source": structure_source,
        "structure_resolution_status": final_status,
        "molecular_formula": props.get("molecular_formula", "") or external.get("external_formula", ""),
        "molecular_weight": props.get("molecular_weight", "") or external.get("external_molecular_weight", ""),
        "exact_molecular_weight": props.get("exact_molecular_weight", ""),
        "clogp": props.get("clogp", "") or external.get("external_clogp", ""),
        "tpsa": props.get("tpsa", "") or external.get("external_tpsa", ""),
        "hbd": props.get("hbd", "") or external.get("external_hbd", ""),
        "hba": props.get("hba", "") or external.get("external_hba", ""),
        "rotatable_bonds": props.get("rotatable_bonds", "") or external.get("external_rotatable_bonds", ""),
        "ring_count": props.get("ring_count", ""),
        "aromatic_ring_count": props.get("aromatic_ring_count", ""),
        "heavy_atom_count": props.get("heavy_atom_count", "") or external.get("external_heavy_atom_count", ""),
        "formal_charge": props.get("formal_charge", "") or external.get("external_formal_charge", ""),
        "fraction_csp3": props.get("fraction_csp3", ""),
        "rdkit_parse_status": props.get("rdkit_parse_status", ""),
        "source_type": clean(row.get("source_type")),
        "inventory_status": inventory_status,
    })

resolved_fieldnames = list(dict.fromkeys(
    list(compound_rows[0].keys()) +
    [
        "row_number",
        "compound_id",
        "compound_name",
        "inventory_status",
        "original_smiles",
        "pubchem_cid",
        "chembl_id",
        "resolved_smiles",
        "structure_source",
        "structure_resolution_status",
        "structure_resolution_message",
        "rdkit_available",
        "source",
        "url",
        "external_formula",
        "external_molecular_weight",
        "external_clogp",
        "external_tpsa",
        "external_hbd",
        "external_hba",
        "external_rotatable_bonds",
        "external_heavy_atom_count",
        "external_formal_charge",
        "external_pref_name",
        "external_max_phase",
        "external_molecule_type",
        "rdkit_parse_status",
        "rdkit_canonical_smiles_preview",
        "molecular_formula",
        "molecular_weight",
        "exact_molecular_weight",
        "clogp",
        "tpsa",
        "hbd",
        "hba",
        "rotatable_bonds",
        "ring_count",
        "aromatic_ring_count",
        "heavy_atom_count",
        "formal_charge",
        "fraction_csp3",
    ]
))

property_fieldnames = [
    "compound_id",
    "compound_name",
    "resolved_smiles",
    "structure_source",
    "structure_resolution_status",
    "molecular_formula",
    "molecular_weight",
    "exact_molecular_weight",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "ring_count",
    "aromatic_ring_count",
    "heavy_atom_count",
    "formal_charge",
    "fraction_csp3",
    "rdkit_parse_status",
    "source_type",
    "inventory_status",
]

fetch_fieldnames = [
    "compound_id",
    "compound_name",
    "source",
    "identifier",
    "source_field",
    "attempted",
    "fetch_status",
    "message",
    "url",
    "retrieved_smiles",
    "retrieved_at",
]

write_tsv(processed_dir / "resolved_compound_structures.tsv", resolved_rows, resolved_fieldnames)
write_tsv(processed_dir / "compound_property_annotations.tsv", property_rows, property_fieldnames)
write_tsv(processed_dir / "compound_structure_fetch_audit.tsv", fetch_rows, fetch_fieldnames)
write_tsv(cached_dir / "resolved_compound_structures.tsv", resolved_rows, resolved_fieldnames)

resolved_count = sum(1 for row in resolved_rows if row["structure_resolution_status"] in {"resolved_validated", "resolved_not_rdkit_validated"})
valid_rdkit_count = sum(1 for row in resolved_rows if row.get("rdkit_parse_status") == "valid")
unresolved_count = sum(1 for row in resolved_rows if row["structure_resolution_status"] == "unresolved")
invalid_smiles_count = sum(1 for row in resolved_rows if row["structure_resolution_status"] == "resolved_invalid_smiles")
public_fetch_attempts = sum(1 for row in fetch_rows if row["attempted"] == "TRUE")
public_fetch_successes = sum(1 for row in fetch_rows if row["fetch_status"] == "success")

missing_structure_fraction = unresolved_count / len(resolved_rows) if resolved_rows else 1.0
if missing_structure_fraction > max_missing_structure_fraction:
    add_issue(
        "ERROR",
        "missing_structure_fraction",
        "resolved_compound_structures.tsv",
        f"Missing structure fraction {missing_structure_fraction:.4f} exceeds configured maximum {max_missing_structure_fraction:.4f}."
    )

if resolved_count == 0:
    add_issue("ERROR", "resolved_structure_count", "resolved_compound_structures.tsv", "No compound structures were resolved.")

write_tsv(processed_dir / "compound_structure_resolution_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "library_input_mode": library_input_mode,
    "compounds": len(resolved_rows),
    "resolved_structures": resolved_count,
    "rdkit_valid_structures": valid_rdkit_count,
    "unresolved_structures": unresolved_count,
    "invalid_resolved_smiles": invalid_smiles_count,
    "missing_structure_fraction": round(missing_structure_fraction, 6),
    "max_missing_structure_fraction": max_missing_structure_fraction,
    "public_fetch_enabled": enable_public_fetch,
    "public_fetch_attempts": public_fetch_attempts,
    "public_fetch_successes": public_fetch_successes,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "compound_structure_resolution_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_structure_resolution_summary.json", summary)

preview_fields = [
    "compound_id",
    "compound_name",
    "structure_source",
    "structure_resolution_status",
    "rdkit_parse_status",
    "molecular_weight",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound structure resolution</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound structure resolution</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Resolved structures preview</h2>
{table_html(resolved_rows, preview_fields)}
<h2>Fetch audit</h2>
{table_html(fetch_rows, fetch_fieldnames)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_structure_resolution_report.html").write_text(html, encoding="utf-8")

print("Compound structure resolution complete.")
print("Status:", status)
print("Compounds:", len(resolved_rows))
print("Resolved structures:", resolved_count)
print("RDKit-valid structures:", valid_rdkit_count)
print("Unresolved structures:", unresolved_count)
print("Public fetch attempts:", public_fetch_attempts)
print("Public fetch successes:", public_fetch_successes)
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_structures/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Compound structure resolution failed. See data/processed/compound_structure_resolution_issues.csv")