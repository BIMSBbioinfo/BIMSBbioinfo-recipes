#!/usr/bin/env python3
# language: python

import csv
import hashlib
import json
from pathlib import Path

node_version = "standardize_query_structure_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/query_structure")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")

    rdkit_available = True
except Exception:
    Chem = None
    rdMolStandardize = None
    rdBase = None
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


def smiles_hash(smiles):
    return "SMILES_SHA256_" + hashlib.sha256(clean(smiles).encode("utf-8")).hexdigest()[:24]


def choose_largest_fragment(mol):
    if rdMolStandardize is None or not hasattr(rdMolStandardize, "LargestFragmentChooser"):
        return mol
    chooser = rdMolStandardize.LargestFragmentChooser()
    choose_fun = getattr(chooser, "choose", None) or getattr(chooser, "Choose", None)
    if choose_fun is None:
        return mol
    return choose_fun(mol)


def uncharge_molecule(mol):
    if rdMolStandardize is None or not hasattr(rdMolStandardize, "Uncharger"):
        return mol
    uncharger = rdMolStandardize.Uncharger()
    uncharge_fun = getattr(uncharger, "uncharge", None) or getattr(uncharger, "Uncharge", None)
    if uncharge_fun is None:
        return mol
    return uncharge_fun(mol)


def mol_to_inchi_values(mol):
    try:
        blocker = None
        if rdBase is not None and hasattr(rdBase, "BlockLogs"):
            blocker = rdBase.BlockLogs()

        inchi = Chem.MolToInchi(mol)
        inchikey = Chem.MolToInchiKey(mol)

        if blocker is not None:
            del blocker

        return inchi, inchikey, ""
    except Exception as exc:
        return "", "", str(exc)


def standardize_smiles(smiles, keep_largest_fragment=True, neutralize_charges=True):
    result = {
        "standardization_status": "",
        "standardization_steps": "",
        "standardization_changed": "",
        "resolved_canonical_smiles": "",
        "standardized_canonical_smiles": "",
        "standardized_isomeric_smiles": "",
        "standardized_nonisomeric_smiles": "",
        "standardized_inchi": "",
        "standardized_inchikey": "",
        "connectivity_inchikey14": "",
        "deduplication_key": "",
        "standardization_message": "",
    }

    if not rdkit_available:
        result["standardization_status"] = "rdkit_not_available"
        result["standardization_message"] = "RDKit is required for query structure standardization."
        return result

    if is_blank(smiles):
        result["standardization_status"] = "missing_smiles"
        result["standardization_message"] = "No resolved SMILES available."
        return result

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        result["standardization_status"] = "invalid_smiles"
        result["standardization_message"] = "RDKit could not parse resolved SMILES."
        return result

    steps = ["parsed"]
    resolved_canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    try:
        if rdMolStandardize is not None and hasattr(rdMolStandardize, "Cleanup"):
            mol = rdMolStandardize.Cleanup(mol)
            steps.append("cleanup")

        if keep_largest_fragment:
            before = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            mol = choose_largest_fragment(mol)
            after = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            steps.append("largest_fragment")
            if before != after:
                steps.append("fragment_removed")

        if neutralize_charges:
            before = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            mol = uncharge_molecule(mol)
            after = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            steps.append("uncharge")
            if before != after:
                steps.append("charge_adjusted")

        Chem.SanitizeMol(mol)

        standardized_iso = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

        mol_no_stereo = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol_no_stereo)
        standardized_noniso = Chem.MolToSmiles(mol_no_stereo, canonical=True, isomericSmiles=False)

        inchi, inchikey, inchi_error = mol_to_inchi_values(mol)
        dedup_key = inchikey if inchikey else smiles_hash(standardized_iso)

        result.update({
            "standardization_status": "standardized",
            "standardization_steps": ";".join(steps),
            "standardization_changed": str(resolved_canonical != standardized_iso).upper(),
            "resolved_canonical_smiles": resolved_canonical,
            "standardized_canonical_smiles": standardized_iso,
            "standardized_isomeric_smiles": standardized_iso,
            "standardized_nonisomeric_smiles": standardized_noniso,
            "standardized_inchi": inchi,
            "standardized_inchikey": inchikey,
            "connectivity_inchikey14": inchikey[:14] if inchikey else "",
            "deduplication_key": dedup_key,
            "standardization_message": "" if not inchi_error else "InChI unavailable; canonical SMILES hash used as fallback key.",
        })

        return result
    except Exception as exc:
        result["standardization_status"] = "standardization_failed"
        result["standardization_message"] = str(exc)
        return result


query_path = processed_dir / "resolved_query_structure.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not query_path.exists():
    add_issue("ERROR", "resolved_query_structure_available", str(query_path), "Run Resolve Query Structure before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for query structure standardization.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "query_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Query structure standardization failed before reading inputs.")

query_rows = read_tsv(query_path)
params = load_parameters(params_path)

if len(query_rows) != 1:
    add_issue("ERROR", "one_resolved_query_row", str(query_path), f"Expected one resolved query row; observed {len(query_rows)}.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "query_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Query structure standardization failed because input is invalid.")

query = query_rows[0]

keep_largest_fragment = bool_value(get_param(params, "STANDARDIZE_KEEP_LARGEST_FRAGMENT", "TRUE"), True)
neutralize_charges = bool_value(get_param(params, "STANDARDIZE_NEUTRALIZE_CHARGES", "TRUE"), True)

query_id = clean(query.get("query_id"))
query_name = clean(query.get("query_name"))
resolved_smiles = clean(query.get("resolved_smiles"))

std = standardize_smiles(
    resolved_smiles,
    keep_largest_fragment=keep_largest_fragment,
    neutralize_charges=neutralize_charges,
)

if std["standardization_status"] != "standardized":
    add_issue(
        "ERROR",
        "query_structure_standardized",
        query_id,
        std.get("standardization_message", "Query structure could not be standardized.")
    )

standardized_row = dict(query)
standardized_row.update({
    "query_id": query_id,
    "query_name": query_name,
    "original_resolved_smiles": resolved_smiles,
    "keep_largest_fragment": str(keep_largest_fragment).upper(),
    "neutralize_charges": str(neutralize_charges).upper(),
})
standardized_row.update(std)

fields = list(dict.fromkeys(
    list(query.keys()) +
    [
        "original_resolved_smiles",
        "keep_largest_fragment",
        "neutralize_charges",
        "standardization_status",
        "standardization_steps",
        "standardization_changed",
        "resolved_canonical_smiles",
        "standardized_canonical_smiles",
        "standardized_isomeric_smiles",
        "standardized_nonisomeric_smiles",
        "standardized_inchi",
        "standardized_inchikey",
        "connectivity_inchikey14",
        "deduplication_key",
        "standardization_message",
    ]
))

write_tsv(processed_dir / "standardized_query_structure.tsv", [standardized_row], fields)
write_tsv(cached_dir / "standardized_query_structure.tsv", [standardized_row], fields)
write_tsv(processed_dir / "query_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "query_id": query_id,
    "query_name": query_name,
    "standardization_status": std.get("standardization_status", ""),
    "standardization_changed": std.get("standardization_changed", ""),
    "standardization_steps": std.get("standardization_steps", ""),
    "standardized_inchikey": std.get("standardized_inchikey", ""),
    "connectivity_inchikey14": std.get("connectivity_inchikey14", ""),
    "keep_largest_fragment": keep_largest_fragment,
    "neutralize_charges": neutralize_charges,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "query_structure_standardization_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "query_structure_standardization_summary.json", summary)

preview_fields = [
    "query_id",
    "query_name",
    "structure_source",
    "standardization_status",
    "standardization_changed",
    "standardized_canonical_smiles",
    "standardized_inchikey",
    "standardization_steps",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Query structure standardization</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Query structure standardization</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Standardized query</h2>
{table_html([standardized_row], preview_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "query_structure_standardization_report.html").write_text(html, encoding="utf-8")

print("Query structure standardization complete.")
print("Status:", status)
print("Query:", query_name)
print("Standardization status:", std.get("standardization_status", ""))
print("Standardization changed:", std.get("standardization_changed", ""))
print("Standardized InChIKey:", std.get("standardized_inchikey", ""))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/query_structure/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Query structure standardization failed. See data/processed/query_structure_standardization_issues.csv")