#!/usr/bin/env python3
# language: python

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

node_version = "standardize_and_deduplicate_compounds_v1.1"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_structures")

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
    RDLogger = None
    rdBase = None
    rdMolStandardize = None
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


def smiles_hash(smiles):
    return "SMILES_SHA256_" + hashlib.sha256(clean(smiles).encode("utf-8")).hexdigest()[:24]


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


def standardize_smiles(smiles, keep_largest_fragment=True, neutralize_charges=True):
    result = {
        "rdkit_parse_status": "",
        "standardization_status": "",
        "standardization_steps": "",
        "standardization_changed": "",
        "original_canonical_smiles": "",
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
        result["rdkit_parse_status"] = "rdkit_not_available"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "RDKit is not available."
        return result

    if is_blank(smiles):
        result["rdkit_parse_status"] = "missing_smiles"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "Missing resolved SMILES."
        return result

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        result["rdkit_parse_status"] = "invalid_smiles"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "RDKit could not parse resolved SMILES."
        return result

    steps = ["parsed"]
    original_canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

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
        standardized_canonical = standardized_iso

        mol_no_stereo = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol_no_stereo)
        standardized_noniso = Chem.MolToSmiles(mol_no_stereo, canonical=True, isomericSmiles=False)

        inchi, inchikey, inchi_error = mol_to_inchi_values(mol)
        connectivity = inchikey[:14] if inchikey else ""
        dedup_key = inchikey if inchikey else smiles_hash(standardized_canonical)

        result.update({
            "rdkit_parse_status": "valid",
            "standardization_status": "standardized",
            "standardization_steps": ";".join(steps),
            "standardization_changed": str(original_canonical != standardized_canonical).upper(),
            "original_canonical_smiles": original_canonical,
            "standardized_canonical_smiles": standardized_canonical,
            "standardized_isomeric_smiles": standardized_iso,
            "standardized_nonisomeric_smiles": standardized_noniso,
            "standardized_inchi": inchi,
            "standardized_inchikey": inchikey,
            "connectivity_inchikey14": connectivity,
            "deduplication_key": dedup_key,
            "standardization_message": "" if not inchi_error else "InChI unavailable; used canonical SMILES hash for deduplication.",
        })

        return result
    except Exception as exc:
        result["rdkit_parse_status"] = "valid"
        result["standardization_status"] = "standardization_failed"
        result["standardization_message"] = str(exc)
        return result


def inventory_is_usable(status):
    bad = {
        "depleted",
        "unavailable",
        "not_available",
        "not available",
        "failed_qc",
        "failed qc",
        "withdrawn",
        "retired",
        "lost",
        "empty",
    }
    return clean(status).lower() not in bad


def representative_sort_key(row):
    usable_rank = 0 if row.get("inventory_usable") == "TRUE" else 1
    amount = numeric_value(row.get("amount_mg"), -1.0)
    source_rank = {
        "user_smiles": 0,
        "pubchem": 1,
        "chembl": 2,
        "sdf": 3,
        "none": 9,
    }.get(clean(row.get("structure_source")).lower(), 8)
    row_number = int(numeric_value(row.get("input_row_number"), 999999))
    return (usable_rank, -amount, source_rank, row_number, clean(row.get("compound_id")))


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as handle:
    config = json.load(handle)

params = {}
selection_parameter_path = Path(read_input_value(config, "SELECTION_PARAMETERS_FILE", "input/selection_parameters.tsv"))
effective_parameter_path = processed_dir / "compound_library_effective_parameters.tsv"

if selection_parameter_path.exists():
    params.update(load_parameters(selection_parameter_path))
if effective_parameter_path.exists():
    params.update(load_parameters(effective_parameter_path))

compound_id_col = get_setting(config, params, "COMPOUND_ID_COLUMN", "compound_id")
compound_name_col = get_setting(config, params, "COMPOUND_NAME_COLUMN", "compound_name")
inventory_status_col = get_setting(config, params, "INVENTORY_STATUS_COLUMN", "inventory_status")
keep_largest_fragment = bool_value(get_setting(config, params, "KEEP_LARGEST_FRAGMENT", "TRUE"), True)
neutralize_charges = bool_value(get_setting(config, params, "NEUTRALIZE_CHARGES", "TRUE"), True)

input_path = processed_dir / "resolved_compound_structures.tsv"

if not input_path.exists():
    add_issue("ERROR", "resolved_structures_available", str(input_path), "Run Resolve Missing Structures and Properties before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for compound standardization and deduplication.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Compound standardization failed before processing compounds.")

compound_rows = read_tsv(input_path)

if not compound_rows:
    add_issue("ERROR", "resolved_structures_nonempty", str(input_path), "Resolved structure table is empty.")

required_cols = [compound_id_col, compound_name_col, "resolved_smiles", "structure_resolution_status"]

if compound_rows:
    missing_cols = [col for col in required_cols if col not in compound_rows[0]]
    if missing_cols:
        add_issue("ERROR", "required_columns_present", str(input_path), "Missing columns: " + ", ".join(missing_cols))

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Compound standardization failed because required columns are missing.")

standardized_rows = []

for index, row in enumerate(compound_rows, start=1):
    compound_id = clean(row.get(compound_id_col))
    compound_name = clean(row.get(compound_name_col))
    inventory_status = clean(row.get(inventory_status_col))
    resolved_smiles = clean(row.get("resolved_smiles"))

    std = standardize_smiles(
        resolved_smiles,
        keep_largest_fragment=keep_largest_fragment,
        neutralize_charges=neutralize_charges,
    )

    if std["standardization_status"] in {"not_standardized", "standardization_failed"}:
        add_issue(
            "WARNING",
            "compound_standardized",
            compound_id,
            std.get("standardization_message", "Compound could not be standardized.")
        )

    out = dict(row)
    out.update({
        "input_row_number": str(index),
        "compound_id": compound_id,
        "compound_name": compound_name,
        "inventory_status": inventory_status,
        "inventory_usable": str(inventory_is_usable(inventory_status)).upper(),
        "original_resolved_smiles": resolved_smiles,
    })
    out.update(std)
    standardized_rows.append(out)

valid_rows = [row for row in standardized_rows if row.get("standardization_status") == "standardized"]
invalid_count = len(standardized_rows) - len(valid_rows)

groups = defaultdict(list)

for row in standardized_rows:
    key = clean(row.get("deduplication_key"))
    if is_blank(key):
        key = "UNSTANDARDIZED:" + clean(row.get("compound_id"))
        row["deduplication_key"] = key
    groups[key].append(row)

duplicate_group_rows = []
representative_rows = []

sorted_groups = sorted(
    groups.items(),
    key=lambda item: min(int(numeric_value(row.get("input_row_number"), 999999)) for row in item[1])
)

for group_index, (dedup_key, members) in enumerate(sorted_groups, start=1):
    group_id = f"DUP{group_index:04d}"
    members_sorted = sorted(members, key=representative_sort_key)
    representative = members_sorted[0]
    representative_id = clean(representative.get("compound_id"))
    group_size = len(members)

    for member_rank, member in enumerate(members_sorted, start=1):
        member["duplicate_group_id"] = group_id
        member["duplicate_group_size"] = str(group_size)
        member["is_duplicate"] = str(group_size > 1).upper()
        member["is_representative"] = str(member_rank == 1).upper()
        member["representative_compound_id"] = representative_id
        member["deduplication_rank"] = str(member_rank)

        if member_rank == 1:
            member["deduplication_decision_reason"] = "Representative selected by inventory usability, amount available, structure-source priority, and input order."
            representative_rows.append(member)
        else:
            member["deduplication_decision_reason"] = "Exact duplicate of representative compound based on standardized structure key."

    duplicate_group_rows.append({
        "duplicate_group_id": group_id,
        "deduplication_key": dedup_key,
        "standardized_inchikey": clean(representative.get("standardized_inchikey")),
        "connectivity_inchikey14": clean(representative.get("connectivity_inchikey14")),
        "group_size": str(group_size),
        "representative_compound_id": representative_id,
        "member_compound_ids": ";".join(clean(row.get("compound_id")) for row in members_sorted),
        "member_compound_names": ";".join(clean(row.get("compound_name")) for row in members_sorted),
        "duplicate_group_type": "exact_duplicate" if group_size > 1 else "singleton",
        "representative_inventory_status": clean(representative.get("inventory_status")),
        "representative_amount_mg": clean(representative.get("amount_mg")),
    })

duplicate_groups = sum(1 for row in duplicate_group_rows if row["duplicate_group_type"] == "exact_duplicate")
duplicate_compounds_collapsed = sum(int(row["group_size"]) - 1 for row in duplicate_group_rows)

if len(representative_rows) == 0:
    add_issue("ERROR", "deduplicated_library_nonempty", "deduplicated_compound_library.tsv", "No representative compounds were selected.")

if invalid_count > 0:
    add_issue("WARNING", "invalid_or_unstandardized_structures", "standardized_compound_library.tsv", f"{invalid_count} compounds were not fully standardized.")

extra_fields = [
    "input_row_number",
    "compound_id",
    "compound_name",
    "inventory_status",
    "inventory_usable",
    "original_resolved_smiles",
    "rdkit_parse_status",
    "standardization_status",
    "standardization_steps",
    "standardization_changed",
    "original_canonical_smiles",
    "standardized_canonical_smiles",
    "standardized_isomeric_smiles",
    "standardized_nonisomeric_smiles",
    "standardized_inchi",
    "standardized_inchikey",
    "connectivity_inchikey14",
    "deduplication_key",
    "duplicate_group_id",
    "duplicate_group_size",
    "is_duplicate",
    "is_representative",
    "representative_compound_id",
    "deduplication_rank",
    "deduplication_decision_reason",
    "standardization_message",
]

fieldnames = list(dict.fromkeys(list(compound_rows[0].keys()) + extra_fields))

duplicate_group_fields = [
    "duplicate_group_id",
    "deduplication_key",
    "standardized_inchikey",
    "connectivity_inchikey14",
    "group_size",
    "representative_compound_id",
    "member_compound_ids",
    "member_compound_names",
    "duplicate_group_type",
    "representative_inventory_status",
    "representative_amount_mg",
]

write_tsv(processed_dir / "standardized_compound_library.tsv", standardized_rows, fieldnames)
write_tsv(processed_dir / "deduplicated_compound_library.tsv", representative_rows, fieldnames)
write_tsv(processed_dir / "compound_duplicate_groups.tsv", duplicate_group_rows, duplicate_group_fields)

inventory_representatives = [
    row for row in representative_rows
    if row.get("inventory_usable") == "TRUE"
]

write_tsv(processed_dir / "deduplicated_inventory_usable_compound_library.tsv", inventory_representatives, fieldnames)

write_tsv(cached_dir / "standardized_compound_library.tsv", standardized_rows, fieldnames)
write_tsv(cached_dir / "deduplicated_compound_library.tsv", representative_rows, fieldnames)

write_tsv(processed_dir / "compound_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "rdkit_warning_logs_suppressed": True,
    "input_compounds": len(standardized_rows),
    "standardized_compounds": len(valid_rows),
    "unstandardized_compounds": invalid_count,
    "standardization_changed_compounds": sum(1 for row in standardized_rows if row.get("standardization_changed") == "TRUE"),
    "duplicate_groups": duplicate_groups,
    "duplicate_compounds_collapsed": duplicate_compounds_collapsed,
    "deduplicated_representatives": len(representative_rows),
    "inventory_usable_representatives": len(inventory_representatives),
    "keep_largest_fragment": keep_largest_fragment,
    "neutralize_charges": neutralize_charges,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "compound_standardization_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_standardization_summary.json", summary)

preview_fields = [
    "compound_id",
    "compound_name",
    "standardization_status",
    "standardization_changed",
    "standardized_canonical_smiles",
    "standardized_inchikey",
    "duplicate_group_id",
    "duplicate_group_size",
    "is_representative",
    "inventory_status",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound standardization and deduplication</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound standardization and deduplication</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Standardized compound preview</h2>
{table_html(standardized_rows, preview_fields)}
<h2>Duplicate groups</h2>
{table_html(duplicate_group_rows, duplicate_group_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_standardization_report.html").write_text(html, encoding="utf-8")

print("Compound standardization and deduplication complete.")
print("Status:", status)
print("Input compounds:", len(standardized_rows))
print("Standardized compounds:", len(valid_rows))
print("Deduplicated representatives:", len(representative_rows))
print("Duplicate groups:", duplicate_groups)
print("Duplicate compounds collapsed:", duplicate_compounds_collapsed)
print("Inventory-usable representatives:", len(inventory_representatives))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_structures/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Compound standardization and deduplication failed. See data/processed/compound_standardization_issues.csv")