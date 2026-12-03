#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "calculate_molecular_descriptors_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_descriptors")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")

    rdkit_available = True
except Exception:
    Chem = None
    Crippen = None
    Descriptors = None
    Lipinski = None
    QED = None
    rdMolDescriptors = None
    rdkit_available = False


def clean(x):
    if x is None:
        return ""
    return str(x).strip()


def is_blank(x):
    return clean(x) == "" or clean(x).lower() in {"nan", "none", "null"}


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


def fmt_number(x, digits=4):
    if x is None:
        return ""
    try:
        if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
            return ""
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def fmt_int(x):
    if x is None:
        return ""
    try:
        return str(int(x))
    except Exception:
        return ""


def pick_smiles(row):
    for col in [
        "standardized_canonical_smiles",
        "standardized_isomeric_smiles",
        "resolved_smiles",
        "smiles",
    ]:
        value = clean(row.get(col))
        if not is_blank(value):
            return value, col
    return "", ""


def calculate_descriptors(smiles):
    empty = {
        "descriptor_status": "not_calculated",
        "descriptor_message": "",
        "descriptor_smiles": "",
        "descriptor_canonical_smiles": "",
        "molecular_formula": "",
        "molecular_weight": "",
        "exact_molecular_weight": "",
        "clogp": "",
        "molar_refractivity": "",
        "tpsa": "",
        "hbd": "",
        "hba": "",
        "rotatable_bonds": "",
        "heavy_atom_count": "",
        "hetero_atom_count": "",
        "ring_count": "",
        "aromatic_ring_count": "",
        "aliphatic_ring_count": "",
        "saturated_ring_count": "",
        "formal_charge": "",
        "fraction_csp3": "",
        "chiral_centers_total": "",
        "chiral_centers_unassigned": "",
        "amide_bonds": "",
        "qed": "",
        "lipinski_rule_of_5_violations": "",
        "lipinski_pass": "",
        "veber_violations": "",
        "veber_pass": "",
        "lead_like_violations": "",
        "lead_like_pass": "",
    }

    if not rdkit_available:
        empty["descriptor_status"] = "rdkit_not_available"
        empty["descriptor_message"] = "RDKit is required for molecular descriptor calculation."
        return empty

    if is_blank(smiles):
        empty["descriptor_status"] = "missing_smiles"
        empty["descriptor_message"] = "No standardized or resolved SMILES available."
        return empty

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        empty["descriptor_status"] = "invalid_smiles"
        empty["descriptor_message"] = "RDKit could not parse the selected SMILES."
        return empty

    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    mw = Descriptors.MolWt(mol)
    exact_mw = Descriptors.ExactMolWt(mol)
    clogp = Crippen.MolLogP(mol)
    mr = Crippen.MolMR(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rot = Lipinski.NumRotatableBonds(mol)
    heavy = mol.GetNumHeavyAtoms()
    hetero = Lipinski.NumHeteroatoms(mol)
    rings = rdMolDescriptors.CalcNumRings(mol)
    aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    aliphatic_rings = rdMolDescriptors.CalcNumAliphaticRings(mol)
    saturated_rings = rdMolDescriptors.CalcNumSaturatedRings(mol)
    charge = Chem.GetFormalCharge(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    unassigned_chiral = sum(1 for _, label in chiral_centers if label == "?")
    amide_bonds = rdMolDescriptors.CalcNumAmideBonds(mol)
    qed = QED.qed(mol)

    lipinski_violations = int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10)
    veber_violations = int(tpsa > 140) + int(rot > 10)
    lead_like_violations = int(mw > 350) + int(clogp > 3.5) + int(rot > 7)

    return {
        "descriptor_status": "calculated",
        "descriptor_message": "",
        "descriptor_smiles": smiles,
        "descriptor_canonical_smiles": canonical,
        "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": fmt_number(mw),
        "exact_molecular_weight": fmt_number(exact_mw),
        "clogp": fmt_number(clogp),
        "molar_refractivity": fmt_number(mr),
        "tpsa": fmt_number(tpsa),
        "hbd": fmt_int(hbd),
        "hba": fmt_int(hba),
        "rotatable_bonds": fmt_int(rot),
        "heavy_atom_count": fmt_int(heavy),
        "hetero_atom_count": fmt_int(hetero),
        "ring_count": fmt_int(rings),
        "aromatic_ring_count": fmt_int(aromatic_rings),
        "aliphatic_ring_count": fmt_int(aliphatic_rings),
        "saturated_ring_count": fmt_int(saturated_rings),
        "formal_charge": fmt_int(charge),
        "fraction_csp3": fmt_number(fsp3),
        "chiral_centers_total": fmt_int(len(chiral_centers)),
        "chiral_centers_unassigned": fmt_int(unassigned_chiral),
        "amide_bonds": fmt_int(amide_bonds),
        "qed": fmt_number(qed),
        "lipinski_rule_of_5_violations": fmt_int(lipinski_violations),
        "lipinski_pass": str(lipinski_violations <= 1).upper(),
        "veber_violations": fmt_int(veber_violations),
        "veber_pass": str(veber_violations == 0).upper(),
        "lead_like_violations": fmt_int(lead_like_violations),
        "lead_like_pass": str(lead_like_violations == 0).upper(),
    }


def summarize_numeric(rows, column):
    values = []
    for row in rows:
        value = numeric_value(row.get(column))
        if value is not None:
            values.append(value)

    if not values:
        return {
            "descriptor": column,
            "n": "0",
            "min": "",
            "q1": "",
            "median": "",
            "mean": "",
            "q3": "",
            "max": "",
        }

    values = sorted(values)
    n = len(values)

    def quantile(q):
        if n == 1:
            return values[0]
        pos = (n - 1) * q
        lo = int(math.floor(pos))
        hi = int(math.ceil(pos))
        if lo == hi:
            return values[lo]
        return values[lo] + (values[hi] - values[lo]) * (pos - lo)

    return {
        "descriptor": column,
        "n": str(n),
        "min": fmt_number(min(values)),
        "q1": fmt_number(quantile(0.25)),
        "median": fmt_number(quantile(0.50)),
        "mean": fmt_number(sum(values) / n),
        "q3": fmt_number(quantile(0.75)),
        "max": fmt_number(max(values)),
    }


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

input_path = processed_dir / "deduplicated_compound_library.tsv"

if not input_path.exists():
    add_issue(
        "ERROR",
        "deduplicated_library_available",
        str(input_path),
        "Run Standardize and Deduplicate Compounds before this node."
    )

if not rdkit_available:
    add_issue(
        "ERROR",
        "rdkit_available",
        "python_environment",
        "RDKit is required for molecular descriptor calculation."
    )

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_descriptor_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Molecular descriptor calculation failed before processing compounds.")

compound_rows = read_tsv(input_path)

if not compound_rows:
    add_issue("ERROR", "deduplicated_library_nonempty", str(input_path), "Deduplicated compound table is empty.")

required_cols = [compound_id_col, compound_name_col]

if compound_rows:
    missing_cols = [col for col in required_cols if col not in compound_rows[0]]
    if missing_cols:
        add_issue("ERROR", "required_columns_present", str(input_path), "Missing columns: " + ", ".join(missing_cols))

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_descriptor_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Molecular descriptor calculation failed because required columns are missing.")

descriptor_rows = []

for row_number, row in enumerate(compound_rows, start=1):
    compound_id = clean(row.get(compound_id_col))
    compound_name = clean(row.get(compound_name_col))
    smiles, smiles_source_column = pick_smiles(row)

    descriptors = calculate_descriptors(smiles)

    if descriptors["descriptor_status"] != "calculated":
        add_issue(
            "WARNING",
            "descriptor_calculated",
            compound_id,
            descriptors.get("descriptor_message", "Descriptor calculation did not complete.")
        )

    out = dict(row)
    out.update({
        "descriptor_row_number": str(row_number),
        "compound_id": compound_id,
        "compound_name": compound_name,
        "descriptor_smiles_source_column": smiles_source_column,
    })
    out.update(descriptors)
    descriptor_rows.append(out)

calculated_rows = [row for row in descriptor_rows if row.get("descriptor_status") == "calculated"]
inventory_usable_rows = [
    row for row in descriptor_rows
    if clean(row.get("inventory_usable")).upper() == "TRUE"
    and row.get("descriptor_status") == "calculated"
]

descriptor_columns = [
    "molecular_weight",
    "exact_molecular_weight",
    "clogp",
    "molar_refractivity",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "heavy_atom_count",
    "hetero_atom_count",
    "ring_count",
    "aromatic_ring_count",
    "aliphatic_ring_count",
    "saturated_ring_count",
    "formal_charge",
    "fraction_csp3",
    "chiral_centers_total",
    "chiral_centers_unassigned",
    "amide_bonds",
    "qed",
    "lipinski_rule_of_5_violations",
    "veber_violations",
    "lead_like_violations",
]

summary_rows = [summarize_numeric(calculated_rows, col) for col in descriptor_columns]

status_counts = {}
for row in descriptor_rows:
    key = clean(row.get("descriptor_status"))
    status_counts[key] = status_counts.get(key, 0) + 1

class_rows = [
    {
        "metric": "lipinski_pass",
        "value": sum(1 for row in calculated_rows if row.get("lipinski_pass") == "TRUE"),
    },
    {
        "metric": "veber_pass",
        "value": sum(1 for row in calculated_rows if row.get("veber_pass") == "TRUE"),
    },
    {
        "metric": "lead_like_pass",
        "value": sum(1 for row in calculated_rows if row.get("lead_like_pass") == "TRUE"),
    },
]

extra_fields = [
    "descriptor_row_number",
    "compound_id",
    "compound_name",
    "descriptor_smiles_source_column",
    "descriptor_status",
    "descriptor_message",
    "descriptor_smiles",
    "descriptor_canonical_smiles",
    "molecular_formula",
    "molecular_weight",
    "exact_molecular_weight",
    "clogp",
    "molar_refractivity",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "heavy_atom_count",
    "hetero_atom_count",
    "ring_count",
    "aromatic_ring_count",
    "aliphatic_ring_count",
    "saturated_ring_count",
    "formal_charge",
    "fraction_csp3",
    "chiral_centers_total",
    "chiral_centers_unassigned",
    "amide_bonds",
    "qed",
    "lipinski_rule_of_5_violations",
    "lipinski_pass",
    "veber_violations",
    "veber_pass",
    "lead_like_violations",
    "lead_like_pass",
]

fieldnames = list(dict.fromkeys(list(compound_rows[0].keys()) + extra_fields))

write_tsv(processed_dir / "compound_molecular_descriptors.tsv", descriptor_rows, fieldnames)
write_tsv(processed_dir / "inventory_usable_compound_molecular_descriptors.tsv", inventory_usable_rows, fieldnames)
write_tsv(processed_dir / "compound_descriptor_distribution_summary.tsv", summary_rows, ["descriptor", "n", "min", "q1", "median", "mean", "q3", "max"])
write_tsv(processed_dir / "compound_descriptor_class_summary.tsv", class_rows, ["metric", "value"])
write_tsv(cached_dir / "compound_molecular_descriptors.tsv", descriptor_rows, fieldnames)
write_tsv(cached_dir / "inventory_usable_compound_molecular_descriptors.tsv", inventory_usable_rows, fieldnames)

write_tsv(processed_dir / "compound_descriptor_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "input_compounds": len(compound_rows),
    "descriptor_rows": len(descriptor_rows),
    "descriptors_calculated": len(calculated_rows),
    "inventory_usable_descriptor_rows": len(inventory_usable_rows),
    "lipinski_pass": sum(1 for row in calculated_rows if row.get("lipinski_pass") == "TRUE"),
    "veber_pass": sum(1 for row in calculated_rows if row.get("veber_pass") == "TRUE"),
    "lead_like_pass": sum(1 for row in calculated_rows if row.get("lead_like_pass") == "TRUE"),
    "descriptor_status_counts": status_counts,
    "warnings": warning_count,
    "errors": error_count,
}

summary_metric_rows = []
for key, value in summary.items():
    if isinstance(value, dict):
        for subkey, subvalue in value.items():
            summary_metric_rows.append({"metric": key + "." + subkey, "value": subvalue})
    else:
        summary_metric_rows.append({"metric": key, "value": value})

write_tsv(processed_dir / "compound_descriptor_summary.tsv", summary_metric_rows, ["metric", "value"])
write_json(processed_dir / "compound_descriptor_summary.json", summary)

preview_fields = [
    "compound_id",
    "compound_name",
    "descriptor_status",
    "molecular_formula",
    "molecular_weight",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "ring_count",
    "fraction_csp3",
    "qed",
    "lipinski_pass",
    "veber_pass",
    "inventory_status",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound molecular descriptors</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound molecular descriptors</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_metric_rows, ["metric", "value"])}
<h2>Descriptor distributions</h2>
{table_html(summary_rows, ["descriptor", "n", "min", "q1", "median", "mean", "q3", "max"])}
<h2>Descriptor preview</h2>
{table_html(descriptor_rows, preview_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_molecular_descriptor_report.html").write_text(html, encoding="utf-8")

print("Molecular descriptor calculation complete.")
print("Status:", status)
print("Input compounds:", len(compound_rows))
print("Descriptor rows:", len(descriptor_rows))
print("Descriptors calculated:", len(calculated_rows))
print("Inventory-usable descriptor rows:", len(inventory_usable_rows))
print("Lipinski pass:", sum(1 for row in calculated_rows if row.get("lipinski_pass") == "TRUE"))
print("Veber pass:", sum(1 for row in calculated_rows if row.get("veber_pass") == "TRUE"))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_descriptors/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Molecular descriptor calculation failed. See data/processed/compound_descriptor_issues.csv")