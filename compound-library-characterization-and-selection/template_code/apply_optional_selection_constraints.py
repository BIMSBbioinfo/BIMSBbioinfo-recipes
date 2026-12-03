#!/usr/bin/env python3
# language: python

import csv
import json
import math
from pathlib import Path

node_version = "calculate_fingerprints_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/compound_fingerprints")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")

    rdkit_available = True
except Exception:
    Chem = None
    AllChem = None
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


def int_value(x, default=None):
    try:
        if is_blank(x):
            return default
        return int(float(x))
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


def pick_smiles(row):
    for col in [
        "descriptor_canonical_smiles",
        "standardized_canonical_smiles",
        "standardized_isomeric_smiles",
        "resolved_smiles",
        "smiles",
    ]:
        value = clean(row.get(col))
        if not is_blank(value):
            return value, col
    return "", ""


def bitvector_to_bits(fp, n_bits):
    on_bits = set(int(x) for x in list(fp.GetOnBits()))
    return ["1" if i in on_bits else "0" for i in range(n_bits)]


def calculate_morgan_fingerprint(smiles, radius, n_bits, use_chirality):
    if not rdkit_available:
        return {
            "fingerprint_status": "rdkit_not_available",
            "fingerprint_message": "RDKit is required for fingerprint calculation.",
            "canonical_smiles_for_fingerprint": "",
            "on_bits": "",
            "on_bit_count": "",
            "bit_density": "",
            "bit_values": [],
        }

    if is_blank(smiles):
        return {
            "fingerprint_status": "missing_smiles",
            "fingerprint_message": "No descriptor or standardized SMILES available.",
            "canonical_smiles_for_fingerprint": "",
            "on_bits": "",
            "on_bit_count": "",
            "bit_density": "",
            "bit_values": [],
        }

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {
            "fingerprint_status": "invalid_smiles",
            "fingerprint_message": "RDKit could not parse selected SMILES.",
            "canonical_smiles_for_fingerprint": "",
            "on_bits": "",
            "on_bit_count": "",
            "bit_density": "",
            "bit_values": [],
        }

    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)

    fp = AllChem.GetMorganFingerprintAsBitVect(
        mol,
        radius,
        nBits=n_bits,
        useChirality=use_chirality,
    )

    on_bits = [int(x) for x in list(fp.GetOnBits())]
    bit_values = bitvector_to_bits(fp, n_bits)

    return {
        "fingerprint_status": "calculated",
        "fingerprint_message": "",
        "canonical_smiles_for_fingerprint": canonical,
        "on_bits": ";".join(str(x) for x in on_bits),
        "on_bit_count": str(len(on_bits)),
        "bit_density": f"{len(on_bits) / n_bits:.6f}",
        "bit_values": bit_values,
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
fingerprint_method = get_setting(config, params, "FINGERPRINT_METHOD", "morgan").lower()
fingerprint_radius = int_value(get_setting(config, params, "FINGERPRINT_RADIUS", "2"), 2)
fingerprint_n_bits = int_value(get_setting(config, params, "FINGERPRINT_N_BITS", "2048"), 2048)
fingerprint_use_chirality = bool_value(get_setting(config, params, "FINGERPRINT_USE_CHIRALITY", "TRUE"), True)

if fingerprint_method not in {"morgan", "ecfp"}:
    add_issue(
        "ERROR",
        "fingerprint_method_supported",
        "FINGERPRINT_METHOD",
        "Only Morgan/ECFP-style RDKit fingerprints are supported by this node."
    )

if fingerprint_radius is None or fingerprint_radius < 1:
    add_issue("ERROR", "fingerprint_radius_valid", "FINGERPRINT_RADIUS", "Fingerprint radius must be at least 1.")

if fingerprint_n_bits is None or fingerprint_n_bits < 128:
    add_issue("ERROR", "fingerprint_n_bits_valid", "FINGERPRINT_N_BITS", "Fingerprint bit length must be at least 128.")

input_path = processed_dir / "compound_molecular_descriptors.tsv"

if not input_path.exists():
    add_issue(
        "ERROR",
        "descriptor_table_available",
        str(input_path),
        "Run Calculate Molecular Descriptors before this node."
    )

if not rdkit_available:
    add_issue(
        "ERROR",
        "rdkit_available",
        "python_environment",
        "RDKit is required for fingerprint calculation."
    )

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_fingerprint_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Fingerprint calculation failed before processing compounds.")

descriptor_rows = read_tsv(input_path)

if not descriptor_rows:
    add_issue("ERROR", "descriptor_table_nonempty", str(input_path), "Descriptor table is empty.")

required_cols = [compound_id_col, compound_name_col]

if descriptor_rows:
    missing_cols = [col for col in required_cols if col not in descriptor_rows[0]]
    if missing_cols:
        add_issue("ERROR", "required_columns_present", str(input_path), "Missing columns: " + ", ".join(missing_cols))

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_fingerprint_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Fingerprint calculation failed because required columns are missing.")

fingerprint_rows = []
matrix_rows = []

bit_columns = [f"bit_{i}" for i in range(fingerprint_n_bits)]

for row_number, row in enumerate(descriptor_rows, start=1):
    compound_id = clean(row.get(compound_id_col))
    compound_name = clean(row.get(compound_name_col))
    smiles, smiles_source_column = pick_smiles(row)

    fp = calculate_morgan_fingerprint(
        smiles,
        radius=fingerprint_radius,
        n_bits=fingerprint_n_bits,
        use_chirality=fingerprint_use_chirality,
    )

    if fp["fingerprint_status"] != "calculated":
        add_issue(
            "WARNING",
            "fingerprint_calculated",
            compound_id,
            fp.get("fingerprint_message", "Fingerprint calculation did not complete.")
        )

    fingerprint_rows.append({
        "fingerprint_row_number": str(row_number),
        "compound_id": compound_id,
        "compound_name": compound_name,
        "fingerprint_status": fp["fingerprint_status"],
        "fingerprint_message": fp["fingerprint_message"],
        "fingerprint_method": "morgan",
        "fingerprint_radius": str(fingerprint_radius),
        "fingerprint_n_bits": str(fingerprint_n_bits),
        "fingerprint_use_chirality": str(fingerprint_use_chirality).upper(),
        "fingerprint_smiles_source_column": smiles_source_column,
        "canonical_smiles_for_fingerprint": fp["canonical_smiles_for_fingerprint"],
        "on_bits": fp["on_bits"],
        "on_bit_count": fp["on_bit_count"],
        "bit_density": fp["bit_density"],
        "inventory_usable": clean(row.get("inventory_usable")),
        "inventory_status": clean(row.get("inventory_status")),
        "source_type": clean(row.get("source_type")),
    })

    matrix_row = {
        "compound_id": compound_id,
        "compound_name": compound_name,
        "fingerprint_status": fp["fingerprint_status"],
    }

    if fp["fingerprint_status"] == "calculated":
        for col, bit in zip(bit_columns, fp["bit_values"]):
            matrix_row[col] = bit
    else:
        for col in bit_columns:
            matrix_row[col] = ""

    matrix_rows.append(matrix_row)

fingerprint_fieldnames = [
    "fingerprint_row_number",
    "compound_id",
    "compound_name",
    "fingerprint_status",
    "fingerprint_message",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "fingerprint_use_chirality",
    "fingerprint_smiles_source_column",
    "canonical_smiles_for_fingerprint",
    "on_bits",
    "on_bit_count",
    "bit_density",
    "inventory_usable",
    "inventory_status",
    "source_type",
]

matrix_fieldnames = ["compound_id", "compound_name", "fingerprint_status"] + bit_columns

calculated_rows = [row for row in fingerprint_rows if row.get("fingerprint_status") == "calculated"]
inventory_usable_calculated = [
    row for row in fingerprint_rows
    if row.get("fingerprint_status") == "calculated"
    and clean(row.get("inventory_usable")).upper() == "TRUE"
]

write_tsv(processed_dir / "compound_fingerprints.tsv", fingerprint_rows, fingerprint_fieldnames)
write_tsv(processed_dir / "compound_fingerprint_matrix.tsv", matrix_rows, matrix_fieldnames)
write_tsv(cached_dir / "compound_fingerprints.tsv", fingerprint_rows, fingerprint_fieldnames)
write_tsv(cached_dir / "compound_fingerprint_matrix.tsv", matrix_rows, matrix_fieldnames)

write_tsv(processed_dir / "compound_fingerprint_issues.csv", issues, ["severity", "check_name", "item", "message"])

bit_density_values = []
on_bit_values = []

for row in calculated_rows:
    try:
        bit_density_values.append(float(row["bit_density"]))
        on_bit_values.append(int(row["on_bit_count"]))
    except Exception:
        pass

def mean(values):
    return sum(values) / len(values) if values else 0.0

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

manifest = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "fingerprint_method": "morgan",
    "fingerprint_radius": fingerprint_radius,
    "fingerprint_n_bits": fingerprint_n_bits,
    "fingerprint_use_chirality": fingerprint_use_chirality,
    "input_file": str(input_path),
    "fingerprint_rows": len(fingerprint_rows),
    "fingerprints_calculated": len(calculated_rows),
    "inventory_usable_fingerprints": len(inventory_usable_calculated),
    "mean_on_bit_count": round(mean(on_bit_values), 4),
    "mean_bit_density": round(mean(bit_density_values), 6),
    "warnings": warning_count,
    "errors": error_count,
}

manifest_rows = []
for key, value in manifest.items():
    manifest_rows.append({"metric": key, "value": value})

write_tsv(processed_dir / "compound_fingerprint_manifest.tsv", manifest_rows, ["metric", "value"])
write_json(processed_dir / "compound_fingerprint_manifest.json", manifest)

preview_fields = [
    "compound_id",
    "compound_name",
    "fingerprint_status",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "on_bit_count",
    "bit_density",
    "inventory_status",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound fingerprints</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound fingerprints</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Fingerprint manifest</h2>
{table_html(manifest_rows, ["metric", "value"])}
<h2>Fingerprint preview</h2>
{table_html(fingerprint_rows, preview_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_fingerprint_report.html").write_text(html, encoding="utf-8")

print("Compound fingerprint calculation complete.")
print("Status:", status)
print("Fingerprint method: Morgan")
print("Fingerprint radius:", fingerprint_radius)
print("Fingerprint bits:", fingerprint_n_bits)
print("Fingerprint rows:", len(fingerprint_rows))
print("Fingerprints calculated:", len(calculated_rows))
print("Inventory-usable fingerprints:", len(inventory_usable_calculated))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/compound_fingerprints/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Compound fingerprint calculation failed. See data/processed/compound_fingerprint_issues.csv")