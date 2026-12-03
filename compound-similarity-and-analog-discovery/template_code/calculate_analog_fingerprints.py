#!/usr/bin/env python3
# language: python

import csv
import json
from pathlib import Path

node_version = "calculate_analog_fingerprints_v1.0"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_fingerprints")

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


def bool_value(x, default=False):
    if is_blank(x):
        return default
    return clean(x).lower() in {"true", "t", "yes", "y", "1"}


def int_value(x, default):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def number_string(x, digits=6):
    try:
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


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


try:
    from rdkit import Chem, rdBase
    from rdkit.Chem import MACCSkeys, rdFingerprintGenerator

    rdkit_available = True
    rdkit_version = rdBase.rdkitVersion
except Exception:
    Chem = None
    MACCSkeys = None
    rdFingerprintGenerator = None
    rdkit_available = False
    rdkit_version = ""


def load_parameters(path):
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


def make_fingerprint(mol, method, radius, n_bits, use_chirality):
    method_norm = clean(method).lower()

    if method_norm in {"morgan", "ecfp", "ecfp_like"}:
        generator = rdFingerprintGenerator.GetMorganGenerator(
            radius=radius,
            fpSize=n_bits,
            includeChirality=use_chirality,
        )
        return generator.GetFingerprint(mol), "morgan"

    if method_norm in {"rdkit", "topological"}:
        generator = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=n_bits)
        return generator.GetFingerprint(mol), "rdkit"

    if method_norm in {"maccs", "maccskeys", "maccs_keys"}:
        return MACCSkeys.GenMACCSKeys(mol), "maccs"

    raise ValueError(f"Unsupported fingerprint method: {method}")


analog_path = processed_dir / "analog_properties_and_bioactivities.tsv"
fallback_analog_path = processed_dir / "standardized_analog_structures.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

if not analog_path.exists() and fallback_analog_path.exists():
    analog_path = fallback_analog_path

if not analog_path.exists():
    add_issue("ERROR", "analog_structures_available", str(analog_path), "Run Resolve and Standardize Analog Structures before this node.")

if not params_path.exists():
    add_issue("ERROR", "effective_parameters_available", str(params_path), "Run Validate Query Compound Input before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for analog fingerprint calculation.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_fingerprint_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog fingerprint calculation failed before reading inputs.")

analog_rows = read_tsv(analog_path)
params = load_parameters(params_path)

if not analog_rows:
    add_issue("ERROR", "analog_rows_nonempty", str(analog_path), "Analog structure table is empty.")

fingerprint_method = get_param(params, "FINGERPRINT_METHOD", "morgan")
fingerprint_radius = int_value(get_param(params, "FINGERPRINT_RADIUS", "2"), 2)
fingerprint_n_bits = int_value(get_param(params, "FINGERPRINT_N_BITS", "2048"), 2048)
fingerprint_use_chirality = bool_value(get_param(params, "FINGERPRINT_USE_CHIRALITY", "TRUE"), True)

fingerprint_rows = []
bit_rows = []

for row in analog_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    smiles = clean(row.get("standardized_canonical_smiles"))

    if is_blank(smiles):
        add_issue("WARNING", "analog_smiles_available", candidate_id, "No standardized analog SMILES available; fingerprint not calculated.")
        out = dict(row)
        out.update({
            "node_version": node_version,
            "rdkit_version": rdkit_version,
            "fingerprint_method": "",
            "fingerprint_radius": "",
            "fingerprint_n_bits": "",
            "fingerprint_use_chirality": "",
            "fingerprint_status": "missing_smiles",
            "fingerprint_on_bit_count": "",
            "fingerprint_density": "",
            "fingerprint_on_bits": "",
            "fingerprint_bitstring": "",
        })
        fingerprint_rows.append(out)
        continue

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        add_issue("WARNING", "analog_smiles_parseable", candidate_id, "RDKit could not parse standardized analog SMILES; fingerprint not calculated.")
        out = dict(row)
        out.update({
            "node_version": node_version,
            "rdkit_version": rdkit_version,
            "fingerprint_method": "",
            "fingerprint_radius": "",
            "fingerprint_n_bits": "",
            "fingerprint_use_chirality": "",
            "fingerprint_status": "invalid_smiles",
            "fingerprint_on_bit_count": "",
            "fingerprint_density": "",
            "fingerprint_on_bits": "",
            "fingerprint_bitstring": "",
        })
        fingerprint_rows.append(out)
        continue

    try:
        fingerprint, resolved_method = make_fingerprint(
            mol,
            fingerprint_method,
            fingerprint_radius,
            fingerprint_n_bits,
            fingerprint_use_chirality,
        )
        bitstring = fingerprint.ToBitString()
        on_bits = list(fingerprint.GetOnBits())
        actual_n_bits = fingerprint.GetNumBits()

        out = dict(row)
        out.update({
            "node_version": node_version,
            "rdkit_version": rdkit_version,
            "fingerprint_method": resolved_method,
            "fingerprint_radius": fingerprint_radius,
            "fingerprint_n_bits": actual_n_bits,
            "fingerprint_use_chirality": str(fingerprint_use_chirality).upper(),
            "fingerprint_status": "calculated",
            "fingerprint_on_bit_count": len(on_bits),
            "fingerprint_density": number_string(len(on_bits) / actual_n_bits if actual_n_bits else 0),
            "fingerprint_on_bits": ";".join(str(x) for x in on_bits),
            "fingerprint_bitstring": bitstring,
        })
        fingerprint_rows.append(out)

        for bit in on_bits:
            bit_rows.append({
                "analog_candidate_id": candidate_id,
                "analog_pref_name": clean(row.get("analog_pref_name")),
                "fingerprint_method": resolved_method,
                "fingerprint_radius": fingerprint_radius,
                "fingerprint_n_bits": actual_n_bits,
                "fingerprint_use_chirality": str(fingerprint_use_chirality).upper(),
                "bit_index": bit,
            })

    except Exception as exc:
        add_issue("WARNING", "analog_fingerprint_calculated", candidate_id, str(exc))
        out = dict(row)
        out.update({
            "node_version": node_version,
            "rdkit_version": rdkit_version,
            "fingerprint_method": "",
            "fingerprint_radius": "",
            "fingerprint_n_bits": "",
            "fingerprint_use_chirality": "",
            "fingerprint_status": "fingerprint_failed",
            "fingerprint_on_bit_count": "",
            "fingerprint_density": "",
            "fingerprint_on_bits": "",
            "fingerprint_bitstring": "",
        })
        fingerprint_rows.append(out)

calculated_count = sum(1 for row in fingerprint_rows if row.get("fingerprint_status") == "calculated")
if calculated_count == 0:
    add_issue("ERROR", "analog_fingerprints_available", "analog_fingerprints.tsv", "No analog fingerprints were calculated.")

base_fields = list(analog_rows[0].keys()) if analog_rows else []
extra_fields = [
    "node_version",
    "rdkit_version",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "fingerprint_use_chirality",
    "fingerprint_status",
    "fingerprint_on_bit_count",
    "fingerprint_density",
    "fingerprint_on_bits",
    "fingerprint_bitstring",
]
fingerprint_fields = list(dict.fromkeys(base_fields + extra_fields))

bit_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "fingerprint_use_chirality",
    "bit_index",
]

write_tsv(processed_dir / "analog_fingerprints.tsv", fingerprint_rows, fingerprint_fields)
write_tsv(processed_dir / "analog_fingerprint_bits.tsv", bit_rows, bit_fields)
write_tsv(cached_dir / "analog_fingerprints.tsv", fingerprint_rows, fingerprint_fields)
write_tsv(cached_dir / "analog_fingerprint_bits.tsv", bit_rows, bit_fields)

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

write_csv(processed_dir / "analog_fingerprint_issues.csv", issues, ["severity", "check_name", "item", "message"])

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_version": rdkit_version,
    "input_analogs": len(analog_rows),
    "fingerprints_calculated": calculated_count,
    "fingerprint_method": fingerprint_method,
    "fingerprint_radius": fingerprint_radius,
    "fingerprint_n_bits": fingerprint_n_bits,
    "fingerprint_use_chirality": fingerprint_use_chirality,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_fingerprint_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_fingerprint_summary.json", summary)

preview_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "fingerprint_status",
    "fingerprint_method",
    "fingerprint_radius",
    "fingerprint_n_bits",
    "fingerprint_on_bit_count",
    "fingerprint_density",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Analog fingerprints</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Analog fingerprints</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Analog fingerprint preview</h2>
{table_html(fingerprint_rows, preview_fields, max_rows=120)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_fingerprint_report.html").write_text(html, encoding="utf-8")

print("Analog fingerprint calculation complete.")
print("Status:", status)
print("RDKit version:", rdkit_version)
print("Input analogs:", len(analog_rows))
print("Fingerprints calculated:", calculated_count)
print("Fingerprint method:", fingerprint_method)
print("Fingerprint radius:", fingerprint_radius)
print("Fingerprint bits:", fingerprint_n_bits)
print("Use chirality:", str(fingerprint_use_chirality).upper())
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_fingerprints/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog fingerprint calculation failed. See data/processed/analog_fingerprint_issues.csv")