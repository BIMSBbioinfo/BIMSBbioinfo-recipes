#!/usr/bin/env python3
# language: python

import csv
import hashlib
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

node_version = "resolve_and_standardize_analog_structures_v1.2"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")
cached_dir = Path("data/cached/analog_structures")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)
cached_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")
    rdkit_available = True
except Exception:
    Chem = None
    Crippen = None
    Descriptors = None
    QED = None
    rdMolDescriptors = None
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


def number_string(x, digits=4):
    try:
        return f"{float(x):.{digits}f}"
    except Exception:
        return ""


def int_string(x):
    try:
        return str(int(x))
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


def split_ids(value):
    value = clean(value)
    if is_blank(value):
        return []
    for sep in [";", "|", ","]:
        value = value.replace(sep, " ")
    return [x.strip() for x in value.split() if x.strip()]


def unique_preserve(values):
    out = []
    seen = set()
    for value in values:
        key = clean(value)
        if key and key not in seen:
            out.append(key)
            seen.add(key)
    return out


def smiles_hash(smiles):
    return "SMILES_SHA256_" + hashlib.sha256(clean(smiles).encode("utf-8")).hexdigest()[:24]


def record_get_case_insensitive(record, *keys):
    lower = {clean(k).lower(): v for k, v in record.items()}
    for key in keys:
        value = lower.get(clean(key).lower())
        if not is_blank(value):
            return clean(value)
    return ""


def fetch_json(url, timeout=30):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "compound-similarity-analog-discovery-workflow/1.0",
            "Accept": "application/json",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def pubchem_fetch_by_cid(cid):
    fields = [
        "SMILES",
        "ConnectivitySMILES",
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
        "Title",
        "InChIKey",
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
    return {
        "fetch_source": "pubchem",
        "fetch_url": url,
        "fetched_smiles": first_nonblank(
            record_get_case_insensitive(rec, "SMILES"),
            record_get_case_insensitive(rec, "ConnectivitySMILES"),
            record_get_case_insensitive(rec, "IsomericSMILES"),
            record_get_case_insensitive(rec, "CanonicalSMILES"),
        ),
        "fetched_name": first_nonblank(
            record_get_case_insensitive(rec, "Title"),
            record_get_case_insensitive(rec, "IUPACName"),
        ),
        "fetched_formula": record_get_case_insensitive(rec, "MolecularFormula"),
        "fetched_molecular_weight": record_get_case_insensitive(rec, "MolecularWeight"),
        "fetched_clogp": record_get_case_insensitive(rec, "XLogP"),
        "fetched_tpsa": record_get_case_insensitive(rec, "TPSA"),
        "fetched_hbd": record_get_case_insensitive(rec, "HBondDonorCount"),
        "fetched_hba": record_get_case_insensitive(rec, "HBondAcceptorCount"),
        "fetched_rotatable_bonds": record_get_case_insensitive(rec, "RotatableBondCount"),
        "fetched_heavy_atom_count": record_get_case_insensitive(rec, "HeavyAtomCount"),
        "fetched_formal_charge": record_get_case_insensitive(rec, "Charge"),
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
        "fetched_name": clean(data.get("pref_name")),
        "fetched_molecule_type": clean(data.get("molecule_type")),
        "fetched_max_phase": clean(data.get("max_phase")),
        "fetched_formula": clean(props.get("full_molformula")),
        "fetched_molecular_weight": clean(props.get("full_mwt")),
        "fetched_clogp": clean(props.get("alogp")),
        "fetched_tpsa": clean(props.get("psa")),
        "fetched_hbd": clean(props.get("hbd")),
        "fetched_hba": clean(props.get("hba")),
        "fetched_rotatable_bonds": clean(props.get("rtb")),
        "fetched_heavy_atom_count": clean(props.get("heavy_atoms")),
        "fetched_formal_charge": clean(props.get("formal_charge")),
    }


def choose_largest_fragment(mol):
    if rdMolStandardize is None or not hasattr(rdMolStandardize, "LargestFragmentChooser"):
        return mol
    chooser = rdMolStandardize.LargestFragmentChooser()
    choose_fun = getattr(chooser, "choose", None) or getattr(chooser, "Choose", None)
    return choose_fun(mol) if choose_fun is not None else mol


def uncharge_molecule(mol):
    if rdMolStandardize is None or not hasattr(rdMolStandardize, "Uncharger"):
        return mol
    uncharger = rdMolStandardize.Uncharger()
    uncharge_fun = getattr(uncharger, "uncharge", None) or getattr(uncharger, "Uncharge", None)
    return uncharge_fun(mol) if uncharge_fun is not None else mol


def mol_to_inchi_values(mol):
    try:
        blocker = rdBase.BlockLogs() if rdBase is not None and hasattr(rdBase, "BlockLogs") else None
        inchi = Chem.MolToInchi(mol)
        inchikey = Chem.MolToInchiKey(mol)
        if blocker is not None:
            del blocker
        return inchi, inchikey, ""
    except Exception as exc:
        return "", "", str(exc)


def standardize_smiles(smiles, keep_largest_fragment=True, neutralize_charges=True):
    result = {
        "rdkit_parse_status": "",
        "standardization_status": "",
        "standardization_steps": "",
        "standardization_changed": "",
        "input_canonical_smiles": "",
        "standardized_canonical_smiles": "",
        "standardized_isomeric_smiles": "",
        "standardized_nonisomeric_smiles": "",
        "standardized_inchi": "",
        "standardized_inchikey": "",
        "connectivity_inchikey14": "",
        "deduplication_key": "",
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
        "qed": "",
        "standardization_message": "",
    }

    if not rdkit_available:
        result["rdkit_parse_status"] = "rdkit_not_available"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "RDKit is required for analog standardization."
        return result

    if is_blank(smiles):
        result["rdkit_parse_status"] = "missing_smiles"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "No analog SMILES available."
        return result

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        result["rdkit_parse_status"] = "invalid_smiles"
        result["standardization_status"] = "not_standardized"
        result["standardization_message"] = "RDKit could not parse analog SMILES."
        return result

    input_canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    steps = ["parsed"]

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
            "rdkit_parse_status": "valid",
            "standardization_status": "standardized",
            "standardization_steps": ";".join(steps),
            "standardization_changed": str(input_canonical != standardized_iso).upper(),
            "input_canonical_smiles": input_canonical,
            "standardized_canonical_smiles": standardized_iso,
            "standardized_isomeric_smiles": standardized_iso,
            "standardized_nonisomeric_smiles": standardized_noniso,
            "standardized_inchi": inchi,
            "standardized_inchikey": inchikey,
            "connectivity_inchikey14": inchikey[:14] if inchikey else "",
            "deduplication_key": dedup_key,
            "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
            "molecular_weight": number_string(Descriptors.MolWt(mol)),
            "exact_molecular_weight": number_string(Descriptors.ExactMolWt(mol)),
            "clogp": number_string(Crippen.MolLogP(mol)),
            "tpsa": number_string(rdMolDescriptors.CalcTPSA(mol)),
            "hbd": int_string(rdMolDescriptors.CalcNumHBD(mol)),
            "hba": int_string(rdMolDescriptors.CalcNumHBA(mol)),
            "rotatable_bonds": int_string(rdMolDescriptors.CalcNumRotatableBonds(mol)),
            "ring_count": int_string(rdMolDescriptors.CalcNumRings(mol)),
            "aromatic_ring_count": int_string(rdMolDescriptors.CalcNumAromaticRings(mol)),
            "heavy_atom_count": int_string(mol.GetNumHeavyAtoms()),
            "formal_charge": int_string(Chem.GetFormalCharge(mol)),
            "fraction_csp3": number_string(rdMolDescriptors.CalcFractionCSP3(mol)),
            "qed": number_string(QED.qed(mol)),
            "standardization_message": "" if not inchi_error else "InChI unavailable; canonical SMILES hash used as fallback key.",
        })
        return result

    except Exception as exc:
        result["rdkit_parse_status"] = "valid"
        result["standardization_status"] = "standardization_failed"
        result["standardization_message"] = str(exc)
        return result


candidate_path = processed_dir / "merged_analog_candidates.tsv"
query_path = processed_dir / "standardized_query_structure.tsv"
params_path = processed_dir / "analog_discovery_effective_parameters.tsv"

for required_path, check_name, message in [
    (candidate_path, "merged_candidates_available", "Run Merge and Deduplicate Analog Candidates before this node."),
    (query_path, "standardized_query_available", "Run Standardize Query Structure before this node."),
    (params_path, "effective_parameters_available", "Run Validate Query Compound Input before this node."),
]:
    if not required_path.exists():
        add_issue("ERROR", check_name, str(required_path), message)

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for analog standardization.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog structure standardization failed before reading inputs.")

candidate_rows = read_tsv(candidate_path)
query_rows = read_tsv(query_path)
params = load_parameters(params_path)

if not candidate_rows:
    add_issue("ERROR", "merged_candidates_nonempty", str(candidate_path), "Merged candidate table is empty.")

if len(query_rows) != 1:
    add_issue("ERROR", "one_standardized_query_row", str(query_path), f"Expected one standardized query row; observed {len(query_rows)}.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_csv(processed_dir / "analog_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Analog structure standardization failed after reading inputs.")

query = query_rows[0]
query_inchikey = first_nonblank(query.get("standardized_inchikey"), query.get("rdkit_inchikey"))
query_connectivity = first_nonblank(query.get("connectivity_inchikey14"))

keep_largest_fragment = bool_value(get_param(params, "STANDARDIZE_KEEP_LARGEST_FRAGMENT", "TRUE"), True)
neutralize_charges = bool_value(get_param(params, "STANDARDIZE_NEUTRALIZE_CHARGES", "TRUE"), True)

standardized_rows = []
unstandardized_rows = []
fetch_audit_rows = []
self_match_rows = []

for row in candidate_rows:
    candidate_id = clean(row.get("analog_candidate_id"))
    candidate_name = clean(row.get("analog_pref_name"))

    candidate_smiles = first_nonblank(
        row.get("analog_canonical_smiles"),
        row.get("analog_isomeric_smiles"),
        row.get("standardized_canonical_smiles"),
        row.get("canonical_smiles"),
        row.get("smiles"),
    )

    fetched_annotations = {}
    structure_source = "candidate_smiles" if not is_blank(candidate_smiles) else "none"
    resolution_message = ""

    if is_blank(candidate_smiles):
        pubchem_ids = unique_preserve(
            split_ids(row.get("primary_pubchem_cid")) + split_ids(row.get("analog_pubchem_cids"))
        )
        chembl_ids = unique_preserve(
            split_ids(row.get("primary_chembl_id")) + split_ids(row.get("analog_chembl_ids"))
        )

        fetch_candidates = [("pubchem", x) for x in pubchem_ids] + [("chembl", x.upper()) for x in chembl_ids]

        for source, identifier in fetch_candidates:
            try:
                fetched = pubchem_fetch_by_cid(identifier) if source == "pubchem" else chembl_fetch_by_id(identifier)

                fetch_audit_rows.append({
                    "analog_candidate_id": candidate_id,
                    "analog_pref_name": candidate_name,
                    "source": source,
                    "identifier": identifier,
                    "fetch_status": "success" if not is_blank(fetched.get("fetched_smiles")) else "success_no_smiles",
                    "retrieved_smiles": fetched.get("fetched_smiles", ""),
                    "url": fetched.get("fetch_url", ""),
                    "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "message": "",
                })

                for key, value in fetched.items():
                    if key not in {"fetched_smiles", "fetch_source", "fetch_url"} and not is_blank(value):
                        fetched_annotations[key] = value

                if not is_blank(fetched.get("fetched_smiles")):
                    candidate_smiles = fetched["fetched_smiles"]
                    structure_source = source
                    resolution_message = "Fetched missing analog structure from " + source + "."
                    break

            except Exception as exc:
                fetch_audit_rows.append({
                    "analog_candidate_id": candidate_id,
                    "analog_pref_name": candidate_name,
                    "source": source,
                    "identifier": identifier,
                    "fetch_status": "failed",
                    "retrieved_smiles": "",
                    "url": "",
                    "retrieved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
                    "message": str(exc),
                })

    std = standardize_smiles(
        candidate_smiles,
        keep_largest_fragment=keep_largest_fragment,
        neutralize_charges=neutralize_charges,
    )

    query_match_type = "none"
    is_query_self_match = "FALSE"

    if query_inchikey and clean(std.get("standardized_inchikey")) == query_inchikey:
        query_match_type = "exact_inchikey_match"
        is_query_self_match = "TRUE"
    elif query_connectivity and clean(std.get("connectivity_inchikey14")) == query_connectivity:
        query_match_type = "same_connectivity_inchikey14_match"
        is_query_self_match = "POSSIBLE_CONNECTIVITY_MATCH"

    out = dict(row)
    out.update({
        "analog_resolution_source": structure_source,
        "analog_resolution_message": resolution_message,
        "original_analog_smiles": candidate_smiles,
        "keep_largest_fragment": str(keep_largest_fragment).upper(),
        "neutralize_charges": str(neutralize_charges).upper(),
        "query_match_type": query_match_type,
        "query_match_policy": "remove_exact_and_same_connectivity_query_matches_before_ranking",
        "is_query_self_match_after_standardization": is_query_self_match,
    })
    out.update(fetched_annotations)
    out.update(std)

    if std["standardization_status"] != "standardized":
        add_issue(
            "WARNING",
            "analog_structure_standardized",
            candidate_id,
            std.get("standardization_message", "Analog structure could not be standardized."),
        )
        unstandardized_rows.append(out)
    elif query_match_type != "none":
        self_match_rows.append(out)
    else:
        standardized_rows.append(out)

standardized_rows = sorted(standardized_rows, key=lambda row: clean(row.get("analog_candidate_id")))
unstandardized_rows = sorted(unstandardized_rows, key=lambda row: clean(row.get("analog_candidate_id")))
self_match_rows = sorted(self_match_rows, key=lambda row: clean(row.get("analog_candidate_id")))

if not standardized_rows:
    add_issue("ERROR", "standardized_analogs_available", "standardized_analog_structures.tsv", "No non-query standardized analogs are available.")

base_fields = list(candidate_rows[0].keys()) if candidate_rows else []
extra_fields = [
    "analog_resolution_source",
    "analog_resolution_message",
    "original_analog_smiles",
    "keep_largest_fragment",
    "neutralize_charges",
    "query_match_type",
    "query_match_policy",
    "is_query_self_match_after_standardization",
    "fetched_name",
    "fetched_molecule_type",
    "fetched_max_phase",
    "fetched_formula",
    "fetched_molecular_weight",
    "fetched_clogp",
    "fetched_tpsa",
    "fetched_hbd",
    "fetched_hba",
    "fetched_rotatable_bonds",
    "fetched_heavy_atom_count",
    "fetched_formal_charge",
    "rdkit_parse_status",
    "standardization_status",
    "standardization_steps",
    "standardization_changed",
    "input_canonical_smiles",
    "standardized_canonical_smiles",
    "standardized_isomeric_smiles",
    "standardized_nonisomeric_smiles",
    "standardized_inchi",
    "standardized_inchikey",
    "connectivity_inchikey14",
    "deduplication_key",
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
    "qed",
    "standardization_message",
]
fields = list(dict.fromkeys(base_fields + extra_fields))

fetch_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "source",
    "identifier",
    "fetch_status",
    "retrieved_smiles",
    "url",
    "retrieved_at",
    "message",
]

write_tsv(processed_dir / "standardized_analog_structures.tsv", standardized_rows, fields)
write_tsv(processed_dir / "unstandardized_analog_candidates.tsv", unstandardized_rows, fields)
write_tsv(processed_dir / "analog_self_matches_after_standardization.tsv", self_match_rows, fields)
write_tsv(processed_dir / "analog_structure_fetch_audit.tsv", fetch_audit_rows, fetch_fields)
write_tsv(cached_dir / "standardized_analog_structures.tsv", standardized_rows, fields)
write_csv(processed_dir / "analog_structure_standardization_issues.csv", issues, ["severity", "check_name", "item", "message"])

exact_query_matches_removed = sum(1 for row in self_match_rows if row.get("query_match_type") == "exact_inchikey_match")
same_connectivity_query_matches_removed = sum(1 for row in self_match_rows if row.get("query_match_type") == "same_connectivity_inchikey14_match")

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "input_candidates": len(candidate_rows),
    "standardized_non_query_analogs": len(standardized_rows),
    "unstandardized_candidates": len(unstandardized_rows),
    "query_self_or_connectivity_matches_removed": len(self_match_rows),
    "exact_query_inchikey_matches_removed": exact_query_matches_removed,
    "same_connectivity_query_matches_removed": same_connectivity_query_matches_removed,
    "standardization_changed_analogs": sum(1 for row in standardized_rows if row.get("standardization_changed") == "TRUE"),
    "fetch_attempts_for_missing_structures": len(fetch_audit_rows),
    "fetch_successes_for_missing_structures": sum(1 for row in fetch_audit_rows if row["fetch_status"] == "success"),
    "keep_largest_fragment": keep_largest_fragment,
    "neutralize_charges": neutralize_charges,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]
write_tsv(processed_dir / "analog_structure_standardization_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "analog_structure_standardization_summary.json", summary)

preview_fields = [
    "analog_candidate_id",
    "analog_pref_name",
    "analog_sources",
    "query_match_type",
    "standardization_status",
    "standardization_changed",
    "molecular_weight",
    "clogp",
    "tpsa",
    "qed",
    "standardized_canonical_smiles",
]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Analog structure standardization</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Analog structure standardization</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Standardized non-query analog preview</h2>
{table_html(standardized_rows, preview_fields, max_rows=100)}
<h2>Unstandardized candidates</h2>
{table_html(unstandardized_rows, preview_fields, max_rows=100)}
<h2>Query self/connectivity matches removed</h2>
{table_html(self_match_rows, preview_fields)}
<h2>Fetch audit</h2>
{table_html(fetch_audit_rows, fetch_fields, max_rows=150)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "analog_structure_standardization_report.html").write_text(html, encoding="utf-8")

print("Analog structure standardization complete.")
print("Status:", status)
print("Input candidates:", len(candidate_rows))
print("Standardized non-query analogs:", len(standardized_rows))
print("Unstandardized candidates:", len(unstandardized_rows))
print("Query self/connectivity matches removed:", len(self_match_rows))
print("Exact query InChIKey matches removed:", exact_query_matches_removed)
print("Same-connectivity query matches removed:", same_connectivity_query_matches_removed)
print("Fetch attempts for missing structures:", len(fetch_audit_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/, data/cached/analog_structures/, and outputs/.")

if status == "FAIL":
    raise SystemExit("Analog structure standardization failed. See data/processed/analog_structure_standardization_issues.csv")