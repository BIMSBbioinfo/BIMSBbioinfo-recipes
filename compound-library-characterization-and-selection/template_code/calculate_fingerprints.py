#!/usr/bin/env python3
# language: python

import csv
import json
import re
from pathlib import Path

node_version = "apply_optional_selection_constraints_v1.2"

processed_dir = Path("data/processed")
outputs_dir = Path("outputs")

processed_dir.mkdir(parents=True, exist_ok=True)
outputs_dir.mkdir(parents=True, exist_ok=True)

try:
    from rdkit import Chem, RDLogger, rdBase

    RDLogger.DisableLog("rdApp.warning")
    rdBase.DisableLog("rdApp.warning")
    rdkit_available = True
except Exception:
    Chem = None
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


def int_value(x, default=0):
    try:
        if is_blank(x):
            return default
        return int(float(clean(x)))
    except Exception:
        return default


def number_value(x):
    try:
        if is_blank(x):
            return None
        return float(clean(x))
    except Exception:
        return None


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


def norm_key(x):
    x = clean(x).lower()
    x = re.sub(r"[^a-z0-9]+", "_", x)
    return x.strip("_")


def norm_row(row):
    return {norm_key(k): clean(v) for k, v in row.items()}


def first_value(row_norm, keys, default=""):
    for key in keys:
        key_norm = norm_key(key)
        if key_norm in row_norm and not is_blank(row_norm[key_norm]):
            return row_norm[key_norm]
    return default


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
        row_norm = norm_row(row)
        key = first_value(row_norm, ["parameter", "key", "name"])
        value = first_value(row_norm, ["value", "setting"])
        if key:
            out[key] = value
    return out


def get_setting(config, params, keys, default=""):
    if isinstance(keys, str):
        keys = [keys]

    for key in keys:
        value = read_input_value(config, key, "")
        if not is_blank(value):
            return value

    for key in keys:
        if key in params and not is_blank(params[key]):
            return clean(params[key])

    return default


def choose_existing_path(candidates):
    for path in candidates:
        if path and Path(path).exists():
            return Path(path)
    return None


def split_values(x):
    return [clean(v).lower() for v in re.split(r"[;,]", clean(x)) if not is_blank(v)]


def compare_value(observed_raw, operator, threshold_raw):
    operator = clean(operator).lower()
    observed_text = clean(observed_raw)
    threshold_text = clean(threshold_raw)

    if operator in {">=", ">", "<=", "<"}:
        observed = number_value(observed_raw)
        threshold = number_value(threshold_raw)
        if observed is None or threshold is None:
            return None, "numeric comparison requires numeric observed and threshold values"
        if operator == ">=":
            return observed >= threshold, ""
        if operator == ">":
            return observed > threshold, ""
        if operator == "<=":
            return observed <= threshold, ""
        if operator == "<":
            return observed < threshold, ""

    if operator in {"=", "==", "equals"}:
        observed_num = number_value(observed_raw)
        threshold_num = number_value(threshold_raw)
        if observed_num is not None and threshold_num is not None:
            return observed_num == threshold_num, ""
        return observed_text.lower() == threshold_text.lower(), ""

    if operator in {"!=", "not_equals"}:
        return observed_text.lower() != threshold_text.lower(), ""

    if operator in {"in", "one_of"}:
        allowed = split_values(threshold_raw)
        if not allowed:
            return None, "in comparison has no allowed values"
        return observed_text.lower() in allowed, ""

    if operator in {"not_in", "not_one_of"}:
        blocked = split_values(threshold_raw)
        if not blocked:
            return None, "not_in comparison has no blocked values"
        return observed_text.lower() not in blocked, ""

    return None, f"unsupported operator: {operator}"


def standardize_constraints(rows):
    standardized = []

    for i, row in enumerate(rows, start=1):
        row_norm = norm_row(row)

        enabled_raw = first_value(row_norm, ["enabled", "active", "include", "use"], "TRUE")
        if not bool_value(enabled_raw, True):
            continue

        name = first_value(
            row_norm,
            ["constraint_name", "constraint_id", "rule_id", "name", "parameter"],
            f"constraint_{i}"
        )
        field = first_value(
            row_norm,
            ["field", "descriptor", "property", "property_name", "column", "column_name", "variable"],
            ""
        )

        required_raw = first_value(row_norm, ["required", "is_required", "hard_filter", "mandatory", "exclude_on_fail"], "")
        type_raw = first_value(row_norm, ["constraint_type", "type"], "")

        if not is_blank(required_raw):
            required = bool_value(required_raw, True)
        elif clean(type_raw).lower() in {"optional", "soft", "warning", "flag"}:
            required = False
        else:
            required = True

        if is_blank(field):
            add_issue("WARNING", "constraint_field_present", name, "Constraint row has no field/property column and was skipped.")
            continue

        operator = first_value(row_norm, ["operator", "op", "comparison"], "")
        value = first_value(row_norm, ["value", "threshold", "cutoff"], "")

        added = False

        if not is_blank(operator) and not is_blank(value):
            standardized.append({
                "constraint_name": name,
                "field": field,
                "operator": operator,
                "value": value,
                "required": required,
                "source_row": str(i),
            })
            added = True

        min_value = first_value(row_norm, ["min", "minimum", "min_value", "lower", "lower_bound"], "")
        max_value = first_value(row_norm, ["max", "maximum", "max_value", "upper", "upper_bound"], "")
        allowed_values = first_value(row_norm, ["allowed_value", "allowed_values", "allowed", "values"], "")

        if not is_blank(min_value):
            standardized.append({
                "constraint_name": name + "_minimum",
                "field": field,
                "operator": ">=",
                "value": min_value,
                "required": required,
                "source_row": str(i),
            })
            added = True

        if not is_blank(max_value):
            standardized.append({
                "constraint_name": name + "_maximum",
                "field": field,
                "operator": "<=",
                "value": max_value,
                "required": required,
                "source_row": str(i),
            })
            added = True

        if not is_blank(allowed_values):
            standardized.append({
                "constraint_name": name + "_allowed_values",
                "field": field,
                "operator": "in",
                "value": allowed_values,
                "required": required,
                "source_row": str(i),
            })
            added = True

        if not added:
            add_issue(
                "WARNING",
                "constraint_rule_interpretable",
                name,
                "Constraint row did not contain operator/value or min/max/allowed-values information and was skipped."
            )

    return standardized


def standardize_substructure_filters(rows):
    filters = []

    if not rdkit_available:
        if rows:
            add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required to apply SMARTS substructure filters.")
        return filters

    for i, row in enumerate(rows, start=1):
        row_norm = norm_row(row)

        enabled_raw = first_value(row_norm, ["enabled", "active", "include", "use"], "TRUE")
        if not bool_value(enabled_raw, True):
            continue

        name = first_value(row_norm, ["filter_name", "filter_id", "rule_id", "name"], f"substructure_filter_{i}")
        smarts = first_value(row_norm, ["smarts", "smart", "pattern", "substructure_smarts"], "")
        action = first_value(row_norm, ["action", "filter_action", "decision"], "")

        required_raw = first_value(row_norm, ["required", "is_required", "hard_filter", "exclude_on_match"], "")
        if not is_blank(required_raw):
            required = bool_value(required_raw, True)
        else:
            required = True

        exclude_raw = first_value(row_norm, ["exclude_if_present", "exclude_on_match", "hard_exclude"], "")
        if not is_blank(exclude_raw):
            exclude_if_present = bool_value(exclude_raw, True)
        elif "flag" in clean(action).lower() or "warn" in clean(action).lower():
            exclude_if_present = False
        else:
            exclude_if_present = True

        if is_blank(smarts):
            add_issue("WARNING", "substructure_smarts_present", name, "Substructure-filter row has no SMARTS and was skipped.")
            continue

        query = Chem.MolFromSmarts(smarts)
        if query is None:
            add_issue("ERROR", "substructure_smarts_valid", name, f"Invalid SMARTS pattern: {smarts}")
            continue

        filters.append({
            "filter_name": name,
            "smarts": smarts,
            "required": required,
            "exclude_if_present": exclude_if_present,
            "action": "exclude_if_present" if exclude_if_present else "flag_if_present",
            "source_row": str(i),
            "query": query,
        })

    return filters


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


if not Path("input.json").exists():
    raise SystemExit("input.json was not found.")

with Path("input.json").open("r", encoding="utf-8") as handle:
    config = json.load(handle)

params = {}
selection_parameter_path = get_setting(
    config,
    params,
    ["SELECTION_PARAMETERS_FILE", "SECTION_PARAMETERS_FILE"],
    "input/selection_parameters.tsv"
)

if Path(selection_parameter_path).exists():
    params.update(load_parameters(selection_parameter_path))

effective_parameter_path = processed_dir / "compound_library_effective_parameters.tsv"
if effective_parameter_path.exists():
    params.update(load_parameters(effective_parameter_path))

compound_id_col = get_setting(config, params, "COMPOUND_ID_COLUMN", "compound_id")
compound_name_col = get_setting(config, params, "COMPOUND_NAME_COLUMN", "compound_name")
inventory_status_col = get_setting(config, params, "INVENTORY_STATUS_COLUMN", "inventory_status")
desired_subset_size = int_value(get_setting(config, params, "DESIRED_SUBSET_SIZE", "0"), 0)

constraints_file = get_setting(config, params, "SELECTION_CONSTRAINTS_FILE", "input/selection_constraints.tsv")
substructure_filters_file = get_setting(config, params, "SUBSTRUCTURE_FILTERS_FILE", "input/substructure_filters.tsv")

descriptor_path = processed_dir / "compound_molecular_descriptors.tsv"
fingerprint_path = processed_dir / "compound_fingerprints.tsv"

constraint_path = choose_existing_path([
    processed_dir / "selection_constraints_validated.tsv",
    constraints_file,
])

substructure_path = choose_existing_path([
    processed_dir / "substructure_filters_validated.tsv",
    substructure_filters_file,
])

if not descriptor_path.exists():
    add_issue("ERROR", "descriptor_table_available", str(descriptor_path), "Run Calculate Molecular Descriptors before this node.")

if not fingerprint_path.exists():
    add_issue("ERROR", "fingerprint_table_available", str(fingerprint_path), "Run Calculate Fingerprints before this node.")

if not rdkit_available:
    add_issue("ERROR", "rdkit_available", "python_environment", "RDKit is required for SMARTS substructure filtering.")

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_selection_constraint_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Selection-constraint application failed before reading inputs.")

descriptor_rows = read_tsv(descriptor_path)
fingerprint_rows = read_tsv(fingerprint_path)

if not descriptor_rows:
    add_issue("ERROR", "descriptor_table_nonempty", str(descriptor_path), "Descriptor table is empty.")

required_descriptor_cols = [compound_id_col, compound_name_col, "descriptor_status"]

if descriptor_rows:
    missing_cols = [col for col in required_descriptor_cols if col not in descriptor_rows[0]]
    if missing_cols:
        add_issue("ERROR", "descriptor_required_columns", str(descriptor_path), "Missing columns: " + ", ".join(missing_cols))

if any(issue["severity"] == "ERROR" for issue in issues):
    write_tsv(processed_dir / "compound_selection_constraint_issues.csv", issues, ["severity", "check_name", "item", "message"])
    raise SystemExit("Selection-constraint application failed because required descriptor columns are missing.")

fingerprint_by_id = {clean(row.get(compound_id_col)): row for row in fingerprint_rows}

compound_rows = []
for row in descriptor_rows:
    compound_id = clean(row.get(compound_id_col))
    out = dict(row)
    fp = fingerprint_by_id.get(compound_id, {})
    for col in ["fingerprint_status", "on_bit_count", "bit_density"]:
        if col not in out or is_blank(out.get(col)):
            out[col] = clean(fp.get(col))
    compound_rows.append(out)

constraint_rows_raw = read_tsv(constraint_path) if constraint_path is not None else []
substructure_rows_raw = read_tsv(substructure_path) if substructure_path is not None else []

active_constraints = standardize_constraints(constraint_rows_raw)
active_filters = standardize_substructure_filters(substructure_rows_raw)

constraint_audit = []
detail_audit = []
substructure_hits = []

eligible_rows = []
excluded_rows = []

for row_index, row in enumerate(compound_rows, start=1):
    compound_id = clean(row.get(compound_id_col))
    compound_name = clean(row.get(compound_name_col))

    fail_reasons = []
    warning_reasons = []
    failed_constraints = []
    passed_constraints = []
    substructure_exclusion_flags = []
    substructure_warning_flags = []

    def record_detail(name, rule_type, field, operator, threshold, observed, required, passed, issue=""):
        detail_audit.append({
            "compound_id": compound_id,
            "compound_name": compound_name,
            "constraint_name": name,
            "constraint_type": rule_type,
            "field": field,
            "operator": operator,
            "threshold": threshold,
            "observed_value": observed,
            "required": str(required).upper(),
            "pass": str(passed).upper() if passed is not None else "UNKNOWN",
            "issue": issue,
        })

    def apply_required_check(name, field, expected="TRUE"):
        observed = clean(row.get(field))
        passed = observed.upper() == expected.upper()
        record_detail(name, "system_required", field, "==", expected, observed, True, passed)
        if passed:
            passed_constraints.append(name)
        else:
            failed_constraints.append(name)
            fail_reasons.append(f"{name} failed: {field} observed={observed}")

    if "inventory_usable" in row:
        apply_required_check("inventory_usable", "inventory_usable", "TRUE")
    elif inventory_status_col in row:
        bad_status = clean(row.get(inventory_status_col)).lower() in {
            "depleted", "unavailable", "not_available", "not available", "failed_qc",
            "failed qc", "withdrawn", "retired", "lost", "empty"
        }
        passed = not bad_status
        record_detail(
            "inventory_status_available",
            "system_required",
            inventory_status_col,
            "not_in",
            "depleted;unavailable;failed_qc;withdrawn;retired;lost;empty",
            row.get(inventory_status_col),
            True,
            passed
        )
        if passed:
            passed_constraints.append("inventory_status_available")
        else:
            failed_constraints.append("inventory_status_available")
            fail_reasons.append(f"Inventory status is {clean(row.get(inventory_status_col))}")
    else:
        warning_reasons.append("No inventory status field found; physical availability could not be checked.")

    apply_required_check("descriptor_status_calculated", "descriptor_status", "calculated")
    apply_required_check("fingerprint_status_calculated", "fingerprint_status", "calculated")

    for constraint in active_constraints:
        field = constraint["field"]
        name = constraint["constraint_name"]
        operator = constraint["operator"]
        threshold = constraint["value"]
        required = constraint["required"]

        if field not in row:
            issue = f"Field {field} is not present in compound descriptor table."
            record_detail(name, "configured_constraint", field, operator, threshold, "", required, None, issue)
            if required:
                failed_constraints.append(name)
                fail_reasons.append(issue)
            else:
                warning_reasons.append(issue)
            continue

        observed = clean(row.get(field))
        passed, issue = compare_value(observed, operator, threshold)

        record_detail(name, "configured_constraint", field, operator, threshold, observed, required, passed, issue)

        if passed is True:
            passed_constraints.append(name)
        elif required:
            failed_constraints.append(name)
            fail_reasons.append(f"{name} failed: {field} {operator} {threshold} observed={observed}")
        else:
            warning_reasons.append(f"{name} warning: {field} {operator} {threshold} observed={observed}")

    smiles, smiles_source = pick_smiles(row)
    mol = Chem.MolFromSmiles(smiles) if rdkit_available and not is_blank(smiles) else None

    for filt in active_filters:
        present = False
        issue = ""

        if mol is None:
            issue = "Compound SMILES could not be parsed for SMARTS filtering."
        else:
            present = bool(mol.HasSubstructMatch(filt["query"]))

        substructure_hits.append({
            "compound_id": compound_id,
            "compound_name": compound_name,
            "filter_name": filt["filter_name"],
            "smarts": filt["smarts"],
            "action": filt["action"],
            "required": str(filt["required"]).upper(),
            "present": str(present).upper(),
            "smiles_source": smiles_source,
            "issue": issue,
        })

        if issue:
            if filt["required"]:
                failed_constraints.append(filt["filter_name"])
                fail_reasons.append(issue)
            else:
                warning_reasons.append(issue)
            continue

        if present and filt["exclude_if_present"]:
            substructure_exclusion_flags.append(filt["filter_name"])
            failed_constraints.append(filt["filter_name"])
            fail_reasons.append(f"Substructure exclusion hit: {filt['filter_name']}")
        elif present:
            substructure_warning_flags.append(filt["filter_name"])
            warning_reasons.append(f"Substructure warning hit: {filt['filter_name']}")

    out = dict(row)
    out.update({
        "constraint_status": "pass" if not fail_reasons else "fail",
        "constraint_warning": str(bool(warning_reasons)).upper(),
        "constraint_pass_count": str(len(set(passed_constraints))),
        "constraint_fail_count": str(len(set(failed_constraints))),
        "constraint_fail_reasons": "; ".join(dict.fromkeys(fail_reasons)),
        "constraint_warning_reasons": "; ".join(dict.fromkeys(warning_reasons)),
        "substructure_exclusion_flags": ";".join(dict.fromkeys(substructure_exclusion_flags)),
        "substructure_warning_flags": ";".join(dict.fromkeys(substructure_warning_flags)),
    })

    constraint_audit.append(out)

    if out["constraint_status"] == "pass":
        eligible_rows.append(out)
    else:
        excluded_rows.append(out)

if not eligible_rows:
    add_issue("ERROR", "eligible_compounds_available", "constraint_filtered_compound_library.tsv", "No compounds passed selection constraints.")

if desired_subset_size > 0 and len(eligible_rows) < desired_subset_size:
    add_issue(
        "WARNING",
        "eligible_count_vs_desired_subset_size",
        "constraint_filtered_compound_library.tsv",
        f"Only {len(eligible_rows)} compounds passed constraints, fewer than desired subset size {desired_subset_size}."
    )

fieldnames = list(dict.fromkeys(
    list(compound_rows[0].keys()) +
    [
        "constraint_status",
        "constraint_warning",
        "constraint_pass_count",
        "constraint_fail_count",
        "constraint_fail_reasons",
        "constraint_warning_reasons",
        "substructure_exclusion_flags",
        "substructure_warning_flags",
    ]
))

detail_fields = [
    "compound_id",
    "compound_name",
    "constraint_name",
    "constraint_type",
    "field",
    "operator",
    "threshold",
    "observed_value",
    "required",
    "pass",
    "issue",
]

substructure_fields = [
    "compound_id",
    "compound_name",
    "filter_name",
    "smarts",
    "action",
    "required",
    "present",
    "smiles_source",
    "issue",
]

write_tsv(processed_dir / "compound_constraint_audit.tsv", constraint_audit, fieldnames)
write_tsv(processed_dir / "compound_constraint_detail_audit.tsv", detail_audit, detail_fields)
write_tsv(processed_dir / "compound_substructure_filter_hits.tsv", substructure_hits, substructure_fields)
write_tsv(processed_dir / "constraint_filtered_compound_library.tsv", eligible_rows, fieldnames)
write_tsv(processed_dir / "constraint_excluded_compounds.tsv", excluded_rows, fieldnames)
write_tsv(processed_dir / "compound_selection_constraint_issues.csv", issues, ["severity", "check_name", "item", "message"])

error_count = sum(1 for issue in issues if issue["severity"] == "ERROR")
warning_count = sum(1 for issue in issues if issue["severity"] == "WARNING")
status = "FAIL" if error_count else ("WARNING" if warning_count else "PASS")

summary = {
    "status": status,
    "node_version": node_version,
    "rdkit_available": rdkit_available,
    "input_compounds": len(compound_rows),
    "configured_constraints": len(active_constraints),
    "substructure_filters": len(active_filters),
    "constraint_detail_rows": len(detail_audit),
    "substructure_filter_rows": len(substructure_hits),
    "eligible_compounds": len(eligible_rows),
    "excluded_compounds": len(excluded_rows),
    "warning_compounds": sum(1 for row in constraint_audit if row.get("constraint_warning") == "TRUE"),
    "desired_subset_size": desired_subset_size,
    "warnings": warning_count,
    "errors": error_count,
}

summary_rows = [{"metric": key, "value": value} for key, value in summary.items()]

write_tsv(processed_dir / "compound_selection_constraint_summary.tsv", summary_rows, ["metric", "value"])
write_json(processed_dir / "compound_selection_constraint_summary.json", summary)

preview_fields = [
    "compound_id",
    "compound_name",
    "constraint_status",
    "constraint_warning",
    "constraint_fail_reasons",
    "substructure_exclusion_flags",
    "molecular_weight",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "inventory_status",
]

preview_fields = [field for field in preview_fields if field in fieldnames]

html = f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Compound selection constraints</title>
<style>
body{{font-family:Arial,sans-serif;margin:28px;line-height:1.4;color:#111827}}
table{{border-collapse:collapse;width:100%;margin-top:12px}}
th,td{{border:1px solid #ddd;padding:6px;text-align:left;vertical-align:top;font-size:13px}}
th{{background:#f3f4f6}}
code{{background:#f3f4f6;padding:1px 4px}}
</style>
</head>
<body>
<h1>Compound selection constraints</h1>
<p>Status: <strong>{html_escape(status)}</strong></p>
<h2>Summary</h2>
{table_html(summary_rows, ["metric", "value"])}
<h2>Constraint audit preview</h2>
{table_html(constraint_audit, preview_fields)}
<h2>Constraint detail preview</h2>
{table_html(detail_audit, detail_fields)}
<h2>Substructure filter preview</h2>
{table_html(substructure_hits, substructure_fields)}
<h2>Issues</h2>
{table_html(issues, ["severity", "check_name", "item", "message"])}
</body>
</html>
"""

(outputs_dir / "compound_selection_constraint_report.html").write_text(html, encoding="utf-8")

print("Selection-constraint application complete.")
print("Status:", status)
print("Input compounds:", len(compound_rows))
print("Configured constraints:", len(active_constraints))
print("Substructure filters:", len(active_filters))
print("Eligible compounds:", len(eligible_rows))
print("Excluded compounds:", len(excluded_rows))
print("Warnings:", warning_count)
print("Errors:", error_count)
print("Outputs written to data/processed/ and outputs/.")

if status == "FAIL":
    raise SystemExit("Selection-constraint application failed. See data/processed/compound_selection_constraint_issues.csv")