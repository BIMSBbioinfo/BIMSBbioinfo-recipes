#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

try:
    import yaml
except ModuleNotFoundError:
    yaml = None


TARGET_CONFIG_NAME = "target_lookup.yaml"
ANALOG_CONFIG_NAME = "analog_query.yaml"

STANDARD_ACTIVITY_TYPES = ["IC50", "Ki", "Kd", "EC50", "XC50", "AC50", "Potency"]


def read_inputs(path: str | Path = "input.json") -> dict:
    input_path = Path(path)
    if not input_path.exists():
        return {}

    data = json.loads(input_path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        return {}

    if isinstance(data.get("bindings"), dict):
        data = {**data, **data["bindings"]}

    return data


def unwrap(value, default=None):
    if isinstance(value, dict) and "value" in value:
        value = value.get("value")
    if value is None:
        return default
    if isinstance(value, str) and value.strip() == "":
        return default
    return value


def get(inputs: dict, key: str, default=None):
    for candidate in (key, key.upper(), key.lower()):
        if candidate in inputs:
            return unwrap(inputs[candidate], default)
    return default


def parse_float(inputs: dict, key: str, default: float, errors: list[str]) -> float:
    value = get(inputs, key, default)
    try:
        return float(value)
    except (TypeError, ValueError):
        errors.append(f"{key} must be numeric.")
        return default


def parse_int(inputs: dict, key: str, default: int, errors: list[str]) -> int:
    value = get(inputs, key, default)
    try:
        return int(float(value))
    except (TypeError, ValueError):
        errors.append(f"{key} must be an integer.")
        return default


def parse_bool(inputs: dict, key: str, default: bool, errors: list[str]) -> bool:
    value = get(inputs, key, default)
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y", "on"}:
        return True
    if text in {"0", "false", "no", "n", "off"}:
        return False
    errors.append(f"{key} must be true or false.")
    return default


def yaml_scalar(value):
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    return json.dumps(str(value))


def write_yaml(path: str | Path, data: dict) -> None:
    if yaml is not None:
        Path(path).write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        return

    lines = []

    def emit(obj, indent=0):
        pad = " " * indent
        for key, value in obj.items():
            if isinstance(value, dict):
                lines.append(f"{pad}{key}:")
                emit(value, indent + 2)
            elif isinstance(value, list):
                lines.append(f"{pad}{key}:")
                for item in value:
                    lines.append(f"{pad}  - {yaml_scalar(item)}")
            else:
                lines.append(f"{pad}{key}: {yaml_scalar(value)}")

    emit(data)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_json(path: str | Path, data) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def fail(errors: list[str], warnings: list[str]) -> None:
    log_lines = [
        "Validate Parameters node complete.",
        "Status: FAIL",
        f"Warnings: {len(warnings)}",
        f"Errors: {len(errors)}",
    ]
    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)
    if errors:
        log_lines.append("Error details:")
        log_lines.extend(f"- {error}" for error in errors)
    print("\n".join(log_lines))
    raise SystemExit("Input validation failed.")


def main() -> None:
    inputs = read_inputs()
    warnings = []
    errors = []

    target = str(get(inputs, "TARGET", "")).strip()
    species = str(get(inputs, "SPECIES", "Homo sapiens")).strip()
    mechanism_raw = get(inputs, "MECHANISM", None)
    mechanism = str(mechanism_raw).strip() if mechanism_raw else None

    min_pchembl = parse_float(inputs, "MIN_PCHEMBL", 6.0, errors)
    top_n_table = parse_int(inputs, "TOP_N_TABLE", 25, errors)
    top_n_selectivity = parse_int(inputs, "TOP_N_SELECTIVITY", 40, errors)
    top_n_full = parse_int(inputs, "TOP_N_FULL", 200, errors)

    query_smiles = get(inputs, "QUERY_SMILES", None)
    query_chembl_id = get(inputs, "QUERY_CHEMBL_ID", None)
    query_pubchem_cid = get(inputs, "QUERY_PUBCHEM_CID", None)

    query_smiles = str(query_smiles).strip() if query_smiles else None
    query_chembl_id = str(query_chembl_id).strip() if query_chembl_id else None
    query_pubchem_cid = str(query_pubchem_cid).strip() if query_pubchem_cid else None

    similarity_threshold = parse_float(inputs, "SIMILARITY_THRESHOLD", 0.70, errors)
    max_analogs = parse_int(inputs, "MAX_ANALOGS", 50, errors)
    chembl_limit = parse_int(inputs, "CHEMBL_LIMIT", 80, errors)
    pubchem_limit = parse_int(inputs, "PUBCHEM_LIMIT", 80, errors)
    fetch_pubchem_safety = parse_bool(inputs, "FETCH_PUBCHEM_SAFETY", True, errors)

    compound_queries = {
        key: value
        for key, value in {
            "QUERY_SMILES": query_smiles,
            "QUERY_CHEMBL_ID": query_chembl_id,
            "QUERY_PUBCHEM_CID": query_pubchem_cid,
        }.items()
        if value
    }

    if not target and not compound_queries:
        errors.append("Provide TARGET or one compound query: QUERY_SMILES, QUERY_CHEMBL_ID, or QUERY_PUBCHEM_CID.")
    if len(compound_queries) > 1:
        errors.append("Provide only one compound query among QUERY_SMILES, QUERY_CHEMBL_ID, and QUERY_PUBCHEM_CID.")
    if not species:
        errors.append("SPECIES cannot be empty.")
    if min_pchembl <= 0:
        errors.append("MIN_PCHEMBL must be positive.")
    if top_n_table <= 0:
        errors.append("TOP_N_TABLE must be positive.")
    if top_n_selectivity <= 0:
        errors.append("TOP_N_SELECTIVITY must be positive.")
    if top_n_full <= 0:
        errors.append("TOP_N_FULL must be positive.")
    if not 0 < similarity_threshold <= 1:
        errors.append("SIMILARITY_THRESHOLD must be in the interval (0, 1].")
    if max_analogs <= 0:
        errors.append("MAX_ANALOGS must be positive.")
    if chembl_limit <= 0:
        errors.append("CHEMBL_LIMIT must be positive.")
    if pubchem_limit <= 0:
        errors.append("PUBCHEM_LIMIT must be positive.")

    if query_pubchem_cid:
        try:
            query_pubchem_cid_value = int(float(query_pubchem_cid))
            if query_pubchem_cid_value <= 0:
                errors.append("QUERY_PUBCHEM_CID must be a positive integer.")
        except ValueError:
            errors.append("QUERY_PUBCHEM_CID must be a positive integer.")
            query_pubchem_cid_value = None
    else:
        query_pubchem_cid_value = None

    if target and compound_queries:
        warnings.append("An explicit compound query was provided; analog discovery will use it instead of the top ranked target compound.")
    if not target and compound_queries:
        warnings.append("No target query was provided; target-compound ranking should be skipped.")
    if not mechanism:
        warnings.append("No mechanism term was provided; mechanism evidence will not affect ranking.")

    if errors:
        fail(errors, warnings)

    run_target_ranking = bool(target)
    explicit_compound_query = bool(compound_queries)

    target_config = {
        "target": target,
        "species": species,
        "mechanism": mechanism,
        "chembl": {
            "api_base": "https://www.ebi.ac.uk/chembl/api/data",
            "assay_type": "B",
            "min_confidence": 9,
            "target_type": "SINGLE PROTEIN",
            "min_pchembl": min_pchembl,
            "standard_types": STANDARD_ACTIVITY_TYPES,
        },
        "ranking": {
            "top_n_table": top_n_table,
            "top_n_selectivity": top_n_selectivity,
            "top_n_full": top_n_full,
        },
        "paths": {
            "output_dir": "runs/target_lookup/outputs",
            "figures_dir": "runs/target_lookup/figures",
            "cache_dir": "shared/cache",
        },
    }

    analog_config = {
        "from_task1": not explicit_compound_query,
        "task1_ranked": "runs/target_lookup/outputs/ranked_compounds.tsv",
        "fallback_chembl_id": None,
        "similarity_threshold": similarity_threshold,
        "max_results": max_analogs,
        "candidate_pool": {
            "chembl_limit": chembl_limit,
            "pubchem_limit": pubchem_limit,
        },
        "paths": {
            "output_dir": "runs/target_lookup/outputs",
            "figures_dir": "runs/target_lookup/figures",
            "cache_dir": "shared/cache",
            "query_json": "runs/target_lookup/outputs/query_compound.json",
        },
    }

    if query_smiles:
        analog_config["smiles"] = query_smiles
    if query_chembl_id:
        analog_config["chembl_id"] = query_chembl_id
    if query_pubchem_cid_value:
        analog_config["pubchem_cid"] = query_pubchem_cid_value

    write_yaml(TARGET_CONFIG_NAME, target_config)
    write_yaml(ANALOG_CONFIG_NAME, analog_config)

    resolved = {
        "target": target,
        "species": species,
        "mechanism": mechanism,
        "run_target_ranking": run_target_ranking,
        "explicit_compound_query": explicit_compound_query,
        "compound_query_type": next(iter(compound_queries.keys()), None),
        "min_pchembl": min_pchembl,
        "top_n_table": top_n_table,
        "top_n_selectivity": top_n_selectivity,
        "top_n_full": top_n_full,
        "similarity_threshold": similarity_threshold,
        "max_analogs": max_analogs,
        "chembl_limit": chembl_limit,
        "pubchem_limit": pubchem_limit,
        "fallback_chembl_id": None,
        "fetch_pubchem_safety": fetch_pubchem_safety,
        "target_config": TARGET_CONFIG_NAME,
        "analog_config": ANALOG_CONFIG_NAME,
    }
    write_json("resolved_parameters.json", resolved)

    analog_query_mode = "explicit compound" if explicit_compound_query else "top ranked target compound"

    Path("execution_plan.md").write_text(
        "\n".join(
            [
                "# Target ChEMBL Lookup Execution Plan",
                "",
                f"- Target ranking enabled: {run_target_ranking}",
                f"- Target: {target or 'none'}",
                f"- Species: {species}",
                f"- Mechanism hint: {mechanism or 'none'}",
                f"- Minimum pChEMBL: {min_pchembl}",
                f"- Full ranked compound limit: {top_n_full}",
                f"- Analog query mode: {analog_query_mode}",
                f"- Analog similarity threshold: {similarity_threshold}",
                f"- Max analogs: {max_analogs}",
                f"- PubChem safety enabled: {fetch_pubchem_safety}",
                f"- Fallback ChEMBL ID: none",
                "",
            ]
        ),
        encoding="utf-8",
    )

    log_lines = [
        "Validate Parameters node complete.",
        "Status: PASS",
        f"Target queries: {1 if target else 0}",
        f"Target: {target or 'none'}",
        f"Species: {species}",
        f"Desired mechanism: {mechanism or 'none'}",
        f"Target ranking enabled: {run_target_ranking}",
        f"Explicit compound query: {explicit_compound_query}",
        f"Compound query type: {resolved['compound_query_type'] or 'none'}",
        f"Minimum pChEMBL: {min_pchembl}",
        f"Activity type filters: {len(STANDARD_ACTIVITY_TYPES)}",
        f"Ranking table size: {top_n_table}",
        f"Selectivity query size: {top_n_selectivity}",
        f"Full ranked output limit: {top_n_full}",
        f"Analog query mode: {analog_query_mode}",
        f"Analog similarity threshold: {similarity_threshold}",
        f"Max analogs: {max_analogs}",
        f"ChEMBL candidate limit: {chembl_limit}",
        f"PubChem candidate limit: {pubchem_limit}",
        f"PubChem safety enabled: {fetch_pubchem_safety}",
        "Fallback ChEMBL ID: none",
        f"Warnings: {len(warnings)}",
        "Errors: 0",
        f"Outputs written: {TARGET_CONFIG_NAME}, {ANALOG_CONFIG_NAME}, resolved_parameters.json, execution_plan.md.",
    ]

    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)

    print("\n".join(log_lines))


if __name__ == "__main__":
    main()