#!/usr/bin/env python3
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

# Advanced settings: fixed defaults of the recipe, not shown in the Data Input node.
# An agent or a developer can change them here; the Data Input holds only what a user must provide.
DEFAULT_SPECIES = "Homo sapiens"
MAX_PROTEINS_BEFORE_WARNING = 10   # many proteins make a long docking run

# Structures
PREFER_PDB = True                  # use an experimental PDB structure before an AlphaFold model
MAX_RESOLUTION = 2.0               # best accepted PDB resolution in Angstrom
ALPHAFOLD_VERSION = "v4"
RECEPTOR_PH = 7.4

# Pockets and docking
POCKET_TOP_N = 5                   # dock the N best P2Rank pockets of each protein
DOCKING_BOX_SIZE = 20.0            # Angstrom, the same on all three axes
GPU_THREADS = 8000                 # GPU threads per docking
PROCS_PER_GPU = 3                  # docking engines at the same time on one GPU
P2RANK_THREADS = 8
P2RANK_MODEL_EXPERIMENTAL = "default"   # P2Rank model for PDB and file structures
P2RANK_MODEL_ALPHAFOLD = "alphafold"    # P2Rank model for AlphaFold structures
DOCKING_SEED = 42
OUTPUT_FORMAT = "atlas"            # PocketVina results folder; the PoseBusters check needs it
POSEBUSTERS = True                 # check the physical validity of the best pose of every molecule
VISUALIZATIONS = False
FORCE_DOCK = False                 # False: a stopped run goes on; a changed molecule list or setting stops with an error

# Residue contacts
CONTACT_CUTOFF_A = 4.5

# NCBI taxonomy IDs of common species; a number in SPECIES is accepted as it is.
TAXONOMY = {
    "homo sapiens": ("Homo sapiens", 9606), "human": ("Homo sapiens", 9606),
    "mus musculus": ("Mus musculus", 10090), "mouse": ("Mus musculus", 10090),
    "rattus norvegicus": ("Rattus norvegicus", 10116), "rat": ("Rattus norvegicus", 10116),
    "drosophila melanogaster": ("Drosophila melanogaster", 7227), "fly": ("Drosophila melanogaster", 7227),
    "danio rerio": ("Danio rerio", 7955), "zebrafish": ("Danio rerio", 7955),
    "caenorhabditis elegans": ("Caenorhabditis elegans", 6239), "worm": ("Caenorhabditis elegans", 6239),
    "saccharomyces cerevisiae": ("Saccharomyces cerevisiae", 4932), "yeast": ("Saccharomyces cerevisiae", 4932),
    "gallus gallus": ("Gallus gallus", 9031), "chicken": ("Gallus gallus", 9031),
    "bos taurus": ("Bos taurus", 9913), "cow": ("Bos taurus", 9913),
    "sus scrofa": ("Sus scrofa", 9823), "pig": ("Sus scrofa", 9823),
    "arabidopsis thaliana": ("Arabidopsis thaliana", 3702),
    "escherichia coli": ("Escherichia coli", 562),
}
UNIPROT_PATTERN = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
PDB_ID_PATTERN = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
STRUCTURE_EXTENSIONS = (".pdb", ".ent", ".cif", ".mmcif", ".pdbqt")
LIST_EXTENSIONS = (".csv", ".tsv", ".txt")

CONFIG_NAME = "docking_config.yaml"
RESOLVED_NAME = "resolved_parameters.json"
PLAN_NAME = "execution_plan.md"
MANIFEST_NAME = "validation_manifest.json"

RUN_DIR = Path("runs/pocketvina_docking")
OUTPUT_DIR = RUN_DIR / "outputs"
FIGURES_DIR = RUN_DIR / "figures"
STRUCTURES_DIR = RUN_DIR / "structures"
RESULTS_DIR = RUN_DIR / "results"
CACHE_DIR = Path("shared/cache")


def read_inputs() -> dict[str, Any]:
    path = Path("input.json")
    if not path.exists():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, dict) and isinstance(data.get("inputs"), dict):
        return data["inputs"]
    return data if isinstance(data, dict) else {}


def input_value(inputs: dict[str, Any], name: str, default: Any = None) -> Any:
    keys = [name, name.upper(), name.lower()]
    for key in keys:
        if key in inputs:
            value = inputs[key]
            if isinstance(value, dict) and "value" in value:
                return value["value"]
            return value
    return default


def is_blank(value: Any) -> bool:
    if value is None:
        return True
    text = str(value).strip()
    return text == "" or text.lower() in {"none", "null", "na", "n/a"}


def optional_text(value: Any) -> str | None:
    if is_blank(value):
        return None
    text = str(value).strip()
    if text.lower() == "auto":
        return None
    return text


def normalize_path_value(value: Any) -> str | None:
    text = optional_text(value)
    if not text:
        return None

    match = re.match(r"^([A-Za-z]):[\\/](.*)$", text)
    if match:
        drive = match.group(1).lower()
        rest = match.group(2).replace("\\", "/")
        return f"/mnt/{drive}/{rest}"

    return text.replace("\\", "/")


def parse_candidates(value: Any) -> list[str]:
    if value is None or is_blank(value):
        return []

    if isinstance(value, list):
        return [str(item).strip() for item in value if str(item).strip()]

    text = str(value).strip()
    parts = re.split(r"[\n,;]+", text)
    return [part.strip() for part in parts if part.strip()]


def yaml_scalar(value: Any) -> str:
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return str(value)
    text = str(value)
    if text == "":
        return '""'
    # Text that YAML would read back as a number, a date or a boolean is quoted, so an identifier such as the
    # PubChem ID 2244 or a PDB ID made of digits stays text.
    if re.match(r"^[A-Za-z0-9_./:+-]+$", text) and not re.match(r"^[0-9+.-]", text) \
            and text.lower() not in {"true", "false", "yes", "no", "on", "off", "null", "y", "n"}:
        return text
    return json.dumps(text)


def yaml_dump(data: Any, indent: int = 0) -> str:
    pad = " " * indent

    if isinstance(data, dict):
        lines = []
        for key, value in data.items():
            if isinstance(value, (dict, list)):
                lines.append(f"{pad}{key}:")
                lines.append(yaml_dump(value, indent + 2))
            else:
                lines.append(f"{pad}{key}: {yaml_scalar(value)}")
        return "\n".join(lines)

    if isinstance(data, list):
        if not data:
            return f"{pad}[]"
        lines = []
        for item in data:
            if isinstance(item, (dict, list)):
                lines.append(f"{pad}-")
                lines.append(yaml_dump(item, indent + 2))
            else:
                lines.append(f"{pad}- {yaml_scalar(item)}")
        return "\n".join(lines)

    return f"{pad}{yaml_scalar(data)}"


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def taxonomy_for(value: str, errors: list[str]) -> tuple[str, int]:
    text = value.strip()
    if text.isdigit() and int(text) > 0:
        return f"taxonomy {text}", int(text)
    hit = TAXONOMY.get(text.lower())
    if hit:
        return hit
    errors.append(f"SPECIES '{text}' is not known; write the species name (for example Homo sapiens) or its NCBI taxonomy ID.")
    return text, 0


def safe_id(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("_") or "protein"


def parse_proteins(value: Any, errors: list[str], warnings: list[str]) -> list[dict[str, Any]]:
    """PROTEINS: gene symbols, protein names or UniProt accessions, PDB IDs, or structure file names, separated by commas."""
    if value is None or is_blank(value):
        return []
    proteins: list[dict[str, Any]] = []
    seen: set[str] = set()
    for item in parse_candidates(value):
        entry: dict[str, Any] = {"id": None, "query": item, "kind": None, "uniprot": None, "pdb_id": None, "structure_file": None}
        path_text = normalize_path_value(item)
        if path_text and Path(path_text).is_file():
            entry.update(kind="file", structure_file=path_text, id=safe_id(Path(path_text).stem))
        elif path_text and path_text.lower().endswith(STRUCTURE_EXTENSIONS):
            errors.append(f"PROTEINS: structure file not found: {path_text}")
            continue
        elif PDB_ID_PATTERN.match(item):
            entry.update(kind="pdb", pdb_id=item.upper(), id=item.upper())
        elif UNIPROT_PATTERN.match(item):
            entry.update(kind="uniprot", uniprot=item, id=item)
        else:
            entry.update(kind="name", id=safe_id(item))
        if entry["id"].lower() in seen:
            warnings.append(f"PROTEINS: '{item}' is listed more than once; it is docked once.")
            continue
        seen.add(entry["id"].lower())
        proteins.append(entry)
    return proteins


def parse_molecules_input(value: Any, errors: list[str]) -> tuple[list[str], str | None]:
    """MOLECULES: a comma-separated list, or the name of a CSV/TSV/TXT file with the molecules."""
    if value is None or is_blank(value):
        return [], None
    text = str(value).strip()
    path_text = normalize_path_value(text)
    if path_text and Path(path_text).is_file():
        return [], path_text
    if path_text and path_text.lower().endswith(LIST_EXTENSIONS):
        errors.append(f"MOLECULES: file not found: {path_text}")
        return [], None
    return parse_candidates(text), None


def main() -> None:
    inputs = read_inputs()
    warnings: list[str] = []
    errors: list[str] = []

    # The three values a user provides
    species, organism_id = taxonomy_for(optional_text(input_value(inputs, "SPECIES")) or DEFAULT_SPECIES, errors)
    proteins = parse_proteins(input_value(inputs, "PROTEINS"), errors, warnings)
    molecules, molecule_file = parse_molecules_input(input_value(inputs, "MOLECULES"), errors)

    if not proteins and not any(e.startswith("PROTEINS") for e in errors):
        errors.append("PROTEINS is empty; give one or several gene symbols, protein names, UniProt accessions, PDB IDs or structure file names separated by commas.")
    if not molecules and not molecule_file and not any(e.startswith("MOLECULES") for e in errors):
        errors.append("MOLECULES is empty; give drug names, PubChem or ChEMBL IDs or SMILES separated by commas, or the name of a CSV/TSV file.")
    if len(proteins) > MAX_PROTEINS_BEFORE_WARNING:
        warnings.append(f"{len(proteins)} proteins were given; docking many proteins takes long.")

    for directory in [OUTPUT_DIR, FIGURES_DIR, STRUCTURES_DIR, RESULTS_DIR, CACHE_DIR]:
        directory.mkdir(parents=True, exist_ok=True)

    box = float(DOCKING_BOX_SIZE)
    config = {
        "species": species,
        "organism_id": organism_id,
        "proteins": proteins,
        "molecules": molecules,
        "molecule_file": molecule_file,
        "structure": {
            "prefer_pdb": PREFER_PDB,
            "max_resolution": MAX_RESOLUTION,
            "alphafold_version": ALPHAFOLD_VERSION,
            "receptor_ph": RECEPTOR_PH,
        },
        "pockets": {"top_n": POCKET_TOP_N},
        "pocketvina": {
            "output_format": OUTPUT_FORMAT,
            "posebusters": POSEBUSTERS,
            "top_pockets": POCKET_TOP_N,
            "size_x": box,
            "size_y": box,
            "size_z": box,
            "thread": GPU_THREADS,
            "procs_per_gpu": PROCS_PER_GPU,
            "p2rank_threads": P2RANK_THREADS,
            "p2rank_model_experimental": P2RANK_MODEL_EXPERIMENTAL,
            "p2rank_model_alphafold": P2RANK_MODEL_ALPHAFOLD,
            "visualizations": VISUALIZATIONS,
            "seed": DOCKING_SEED,
            "force_dock": FORCE_DOCK,
        },
        "contacts": {"cutoff_a": CONTACT_CUTOFF_A},
        "paths": {
            "output_dir": str(OUTPUT_DIR).replace("\\", "/"),
            "figures_dir": str(FIGURES_DIR).replace("\\", "/"),
            "structures_dir": str(STRUCTURES_DIR).replace("\\", "/"),
            "results_dir": str(RESULTS_DIR).replace("\\", "/"),
            "cache_dir": str(CACHE_DIR).replace("\\", "/"),
        },
    }

    resolved = {
        "species": species,
        "organism_id": organism_id,
        "proteins": [{"id": p["id"], "kind": p["kind"]} for p in proteins],
        "molecule_count_inline": len(molecules),
        "molecule_file": molecule_file or "none",
        "pocket_top_n": POCKET_TOP_N,
        "docking_box": [box, box, box],
        "posebusters": POSEBUSTERS,
        "output_format": OUTPUT_FORMAT,
        "config_file": CONFIG_NAME,
        "status": "fail" if errors else "pass",
        "warnings": warnings,
        "errors": errors,
    }

    Path(CONFIG_NAME).write_text(yaml_dump(config) + "\n", encoding="utf-8")
    write_json(RESOLVED_NAME, resolved)

    protein_lines = [f"  - {p['id']} ({p['kind']})" for p in proteins] or ["  - none"]
    Path(PLAN_NAME).write_text(
        "\n".join(
            [
                "# PocketVina Docking Execution Plan",
                "",
                f"- Species: {species} (taxonomy {organism_id})",
                f"- Proteins: {len(proteins)}",
                *protein_lines,
                f"- Molecules in the input: {len(molecules) if molecules else 'file ' + str(molecule_file)}",
                f"- Pockets docked per protein: up to {POCKET_TOP_N}",
                f"- Docking box: {box} x {box} x {box}",
                f"- PoseBusters check of the best poses: {POSEBUSTERS}",
                "",
                "Downstream nodes resolve and prepare the protein structures, resolve the molecules, run the multi-pocket docking, rank the results, extract residue contacts, generate plots, and compile the final report.",
                "",
            ]
        ),
        encoding="utf-8",
    )

    manifest = {
        "status": "fail" if errors else "pass",
        "artifacts": [CONFIG_NAME, RESOLVED_NAME, PLAN_NAME],
        "warnings": warnings,
        "errors": errors,
    }
    write_json(MANIFEST_NAME, manifest)

    log_lines = [
        "Validate Parameters node complete.",
        f"Status: {'FAIL' if errors else 'PASS'}",
        f"Species: {species} (taxonomy {organism_id})",
        f"Proteins: {len(proteins)}",
        *protein_lines,
        f"Molecules in the input: {len(molecules) if molecules else 'file ' + str(molecule_file)}",
        f"Pockets docked per protein: up to {POCKET_TOP_N}",
        f"PoseBusters check: {'on' if POSEBUSTERS else 'off'}",
        f"Warnings: {len(warnings)}",
        f"Errors: {len(errors)}",
    ]
    if warnings:
        log_lines.append("Warning details:")
        log_lines.extend(f"- {warning}" for warning in warnings)
    if errors:
        log_lines.append("Error details:")
        log_lines.extend(f"- {error}" for error in errors)
    log_lines.append(f"Outputs written: {CONFIG_NAME}, {RESOLVED_NAME}, {PLAN_NAME}, {MANIFEST_NAME}.")
    print("\n".join(log_lines))

    if errors:
        raise SystemExit("Docking input validation failed.")


if __name__ == "__main__":
    main()