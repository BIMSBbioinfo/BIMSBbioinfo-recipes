#!/usr/bin/env python3
from __future__ import annotations

import os
# PDBFixer needs no OpenCL, and the pocl OpenCL library in this env segfaults under WSL.
# This must be set before openmm is imported.
os.environ["OCL_ICD_VENDORS"] = "/nonexistent"

import base64
import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

import yaml
from openmm.app import PDBFile
from pdbfixer import PDBFixer

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
MIN_CHAIN_ATOMS = 200              # a chain smaller than this is not used to trim a multi-chain structure
EMBED_WARNING_MB = 20              # warn when the receptors embedded in the summary are larger than this

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "prepare_receptors.log"
MANIFEST_NAME = "prepare_receptors_manifest.json"

ROOT = Path.cwd().resolve()

SUMMARY_FILE = Path("runs/pocketvina_docking/outputs/protein_summary.json")


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


def read_json(path: str | Path) -> dict:
    file_path = Path(path)
    if not file_path.exists():
        return {}
    return json.loads(file_path.read_text(encoding="utf-8"))


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def file_info(path: Path) -> dict:
    return {
        "file": str(path).replace("\\", "/"),
        "exists": path.exists(),
        "bytes": path.stat().st_size if path.exists() else 0,
    }


def load_config(path: str | Path) -> dict[str, Any]:
    cfg_path = Path(path)
    if not cfg_path.is_absolute():
        cfg_path = (Path.cwd() / cfg_path).resolve()
    data = yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}
    data["_config_path"] = str(cfg_path)
    return data


def resolve_path(rel: str | Path) -> Path:
    path = Path(rel)
    if path.is_absolute():
        return path
    return ROOT / path


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def cfg_path(cfg: dict, key: str) -> Path:
    return ensure_dir(resolve_path(cfg["paths"][key]))


def count_pdb_records(path: Path) -> dict:
    counts = {
        "atom": 0,
        "hetatm": 0,
        "water": 0,
        "chains": 0,
    }
    chains = set()

    if not path.exists():
        return counts

    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ATOM"):
                counts["atom"] += 1
                if len(line) > 21:
                    chains.add(line[21])
            elif line.startswith("HETATM"):
                counts["hetatm"] += 1
                if line[17:20].strip() in {"HOH", "WAT"}:
                    counts["water"] += 1

    counts["chains"] = len(chains)
    return counts


def prepare_with_pdbfixer(src: Path, dest: Path, ph: float) -> dict:
    fixer = PDBFixer(filename=str(src))

    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()

    dropped_long_gaps = []
    for key, residues in list(fixer.missingResidues.items()):
        if len(residues) > 8:
            dropped_long_gaps.append(str(key))
            del fixer.missingResidues[key]

    fixer.findNonstandardResidues()
    nonstandard_count = len(fixer.nonstandardResidues)

    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    missing_atom_residue_count = len(fixer.missingAtoms)

    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)

    record_counts = count_pdb_records(dest)

    return {
        "method": "pdbfixer",
        "ph": ph,
        "dropped_long_gaps": dropped_long_gaps,
        "nonstandard_residue_count": nonstandard_count,
        "missing_atom_residue_count": missing_atom_residue_count,
        "n_atom_lines": record_counts["atom"],
        "n_hetatm_lines": record_counts["hetatm"],
        "n_water_lines": record_counts["water"],
        "n_chains": record_counts["chains"],
        "prepared_pdb": str(dest).replace("\\", "/"),
    }


def dbref_chains(text: str, accession: str | None) -> set[str]:
    """Chains that the PDB file assigns to a UniProt accession (DBREF records), if it has any."""
    if not accession:
        return set()
    chains = set()
    for line in text.splitlines():
        if line.startswith("DBREF") and not line.startswith(("DBREF1", "DBREF2")):
            parts = line.split()
            if "UNP" in parts and len(parts) > 3:
                idx = parts.index("UNP")
                if idx + 1 < len(parts) and parts[idx + 1].split("-")[0].upper() == accession.upper():
                    chains.add(parts[2])
    return chains


def keep_largest_polymer_chain(src: Path, accession: str | None, messages: list[str]) -> tuple[Path, dict]:
    """Keep one chain of a multi-chain structure: the largest chain of the protein (by its DBREF record) or, without one, the largest chain."""
    text = src.read_text(encoding="utf-8", errors="ignore")

    counts: Counter[str] = Counter()
    for line in text.splitlines():
        if line.startswith("ATOM") and len(line) > 21:
            counts[line[21]] += 1

    info = {
        "input_pdb": str(src).replace("\\", "/"),
        "chain_atom_counts": dict(counts),
        "trimmed_to_chain": None,
        "trimmed_pdb": None,
        "chain_rule": None,
    }
    if len(counts) <= 1:
        note(messages, "The structure has one polymer chain; no trimming is needed.")
        return src, info

    own = dbref_chains(text, accession) & set(counts)
    pool = Counter({c: n for c, n in counts.items() if c in own}) if own else counts
    info["chain_rule"] = "largest chain of the UniProt entry (DBREF)" if own else "largest chain"
    chain, n_atoms = pool.most_common(1)[0]

    if n_atoms < MIN_CHAIN_ATOMS:
        note(messages, "Several chains found, but the largest is too small for automatic trimming; the full structure is kept.")
        return src, info

    chain_label = chain.strip() or "A"
    trimmed = src.with_name(src.stem + f"_chain{chain_label}.pdb")
    with trimmed.open("w", encoding="utf-8") as handle:
        for line in text.splitlines(True):
            if line.startswith(("ATOM", "TER", "HETATM")) and len(line) > 21 and line[21] != chain:
                continue
            handle.write(line)

    info["trimmed_to_chain"] = chain_label
    info["trimmed_pdb"] = str(trimmed).replace("\\", "/")
    note(messages, f"Several chains found; kept chain {chain_label} with {n_atoms} ATOM records ({info['chain_rule']}).")
    return trimmed, info


def embed_receptor(dest: Path, prep_info: dict, messages: list[str], warnings: list[str]) -> int:
    """Store a compressed copy of the prepared receptor inside the summary, which is passed to the next nodes
    (also to remote runs), so that a node on another machine can recreate the receptor file."""
    try:
        payload = base64.b64encode(gzip.compress(dest.read_bytes())).decode("ascii")
    except Exception as exc:
        warnings.append(f"Could not embed a copy of {dest.name} in the summary: {exc}")
        return 0
    prep_info["prepared_pdb_name"] = dest.name
    prep_info["prepared_pdb_gz_b64"] = payload
    note(messages, f"Embedded a compressed copy of {dest.name} in the summary ({len(payload)} characters).")
    return len(payload)


def prepared_name(protein: dict) -> str:
    chosen = protein.get("chosen") or {}
    tag = chosen.get("pdb_id") or ("AF" if protein.get("structure_source") == "alphafold" else "LOCAL")
    pid = protein["id"]
    return pid if str(tag).upper() == pid.upper() else f"{pid}_{tag}"


def run_prepare(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    struct_dir = cfg_path(cfg, "structures_dir")
    summary = read_json(SUMMARY_FILE)
    ph = float((cfg.get("structure") or {}).get("receptor_ph") or 7.4)
    note(messages, f"Receptor preparation pH: {ph}")

    embedded = 0
    for protein in summary.get("proteins") or []:
        pid = protein["id"]
        try:
            raw_pdb = Path(protein.get("raw_pdb") or "")
            if not raw_pdb.exists():
                raise RuntimeError(f"raw structure file does not exist: {raw_pdb}")
            note(messages, f"[{pid}] raw structure: {raw_pdb}")
            accession = (protein.get("uniprot") or {}).get("accession")
            selected, chain_info = keep_largest_polymer_chain(raw_pdb, accession, messages)
            dest = struct_dir / f"{prepared_name(protein)}_fixed.pdb"
            note(messages, f"[{pid}] preparing the receptor with PDBFixer")
            prep = prepare_with_pdbfixer(selected, dest, ph)
            prep["chain_selection"] = chain_info
            prep["protein_id"] = dest.stem
            embedded += embed_receptor(dest, prep, messages, warnings)
            protein["prepared"] = prep
        except Exception as exc:
            errors.append(f"{pid}: {type(exc).__name__}: {exc}")
    if embedded > EMBED_WARNING_MB * 1_000_000:
        warnings.append(f"The receptors embedded in the summary are {embedded / 1e6:.0f} MB; many or large proteins make the next steps slow.")
    if not errors:
        SUMMARY_FILE.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def finish(status: str, summary: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Prepare Receptors node complete.", f"Status: {status}"]
    for p in summary.get("proteins", []):
        prep = p.get("prepared") or {}
        if not prep:
            continue
        chain = (prep.get("chain_selection") or {}).get("trimmed_to_chain") or "full structure"
        lines.append(f"{p['id']}: chain {chain}, pH {prep.get('ph')}, {prep.get('n_atom_lines')} atoms, "
                     f"{len(prep.get('dropped_long_gaps') or [])} long gaps dropped, {prep.get('prepared_pdb')}")
    lines.append(f"Receptors prepared: {sum(1 for p in summary.get('proteins', []) if p.get('prepared'))}")
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: protein_summary.json (updated), the prepared receptor files, prepare_receptors_manifest.json, prepare_receptors.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    prepared_files = [Path(p["prepared"]["prepared_pdb"]) for p in summary.get("proteins", []) if p.get("prepared")]
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME,
                               "artifacts": [file_info(SUMMARY_FILE)] + [file_info(p) for p in prepared_files]})
    if status != "PASS":
        raise SystemExit("Receptor preparation failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing required config file: {CONFIG_NAME}. Run the Validate Parameters node first.")
    if not SUMMARY_FILE.exists():
        errors.append(f"Missing {SUMMARY_FILE}. Run the Resolve Protein Structures node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    summary = run_prepare(messages, warnings, errors)
    for p in summary.get("proteins", []):
        prepared = (p.get("prepared") or {}).get("prepared_pdb")
        if prepared and not Path(prepared).exists():
            errors.append(f"{p['id']}: the prepared receptor was not written: {prepared}")
    finish("FAIL" if errors else "PASS", summary, warnings, errors, messages)


if __name__ == "__main__":
    main()