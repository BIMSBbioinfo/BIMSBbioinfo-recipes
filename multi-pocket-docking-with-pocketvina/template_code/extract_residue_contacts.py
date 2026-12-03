#!/usr/bin/env python3
from __future__ import annotations

import base64
import csv
import gzip
import json
import math
import re
import zipfile
from pathlib import Path
from typing import Any

import yaml

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
HBOND_CUTOFF = 3.5                 # Angstrom between a nitrogen or oxygen of the molecule and of the protein (distance only, no angle)
HYDROPHOBIC_CUTOFF_DEFAULT = 4.5   # Angstrom between carbons; the recipe setting contacts.cutoff_a overrides it
DONOR_ELEM = {"N", "O"}
ACCEPTOR_ELEM = {"N", "O", "S"}
HYDRO_ELEM = {"C"}
MAX_HYDROPHOBIC_LISTED = 8         # residues named in the fingerprint table, closest first
FAR_POSE_DISTANCE = 6.0            # a pose with no protein atom closer than this is probably not in the pocket

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "extract_residue_contacts.log"
MANIFEST_NAME = "extract_residue_contacts_manifest.json"

CONTACT_COLUMNS = ["protein", "molecule_name", "pocket", "residue", "chain", "resn", "resi", "protein_atom", "ligand_atom", "distance", "type"]
FINGERPRINT_COLUMNS = ["protein", "molecule_name", "pocket", "n_hbond", "n_hydrophobic", "hbond_residues", "hydrophobic_residues"]
POSE_FILE = re.compile(r"^(?P<receptor>.+)-pocket(?P<pocket>\d+)-(?P<molecule>.+)_best\.sdf$")


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def file_info(path: Path) -> dict:
    return {"file": str(path).replace("\\", "/"), "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else 0}


def load_config(path: str) -> dict[str, Any]:
    return yaml.safe_load((Path.cwd() / path).read_text(encoding="utf-8")) or {}


def parse_protein_atoms(text: str) -> list[dict[str, Any]]:
    atoms = []
    for line in text.splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            name = line[12:16].strip()
            resn = line[17:20].strip()
            resi = line[22:26].strip()
            chain = line[21].strip() or "A"
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            elem = (line[76:78].strip() or name[:1] or "C").upper()
        except (ValueError, IndexError):
            continue
        atoms.append({"name": name, "resn": resn, "resi": resi, "chain": chain, "elem": elem, "xyz": xyz, "label": f"{resn}{resi}"})
    return atoms


def parse_sdf_atoms(text: str) -> list[dict[str, Any]]:
    """Heavy atoms of the first molecule of an SDF text (V2000 molfile); hydrogens are left out."""
    lines = text.splitlines()
    if len(lines) < 5:
        raise RuntimeError("the SDF file is empty")
    counts = lines[3]
    if "V3000" in counts:
        raise RuntimeError("V3000 molfiles are not supported")
    n_atoms = int(counts[:3])
    atoms = []
    for index, line in enumerate(lines[4:4 + n_atoms], start=1):
        parts = line.split()
        symbol = parts[3].strip().capitalize()
        if symbol == "H":
            continue
        atoms.append({"name": f"{symbol}{index}", "elem": symbol.upper(), "xyz": (float(parts[0]), float(parts[1]), float(parts[2]))})
    return atoms


def dist(a, b) -> float:
    return math.sqrt(sum((left - right) ** 2 for left, right in zip(a, b)))


def contacts_for(protein_atoms: list[dict], ligand_atoms: list[dict], hydrophobic_cutoff: float) -> tuple[list[dict], float]:
    """Hydrogen bonds and hydrophobic contacts by distance, the closest atom pair of each residue and type, and the
    smallest distance between the molecule and the protein."""
    rows = []
    closest = float("inf")
    for ligand_atom in ligand_atoms:
        for protein_atom in protein_atoms:
            d = dist(ligand_atom["xyz"], protein_atom["xyz"])
            closest = min(closest, d)
            kind = None
            if d <= HBOND_CUTOFF and ((ligand_atom["elem"] in DONOR_ELEM and protein_atom["elem"] in ACCEPTOR_ELEM)
                                      or (ligand_atom["elem"] in ACCEPTOR_ELEM and protein_atom["elem"] in DONOR_ELEM)):
                kind = "hbond"
            elif d <= hydrophobic_cutoff and ligand_atom["elem"] in HYDRO_ELEM and protein_atom["elem"] in HYDRO_ELEM:
                kind = "hydrophobic"
            if kind:
                rows.append({"residue": protein_atom["label"], "chain": protein_atom["chain"], "resn": protein_atom["resn"],
                             "resi": protein_atom["resi"], "protein_atom": protein_atom["name"], "ligand_atom": ligand_atom["name"],
                             "distance": round(d, 2), "type": kind})
    best: dict[tuple, dict] = {}
    for row in rows:
        key = (row["residue"], row["type"])
        if key not in best or row["distance"] < best[key]["distance"]:
            best[key] = row
    return list(best.values()), closest


def receptor_text(protein: dict, struct_dir: Path) -> str:
    """The prepared receptor, from its file or from the copy embedded in protein_summary.json."""
    prepared = protein.get("prepared") or {}
    name = Path(prepared.get("prepared_pdb_name") or "").name
    for candidate in (Path(str(prepared.get("prepared_pdb") or "").replace("\\", "/")), struct_dir / name if name else None):
        if candidate and candidate.is_file():
            return candidate.read_text(encoding="utf-8", errors="ignore")
    if prepared.get("prepared_pdb_gz_b64"):
        return gzip.decompress(base64.b64decode(prepared["prepared_pdb_gz_b64"])).decode("utf-8", errors="ignore")
    raise RuntimeError(f"{protein['id']}: the prepared receptor is not available; run Prepare Receptors")


def run_contacts(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    out_dir = Path.cwd() / cfg["paths"]["output_dir"]
    struct_dir = Path.cwd() / cfg["paths"]["structures_dir"]
    cutoff = float((cfg.get("contacts") or {}).get("cutoff_a", HYDROPHOBIC_CUTOFF_DEFAULT))
    summary = json.loads((out_dir / "protein_summary.json").read_text(encoding="utf-8"))
    by_receptor = {(p.get("prepared") or {}).get("protein_id") or p["id"]: p for p in summary.get("proteins", [])}

    receptors: dict[str, list[dict]] = {}
    contact_rows: list[dict] = []
    fingerprint: list[dict] = []
    # the poses: the files of the best_poses folder, or the best_poses.zip file when only that came back from the docking machine
    poses: list[tuple[str, str]] = []
    folder = out_dir / "best_poses"
    if folder.exists():
        poses = [(p.name, p.read_text(encoding="utf-8", errors="ignore")) for p in sorted(folder.rglob("*_best.sdf"))]
    archive = out_dir / "best_poses.zip"
    if not poses and archive.exists():
        with zipfile.ZipFile(archive) as bundle:
            poses = [(Path(n).name, bundle.read(n).decode("utf-8", errors="ignore")) for n in sorted(bundle.namelist()) if n.endswith("_best.sdf")]
    if not poses:
        raise RuntimeError("no best-pose SDF files were found in best_poses/ or best_poses.zip; run the Run Multi-Pocket Docking node first")
    note(messages, f"Best poses: {len(poses)}; H-bond cutoff {HBOND_CUTOFF} A, hydrophobic cutoff {cutoff} A")

    for pose_name, pose_text in poses:
        hit = POSE_FILE.match(pose_name)
        if not hit or hit.group("receptor") not in by_receptor:
            warnings.append(f"{pose_name}: the file name does not match a docked protein; skipped.")
            continue
        protein = by_receptor[hit.group("receptor")]
        pid, molecule, pocket = protein["id"], hit.group("molecule"), int(hit.group("pocket"))
        try:
            if hit.group("receptor") not in receptors:
                receptors[hit.group("receptor")] = parse_protein_atoms(receptor_text(protein, struct_dir))
            ligand_atoms = parse_sdf_atoms(pose_text)
            if not ligand_atoms:
                raise RuntimeError("the pose has no heavy atoms")
            hits, closest = contacts_for(receptors[hit.group("receptor")], ligand_atoms, cutoff)
        except Exception as exc:
            errors.append(f"{pid} / {molecule}: {type(exc).__name__}: {exc}")
            continue
        if closest > FAR_POSE_DISTANCE:
            warnings.append(f"{pid} / {molecule}: no protein atom within {FAR_POSE_DISTANCE} A of the pose; it is probably not in the pocket.")
        elif not hits:
            warnings.append(f"{pid} / {molecule}: no contact within the cutoffs.")
        for row in hits:
            contact_rows.append({"protein": pid, "molecule_name": molecule, "pocket": pocket, **row})
        hb = sorted((h for h in hits if h["type"] == "hbond"), key=lambda h: h["distance"])
        hp = sorted((h for h in hits if h["type"] == "hydrophobic"), key=lambda h: h["distance"])
        fingerprint.append({
            "protein": pid, "molecule_name": molecule, "pocket": pocket, "n_hbond": len(hb), "n_hydrophobic": len(hp),
            "hbond_residues": "; ".join(f"{h['residue']} ({h['distance']:.1f} A)" for h in hb) or "None",
            "hydrophobic_residues": "; ".join(f"{h['residue']} ({h['distance']:.1f} A)" for h in hp[:MAX_HYDROPHOBIC_LISTED]) or "None"})

    if fingerprint and not errors:
        contact_rows.sort(key=lambda r: (r["protein"], r["molecule_name"], r["type"], r["distance"]))
        with (out_dir / "contacts.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=CONTACT_COLUMNS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(contact_rows)
        with (out_dir / "contact_fingerprint.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FINGERPRINT_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(fingerprint)
    return {"fingerprint": fingerprint, "n_contacts": len(contact_rows), "out_dir": out_dir, "cutoff": cutoff}


def finish(status: str, info: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Extract Residue Contacts node complete.", f"Status: {status}"]
    fp = info.get("fingerprint") or []
    if fp:
        lines += [f"Poses analysed: {len(fp)}", f"Contacts: {info['n_contacts']}",
                  f"H-bond cutoff A: {HBOND_CUTOFF}", f"Hydrophobic cutoff A: {info['cutoff']}"]
        for row in fp[:5]:
            lines.append(f"{row['protein']} / {row['molecule_name']} (pocket {row['pocket']}): {row['n_hbond']} H-bond residue(s), "
                         f"{row['n_hydrophobic']} hydrophobic")
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: contacts.tsv, contact_fingerprint.tsv, extract_residue_contacts_manifest.json, extract_residue_contacts.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    out_dir = info.get("out_dir")
    artifacts = [file_info(out_dir / n) for n in ("contacts.tsv", "contact_fingerprint.tsv")] if out_dir else []
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME, "artifacts": artifacts})
    if status != "PASS":
        raise SystemExit("Residue contact extraction failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing {CONFIG_NAME}; run the Validate Parameters node first.")
        finish("FAIL", {}, warnings, errors, messages)
    out_dir = Path.cwd() / load_config(CONFIG_NAME)["paths"]["output_dir"]
    for name, node in (("protein_summary.json", "Prepare Receptors"), ("docking_ranking.tsv", "Rank Docking Results")):
        if not (out_dir / name).exists():
            errors.append(f"Missing {out_dir / name}; run the {node} node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    info: dict = {}
    try:
        info = run_contacts(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    finish("FAIL" if errors else "PASS", info, warnings, errors, messages)


if __name__ == "__main__":
    main()