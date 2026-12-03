#!/usr/bin/env python3
from __future__ import annotations

import base64
import csv
import gzip
import json
import re
import shutil
import time
from pathlib import Path
from typing import Any

import yaml
from pocketvina import PocketConfig, PocketVinaConfig, PocketVinaGPU, P2RankConfig

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
REQUIRE_GPU = True                 # stop with a clear message when the machine has no NVIDIA GPU
RESTART_ON_CHANGE = True           # earlier results made with other molecules or settings are replaced
EXPORT_BEST_POSES = True           # best pose of every protein x molecule pair as an SDF file
EXPORT_RESULTS_PAGE = True         # interactive 3D page of the results

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "run_multi_pocket_docking.log"
MANIFEST_NAME = "run_multi_pocket_docking_manifest.json"

ROOT = Path.cwd().resolve()

SUMMARY_FILE = Path("runs/pocketvina_docking/outputs/protein_summary.json")
LIGANDS_FILE = Path("runs/pocketvina_docking/outputs/ligands.tsv")
PAIR_COLUMNS = ["protein", "protein_id", "ligand_id", "vina", "best_pocket", "best_mode", "ligand_efficiency", "pb_valid", "pb_status"]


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


def as_bool(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y", "on"}:
        return True
    if text in {"0", "false", "no", "n", "off"}:
        return False
    return default


def resolve_receptor(prepared: dict, struct_dir: Path, messages: list[str]) -> Path:
    """Locate the prepared receptor PDB, recreating it from the summary when the file is not on this machine.

    Order: the path recorded by Prepare Receptors, the same runs/... path under this run folder, a file of the same
    name in this run folder, and the compressed copy embedded in protein_summary.json (works on any machine)."""
    recorded = prepared.get("prepared_pdb")
    candidates: list[Path] = []
    original_name = None
    if recorded:
        original = Path(str(recorded).replace("\\", "/"))
        original_name = original.name
        candidates.append(original)
        for i, part in enumerate(original.parts):
            if part == "runs":
                candidates.append(ROOT / Path(*original.parts[i:]))
        candidates.extend(sorted(ROOT.rglob(original.name)))
    for candidate in candidates:
        if candidate.exists() and candidate.is_file():
            resolved = candidate.resolve()
            if str(candidate) != str(Path(str(recorded).replace("\\", "/"))):
                note(messages, f"Receptor path remapped: {recorded} -> {resolved}")
            return resolved
    embedded = prepared.get("prepared_pdb_gz_b64")
    if embedded:
        name = Path(prepared.get("prepared_pdb_name") or original_name or "receptor_prepared.pdb").name
        dest = struct_dir / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(gzip.decompress(base64.b64decode(embedded)))
        note(messages, f"Receptor file not found on this machine; recreated from protein_summary.json: {dest}")
        return dest.resolve()
    raise RuntimeError("the prepared receptor does not exist and the summary holds no embedded copy; run Prepare Receptors again")


def gather_receptors(summary: dict, struct_dir: Path, messages: list[str]) -> list[dict]:
    items = []
    for protein in summary.get("proteins") or []:
        prepared = protein.get("prepared") or {}
        if not prepared:
            raise RuntimeError(f"{protein['id']}: no prepared receptor in protein_summary.json; run Prepare Receptors first")
        path = resolve_receptor(prepared, struct_dir, messages)
        items.append({"id": protein["id"], "protein_id": path.stem, "path": path, "model": protein.get("p2rank_model") or "default"})
    ids = [i["protein_id"] for i in items]
    duplicates = sorted({x for x in ids if ids.count(x) > 1})
    if duplicates:
        raise RuntimeError(f"two proteins have the same receptor name: {', '.join(duplicates)}")
    if not items:
        raise RuntimeError("protein_summary.json has no proteins")
    return items


def write_inputs(items: list[dict], dock_dir: Path, messages: list[str]) -> tuple[Path, Path, int]:
    with LIGANDS_FILE.open("r", encoding="utf-8", newline="") as handle:
        ligands = [row for row in csv.DictReader(handle, delimiter="\t") if (row.get("smiles") or "").strip()]
    if not ligands:
        raise RuntimeError(f"{LIGANDS_FILE} has no molecules with a SMILES string; run Resolve Molecules first")
    smiles_file = dock_dir / "ligands.csv"
    with smiles_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["molecule_name", "smiles"])
        for row in ligands:
            writer.writerow([row["molecule_name"], row["smiles"].strip()])
    protein_list = dock_dir / "protein_files.txt"
    protein_list.write_text("".join(f"{i['path']}\n" for i in items), encoding="utf-8")
    note(messages, f"Docking {len(items)} protein(s) x {len(ligands)} molecule(s)")
    return protein_list, smiles_file, len(ligands)


def check_machine(messages: list[str]) -> None:
    """The GPU, Java for P2Rank and P2Rank itself must be available on the machine that runs this node."""
    try:
        from pocketvina.gpu import list_gpus
        from pocketvina.p2rank import check_java, ensure_p2rank
    except ImportError as exc:
        import importlib.metadata as metadata
        import sys
        found = ", ".join(sorted(f"{d.metadata['Name']} {d.version}" for d in metadata.distributions()
                                 if "pocketvina" in (d.metadata["Name"] or "").lower())) or "none"
        raise RuntimeError(f"the PocketVina package of this Python environment is too old or incomplete ({exc}); python: {sys.executable}; installed: {found}. "
                           "This recipe needs pocketvina 0.4 or newer. In that environment run 'pip uninstall -y pocketvina-gpu' and "
                           "'pip install -U pocketvina', or point the node to an environment that has it.") from exc

    gpus = list_gpus()
    if gpus:
        note(messages, "GPU: " + "; ".join(f"{g.name} ({g.memory_total_mib} MiB)" for g in gpus))
    elif REQUIRE_GPU and not list(Path("/etc/OpenCL/vendors").glob("*nvidia*")):
        raise RuntimeError("no NVIDIA GPU was found on this machine; run this node on the GPU machine (the SSH setting of the node)")
    note(messages, f"Java {check_java()} found")
    ensure_p2rank()


def make_config(cfg: dict, protein_list: Path, smiles_file: Path, results_dir: Path, model: str, pockets_dir: Path | None = None):
    pv = cfg.get("pocketvina") or {}
    kwargs: dict[str, Any] = dict(
        protein_paths=str(protein_list),
        smiles_file=str(smiles_file),
        output_dir=str(results_dir),
        output_format=str(pv.get("output_format") or "atlas"),
        top_pockets=int(pv.get("top_pockets") or 5),
        seed=int(pv.get("seed") or 42),
        posebusters=as_bool(pv.get("posebusters"), True),
        procs_per_gpu=pv.get("procs_per_gpu") or "auto",
        p2rank_config=P2RankConfig(threads=int(pv.get("p2rank_threads") or 8), visualizations=False, vis_copy_proteins=False,
                                   output_dir=str(results_dir), model=model),
        pocket_config=PocketConfig(size_x=int(pv.get("size_x") or 20), size_y=int(pv.get("size_y") or 20),
                                   size_z=int(pv.get("size_z") or 20), thread=int(pv.get("thread") or 8000)),
    )
    if pockets_dir is not None:
        kwargs["pockets_dir"] = str(pockets_dir)
    return PocketVinaConfig(**kwargs)


def predict_pockets_by_model(cfg: dict, items: list[dict], work_dir: Path, messages: list[str]) -> Path:
    """Proteins that need different P2Rank models (PDB and AlphaFold structures): P2Rank runs once per model and
    the pockets are collected in one folder, which the docking then uses."""
    from pocketvina import P2RankProcessor

    pv = cfg.get("pocketvina") or {}
    pockets_dir = ensure_dir(work_dir / "pockets")
    for model in sorted({i["model"] for i in items}):
        group = [str(i["path"]) for i in items if i["model"] == model]
        out = ensure_dir(work_dir / f"p2rank_{model}")
        note(messages, f"P2Rank model '{model}' for {len(group)} protein(s)")
        processor = P2RankProcessor(P2RankConfig(threads=int(pv.get("p2rank_threads") or 8), visualizations=False,
                                                 vis_copy_proteins=False, output_dir=str(out), model=model))
        outcome = processor.process_file_list(group)
        failed = [p for p, ok in outcome.items() if not ok]
        if failed:
            raise RuntimeError("P2Rank failed for: " + ", ".join(Path(p).name for p in failed))
        for table in (out / "proteins" / "pockets").glob("*.csv"):
            shutil.copy(table, pockets_dir / table.name)
    return pockets_dir


def run_docking(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    out_dir = cfg_path(cfg, "output_dir")
    struct_dir = cfg_path(cfg, "structures_dir")
    results_dir = cfg_path(cfg, "results_dir")
    dock_dir = ensure_dir(results_dir.parent / "docking_inputs")

    summary = read_json(SUMMARY_FILE)
    items = gather_receptors(summary, struct_dir, messages)
    protein_list, smiles_file, n_ligands = write_inputs(items, dock_dir, messages)
    check_machine(messages)

    models = sorted({i["model"] for i in items})
    pockets_dir = predict_pockets_by_model(cfg, items, dock_dir, messages) if len(models) > 1 else None
    model = models[0]
    pv = cfg.get("pocketvina") or {}

    def build():
        # top_pockets sets how many pockets are docked, so the engine is built without htvs_mode (the two cannot be combined)
        return PocketVinaGPU(make_config(cfg, protein_list, smiles_file, results_dir, model, pockets_dir))

    started = time.time()
    engine = build()
    note(messages, "Starting PocketVina docking" + (" with the PoseBusters check" if as_bool(pv.get("posebusters"), True) else ""))
    try:
        engine.execute_docking()
    except ValueError as exc:
        if not (RESTART_ON_CHANGE and ("run" in str(exc).lower() or "setting" in str(exc).lower() or "ligand" in str(exc).lower())):
            raise
        warnings.append(f"Earlier results in {results_dir.name} were made with other molecules or settings and were replaced ({exc}).")
        shutil.rmtree(results_dir, ignore_errors=True)
        engine = build()
        engine.execute_docking()
    seconds = time.time() - started

    id_of = {i["protein_id"]: i["id"] for i in items}
    for protein_id, reason in (getattr(engine, "failed_proteins", None) or {}).items():
        errors.append(f"{id_of.get(protein_id, protein_id)}: docking failed ({reason})")

    results = engine.results()
    rows = results.pairs().to_dict("records")
    for row in rows:
        row["protein"] = id_of.get(row.get("protein_id"), row.get("protein_id"))
        # the engine stores scores as 32-bit floats; they are rounded so that -9.4 is not written as -9.399999618530273
        for key, digits in (("vina", 2), ("ligand_efficiency", 4)):
            if isinstance(row.get(key), float):
                row[key] = round(row[key], digits)
    pairs_file = out_dir / "docking_pairs.tsv"
    with pairs_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PAIR_COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    modes_file = Path(results.to_combined_csv(str(out_dir / "docking_modes.csv")))
    exported: dict[str, Any] = {"pairs": pairs_file, "modes": modes_file}

    # pockets that were really docked, from the pocket number in the name of each row (<receptor>-pocket<k>)
    pockets: dict[str, set[str]] = {}
    with modes_file.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            hit = re.match(r"^(.*)-pocket(\d+)$", str(row.get("protein") or ""))
            if hit:
                pockets.setdefault(id_of.get(hit.group(1), hit.group(1)), set()).add(hit.group(2))

    if EXPORT_BEST_POSES:
        poses = results.export(str(out_dir / "best_poses"), what="best", fmt="sdf")
        exported["best_poses"] = len(poses)
        # the app brings back files of the outputs folder but not sub-folders, so the poses are also packed in one file
        exported["best_poses_zip"] = Path(shutil.make_archive(str(out_dir / "best_poses"), "zip", root_dir=str(out_dir / "best_poses")))
    if EXPORT_RESULTS_PAGE:
        try:
            exported["page"] = Path(results.show(path=str(out_dir / "docking_results.html")))
        except Exception as exc:
            warnings.append(f"The 3D results page could not be written: {type(exc).__name__}: {exc}")
    results.close()

    valid = sum(1 for r in rows if r.get("pb_valid") is True)
    invalid = sum(1 for r in rows if r.get("pb_valid") is False)
    best: dict[str, dict] = {}
    for r in sorted(rows, key=lambda r: float(r.get("vina") or 0)):
        best.setdefault(r["protein"], r)
    return {"items": items, "n_ligands": n_ligands, "rows": rows, "valid": valid, "invalid": invalid, "best": best,
            "pockets": {k: len(v) for k, v in pockets.items()}, "seconds": seconds, "exported": exported, "results_dir": results_dir}


def finish(status: str, info: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Run Multi-Pocket Docking node complete.", f"Status: {status}"]
    if info:
        lines += [f"Proteins: {len(info['items'])}", f"Molecules: {info['n_ligands']}",
                  f"Pairs docked (protein x molecule): {len(info['rows'])}"]
        if info["valid"] + info["invalid"]:
            lines.append(f"PoseBusters (best pose of each pair): {info['valid']} valid, {info['invalid']} invalid")
        if info["pockets"]:
            lines.append("Pockets docked: " + ", ".join(f"{k} {v}" for k, v in info["pockets"].items()))
        for protein, row in info["best"].items():
            lines.append(f"Best score of {protein}: {row['ligand_id']} {row['vina']} kcal/mol, pocket {row['best_pocket']}, "
                         f"PoseBusters {row.get('pb_status', 'not checked')}")
        lines.append(f"Time: {info['seconds']:.0f} s")
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: docking_pairs.tsv, docking_modes.csv, best_poses.zip (and the best_poses/ folder), docking_results.html, the results folder, "
                     "run_multi_pocket_docking_manifest.json, run_multi_pocket_docking.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    artifacts = []
    if info:
        artifacts = [file_info(p) for p in info["exported"].values() if isinstance(p, Path)] + [file_info(info["results_dir"] / "MANIFEST.json")]
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME, "artifacts": artifacts})
    if status != "PASS":
        raise SystemExit("Multi-pocket docking failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    for needed, node in ((Path(CONFIG_NAME), "Validate Parameters"), (SUMMARY_FILE, "Prepare Receptors"), (LIGANDS_FILE, "Resolve Molecules")):
        if not needed.exists():
            errors.append(f"Missing {needed}; run the {node} node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    info: dict = {}
    try:
        info = run_docking(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    finish("FAIL" if errors else "PASS", info, warnings, errors, messages)


if __name__ == "__main__":
    main()