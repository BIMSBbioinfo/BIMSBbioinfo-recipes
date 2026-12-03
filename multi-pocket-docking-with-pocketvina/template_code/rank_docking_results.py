#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import re
import statistics
from pathlib import Path
from typing import Any

import yaml

# Advanced settings: fixed defaults of this node, not shown in the Data Input node.
PB_INVALID_WARNING = True          # warn when the best-scoring molecule of a protein has a physically invalid pose

CONFIG_NAME = "docking_config.yaml"
LOG_NAME = "rank_docking_results.log"
MANIFEST_NAME = "rank_docking_results_manifest.json"

RANKING_COLUMNS = ["protein", "rank", "rank_valid_only", "molecule_name", "vina", "ligand_efficiency", "best_pocket",
                   "n_pockets_docked", "pocket_gap", "pb_valid", "pb_status", "mw", "logp", "n_heavy", "smiles", "source",
                   "pubchem_cid", "chembl_id", "query_name"]
POCKET_COLUMNS = ["protein", "molecule_name", "pocket", "best_vina"]


def note(messages: list[str], text: str) -> None:
    print(text)
    messages.append(text)


def write_json(path: str | Path, data: Any) -> None:
    Path(path).write_text(json.dumps(data, indent=2), encoding="utf-8")


def file_info(path: Path) -> dict:
    return {"file": str(path).replace("\\", "/"), "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else 0}


def read_table(path: Path, delimiter: str) -> list[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def to_float(value: Any, digits: int | None = None) -> float | None:
    """A number from a table cell; the engine stores scores as 32-bit floats, so they are rounded when they are read."""
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return round(number, digits) if digits is not None else number


def to_bool(value: Any) -> bool | None:
    text = str(value).strip().lower()
    return True if text == "true" else False if text == "false" else None


def fmt(value: Any, digits: int = 2) -> Any:
    return "" if value is None else (round(value, digits) if isinstance(value, float) else value)


def load_config(path: str) -> dict[str, Any]:
    return yaml.safe_load((Path.cwd() / path).read_text(encoding="utf-8")) or {}


def pocket_scores_from_modes(modes: list[dict], id_of: dict[str, str]) -> dict[tuple[str, str], dict[int, float]]:
    """Best Vina score of each protein x molecule in each docked pocket, from the table of all poses
    (its protein column is <receptor>-pocket<k>)."""
    scores: dict[tuple[str, str], dict[int, float]] = {}
    if not modes:
        return scores
    affinity_col = next((c for c in modes[0] if "affinity" in c.lower()), None)
    if affinity_col is None:
        raise RuntimeError("docking_modes.csv has no affinity column")
    for row in modes:
        hit = re.match(r"^(.*)-pocket(\d+)$", str(row.get("protein") or ""))
        value = to_float(row.get(affinity_col), 2)
        if not hit or value is None:
            continue
        key = (id_of.get(hit.group(1), hit.group(1)), str(row.get("molecule_name")))
        pocket = int(hit.group(2))
        per_pocket = scores.setdefault(key, {})
        per_pocket[pocket] = min(value, per_pocket.get(pocket, value))
    return scores


def run_rank(messages: list[str], warnings: list[str], errors: list[str]) -> dict:
    cfg = load_config(CONFIG_NAME)
    out_dir = Path.cwd() / cfg["paths"]["output_dir"]
    summary = json.loads((out_dir / "protein_summary.json").read_text(encoding="utf-8"))
    id_of = {(p.get("prepared") or {}).get("protein_id") or p["id"]: p["id"] for p in summary.get("proteins", [])}

    pairs = read_table(out_dir / "docking_pairs.tsv", "\t")
    modes = read_table(out_dir / "docking_modes.csv", ",")
    ligands = {row["molecule_name"]: row for row in read_table(out_dir / "ligands.tsv", "\t")}
    if not pairs:
        raise RuntimeError("docking_pairs.tsv has no rows; the docking produced no poses")
    pocket_scores = pocket_scores_from_modes(modes, id_of)

    ranking: list[dict] = []
    by_protein: dict[str, list[dict]] = {}
    for row in pairs:
        by_protein.setdefault(row["protein"], []).append(row)

    for protein, rows in by_protein.items():
        entries = []
        for row in rows:
            name = row["ligand_id"]
            per_pocket = pocket_scores.get((protein, name), {})
            best_pocket = int(float(row["best_pocket"])) if to_float(row.get("best_pocket")) is not None else None
            gap = None
            others = [v for k, v in per_pocket.items() if k != best_pocket]
            if best_pocket in per_pocket and others:
                gap = per_pocket[best_pocket] - statistics.mean(others)
            meta = ligands.get(name, {})
            entries.append({
                "protein": protein, "molecule_name": name, "vina": to_float(row.get("vina"), 2),
                "ligand_efficiency": to_float(row.get("ligand_efficiency"), 3), "best_pocket": best_pocket,
                "n_pockets_docked": len(per_pocket) or None, "pocket_gap": gap, "pb_valid": to_bool(row.get("pb_valid")),
                "pb_status": row.get("pb_status") or "not checked", "mw": to_float(meta.get("rdkit_mw")),
                "logp": to_float(meta.get("rdkit_logp")), "n_heavy": meta.get("rdkit_n_heavy"), "smiles": meta.get("smiles"),
                "source": meta.get("source"), "pubchem_cid": meta.get("pubchem_cid"), "chembl_id": meta.get("chembl_id"),
                "query_name": meta.get("query_name"),
            })
        entries.sort(key=lambda e: (e["vina"] if e["vina"] is not None else 0.0, -(e["ligand_efficiency"] or 0.0), e["molecule_name"]))
        valid_rank = 0
        for i, entry in enumerate(entries, start=1):
            entry["rank"] = i
            if entry["pb_valid"] is False:
                entry["rank_valid_only"] = None
            else:
                valid_rank += 1
                entry["rank_valid_only"] = valid_rank
        ranking.extend(entries)

        if PB_INVALID_WARNING and entries and entries[0]["pb_valid"] is False:
            warnings.append(f"{protein}: the best-scoring molecule, {entries[0]['molecule_name']}, has a physically invalid pose "
                            f"({entries[0]['pb_status']}); its score should not be trusted. See rank_valid_only.")
        docked = {e["molecule_name"] for e in entries}
        missing = [n for n in ligands if n not in docked]
        if missing:
            warnings.append(f"{protein}: no pose for {', '.join(missing)}; these molecules could not be docked.")

    for protein in (p["id"] for p in summary.get("proteins", [])):
        if protein not in by_protein:
            errors.append(f"{protein}: no docking result")
    pocket_rows = [{"protein": p, "molecule_name": m, "pocket": k, "best_vina": v}
                   for (p, m), d in sorted(pocket_scores.items()) for k, v in sorted(d.items())]

    if not errors:
        with (out_dir / "docking_ranking.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=RANKING_COLUMNS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows({k: fmt(v) for k, v in e.items()} for e in ranking)
        with (out_dir / "docking_pocket_scores.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=POCKET_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows({k: fmt(v) for k, v in r.items()} for r in pocket_rows)
        per_protein = {}
        info = {p["id"]: p for p in summary.get("proteins", [])}
        for protein, rows in by_protein.items():
            top = [e for e in ranking if e["protein"] == protein]
            ch = (info.get(protein) or {}).get("chosen") or {}
            per_protein[protein] = {
                "structure_source": (info.get(protein) or {}).get("structure_source"),
                "structure": ch.get("pdb_id") or ch.get("alphafold") or ch.get("local_file"),
                "resolution": ch.get("resolution"),
                "uniprot": ((info.get(protein) or {}).get("uniprot") or {}).get("accession"),
                "molecules": len(top), "pb_valid": sum(1 for e in top if e["pb_valid"] is True),
                "pb_invalid": sum(1 for e in top if e["pb_valid"] is False),
                "best": {"molecule": top[0]["molecule_name"], "vina": top[0]["vina"]} if top else None,
                "pockets_docked": max((e["n_pockets_docked"] or 0 for e in top), default=0),
            }
        write_json(out_dir / "ranking_summary.json", {"proteins": per_protein})
    return {"ranking": ranking, "pockets": pocket_rows, "out_dir": out_dir}


def finish(status: str, info: dict, warnings: list[str], errors: list[str], messages: list[str]) -> None:
    lines = ["Rank Docking Results node complete.", f"Status: {status}"]
    ranking = info.get("ranking") or []
    if ranking:
        proteins = list(dict.fromkeys(e["protein"] for e in ranking))
        lines += [f"Proteins: {len(proteins)}", f"Protein x molecule pairs: {len(ranking)}"]
        lines.append(f"PoseBusters: {sum(1 for e in ranking if e['pb_valid'] is True)} valid, "
                     f"{sum(1 for e in ranking if e['pb_valid'] is False)} invalid")
        for protein in proteins:
            top = [e for e in ranking if e["protein"] == protein][:3]
            lines.append(f"Top of {protein}: " + "; ".join(f"{e['molecule_name']} {e['vina']} (pocket {e['best_pocket']})" for e in top))
    lines.append(f"Warnings: {len(warnings)}")
    lines.extend(f"  [warning] {w}" for w in warnings)
    lines.append(f"Errors: {len(errors)}")
    lines.extend(f"  [error] {e}" for e in errors)
    if status == "PASS":
        lines.append("Outputs written: docking_ranking.tsv, docking_pocket_scores.tsv, ranking_summary.json, "
                     "rank_docking_results_manifest.json, rank_docking_results.log.")
    print("\n".join(lines))
    Path(LOG_NAME).write_text("\n".join(messages + [""] + lines) + "\n", encoding="utf-8")
    out_dir = info.get("out_dir")
    artifacts = [file_info(out_dir / n) for n in ("docking_ranking.tsv", "docking_pocket_scores.tsv", "ranking_summary.json")] if out_dir else []
    write_json(MANIFEST_NAME, {"status": status.lower(), "warnings": warnings, "errors": errors, "log": LOG_NAME, "artifacts": artifacts})
    if status != "PASS":
        raise SystemExit("Ranking of the docking results failed.")


def main() -> None:
    warnings: list[str] = []
    errors: list[str] = []
    messages: list[str] = []
    if not Path(CONFIG_NAME).exists():
        errors.append(f"Missing {CONFIG_NAME}; run the Validate Parameters node first.")
        finish("FAIL", {}, warnings, errors, messages)
    out_dir = Path.cwd() / load_config(CONFIG_NAME)["paths"]["output_dir"]
    for name, node in (("protein_summary.json", "Prepare Receptors"), ("ligands.tsv", "Resolve Molecules"),
                       ("docking_pairs.tsv", "Run Multi-Pocket Docking"), ("docking_modes.csv", "Run Multi-Pocket Docking")):
        if not (out_dir / name).exists():
            errors.append(f"Missing {out_dir / name}; run the {node} node first.")
    if errors:
        finish("FAIL", {}, warnings, errors, messages)
    info: dict = {}
    try:
        info = run_rank(messages, warnings, errors)
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
    finish("FAIL" if errors else "PASS", info, warnings, errors, messages)


if __name__ == "__main__":
    main()